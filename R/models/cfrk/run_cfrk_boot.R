run_cfrk_boot <- function(cfg, boot_dir = cfg$paths$outputs_boot_mb, resume = TRUE) {
  boot_idxs_rds <- file.path(boot_dir, "boot_idxs_loc.rds")
  if (!file.exists(boot_idxs_rds)) {
    stop("Bootstrap station index file not found: ", boot_idxs_rds, ". Run generate_mb_boot_splits(cfg) first.")
  }

  cp <- cfg$cfrk_params
  bp_boot <- cfg$boot_params
  B <- as.integer(bp_boot$B)
  boot_idxs_loc <- readRDS(boot_idxs_rds)
  if (length(boot_idxs_loc) < B) {
    stop("boot_idxs_loc.rds contains only ", length(boot_idxs_loc), " replicates (expected ", B, ").")
  }

  cfrk_boot_dir <- file.path(boot_dir, "cfrk")
  ensure_dir(cfrk_boot_dir)

  rep_files <- file.path(cfrk_boot_dir, sprintf("cfrk_boot_rep_%02d.rds", seq_len(B)))
  pending_reps <- if (isTRUE(resume)) which(!file.exists(rep_files)) else seq_len(B)

  cat(sprintf("=== Step 06 [CFRK]: Moving-Block Bootstrap (%d/%d pending replicates) ===\n",
              length(pending_reps), B))
  t0 <- proc.time()[[3L]]

  baus_obj <- prepare_cfrk_baus_and_basis(cfg)
  d1_meta_path <- file.path(cfg$paths$d1_trimmed, "D1_metadata.rds")
  sh_area_path <- file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData")
  baus_rds_path <- cfg$paths$cfrk_baus_rds
  threshold <- cfg$exceedance_threshold

  d1_meta <- readRDS(d1_meta_path)
  e_sh <- new.env(parent = emptyenv())
  load(sh_area_path, envir = e_sh)
  sh_area <- e_sh$sh_area_north_geocoord
  sh_ids <- as.character(sh_area$id_area)

  spdf_check <- build_cfrk_station_compositions(
    df_obs = d1_meta$df_observations_D1,
    df_centraline = d1_meta$df_centraline,
    threshold = threshold,
    zero_eps = cp$zero_eps,
    crs_epsg = cp$crs_epsg
  )
  cent_codes <- as.character(d1_meta$df_centraline$air_quality_station_nat_code)
  if (!identical(as.character(spdf_check$stationid), cent_codes)) {
    stop("Station ordering mismatch between build_cfrk_station_compositions() and df_centraline.")
  }

  if (length(pending_reps) > 0L) {
    n_workers <- min(12L, as.integer(cfg$cv_workers), length(pending_reps))
    cat(sprintf("[CFRK boot] Running %d replicate(s) on %d PSOCK worker(s)...\n",
                length(pending_reps), n_workers))
    proj_root <- cfg$project_root

    worker_init <- function(proj_root, baus_rds_path, d1_meta_path, sh_area_path, cp, threshold) {
      suppressPackageStartupMessages({
        library(FRK)
        library(sf)
        library(sp)
        library(compositions)
        library(terra)
        library(exactextractr)
        library(methods)
      })
      FRK::opts_FRK$set("progress", FALSE)
      FRK::opts_FRK$set("verbose", FALSE)
      source(file.path(proj_root, "R/utils/io_helpers.R"))
      source(file.path(proj_root, "R/models/cfrk/cfrk_core.R"))

      cache <- new.env(parent = globalenv())
      cache$baus_obj <- readRDS(baus_rds_path)
      d1_w <- readRDS(d1_meta_path)
      cache$spdf_full <- build_cfrk_station_compositions(
        df_obs = d1_w$df_observations_D1,
        df_centraline = d1_w$df_centraline,
        threshold = threshold,
        zero_eps = cp$zero_eps,
        crs_epsg = cp$crs_epsg
      )
      e_sh_w <- new.env(parent = emptyenv())
      load(sh_area_path, envir = e_sh_w)
      cache$comuni_utm <- sf::st_transform(e_sh_w$sh_area_north_geocoord, cp$crs_epsg)
      assign(".cfrk_boot_cache", cache, envir = .GlobalEnv)
      TRUE
    }

    worker_boot_fn <- function(b, boot_idxs_loc, cfrk_boot_dir, cp) {
      t_b <- proc.time()[[3L]]
      cache <- get(".cfrk_boot_cache", envir = .GlobalEnv)
      baus_obj <- cache$baus_obj
      spdf_full <- cache$spdf_full
      comuni_utm <- cache$comuni_utm

      idx_st <- as.integer(boot_idxs_loc[[b]])
      data_spdf_b <- spdf_full[idx_st, ]

      fit_res <- fit_predict_cfrk_single(
        data_spdf = data_spdf_b,
        GridBAUs = baus_obj$GridBAUs,
        basis = baus_obj$basis,
        comuni_utm = comuni_utm,
        n_em = cp$n_em,
        tol = cp$tol,
        obs_fs = cp$obs_fs,
        k_type = cp$k_type,
        crs_epsg = cp$crs_epsg,
        print_lik = FALSE
      )

      elapsed_b <- proc.time()[[3L]] - t_b
      rep_obj <- list(
        replicate = as.integer(b),
        n_stations_boot = length(idx_st),
        n_stations_unique = length(unique(idx_st)),
        id_area = as.character(fit_res$df_exc_prob$id_area),
        prob = as.numeric(fit_res$df_exc_prob$z),
        beta_hat = fit_res$beta_hat,
        elapsed = elapsed_b
      )
      saveRDS(rep_obj, file = file.path(cfrk_boot_dir, sprintf("cfrk_boot_rep_%02d.rds", b)))
      list(replicate = b, elapsed = elapsed_b, n_stations = length(idx_st))
    }

    cl <- parallel::makePSOCKcluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, worker_init, proj_root, baus_rds_path, d1_meta_path, sh_area_path, cp, threshold)
    parallel::parLapplyLB(
      cl,
      pending_reps,
      worker_boot_fn,
      boot_idxs_loc = boot_idxs_loc,
      cfrk_boot_dir = cfrk_boot_dir,
      cp = cp
    )
  }

  missing <- which(!file.exists(rep_files))
  if (length(missing) > 0L) {
    stop("CFRK bootstrap missing replicate outputs: ", paste(missing, collapse = ", "))
  }

  prob_matrix <- matrix(NA_real_, nrow = B, ncol = length(sh_ids))
  colnames(prob_matrix) <- sh_ids
  rownames(prob_matrix) <- sprintf("b%02d", seq_len(B))
  rep_times <- numeric(B)

  for (b in seq_len(B)) {
    rep_b <- readRDS(rep_files[b])
    idx_m <- match(sh_ids, as.character(rep_b$id_area))
    if (anyNA(idx_m)) {
      stop("CFRK bootstrap municipality mismatch in replicate ", b)
    }
    prob_matrix[b, ] <- as.numeric(rep_b$prob[idx_m])
    rep_times[b] <- rep_b$elapsed
  }

  if (anyNA(prob_matrix)) {
    stop("CFRK bootstrap aggregated matrix contains ", sum(is.na(prob_matrix)), " NA value(s).")
  }

  prob_list <- lapply(seq_along(sh_ids), function(j) unname(as.numeric(prob_matrix[, j])))
  names(prob_list) <- sh_ids

  agg_out <- list(
    prob_matrix = prob_matrix,
    prob_list = prob_list,
    id_area = sh_ids,
    B = B,
    rep_elapsed = rep_times
  )
  saveRDS(agg_out, file = file.path(cfrk_boot_dir, "cfrk_boot_exc_probs.rds"))

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf(
    "[CFRK boot] Saved %d x %d exceedance matrix (range=[%.4f, %.4f], NA=%d) in %.1fs.\n",
    nrow(prob_matrix), ncol(prob_matrix),
    min(prob_matrix), max(prob_matrix), sum(is.na(prob_matrix)), elapsed
  ))
  invisible(agg_out)
}
