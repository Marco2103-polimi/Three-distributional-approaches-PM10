run_cfrk_boot <- function(cfg,
                          boot_dir = cfg$paths$outputs_boot_mb,
                          resume = isTRUE(cfg$use_cache),
                          n_workers = min(12L, as.integer(cfg$cv_workers))) {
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

  rep_files <- file.path(cfrk_boot_dir, sprintf("cfrk_boot_rep_%03d.rds", seq_len(B)))
  pending_reps <- if (isTRUE(resume)) which(!file.exists(rep_files)) else seq_len(B)

  cat(sprintf("=== Step 06 [CFRK]: Moving-Block Bootstrap (%d/%d pending replicates) ===\n",
              length(pending_reps), B))
  t0 <- proc.time()[[3L]]

  baus_obj <- prepare_cfrk_baus_and_basis(cfg)
  d0_meta_path <- file.path(cfg$paths$trim_inputs, "D0_metadata.rds")
  sh_area_path <- file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData")
  baus_rds_path <- cfg$paths$cfrk_baus_rds
  threshold <- cfg$exceedance_threshold

  e_sh <- new.env(parent = emptyenv())
  load(sh_area_path, envir = e_sh)
  sh_ids <- as.character(e_sh$sh_area_north_geocoord$id_area)

  if (length(pending_reps) > 0L) {
    eff_workers <- min(as.integer(n_workers), length(pending_reps))
    cat(sprintf("[CFRK boot] Running %d replicate(s) on %d PSOCK worker(s)...\n",
                length(pending_reps), eff_workers))
    proj_root <- cfg$project_root

    worker_init <- function(proj_root, baus_rds_path, d0_meta_path, sh_area_path, cp, threshold) {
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
      d0_w <- readRDS(d0_meta_path)
      cache$df_centraline <- d0_w$df_centraline
      cache$station_codes <- as.character(d0_w$df_centraline$air_quality_station_nat_code)
      e_sh_w <- new.env(parent = emptyenv())
      load(sh_area_path, envir = e_sh_w)
      cache$comuni_utm <- sf::st_transform(e_sh_w$sh_area_north_geocoord, cp$crs_epsg)
      cache$threshold <- threshold
      assign(".cfrk_boot_cache", cache, envir = .GlobalEnv)
      TRUE
    }

    worker_boot_fn <- function(b, boot_dir, cfrk_boot_dir, cp) {
      t_b <- proc.time()[[3L]]
      cache <- get(".cfrk_boot_cache", envir = .GlobalEnv)
      rep_data <- readRDS(file.path(boot_dir, sprintf("rep_%03d", b), "rep_trim_data.rds"))

      df_cent_uniq <- cache$df_centraline[rep_data$uniq_idx, , drop = FALSE]
      spdf_uniq <- build_cfrk_station_compositions(
        df_obs = rep_data$df_obs_trim_uniq,
        df_centraline = df_cent_uniq,
        threshold = cache$threshold,
        zero_eps = cp$zero_eps,
        crs_epsg = cp$crs_epsg
      )

      target_codes <- cache$station_codes[rep_data$idx_st]
      idx_expand <- match(target_codes, as.character(spdf_uniq$stationid))
      if (anyNA(idx_expand)) {
        stop("CFRK bootstrap station matching failure in replicate ", b)
      }
      data_spdf_b <- spdf_uniq[idx_expand, ]

      fit_res <- fit_predict_cfrk_single(
        data_spdf = data_spdf_b,
        GridBAUs = cache$baus_obj$GridBAUs,
        basis = cache$baus_obj$basis,
        comuni_utm = cache$comuni_utm,
        n_em = cp$n_em,
        tol = cp$tol,
        obs_fs = cp$obs_fs,
        k_type = cp$k_type,
        crs_epsg = cp$crs_epsg,
        print_lik = FALSE
      )

      elapsed_b <- proc.time()[[3L]] - t_b
      rep_obj <- list(
        replicate         = as.integer(b),
        n_stations_boot   = length(rep_data$idx_st),
        n_stations_unique = length(rep_data$uniq_idx),
        id_area           = as.character(fit_res$df_exc_prob$id_area),
        prob              = as.numeric(fit_res$df_exc_prob$z),
        beta_hat          = fit_res$beta_hat,
        elapsed           = elapsed_b
      )
      saveRDS(rep_obj, file = file.path(cfrk_boot_dir, sprintf("cfrk_boot_rep_%03d.rds", b)))
      list(replicate = b, elapsed = elapsed_b, n_stations = length(rep_data$idx_st))
    }

    cl <- parallel::makePSOCKcluster(eff_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, worker_init, proj_root, baus_rds_path, d0_meta_path, sh_area_path, cp, threshold)
    parallel::parLapplyLB(
      cl,
      pending_reps,
      worker_boot_fn,
      boot_dir = boot_dir,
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
  rownames(prob_matrix) <- sprintf("b%03d", seq_len(B))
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
    prob_list   = prob_list,
    id_area     = sh_ids,
    B           = B,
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
