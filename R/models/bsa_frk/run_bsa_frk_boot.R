run_bsa_frk_boot <- function(cfg,
                             boot_dir = cfg$paths$outputs_boot_mb,
                             resume = TRUE,
                             n_workers = min(6L, as.integer(cfg$cv_workers))) {
  boot_idxs_rds <- file.path(boot_dir, "boot_idxs_loc.rds")
  if (!file.exists(boot_idxs_rds)) {
    stop("Bootstrap station index file not found: ", boot_idxs_rds, ". Run generate_mb_boot_splits(cfg) first.")
  }

  bp <- cfg$bsa_frk_params
  B <- as.integer(cfg$boot_params$B)
  boot_idxs_loc <- readRDS(boot_idxs_rds)
  if (length(boot_idxs_loc) < B) {
    stop("boot_idxs_loc.rds contains only ", length(boot_idxs_loc), " replicates (expected ", B, ").")
  }

  bsa_boot_dir <- file.path(boot_dir, "bsa_frk")
  ensure_dir(bsa_boot_dir)

  rep_files <- file.path(bsa_boot_dir, sprintf("bsa_frk_boot_rep_%02d.rds", seq_len(B)))
  pending_reps <- if (isTRUE(resume)) which(!file.exists(rep_files)) else seq_len(B)

  d1_meta_path <- file.path(cfg$paths$d1_trimmed, "D1_metadata.rds")
  d1_meta <- readRDS(d1_meta_path)
  df_cent <- d1_meta$df_centraline
  sh_area_path <- file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData")
  e_sh <- new.env(parent = emptyenv())
  load(sh_area_path, envir = e_sh)
  sh_area <- e_sh$sh_area_north_geocoord
  sh_ids <- as.character(sh_area$id_area)
  showcase_map <- resolve_boot_showcase_map(cfg, sh_area)

  st_all_utm <- if (!identical(sf::st_crs(df_cent)$epsg, as.integer(bp$crs_epsg))) {
    sf::st_transform(df_cent, bp$crs_epsg)
  } else {
    df_cent
  }
  all_stations_sp <- sp::SpatialPointsDataFrame(
    coords = sf::st_coordinates(st_all_utm)[, 1:2, drop = FALSE],
    data = data.frame(nat_code = as.character(df_cent$air_quality_station_nat_code), stringsAsFactors = FALSE),
    proj4string = sp::CRS(paste0("EPSG:", bp$crs_epsg)),
    match.ID = FALSE
  )
  sp::coordnames(all_stations_sp) <- c("x", "y")

  set.seed(bp$seed)
  basis_obj <- FRK::auto_basis(
    manifold = FRK::plane(),
    regular = bp$basis_regular,
    data = all_stations_sp,
    nres = as.integer(bp$basis_nres),
    type = bp$basis_type
  )
  n_basis <- attributes(basis_obj)$n

  cat(sprintf(
    "=== Step 06 [BSA-FRK]: Moving-Block Bootstrap (%d/%d pending replicates, %d bases, nres=%d) ===\n",
    length(pending_reps), B, n_basis, as.integer(bp$basis_nres)
  ))
  t0 <- proc.time()[[3L]]

  muni_targets <- compute_municipal_trim_targets(cfg)
  if (!identical(as.character(muni_targets$id_area), sh_ids)) {
    stop("muni_targets$id_area order does not match sh_area_north_geocoord$id_area.")
  }

  if (length(pending_reps) > 0L) {
    eff_workers <- min(as.integer(n_workers), length(pending_reps))
    cat(sprintf("[BSA-FRK boot] Running %d replicate(s) on %d PSOCK worker(s)...\n",
                length(pending_reps), eff_workers))

    proj_root <- cfg$project_root
    baus_rds_path <- cfg$paths$cfrk_baus_rds
    q1_path <- file.path(cfg$paths$outputs_trim, "df_Q1_at_stations.rds")
    q99_path <- file.path(cfg$paths$outputs_trim, "df_Q99_at_stations.rds")
    target_quantile <- cfg$target_quantile
    n_show_pts <- cfg$density_params$n_points_pred_support

    worker_init <- function(proj_root, baus_rds_path, basis_obj, d1_meta_path, q1_path, q99_path,
                            sh_area_path, muni_targets, bp, showcase_map, target_quantile, n_show_pts) {
      suppressPackageStartupMessages({
        library(FRK)
        library(sf)
        library(sp)
        library(fda)
        library(fdaACF)
        library(robCompositions)
        library(methods)
      })
      FRK::opts_FRK$set("progress", FALSE)
      FRK::opts_FRK$set("verbose", FALSE)
      source(file.path(proj_root, "R/utils/io_helpers.R"))
      source(file.path(proj_root, "R/models/bsa_frk/bsa_frk_core.R"))

      baus_rds <- readRDS(baus_rds_path)
      baus_sp <- baus_rds$GridBAUs
      baus_sp$altitude_trans <- baus_sp$Elevazione
      baus_sp$densPOP21_trans <- baus_sp$Popolazione.P1

      e_sh_w <- new.env(parent = emptyenv())
      load(sh_area_path, envir = e_sh_w)
      comuni_utm <- sf::st_transform(e_sh_w$sh_area_north_geocoord, bp$crs_epsg)

      cache <- new.env(parent = globalenv())
      cache$baus_sp <- baus_sp
      cache$basis_obj <- basis_obj
      cache$d1_meta <- readRDS(d1_meta_path)
      cache$df_q1_st <- readRDS(q1_path)
      cache$df_q99_st <- readRDS(q99_path)
      cache$comuni_utm <- comuni_utm
      cache$muni_targets <- muni_targets
      cache$showcase_map <- showcase_map
      cache$showcase_ids <- vapply(showcase_map, function(s) as.character(s$id_area), character(1))
      cache$target_quantile <- target_quantile
      cache$n_show_pts <- n_show_pts
      assign(".bsa_frk_boot_cache", cache, envir = .GlobalEnv)
      TRUE
    }

    worker_boot_fn <- function(b, boot_idxs_loc, bsa_boot_dir, bp) {
      t_b <- proc.time()[[3L]]
      cache <- get(".bsa_frk_boot_cache", envir = .GlobalEnv)
      baus_sp <- cache$baus_sp
      basis_obj <- cache$basis_obj
      d1_meta <- cache$d1_meta
      df_q1_st <- cache$df_q1_st
      df_q99_st <- cache$df_q99_st
      comuni_utm <- cache$comuni_utm
      muni_targets <- cache$muni_targets
      showcase_map <- cache$showcase_map
      showcase_ids <- cache$showcase_ids

      # BSA-FRK deduplicates resampled stations per replicate (matching BSAFRK_sources/bootstrap-SDE.R)
      uniq_idx <- sort(unique(as.integer(boot_idxs_loc[[b]])))
      station_codes <- as.character(d1_meta$df_centraline$air_quality_station_nat_code)
      train_codes <- station_codes[uniq_idx]

      df_obs_d1 <- d1_meta$df_observations_D1
      df_obs_b <- df_obs_d1[as.character(df_obs_d1$air_quality_station_nat_code) %in% train_codes, , drop = FALSE]

      fpca_obj <- compute_bsa_aligned_fpca(
        df_obs = df_obs_b,
        df_centraline = d1_meta$df_centraline,
        df_q1_st = df_q1_st,
        df_q99_st = df_q99_st,
        bp = bp
      )

      idx_st <- match(fpca_obj$station_codes, station_codes)
      if (anyNA(idx_st)) {
        stop("Station code mismatch in BSA-FRK bootstrap replicate ", b)
      }
      st_sub <- d1_meta$df_centraline[idx_st, , drop = FALSE]
      st_utm <- if (!identical(sf::st_crs(st_sub)$epsg, as.integer(bp$crs_epsg))) {
        sf::st_transform(st_sub, bp$crs_epsg)
      } else {
        st_sub
      }

      scores_df <- as.data.frame(fpca_obj$scores)
      colnames(scores_df) <- paste0("score", seq_len(bp$nharm))
      scores_df$nat_code <- fpca_obj$station_codes

      stations_sp <- sp::SpatialPointsDataFrame(
        coords = sf::st_coordinates(st_utm)[, 1:2, drop = FALSE],
        data = scores_df,
        proj4string = sp::CRS(paste0("EPSG:", bp$crs_epsg)),
        match.ID = FALSE
      )
      sp::coordnames(stations_sp) <- c("x", "y")

      score_fit <- fit_predict_bsa_frk_scores_serial(
        stations_sp = stations_sp,
        baus_sp = baus_sp,
        basis_obj = basis_obj,
        target_comuni_utm = comuni_utm,
        all_comuni_utm = comuni_utm,
        bp = bp
      )

      z_grid <- fpca_obj$z_grid
      n_pts <- length(z_grid)
      z_step <- 1 / n_pts
      n_com <- nrow(muni_targets)

      # Vectorized CLR evaluation across all 4,380 municipalities (identical to fda::eval.fd(z_grid, reconstruct_fd_from_PCA))
      eval_clr_mat <- matrix(fpca_obj$mean_eval, nrow = n_pts, ncol = n_com) +
        fpca_obj$harm_eval %*% t(score_fit$score_mat)

      adj_thr <- muni_targets$adj_thr
      q1_vec <- muni_targets$Q1
      q99_vec <- muni_targets$Q99

      pover <- numeric(n_com)
      q95_vals <- numeric(n_com)
      showcase_dens <- vector("list", length(showcase_map))
      names(showcase_dens) <- names(showcase_map)

      for (i in seq_len(n_com)) {
        aligned_dens <- as.vector(
          robCompositions::fcenLRinv(z = z_grid, z_step = z_step, eval_clr_mat[, i])
        )

        idx_over50 <- z_grid > adj_thr[i]
        pover[i] <- if (sum(idx_over50) >= 2L) {
          robCompositions::trapzc(step = z_step, f = aligned_dens[idx_over50])
        } else {
          0
        }

        q1_i <- q1_vec[i]
        q99_i <- q99_vec[i]
        x_grid <- seq(q1_i, q99_i, length.out = n_pts)
        x_step <- diff(x_grid)[1L]
        norm_const <- robCompositions::trapzc(step = x_step, f = aligned_dens)
        orig_dens <- aligned_dens / norm_const

        cdf_vals <- c(0, cumsum(0.5 * (head(orig_dens, -1L) + tail(orig_dens, -1L)) * x_step))
        cdf_vals <- cdf_vals / cdf_vals[n_pts]
        q95_vals[i] <- stats::approx(
          x = cdf_vals, y = x_grid, xout = cache$target_quantile, ties = "ordered"
        )$y

        id_i <- as.character(muni_targets$id_area[i])
        show_idx <- match(id_i, showcase_ids)
        if (!is.na(show_idx)) {
          nm <- names(showcase_map)[show_idx]
          supp_500 <- seq(q1_i, q99_i, length.out = cache$n_show_pts)
          dens_500 <- stats::approx(x = x_grid, y = orig_dens, xout = supp_500, rule = 2)$y
          showcase_dens[[nm]] <- cbind(x = supp_500, pdf = dens_500)
        }
      }

      elapsed_b <- proc.time()[[3L]] - t_b
      rep_obj <- list(
        replicate = as.integer(b),
        n_stations_unique = length(uniq_idx),
        n_na_imputed = score_fit$n_na_imputed,
        id_area = as.character(muni_targets$id_area),
        prob = pover,
        q95 = q95_vals,
        showcase_densities = showcase_dens,
        elapsed = elapsed_b
      )
      saveRDS(rep_obj, file = file.path(bsa_boot_dir, sprintf("bsa_frk_boot_rep_%02d.rds", b)))
      list(replicate = b, elapsed = elapsed_b, n_unique = length(uniq_idx), n_na_imputed = score_fit$n_na_imputed)
    }

    cl <- parallel::makePSOCKcluster(eff_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(
      cl, worker_init,
      proj_root, baus_rds_path, basis_obj, d1_meta_path, q1_path, q99_path,
      sh_area_path, muni_targets, bp, showcase_map, target_quantile, n_show_pts
    )
    parallel::parLapplyLB(
      cl,
      pending_reps,
      worker_boot_fn,
      boot_idxs_loc = boot_idxs_loc,
      bsa_boot_dir = bsa_boot_dir,
      bp = bp
    )
  }

  missing <- which(!file.exists(rep_files))
  if (length(missing) > 0L) {
    stop("BSA-FRK bootstrap missing replicate outputs: ", paste(missing, collapse = ", "))
  }

  n_com <- length(sh_ids)
  prob_matrix <- matrix(NA_real_, nrow = B, ncol = n_com)
  q95_matrix  <- matrix(NA_real_, nrow = B, ncol = n_com)
  colnames(prob_matrix) <- sh_ids
  colnames(q95_matrix)  <- sh_ids
  rownames(prob_matrix) <- sprintf("b%02d", seq_len(B))
  rownames(q95_matrix)  <- sprintf("b%02d", seq_len(B))
  rep_times <- numeric(B)
  na_counts <- integer(B)

  showcase_names <- names(showcase_map)
  showcase_densities <- vector("list", length(showcase_names))
  names(showcase_densities) <- showcase_names
  for (nm in showcase_names) {
    showcase_densities[[nm]] <- vector("list", B)
  }

  for (b in seq_len(B)) {
    rep_b <- readRDS(rep_files[b])
    idx_m <- match(sh_ids, as.character(rep_b$id_area))
    if (anyNA(idx_m)) {
      stop("BSA-FRK bootstrap municipality mismatch in replicate ", b)
    }
    prob_matrix[b, ] <- as.numeric(rep_b$prob[idx_m])
    q95_matrix[b, ]  <- as.numeric(rep_b$q95[idx_m])
    rep_times[b] <- rep_b$elapsed
    na_counts[b] <- rep_b$n_na_imputed
    for (nm in showcase_names) {
      showcase_densities[[nm]][[b]] <- rep_b$showcase_densities[[nm]]
    }
  }

  if (anyNA(prob_matrix) || anyNA(q95_matrix)) {
    stop(sprintf(
      "BSA-FRK bootstrap aggregated matrices contain NA values (prob=%d, q95=%d).",
      sum(is.na(prob_matrix)), sum(is.na(q95_matrix))
    ))
  }

  prob_list <- lapply(seq_len(n_com), function(j) unname(as.numeric(prob_matrix[, j])))
  names(prob_list) <- sh_ids
  q95_list <- lapply(seq_len(n_com), function(j) unname(as.numeric(q95_matrix[, j])))
  names(q95_list) <- sh_ids

  saveRDS(
    list(prob_matrix = prob_matrix, prob_list = prob_list, id_area = sh_ids, B = B,
         rep_elapsed = rep_times, na_imputed = na_counts),
    file = file.path(bsa_boot_dir, "bsa_frk_boot_exc_probs.rds")
  )
  saveRDS(
    list(q95_matrix = q95_matrix, q95_list = q95_list, id_area = sh_ids, B = B),
    file = file.path(bsa_boot_dir, "bsa_frk_boot_q95.rds")
  )
  saveRDS(
    list(densities = showcase_densities, showcase_map = showcase_map, B = B),
    file = file.path(bsa_boot_dir, "bsa_frk_boot_showcase_densities.rds")
  )

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf(
    "[BSA-FRK boot] Saved %d x %d matrices (p50=[%.4f,%.4f], q95=[%.2f,%.2f], NA=0, total_score_na_imputed=%d) in %.1fs.\n",
    B, n_com, min(prob_matrix), max(prob_matrix), min(q95_matrix), max(q95_matrix),
    sum(na_counts), elapsed
  ))
  invisible(list(prob_matrix = prob_matrix, q95_matrix = q95_matrix, showcase_densities = showcase_densities))
}
