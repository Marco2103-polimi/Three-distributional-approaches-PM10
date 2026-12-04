run_bsa_frk_cv <- function(cfg, cv_dir = cfg$paths$outputs_cv_s30) {
  bp <- cfg$bsa_frk_params
  n_fold <- cfg$cv_params$n_fold
  folds_path <- file.path(cv_dir, "folds_spatial.rds")
  if (!file.exists(folds_path)) {
    stop("Spatial CV folds not found: ", folds_path, ". Run generate_spatial_cv_splits(cfg) first.")
  }

  ensure_dir(cv_dir)
  folds <- readRDS(folds_path)

  d0_meta_path <- file.path(cfg$paths$trim_inputs, "D0_metadata.rds")
  d0_meta <- readRDS(d0_meta_path)
  sh_area_path <- file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData")

  df_cent <- d0_meta$df_centraline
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

  n_workers <- min(8L, as.integer(cfg$cv_workers), n_fold)
  cat(sprintf(
    "=== Step 05 [BSA-FRK]: Parallel %d-fold Spatial CV (%d bases, nres=%d) on %d workers ===\n",
    n_fold, n_basis, as.integer(bp$basis_nres), n_workers
  ))
  t0 <- proc.time()[[3L]]

  proj_root <- cfg$project_root
  baus_rds_path <- cfg$paths$cfrk_baus_rds
  threshold <- cfg$exceedance_threshold
  threshold45 <- cfg$supp_exceedance_threshold
  alphas <- cfg$mqsr_alphas
  n_pred_pts <- cfg$density_params$n_points_pred_support

  worker_init <- function(proj_root, baus_rds_path, basis_obj, d0_meta_path, sh_area_path, bp) {
    suppressPackageStartupMessages({
      library(FRK)
      library(sf)
      library(sp)
      library(fda)
      library(fdaACF)
      library(robCompositions)
      library(methods)
    })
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
    cache$df_centraline <- readRDS(d0_meta_path)$df_centraline
    cache$comuni_utm <- comuni_utm
    assign(".bsa_frk_worker_cache", cache, envir = .GlobalEnv)
    TRUE
  }

  worker_fold_fn <- function(ind, folds, cv_dir, bp, threshold, threshold45, alphas, n_pred_pts) {
    t_fold <- proc.time()[[3L]]
    cache <- get(".bsa_frk_worker_cache", envir = .GlobalEnv)
    baus_sp <- cache$baus_sp
    basis_obj <- cache$basis_obj
    df_centraline <- cache$df_centraline
    comuni_utm <- cache$comuni_utm

    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    ensure_dir(fold_dir)
    fold_data <- readRDS(file.path(fold_dir, "fold_data.rds"))

    station_codes <- fold_data$station_codes
    df_q1_st <- fold_data$df_q1_st
    df_q99_st <- fold_data$df_q99_st

    fpca_obj <- compute_bsa_aligned_fpca(
      df_obs = fold_data$df_obs_train_trim,
      df_centraline = df_centraline,
      df_q1_st = df_q1_st,
      df_q99_st = df_q99_st,
      bp = bp
    )

    idx_st <- match(fpca_obj$station_codes, station_codes)
    if (anyNA(idx_st)) {
      stop("Station code mismatch in fold ", ind)
    }
    st_sub <- df_centraline[idx_st, , drop = FALSE]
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

    comuni_test_utm <- comuni_utm[as.character(comuni_utm$id_area) %in% fold_data$test_ids_chr, , drop = FALSE]

    score_fit <- fit_predict_bsa_frk_scores_serial(
      stations_sp = stations_sp,
      baus_sp = baus_sp,
      basis_obj = basis_obj,
      target_comuni_utm = comuni_test_utm,
      all_comuni_utm = comuni_utm,
      bp = bp
    )

    # Observation-weighted municipal Q1, Q99, and adj_thr across trimmed test observations
    df_obs_test <- fold_data$df_obs_test_trim
    obs_codes_test <- as.character(df_obs_test$air_quality_station_nat_code)
    obs_muni <- fold_data$muni_of_station[match(obs_codes_test, station_codes)]
    q1_obs <- df_q1_st$sol[match(obs_codes_test, as.character(df_q1_st$nat_code))]
    q99_obs <- df_q99_st$sol[match(obs_codes_test, as.character(df_q99_st$nat_code))]
    if (anyNA(obs_muni) || anyNA(q1_obs) || anyNA(q99_obs)) {
      stop("Missing station trim info in test observations of fold ", ind)
    }
    adj_thr_obs <- (threshold - q1_obs) / (q99_obs - q1_obs)
    adj_thr45_obs <- (threshold45 - q1_obs) / (q99_obs - q1_obs)
    df_test_trim <- data.frame(
      id_area = obs_muni,
      Q1 = q1_obs,
      Q99 = q99_obs,
      adj_thr = adj_thr_obs,
      adj_thr45 = adj_thr45_obs,
      stringsAsFactors = FALSE
    )
    agg_test <- stats::aggregate(cbind(Q1, Q99, adj_thr, adj_thr45) ~ id_area, data = df_test_trim, FUN = mean)

    muni_ids_out <- as.character(as.numeric(comuni_test_utm$id_area))
    idx_agg <- match(muni_ids_out, as.character(agg_test$id_area))
    if (anyNA(idx_agg)) {
      stop("Missing test municipality trim target in fold ", ind)
    }
    q1_muni <- agg_test$Q1[idx_agg]
    q99_muni <- agg_test$Q99[idx_agg]
    adj_thr_muni <- agg_test$adj_thr[idx_agg]
    adj_thr45_muni <- agg_test$adj_thr45[idx_agg]

    z_grid <- fpca_obj$z_grid
    n_pts <- length(z_grid)
    z_step <- 1 / n_pts
    n_test <- nrow(comuni_test_utm)
    prob_pred <- numeric(n_test)
    prob_pred45 <- numeric(n_test)
    q_rows <- vector("list", n_test)

    for (i in seq_len(n_test)) {
      scores_i <- as.numeric(score_fit$score_mat[i, ])
      aligned_clr <- fdaACF::reconstruct_fd_from_PCA(
        pca_struct = fpca_obj$fpca,
        scores = scores_i
      )
      eval_grid <- as.numeric(fda::eval.fd(z_grid, aligned_clr))
      aligned_dens <- as.vector(
        robCompositions::fcenLRinv(z = z_grid, z_step = z_step, eval_grid)
      )

      idx_over <- z_grid > adj_thr_muni[i]
      prob_pred[i] <- if (sum(idx_over) >= 2L) {
        robCompositions::trapzc(step = z_step, f = aligned_dens[idx_over])
      } else {
        0
      }

      idx_over45 <- z_grid > adj_thr45_muni[i]
      prob_pred45[i] <- if (sum(idx_over45) >= 2L) {
        robCompositions::trapzc(step = z_step, f = aligned_dens[idx_over45])
      } else {
        0
      }

      q1_i <- q1_muni[i]
      q99_i <- q99_muni[i]
      x_grid <- seq(q1_i, q99_i, length.out = n_pts)
      x_step <- diff(x_grid)[1L]
      norm_const <- robCompositions::trapzc(step = x_step, f = aligned_dens)
      orig_dens <- aligned_dens / norm_const

      q_pred <- estimate_bsa_quantiles_uniroot(
        alphas = alphas,
        q1 = q1_i,
        q99 = q99_i,
        orig_dens = orig_dens,
        x_step = x_step
      )
      q_rows[[i]] <- data.frame(
        id_area = muni_ids_out[i],
        fold = as.integer(ind),
        alpha_level = alphas,
        q_est = q_pred,
        stringsAsFactors = FALSE
      )

      supp_500 <- seq(q1_i, q99_i, length.out = n_pred_pts)
      dens_500 <- stats::approx(x = x_grid, y = orig_dens, xout = supp_500, rule = 2)$y
      saveRDS(
        data.frame(x = supp_500, pdf = dens_500),
        file = file.path(fold_dir, paste0("bsa_frk_pdf_com_", muni_ids_out[i], ".rds"))
      )
    }

    fold_pred <- list(
      prob_df = data.frame(id_area = muni_ids_out, prob = prob_pred, prob45 = prob_pred45, stringsAsFactors = FALSE),
      quantiles_df = do.call(rbind, q_rows),
      n_na_imputed = score_fit$n_na_imputed,
      elapsed = proc.time()[[3L]] - t_fold
    )
    saveRDS(fold_pred, file = file.path(fold_dir, "bsa_frk_cv_fold_pred.rds"))
    list(fold = ind, n_test_muni = n_test, n_na_imputed = score_fit$n_na_imputed, elapsed = fold_pred$elapsed)
  }

  cl <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)

  parallel::clusterCall(cl, worker_init, proj_root, baus_rds_path, basis_obj, d0_meta_path, sh_area_path, bp)
  fold_results <- parallel::parLapplyLB(
    cl,
    seq_len(n_fold),
    worker_fold_fn,
    folds = folds,
    cv_dir = cv_dir,
    bp = bp,
    threshold = threshold,
    threshold45 = threshold45,
    alphas = alphas,
    n_pred_pts = n_pred_pts
  )

  missing_files <- vapply(seq_len(n_fold), function(ind) {
    !file.exists(file.path(cv_dir, paste0("fold", ind), "bsa_frk_cv_fold_pred.rds"))
  }, logical(1))
  if (any(missing_files)) {
    stop("BSA-FRK CV failed for fold(s): ", paste(which(missing_files), collapse = ", "))
  }

  total_na_imputed <- sum(vapply(fold_results, function(r) r$n_na_imputed, integer(1)))
  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf(
    "[BSA-FRK] Completed %d-fold Spatial CV on %d workers in %.1fs (total_na_imputed=%d).\n",
    n_fold, n_workers, elapsed, total_na_imputed
  ))
  invisible(fold_results)
}
