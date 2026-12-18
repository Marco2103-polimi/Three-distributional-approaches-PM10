simpson_rule <- function(x, y) {
  n <- length(x)
  if (n != length(y) || n < 3L) {
    stop("simpson_rule requires equal-length vectors of length >= 3.")
  }
  if ((n - 1L) %% 2L != 0L) {
    dx <- diff(x)
    return(sum(0.5 * (head(y, -1L) + tail(y, -1L)) * dx))
  }
  h <- (x[n] - x[1L]) / (n - 1L)
  idx_odd_interior <- seq(3L, n - 2L, by = 2L)
  idx_even <- seq(2L, n - 1L, by = 2L)
  (h / 3) * (y[1L] + y[n] + 4 * sum(y[idx_even]) + 2 * sum(y[idx_odd_interior]))
}

compute_bsa_aligned_fpca <- function(df_obs,
                                     df_centraline,
                                     df_q1_st,
                                     df_q99_st,
                                     bp,
                                     CV_error_plot_dir = NULL,
                                     station_codes_target = NULL) {
  station_codes <- as.character(df_centraline$air_quality_station_nat_code)
  obs_codes <- as.character(df_obs$air_quality_station_nat_code)

  keep_idx <- which(station_codes %in% unique(obs_codes))
  station_codes <- station_codes[keep_idx]

  q1_vec <- df_q1_st$sol[match(station_codes, as.character(df_q1_st$nat_code))]
  q99_vec <- df_q99_st$sol[match(station_codes, as.character(df_q99_st$nat_code))]
  if (anyNA(q1_vec) || anyNA(q99_vec)) {
    stop("Missing Q1 or Q99 station thresholds in compute_bsa_aligned_fpca().")
  }

  vals_by_station <- split(df_obs$values_numeric, obs_codes)
  n_bins <- length(bp$hist_breaks) - 1L
  hist_matrix <- matrix(NA_real_, nrow = length(station_codes), ncol = n_bins)

  for (i in seq_along(station_codes)) {
    sc <- station_codes[i]
    vals_i <- vals_by_station[[sc]]
    aligned_i <- (vals_i - q1_vec[i]) / (q99_vec[i] - q1_vec[i])
    hist_matrix[i, ] <- graphics::hist(aligned_i, breaks = bp$hist_breaks, plot = FALSE)$density
  }

  suppressPackageStartupMessages({
    requireNamespace("robCompositions", quietly = TRUE)
    requireNamespace("fda", quietly = TRUE)
  })

  # CV-error plot only when a target directory is given: only the step 03
  # fit passes CV_error_plot_dir, so CV (step 05) and bootstrap (step 06)
  # calls never recreate the plot.
  if (isTRUE(bp$spline_do_cv_error_plot) && !is.null(CV_error_plot_dir)) {
    ensure_dir(CV_error_plot_dir)
    capture.output(
      {
        CV_error <- robCompositions::smoothSplinesVal(
          k = bp$spline_k,
          l = bp$spline_l,
          alpha = bp$spline_alpha_grid,
          data = hist_matrix,
          xcp = bp$spline_xcp,
          prior = bp$spline_prior,
          knots = bp$spline_knots
        )
      },
      file = tempfile(fileext = ".toremove")
    )

    grDevices::png(file.path(CV_error_plot_dir, "alpha-choice-1.png"), width = 10, height = 7, units = "in", res = 200)
    graphics::plot(log10(bp$spline_alpha_grid), CV_error$CVerror,
      xlab = "log10(alpha)", ylab = "CV-Error", type = "b", pch = 16, cex.axis = 1.33,
      cex.lab = 1.33,
      cex = 1.67
    )
    graphics::points(x = 6, y = 2.78336, cex = 3, pch = 1, col = "darkred", lwd = 3)
    grDevices::dev.off()
    rm(CV_error)
  }

  capture.output(
    {
      aligned_smoothed <- robCompositions::smoothSplines(
        k = bp$spline_k,
        l = bp$spline_l,
        alpha = bp$spline_alpha,
        data = hist_matrix,
        xcp = bp$spline_xcp,
        knots = bp$spline_knots,
        num_points = bp$spline_num_points,
        prior = bp$spline_prior
      )
    },
    file = tempfile(fileext = ".toremove")
  )
  
  if (!is.null(station_codes_target)) {
    out_station_codes <- as.character(station_codes_target)
    idx_expand <- match(out_station_codes, station_codes)
    if (anyNA(idx_expand)) {
      stop("Missing station code(s) in station_codes_target for compute_bsa_aligned_fpca().")
    }
    densities_matrix <- aligned_smoothed$Y[idx_expand, , drop = FALSE]
    rep_labels <- sprintf("%s__%03d", out_station_codes, seq_along(out_station_codes))
  } else {
    densities_matrix <- aligned_smoothed$Y
    out_station_codes <- station_codes
    rep_labels <- station_codes
  }
  z_grid <- seq(0, 1, length.out = bp$spline_num_points)

  integrals <- apply(densities_matrix, 1L, function(y) simpson_rule(z_grid, log(y)))
  clr_matrix <- log(densities_matrix) - integrals

  bspline_basis <- fda::create.bspline.basis(
    rangeval = c(0, 1),
    nbasis = bp$clr_nbasis,
    norder = bp$clr_norder
  )
  clr_fd <- fda::Data2fd(
    argvals = z_grid,
    y = t(clr_matrix),
    basisobj = bspline_basis,
    fdnames = list(
      "time" = seq_len(bp$spline_num_points),
      "reps" = rep_labels,
      "values" = "values"
    ),
    lambda = bp$clr_lambda
  )

  fpca <- fda::pca.fd(clr_fd, nharm = bp$nharm)
  mean_eval <- as.numeric(fda::eval.fd(z_grid, fpca$meanfd))
  harm_eval <- fda::eval.fd(z_grid, fpca$harmonics)

  list(
    fpca = fpca,
    clr_fd = clr_fd,
    scores = fpca$scores,
    station_codes = out_station_codes,
    varprop = fpca$varprop,
    z_grid = z_grid,
    mean_eval = mean_eval,
    harm_eval = harm_eval
  )
}

compute_municipal_trim_targets <- function(cfg) {
  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))
  q1_eval <- as.numeric(readRDS(file.path(cfg$paths$outputs_trim, "Q_1.rds")))
  q99_eval <- as.numeric(readRDS(file.path(cfg$paths$outputs_trim, "Q_99.rds")))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))

  adj_thr <- (cfg$exceedance_threshold - q1_eval) / (q99_eval - q1_eval)
  adj_thr45 <- (cfg$supp_exceedance_threshold - q1_eval) / (q99_eval - q1_eval)

  unique_ids <- as.character(unique(df_nodes_areas$id_area))
  counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_ids])
  mat_vals <- cbind(Q1 = q1_eval, Q99 = q99_eval, adj_thr = adj_thr, adj_thr45 = adj_thr45)
  agg_mat <- rowsum(mat_vals, group = df_nodes_areas$id_area, reorder = FALSE)
  agg_mat <- agg_mat[unique_ids, , drop = FALSE] / counts_area

  sh_ids <- as.character(sh_area_north_geocoord$id_area)
  idx_match <- match(sh_ids, unique_ids)
  if (anyNA(idx_match)) {
    stop("Missing municipal trim targets for ", sum(is.na(idx_match)), " municipalities.")
  }

  df_out <- data.frame(
    id_area   = sh_ids,
    Q1        = unname(agg_mat[idx_match, "Q1"]),
    Q99       = unname(agg_mat[idx_match, "Q99"]),
    adj_thr   = unname(agg_mat[idx_match, "adj_thr"]),
    adj_thr45 = unname(agg_mat[idx_match, "adj_thr45"]),
    stringsAsFactors = FALSE
  )
  if (anyNA(df_out)) {
    stop("NA values detected in municipal trim targets.")
  }
  df_out
}

# Municipal mean of BAU-level FRK predictions.
# Equivalent to FRK::predict(sre_fit, newdata = <municipal polygons>)$mu: FRK's
# C_P matrix gives each polygon the equally weighted average of the BAUs whose
# centroid falls inside it. Doing it here avoids FRK's polygon path, which (i)
# for municipalities containing no BAU centroid leaves an empty C_P row, so
# C_P / rowSums(C_P) turns a ~4400 x 47000 sparse matrix dense (several GB), and
# (ii) computes polygon variances that are not used. Municipalities with no BAU
# centroid get NA, imputed afterwards exactly as before.
bsa_frk_bau_to_comuni_mean <- function(pred_baus, comuni_utm) {
  bau_pts <- sf::st_as_sf(
    as.data.frame(sp::coordinates(pred_baus)),
    coords = c(1L, 2L),
    crs = sf::st_crs(comuni_utm)
  )
  hits <- sf::st_intersects(comuni_utm, bau_pts)
  n_in <- lengths(hits)
  w_avg <- Matrix::sparseMatrix(
    i = rep(seq_along(hits), n_in),
    j = unlist(hits, use.names = FALSE),
    x = rep(1 / n_in, n_in),
    dims = c(length(hits), length(pred_baus))
  )
  mu <- as.numeric(w_avg %*% pred_baus$mu)
  mu[n_in == 0L] <- NA_real_
  mu
}

fit_predict_bsa_frk_scores <- function(stations_sp,
                                       baus_sp,
                                       comuni_utm,
                                       nres = 2L,
                                       average_in_BAU = TRUE,
                                       bp,
                                       n_workers = 4L) {
  suppressPackageStartupMessages({
    requireNamespace("FRK", quietly = TRUE)
    requireNamespace("sp", quietly = TRUE)
    requireNamespace("sf", quietly = TRUE)
  })

  set.seed(bp$seed)
  basis_obj <- suppressWarnings(FRK::auto_basis(
    manifold = FRK::plane(),
    regular = bp$basis_regular,
    data = stations_sp,
    nres = nres,
    type = bp$basis_type
  ))
  n_basis <- attributes(basis_obj)$n

  eff_workers <- min(as.integer(n_workers), bp$nharm)

  cl <- parallel::makePSOCKcluster(eff_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function() {
    suppressPackageStartupMessages({
      library(FRK)
      library(sp)
      library(sf)
      library(methods)
    })
    FRK::opts_FRK$set("progress", FALSE)
    FRK::opts_FRK$set("verbose", FALSE)
    TRUE
  })

  fit_one_score <- function(
    l_idx, 
    st_sp, 
    bs_sp, 
    bas_obj, 
    com_utm, 
    k_type_arg, 
    bau_to_comuni, 
    average_in_BAU
  ) {
    t_s <- proc.time()[[3L]]
    fml <- stats::as.formula(sprintf("score%d ~ altitude_trans + densPOP21_trans", l_idx))
    suppressWarnings(suppressMessages(invisible(utils::capture.output({
      sre_obj <- FRK::SRE(
        f = fml,
        data = list(st_sp),
        basis = bas_obj,
        BAUs = bs_sp,
        est_error = TRUE,
        average_in_BAU = average_in_BAU,
        response = "gaussian",
        K_type = k_type_arg
      )
      sre_fit <- FRK::SRE.fit(object = sre_obj, method = "EM")
      pred_baus <- FRK::predict(sre_fit, percentiles = NULL)
    }))))
    mu_com <- bau_to_comuni(pred_baus, com_utm)
    elapsed_s <- proc.time()[[3L]] - t_s
    list(
      score_idx = l_idx,
      mu = mu_com,
      elapsed = elapsed_s
    )
  }

  # The aggregation helper is passed as an argument because PSOCK workers do not
  # see functions sourced into the master's global environment.
  score_results <- parallel::parLapply(
    cl,
    seq_len(bp$nharm),
    fit_one_score,
    st_sp = stations_sp,
    bs_sp = baus_sp,
    bas_obj = basis_obj,
    com_utm = comuni_utm,
    k_type_arg = bp$k_type,
    bau_to_comuni = bsa_frk_bau_to_comuni_mean, 
    average_in_BAU = average_in_BAU
  )

  score_mat <- do.call(cbind, lapply(score_results, function(r) r$mu))
  colnames(score_mat) <- paste0("score", seq_len(bp$nharm), ".pred")
  score_times <- vapply(score_results, function(r) r$elapsed, numeric(1))

  na_rows <- which(apply(score_mat, 1L, anyNA))
  n_na_imputed <- length(na_rows)
  if (n_na_imputed > 0L) {
    no_na_rows <- setdiff(seq_len(nrow(score_mat)), na_rows)
    geom_com <- sf::st_geometry(comuni_utm)
    idx_nn <- sf::st_nearest_feature(geom_com[na_rows], geom_com[no_na_rows])
    score_mat[na_rows, ] <- score_mat[no_na_rows[idx_nn], , drop = FALSE]
  }

  list(
    score_mat    = score_mat,
    n_basis      = n_basis,
    n_na_imputed = n_na_imputed,
    score_times  = score_times
  )
}

reconstruct_bsa_municipal_summaries <- function(score_mat,
                                                fpca_obj,
                                                muni_targets,
                                                cfg) {
  n_com <- nrow(muni_targets)
  z_grid <- fpca_obj$z_grid
  n_pts <- length(z_grid)
  z_step <- 1 / n_pts

  adj_thr <- muni_targets$adj_thr
  adj_thr45 <- muni_targets$adj_thr45
  q1_vec <- muni_targets$Q1
  q99_vec <- muni_targets$Q99

  pover <- numeric(n_com)
  pover45 <- numeric(n_com)
  q95_vals <- numeric(n_com)
  q99_vals <- numeric(n_com)

  all_showcase_specs <- cfg$showcase_municipalities
  showcase_ids <- vapply(all_showcase_specs, function(s) as.character(s$id), character(1))
  pdfs_showcase_all <- vector("list", length(all_showcase_specs))
  names(pdfs_showcase_all) <- names(all_showcase_specs)
  n_show_pts <- cfg$density_params$n_points_pred_support

  suppressPackageStartupMessages({
    library(fda)
    library(fdaACF)
    library(robCompositions)
  })

  for (i in seq_len(n_com)) {
    scores_i <- as.numeric(score_mat[i, ])
    aligned_clr <- fdaACF::reconstruct_fd_from_PCA(
      pca_struct = fpca_obj$fpca,
      scores = scores_i
    )
    eval_grid <- as.numeric(fda::eval.fd(z_grid, aligned_clr))
    aligned_dens <- as.vector(
      robCompositions::fcenLRinv(z = z_grid, z_step = z_step, eval_grid)
    )

    idx_over50 <- z_grid > adj_thr[i]
    pover[i] <- if (sum(idx_over50) >= 2L) {
      robCompositions::trapzc(step = z_step, f = aligned_dens[idx_over50])
    } else {
      0
    }

    idx_over45 <- z_grid > adj_thr45[i]
    pover45[i] <- if (sum(idx_over45) >= 2L) {
      robCompositions::trapzc(step = z_step, f = aligned_dens[idx_over45])
    } else {
      0
    }

    q1_i <- q1_vec[i]
    q99_i <- q99_vec[i]
    x_grid <- seq(q1_i, q99_i, length.out = n_pts)
    x_step <- diff(x_grid)[1L]
    norm_const <- robCompositions::trapzc(step = x_step, aligned_dens)
    orig_dens <- aligned_dens / norm_const

    cdf_vals <- c(0, cumsum(0.5 * (head(orig_dens, -1L) + tail(orig_dens, -1L)) * x_step))
    cdf_vals <- cdf_vals / cdf_vals[n_pts]
    q_pair <- stats::approx(x = cdf_vals, y = x_grid, xout = c(cfg$target_quantile, cfg$who_target_quantile), ties = "ordered")$y
    q95_vals[i] <- q_pair[1L]
    q99_vals[i] <- q_pair[2L]

    id_i <- muni_targets$id_area[i]
    show_idx <- match(id_i, showcase_ids)
    if (!is.na(show_idx)) {
      nm <- names(all_showcase_specs)[show_idx]
      supp_500 <- seq(q1_i, q99_i, length.out = n_show_pts)
      dens_500 <- stats::approx(x = x_grid, y = orig_dens, xout = supp_500, rule = 2)$y
      pdfs_showcase_all[[nm]] <- list(
        id_area = id_i,
        color   = all_showcase_specs[[nm]]$color,
        support = supp_500,
        density = dens_500,
        q1_trim = q1_i,
        q99_trim = q99_i
      )
    }
  }

  id_num <- as.numeric(muni_targets$id_area)
  df_exc_50 <- data.frame(id_area = id_num, z = pover, stringsAsFactors = FALSE)
  df_days_50 <- data.frame(
    id_area = id_num,
    z = pover,
    exceeds_days_limit = (pover * 365) > cfg$exceedance_days_limit,
    stringsAsFactors = FALSE
  )

  df_exc_45 <- data.frame(id_area = id_num, z = pover45, stringsAsFactors = FALSE)
  df_days_45 <- data.frame(
    id_area = id_num,
    z = pover45,
    exceeds_days_limit = (pover45 * 365) > cfg$supp_exceedance_days_limit,
    stringsAsFactors = FALSE
  )

  ord_id <- order(id_num)
  df_q95 <- data.frame(id_area = id_num[ord_id], z = q95_vals[ord_id], stringsAsFactors = FALSE)

  who_levels_st <- c(
    "<= 45 (AQG)",
    "(45, 50] (IT4)",
    "(50, 75] (IT3)",
    "(75, 100] (IT2)",
    "(100, 150] (IT1)",
    "> 150 (Above IT1)"
  )
  who_class_st <- cut(
    q99_vals,
    breaks = c(-Inf, 45, 50, 75, 100, 150, Inf),
    labels = who_levels_st,
    right = TRUE
  )
  df_who_short <- data.frame(
    id_area = id_num,
    q99_pm10 = q99_vals,
    who_target = factor(who_class_st, levels = who_levels_st, ordered = TRUE),
    stringsAsFactors = FALSE
  )

  pdfs_showcase <- pdfs_showcase_all[names(all_showcase_specs)]

  list(
    df_exc_prob    = df_exc_50,
    df_exc_days    = df_days_50,
    df_exc_prob_45 = df_exc_45,
    df_exc_days_45 = df_days_45,
    df_q95         = df_q95,
    df_who_short   = df_who_short,
    pdfs_showcase  = pdfs_showcase
  )
}

estimate_bsa_quantiles_uniroot <- function(alphas, q1, q99, orig_dens, x_step) {
  x_grid <- seq(q1, q99, length.out = length(orig_dens))
  idx_all <- x_grid < q99
  cdf_max <- if (sum(idx_all) >= 2L) {
    robCompositions::trapzc(step = x_step, f = orig_dens[idx_all])
  } else {
    1
  }

  vapply(alphas, function(q) {
    if (q >= cdf_max) {
      return(q99)
    }
    stats::uniroot(
      f = function(x) {
        idx_q <- x_grid < x
        if (sum(idx_q) < 2L) {
          return(-q)
        }
        robCompositions::trapzc(step = x_step, f = orig_dens[idx_q]) - q
      },
      interval = c(q1, q99)
    )$root
  }, numeric(1))
}

fit_predict_bsa_frk_scores_serial <- function(stations_sp,
                                              baus_sp,
                                              basis_obj,
                                              target_comuni_utm,
                                              all_comuni_utm,
                                              bp,
                                              average_in_BAU = TRUE) {
  suppressPackageStartupMessages({
    requireNamespace("FRK", quietly = TRUE)
    requireNamespace("sp", quietly = TRUE)
    requireNamespace("sf", quietly = TRUE)
  })
  FRK::opts_FRK$set("progress", FALSE)
  FRK::opts_FRK$set("verbose", FALSE)

  n_target <- nrow(target_comuni_utm)
  score_mat <- matrix(NA_real_, nrow = n_target, ncol = bp$nharm)
  colnames(score_mat) <- paste0("score", seq_len(bp$nharm), ".pred")
  score_times <- numeric(bp$nharm)
  pred_baus_list <- vector("list", bp$nharm)

  for (l_idx in seq_len(bp$nharm)) {
    t_s <- proc.time()[[3L]]
    fml <- stats::as.formula(sprintf("score%d ~ altitude_trans + densPOP21_trans", l_idx))
    suppressWarnings(suppressMessages(invisible(utils::capture.output({
      sre_obj <- FRK::SRE(
        f = fml,
        data = list(stations_sp),
        basis = basis_obj,
        BAUs = baus_sp,
        est_error = TRUE,
        average_in_BAU = average_in_BAU,
        response = "gaussian",
        K_type = bp$k_type
      )
      sre_fit <- FRK::SRE.fit(object = sre_obj, method = "EM")
      pred_baus_list[[l_idx]] <- FRK::predict(sre_fit, percentiles = NULL)
    }))))
    score_mat[, l_idx] <- bsa_frk_bau_to_comuni_mean(pred_baus_list[[l_idx]], target_comuni_utm)
    score_times[l_idx] <- proc.time()[[3L]] - t_s
  }

  na_rows <- which(apply(score_mat, 1L, anyNA))
  n_na_imputed <- length(na_rows)
  if (n_na_imputed > 0L) {
    if (identical(nrow(target_comuni_utm), nrow(all_comuni_utm)) &&
        identical(as.character(target_comuni_utm$id_area), as.character(all_comuni_utm$id_area))) {
      no_na_rows <- setdiff(seq_len(n_target), na_rows)
      geom_target <- sf::st_geometry(target_comuni_utm)
      idx_nn <- sf::st_nearest_feature(geom_target[na_rows], geom_target[no_na_rows])
      score_mat[na_rows, ] <- score_mat[no_na_rows[idx_nn], , drop = FALSE]
    } else {
      na_ids <- as.character(target_comuni_utm$id_area[na_rows])
      cand_comuni <- all_comuni_utm[!(as.character(all_comuni_utm$id_area) %in% na_ids), , drop = FALSE]
      idx_nn <- sf::st_nearest_feature(
        sf::st_geometry(target_comuni_utm)[na_rows],
        sf::st_geometry(cand_comuni)
      )
      nn_comuni <- cand_comuni[idx_nn, , drop = FALSE]
      for (l_idx in seq_len(bp$nharm)) {
        score_mat[na_rows, l_idx] <- bsa_frk_bau_to_comuni_mean(pred_baus_list[[l_idx]], nn_comuni)
      }
    }
  }

  list(
    score_mat = score_mat,
    n_na_imputed = n_na_imputed,
    score_times = score_times
  )
}

# Score-vs-range diagnostic (review Q3(a)). Only step 03 passes out_dir;
# steps 04/05/06 never call this, and the NULL default keeps it a no-op.
plot_bsa_score_vs_range <- function(scores, r, out_dir = NULL) {
  if (is.null(out_dir)) return(invisible(NULL))
  ensure_dir(out_dir)
  png(file.path(out_dir, "fig_bsa_score_vs_range.png"),
      width = 10, height = 8, units = "in", res = 200)
  par(mfrow = c(2, 2))
  for (j in seq_len(ncol(scores))) {
    plot(r, scores[, j], pch = 16, cex = 0.7, col = "grey40",
         xlab = "r = Q99 - Q1", ylab = paste("FPCA score", j))
    abline(lm(scores[, j] ~ r), col = "darkred", lwd = 2)
    ct <- cor.test(r, scores[, j])
    lab <- sprintf("r = %.3f", ct$estimate)
    u <- par("usr")  # user coords of the current panel (Inf coords get clipped)
    if (j <= 2L) {  # panels 1-2: bottom right
      text(u[2] * 0.9, u[3] * 0.9, lab, cex = 1.5)
    } else {        # panels 3-4: top right
      text(u[2] * 0.9, u[4] * 0.9, lab, cex = 1.5)
    }
  }
  dev.off()
  invisible(NULL)
}

# Range-vs-shape-moments diagnostic (review Q3(a)): r = Q99 - Q1 vs
# skewness / excess kurtosis of the raw PM10 values. Only step 03 passes
# out_dir; the NULL default keeps it a no-op elsewhere.
plot_bsa_range_vs_moments <- function(r, skew, kurt, out_dir = NULL) {
  if (is.null(out_dir)) return(invisible(NULL))
  ensure_dir(out_dir)
  png(file.path(out_dir, "fig_bsa_range_vs_moments.png"),
      width = 10, height = 5, units = "in", res = 200)
  par(mfrow = c(1, 2))
  for (nm in c("skew", "kurt")) {
    v <- if (nm == "skew") skew else kurt
    plot(r, v, pch = 16, cex = 0.7, col = "grey40",
         xlab = "r = Q99 - Q1", ylab = nm)
    abline(lm(v ~ r), col = "darkred", lwd = 2)
    ct <- cor.test(r, v)
    u <- par("usr")
    if (nm == "skew") {
      text(85, 0.4, sprintf("r = %.3f", ct$estimate), cex = 1.5)
    } else {
      text(85, 3.3 , sprintf("r = %.3f", ct$estimate), cex = 1.5)
    }
  }
  dev.off()
  invisible(NULL)
}

# Cross-variogram of the FPCA scores (review Q4(d)), via gstat. Only step 03
# passes out_dir; the NULL default keeps it a no-op elsewhere.
plot_bsa_score_cross_variogram <- function(scores, coords, out_dir = NULL) {
  if (is.null(out_dir)) return(invisible(NULL))
  suppressPackageStartupMessages({
    library(gstat)
    library(sp)
    library(sf)
  })
  ensure_dir(out_dir)
  score_cols <- paste0("score", seq_len(ncol(scores)))
  d <- as.data.frame(scores)
  colnames(d) <- score_cols
  coords[, 1] <- coords[, 1] * 7 / 5
  colnames(coords) <- c("x", "y")
  pts <- sf::st_as_sf(cbind(coords, d), coords = c("x", "y"), crs = 4326)
  pts <- sf::st_transform(pts, 32632)
  spdf <- sp::SpatialPointsDataFrame(sf::st_coordinates(pts), as.data.frame(pts)[, score_cols])
  g <- NULL
  for (nm in names(spdf)) {
    g <- gstat(g, nm, as.formula(paste(nm, "~ 1")), data = spdf)
  }
  v <- variogram(g, cutoff = max(sp::spDists(spdf)) / 2, width = max(sp::spDists(spdf)) / 30)
  png(file.path(out_dir, "fig_bsa_score_cross_variogram.png"),
      width = 10, height = 10, units = "in", res = 200)
  print(plot(v))
  dev.off()
  invisible(NULL)
}

# clr-transformed densities for all stations
plot_bsa_clr_densities <- function(clr_fd, z_grid, out_dir = NULL) {
  if (is.null(out_dir)) return(invisible(NULL))
  ensure_dir(out_dir)
  clr_curves <- fda::eval.fd(z_grid, clr_fd)
  png(file.path(out_dir, "fig_bsa_clr_densities.png"),
      width = 10, height = 7, units = "in", res = 200)
  graphics::matplot(z_grid, clr_curves, type = "l", lty = 1, col = "grey70",
                    xlab = "z (aligned support [0,1])", ylab = "clr(f)(z)",
                    main = paste("clr-transformed densities, all", ncol(clr_curves), "stations"))
  dev.off()
  invisible(NULL)
}
