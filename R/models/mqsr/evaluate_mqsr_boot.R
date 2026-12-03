evaluate_mqsr_boot <- function(cfg,
                               boot_dir = cfg$paths$outputs_boot_mb,
                               resume = TRUE,
                               n_workers = min(12L, as.integer(cfg$cv_workers))) {
  B <- as.integer(cfg$boot_params$B)
  f_paths <- file.path(boot_dir, sprintf("f_all_%d.csv", seq_len(B) - 1L))
  b_paths <- file.path(boot_dir, sprintf("beta_all_%d.csv", seq_len(B) - 1L))
  missing_in <- which(!file.exists(f_paths) | !file.exists(b_paths))
  if (length(missing_in) > 0L) {
    stop("Missing MQSR bootstrap fit CSV(s) for 1-based replicate(s): ", paste(missing_in, collapse = ", "))
  }

  mqsr_boot_dir <- file.path(boot_dir, "mqsr")
  ensure_dir(mqsr_boot_dir)

  rep_files <- file.path(mqsr_boot_dir, sprintf("mqsr_boot_rep_%02d.rds", seq_len(B)))
  pending_reps <- if (isTRUE(resume)) which(!file.exists(rep_files)) else seq_len(B)

  cat(sprintf("=== Step 06 [MQSR]: Evaluating %d/%d pending bootstrap replicates ===\n",
              length(pending_reps), B))
  t0 <- proc.time()[[3L]]

  sh_area_path <- file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData")
  e_sh <- new.env(parent = emptyenv())
  load(sh_area_path, envir = e_sh)
  sh_area <- e_sh$sh_area_north_geocoord
  sh_ids <- as.character(sh_area$id_area)
  showcase_map <- resolve_boot_showcase_map(cfg, sh_area)
  muni_targets <- compute_municipal_trim_targets(cfg)
  if (!identical(as.character(muni_targets$id_area), sh_ids)) {
    stop("muni_targets$id_area does not match sh_area_north_geocoord$id_area.")
  }

  if (length(pending_reps) > 0L) {
    eff_workers <- min(as.integer(n_workers), length(pending_reps))
    cat(sprintf("[MQSR boot eval] Processing %d replicate(s) on %d PSOCK worker(s)...\n",
                length(pending_reps), eff_workers))

    proj_root <- cfg$project_root
    mesh_rds_path <- file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData")
    eval_pts_path <- file.path(cfg$paths$geometries, "EvalPoints_grid.rds")
    nodes_areas_path <- file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds")
    dens_eval_path <- file.path(cfg$paths$covariates, "density_northitaly_eval.csv")
    alt_eval_path <- file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv")

    worker_init <- function(proj_root, mesh_rds_path, eval_pts_path, nodes_areas_path,
                            dens_eval_path, alt_eval_path, sh_ids, muni_targets,
                            showcase_map, cfg) {
      suppressPackageStartupMessages({
        library(fdaPDE)
        library(quadprog)
      })
      source(file.path(proj_root, "R/utils/io_helpers.R"))
      source(file.path(proj_root, "R/utils/covariates_utils.R"))
      source(file.path(proj_root, "R/utils/density_utils.R"))

      mesh <- readRDS(mesh_rds_path)
      FEMbasis <- fdaPDE::create.FEM.basis(mesh)
      nnodes <- nrow(mesh$nodes)

      eval_points_raw <- readRDS(eval_pts_path)
      eval_points_scaled <- eval_points_raw
      eval_points_scaled[, 1L] <- eval_points_scaled[, 1L] * cfg$lon_scale

      df_nodes_areas <- readRDS(nodes_areas_path)
      dens_eval <- read.csv(dens_eval_path)$V1
      alt_eval <- read.csv(alt_eval_path)$x
      X_eval <- build_covariate_matrix(dens_eval, alt_eval)

      unique_nodes_ids <- as.character(unique(df_nodes_areas$id_area))
      counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_nodes_ids])

      cache <- new.env(parent = globalenv())
      cache$FEMbasis <- FEMbasis
      cache$nnodes <- nnodes
      cache$eval_points_scaled <- eval_points_scaled
      cache$neval <- nrow(eval_points_scaled)
      cache$df_nodes_areas <- df_nodes_areas
      cache$unique_nodes_ids <- unique_nodes_ids
      cache$counts_area <- counts_area
      cache$X_eval <- X_eval
      cache$q <- ncol(X_eval)
      cache$sh_ids <- sh_ids
      cache$muni_targets <- muni_targets
      cache$showcase_map <- showcase_map
      cache$showcase_ids <- vapply(showcase_map, function(s) as.character(s$id_area), character(1))
      cache$cfg <- cfg
      assign(".mqsr_boot_eval_cache", cache, envir = .GlobalEnv)
      TRUE
    }

    worker_eval_fn <- function(b, boot_dir, mqsr_boot_dir) {
      t_b <- proc.time()[[3L]]
      cache <- get(".mqsr_boot_eval_cache", envir = .GlobalEnv)
      cfg <- cache$cfg
      cp <- cfg$cv_params
      alphas <- cfg$mqsr_alphas
      h <- length(alphas)
      nnodes <- cache$nnodes
      neval <- cache$neval
      q <- cache$q
      sh_ids <- cache$sh_ids
      muni_targets <- cache$muni_targets
      showcase_map <- cache$showcase_map
      showcase_ids <- cache$showcase_ids
      thr_orig <- cfg$exceedance_threshold
      idx95 <- which(abs(alphas - cfg$target_quantile) < 1e-9)

      f_vec <- read.csv(file.path(boot_dir, sprintf("f_all_%d.csv", b - 1L)), header = FALSE)$V1
      beta_vec <- suppressWarnings(
        read.csv(file.path(boot_dir, sprintf("beta_all_%d.csv", b - 1L)), header = FALSE)$V1
      )

      mat_qe <- matrix(NA_real_, nrow = neval, ncol = h)
      for (j in seq_len(h)) {
        f_j <- f_vec[((j - 1L) * nnodes + 1L):(j * nnodes)]
        beta_j <- beta_vec[((j - 1L) * q + 1L):(j * q)]
        f_eval_j <- as.vector(fdaPDE::eval.FEM(
          fdaPDE::FEM(coeff = f_j, FEMbasis = cache$FEMbasis),
          locations = cache$eval_points_scaled
        ))
        mat_qe[, j] <- f_eval_j + as.vector(cache$X_eval %*% beta_j)
      }

      agg_raw <- rowsum(mat_qe, group = cache$df_nodes_areas$id_area, reorder = FALSE)
      agg_raw <- agg_raw[cache$unique_nodes_ids, , drop = FALSE] / cache$counts_area
      muni_q_mat <- agg_raw[sh_ids, , drop = FALSE] * cfg$y_scale

      n_com <- length(sh_ids)
      q95_vec <- as.numeric(muni_q_mat[, idx95])
      prob_dens <- numeric(n_com)
      prob_quant <- numeric(n_com)
      showcase_dens <- vector("list", length(showcase_map))
      names(showcase_dens) <- names(showcase_map)

      q1_vec <- muni_targets$Q1
      q99_vec <- muni_targets$Q99

      for (i in seq_len(n_com)) {
        q_p <- as.numeric(muni_q_mat[i, ])
        prob_quant[i] <- prob_sforamento_at_point(
          threshold = thr_orig, quantiles_at_point = q_p, alphas = alphas
        )

        basis_i <- build_adaptive_gaussian_basis(
          quantiles_p = q_p,
          num_basis = cp$num_basis,
          scale_sd_denom = cp$scale_sd_denom
        )
        res_i <- reconstruct_density_qp(
          quantiles_p = q_p,
          alphas = alphas,
          mean_basis = basis_i$mean_basis,
          sd_basis = basis_i$sd_basis,
          start_prediction_support = q1_vec[i],
          end_prediction_support = q99_vec[i],
          n_points_support = cp$n_points_support,
          n_points_pred_support = cp$n_points_pred_support,
          lambda_reg = cp$lambda_reg,
          normalize_pdf = cp$normalize_pdf
        )

        supp <- res_i$support_pred
        if (thr_orig > max(supp)) {
          prob_dens[i] <- 0
        } else if (thr_orig < min(supp)) {
          prob_dens[i] <- 1
        } else {
          cdf_thr <- stats::approx(x = supp, y = res_i$cdf_seq_x_pred, xout = thr_orig)$y
          prob_dens[i] <- min(1, max(0, 1 - cdf_thr))
        }

        show_idx <- match(sh_ids[i], showcase_ids)
        if (!is.na(show_idx)) {
          nm <- names(showcase_map)[show_idx]
          showcase_dens[[nm]] <- cbind(x = supp, pdf = res_i$dens_seq_x_pred)
        }
      }

      elapsed_b <- proc.time()[[3L]] - t_b
      rep_obj <- list(
        replicate = as.integer(b),
        id_area = sh_ids,
        prob = prob_dens,
        prob_from_quantiles = prob_quant,
        q95 = q95_vec,
        showcase_densities = showcase_dens,
        elapsed = elapsed_b
      )
      saveRDS(rep_obj, file = file.path(mqsr_boot_dir, sprintf("mqsr_boot_rep_%02d.rds", b)))
      list(replicate = b, elapsed = elapsed_b)
    }

    cl <- parallel::makePSOCKcluster(eff_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(
      cl, worker_init,
      proj_root, mesh_rds_path, eval_pts_path, nodes_areas_path,
      dens_eval_path, alt_eval_path, sh_ids, muni_targets, showcase_map, cfg
    )
    parallel::parLapplyLB(
      cl,
      pending_reps,
      worker_eval_fn,
      boot_dir = boot_dir,
      mqsr_boot_dir = mqsr_boot_dir
    )
  }

  missing <- which(!file.exists(rep_files))
  if (length(missing) > 0L) {
    stop("MQSR bootstrap evaluation missing replicate output(s): ", paste(missing, collapse = ", "))
  }

  n_com <- length(sh_ids)
  prob_matrix <- matrix(NA_real_, nrow = B, ncol = n_com)
  prob_quant_matrix <- matrix(NA_real_, nrow = B, ncol = n_com)
  q95_matrix <- matrix(NA_real_, nrow = B, ncol = n_com)
  colnames(prob_matrix) <- sh_ids
  colnames(prob_quant_matrix) <- sh_ids
  colnames(q95_matrix) <- sh_ids
  rownames(prob_matrix) <- sprintf("b%02d", seq_len(B))
  rownames(prob_quant_matrix) <- sprintf("b%02d", seq_len(B))
  rownames(q95_matrix) <- sprintf("b%02d", seq_len(B))
  rep_times <- numeric(B)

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
      stop("MQSR bootstrap municipality mismatch in replicate ", b)
    }
    prob_matrix[b, ] <- as.numeric(rep_b$prob[idx_m])
    prob_quant_matrix[b, ] <- as.numeric(rep_b$prob_from_quantiles[idx_m])
    q95_matrix[b, ] <- as.numeric(rep_b$q95[idx_m])
    rep_times[b] <- rep_b$elapsed
    for (nm in showcase_names) {
      showcase_densities[[nm]][[b]] <- rep_b$showcase_densities[[nm]]
    }
  }

  if (anyNA(prob_matrix) || anyNA(q95_matrix)) {
    stop(sprintf(
      "MQSR bootstrap aggregated matrices contain NA values (prob=%d, q95=%d).",
      sum(is.na(prob_matrix)), sum(is.na(q95_matrix))
    ))
  }

  prob_list <- lapply(seq_len(n_com), function(j) unname(as.numeric(prob_matrix[, j])))
  names(prob_list) <- sh_ids
  q95_list <- lapply(seq_len(n_com), function(j) unname(as.numeric(q95_matrix[, j])))
  names(q95_list) <- sh_ids

  saveRDS(
    list(
      prob_matrix = prob_matrix,
      prob_from_quantiles_matrix = prob_quant_matrix,
      prob_list = prob_list,
      id_area = sh_ids,
      B = B,
      rep_elapsed = rep_times
    ),
    file = file.path(mqsr_boot_dir, "mqsr_boot_exc_probs.rds")
  )
  saveRDS(
    list(q95_matrix = q95_matrix, q95_list = q95_list, id_area = sh_ids, B = B),
    file = file.path(mqsr_boot_dir, "mqsr_boot_q95.rds")
  )
  saveRDS(
    list(densities = showcase_densities, showcase_map = showcase_map, B = B),
    file = file.path(mqsr_boot_dir, "mqsr_boot_showcase_densities.rds")
  )

  stats_q95 <- data.frame(
    id_area = sh_ids,
    mean_q95 = colMeans(q95_matrix),
    sd_q95   = apply(q95_matrix, 2L, stats::sd),
    var_q95  = apply(q95_matrix, 2L, stats::var),
    stringsAsFactors = FALSE
  )
  saveRDS(stats_q95, file = file.path(mqsr_boot_dir, "mqsr_boot_municipal_stats_q95.rds"))

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf(
    "[MQSR boot eval] Saved %d x %d matrices (p50=[%.4f,%.4f], q95=[%.2f,%.2f], NA=0) in %.1fs.\n",
    B, n_com, min(prob_matrix), max(prob_matrix), min(q95_matrix), max(q95_matrix), elapsed
  ))
  invisible(list(prob_matrix = prob_matrix, q95_matrix = q95_matrix, showcase_densities = showcase_densities))
}
