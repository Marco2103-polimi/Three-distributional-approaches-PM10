run_step02_trimming_to_D1 <- function(cfg) {
  cat("=== Step 02: Spatial quantile trimming (Q1, Q99) and D1 construction ===\n")
  ensure_dir(cfg$paths$outputs_trim)
  ensure_dir(cfg$paths$d1_trimmed)

  meta_d0 <- readRDS(file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  df_centraline <- meta_d0$df_centraline
  df_obs <- meta_d0$df_observations_D0
  n_obs_rip_d0 <- meta_d0$n_obs_rip
  locs <- meta_d0$locs
  X <- meta_d0$X
  X_eval <- meta_d0$X_eval
  n <- nrow(locs)

  expected_cpp <- file.path(
    cfg$paths$outputs_trim,
    c("f_1.csv", "fn_1.csv", "beta_1.csv", "f_99.csv", "fn_99.csv", "beta_99.csv")
  )
  run_cpp_target(
    cfg = cfg,
    binary_name = "mqsr_trimming",
    args_named = c(
      "mesh-dir" = cfg$paths$mesh_dir,
      "y"        = file.path(cfg$paths$trim_inputs, "y.csv"),
      "locs"     = file.path(cfg$paths$trim_inputs, "locs_rip.csv"),
      "X"        = file.path(cfg$paths$trim_inputs, "X_rip.csv"),
      "out-dir"  = cfg$paths$outputs_trim
    ),
    expected_outputs = expected_cpp
  )

  mesh <- readRDS(file.path(cfg$paths$geometries, "mesh_canotto_inla/mesh.RData"))
  FEMbasis <- fdaPDE::create.FEM.basis(mesh)

  eval_points_raw <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  eval_points_scaled <- eval_points_raw
  eval_points_scaled[, 1] <- eval_points_scaled[, 1] * cfg$lon_scale

  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))

  mu_stations <- vector("list", length(cfg$trim_alphas))
  q_eval_list <- vector("list", length(cfg$trim_alphas))

  for (idx in seq_along(cfg$trim_alphas)) {
    alpha <- cfg$trim_alphas[idx]
    alpha_str <- as.character(round(alpha * 100))

    f_hat <- read.csv(file.path(cfg$paths$outputs_trim, paste0("f_", alpha_str, ".csv")), header = FALSE)$V1
    fn_hat_rip <- read.csv(file.path(cfg$paths$outputs_trim, paste0("fn_", alpha_str, ".csv")), header = FALSE)$V1
    beta_hat <- suppressWarnings(
      read.csv(file.path(cfg$paths$outputs_trim, paste0("beta_", alpha_str, ".csv")), header = FALSE)$V1
    )

    fn_hat <- extract_station_first_values(fn_hat_rip, n_obs_rip_d0)
    fn_eval_check <- as.vector(fdaPDE::eval.FEM(fdaPDE::FEM(coeff = f_hat, FEMbasis = FEMbasis), locations = locs))
    if (max(abs(fn_hat - fn_eval_check)) > 1e-10) {
      stop("Inconsistency between fn_", alpha_str, " and eval.FEM(f_", alpha_str, ").")
    }

    mu_station <- fn_hat + as.vector(X %*% beta_hat)
    mu_stations[[idx]] <- mu_station

    df_station <- data.frame(
      sol = mu_station * cfg$y_scale,
      x = locs[, 1],
      y = locs[, 2],
      nat_code = df_centraline$air_quality_station_nat_code
    )
    saveRDS(df_station, file = file.path(cfg$paths$outputs_trim, paste0("df_Q", alpha_str, "_at_stations.rds")))

    f_eval <- fdaPDE::eval.FEM(fdaPDE::FEM(f_hat, FEMbasis), locations = eval_points_scaled)
    q_eval_scaled <- f_eval + X_eval %*% beta_hat
    q_eval_list[[idx]] <- as.vector(q_eval_scaled) * cfg$y_scale
    saveRDS(q_eval_scaled * cfg$y_scale, file = file.path(cfg$paths$outputs_trim, paste0("Q_", alpha_str, ".rds")))
  }

  # Municipal averages of Q1 and Q99 trimming surfaces (original ug/m^3 units)
  unique_ids <- as.character(unique(df_nodes_areas$id_area))
  counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_ids])
  mat_trim <- rowsum(cbind(q_eval_list[[1L]], q_eval_list[[2L]]), group = df_nodes_areas$id_area, reorder = FALSE)
  mat_trim <- mat_trim[unique_ids, , drop = FALSE] / counts_area
  areas_avg_trim_quantiles <- lapply(seq_along(unique_ids), function(i) unname(as.numeric(mat_trim[i, ])))
  names(areas_avg_trim_quantiles) <- unique_ids
  saveRDS(areas_avg_trim_quantiles, file = file.path(cfg$paths$outputs_trim, "Q1_Q99_trim_all_comuni.rds"))

  left_threshold <- mu_stations[[1L]] * cfg$y_scale
  right_threshold <- mu_stations[[2L]] * cfg$y_scale

  df_obs$UO <- rep(0, nrow(df_obs))
  df_obs$LO <- rep(0, nrow(df_obs))
  station_codes <- df_centraline$air_quality_station_nat_code

  for (i in seq_len(n)) {
    is_station <- df_obs$air_quality_station_nat_code == station_codes[i]
    idx_uo <- which(df_obs$values_numeric > right_threshold[i] & is_station)
    idx_lo <- which(df_obs$values_numeric < left_threshold[i] & is_station)
    if (length(idx_uo) > 0L) df_obs$UO[idx_uo] <- 1
    if (length(idx_lo) > 0L) df_obs$LO[idx_lo] <- 1
  }
  saveRDS(df_obs, file = file.path(cfg$paths$outputs_trim, "misurazioni_trimmed.rds"))

  # Build clean dataset D1
  df_obs_d1 <- df_obs[!(df_obs$LO == 1 | df_obs$UO == 1), , drop = FALSE]
  obs_by_station_d1 <- vector("list", n)
  n_obs_rip_d1 <- integer(n)

  for (i in seq_len(n)) {
    df_i <- df_obs_d1[which(df_obs_d1$air_quality_station_nat_code == station_codes[i]), , drop = FALSE]
    n_obs_rip_d1[i] <- nrow(df_i)
    obs_by_station_d1[[i]] <- df_i$values_numeric
  }

  data_d1_scaled <- unlist(obs_by_station_d1, use.names = FALSE) / cfg$y_scale
  locs_rip_d1 <- locs[rep(seq_len(n), times = n_obs_rip_d1), , drop = FALSE]
  X_rip_d1 <- expand_covariates_by_station(X, n_obs_rip_d1)

  write_csv_formatted(locs,           file.path(cfg$paths$d1_trimmed, "locs.csv"),     digits = 22)
  write_csv_formatted(locs_rip_d1,    file.path(cfg$paths$d1_trimmed, "locs_rip.csv"), digits = 22)
  write_csv_formatted(data_d1_scaled, file.path(cfg$paths$d1_trimmed, "y.csv"),        digits = 22)
  write_csv_formatted(X,              file.path(cfg$paths$d1_trimmed, "X.csv"),        digits = 16)
  write_csv_formatted(X_rip_d1,       file.path(cfg$paths$d1_trimmed, "X_rip.csv"),    digits = 16)
  write_csv_formatted(X_eval,         file.path(cfg$paths$d1_trimmed, "X_eval.csv"),   digits = 16)

  d1_meta <- list(
    df_centraline = df_centraline,
    df_observations_D1 = df_obs_d1,
    n_obs_rip = n_obs_rip_d1,
    locs = locs,
    X = X,
    X_eval = X_eval
  )
  saveRDS(d1_meta, file = file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  cat("Step 02 complete: D1 contains", length(data_d1_scaled), "observations across", n, "stations.\n")
  invisible(d1_meta)
}
