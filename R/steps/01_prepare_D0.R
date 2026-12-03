run_step01_prepare_D0 <- function(cfg) {
  cat("=== Step 01: Preparing D0 inputs and covariates ===\n")
  ensure_dir(cfg$paths$trim_inputs)

  gpkg_path <- file.path(cfg$paths$d0_raw, "centraline_nord_italia_PM10_aggregate.gpkg")
  obs_path  <- file.path(cfg$paths$d0_raw, "misurazioni_nord_italia_PM10_aggregate.csv")

  station_data <- read_station_locations_scaled(gpkg_path, lon_scale = cfg$lon_scale)
  df_centraline <- station_data$df_stations
  locs <- station_data$locs
  n <- nrow(locs)

  raw_lines <- readLines(obs_path, warn = FALSE)
  split_lines <- strsplit(gsub('"', "", raw_lines), ";", fixed = TRUE)
  obs_mat <- do.call(rbind, split_lines)
  df_obs <- as.data.frame(obs_mat[-1L, -1L, drop = FALSE], stringsAsFactors = FALSE)
  colnames(df_obs) <- obs_mat[1L, -1L]
  df_obs$values_numeric <- as.numeric(gsub(",", ".", df_obs$values_numeric, fixed = TRUE))

  if (anyNA(df_obs$values_numeric) || any(df_obs$values_numeric < 0)) {
    stop("Invalid PM10 measurements detected in D0 raw observations.")
  }

  station_codes <- df_centraline$air_quality_station_nat_code
  obs_by_station <- vector("list", n)
  n_obs_rip <- integer(n)

  for (i in seq_len(n)) {
    df_i <- df_obs[which(df_obs$air_quality_station_nat_code == station_codes[i]), , drop = FALSE]
    n_obs_rip[i] <- nrow(df_i)
    obs_by_station[[i]] <- df_i$values_numeric
  }

  data_no_rescale <- unlist(obs_by_station, use.names = FALSE)
  data_scaled <- data_no_rescale / cfg$y_scale
  locs_rip <- locs[rep(seq_len(n), times = n_obs_rip), , drop = FALSE]

  dens_locs <- read.csv(file.path(cfg$paths$covariates, "density_locs.csv"))[, -1L]
  elev_locs <- df_centraline$altitude

  X <- build_covariate_matrix(dens_locs, elev_locs)
  X_rip <- expand_covariates_by_station(X, n_obs_rip)

  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1
  alt_eval  <- read.csv(file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv"))$x
  X_eval <- build_covariate_matrix(dens_eval, alt_eval)

  write_csv_formatted(locs,       file.path(cfg$paths$trim_inputs, "locs.csv"),       digits = 22)
  write_csv_formatted(locs_rip,   file.path(cfg$paths$trim_inputs, "locs_rip.csv"),   digits = 22)
  write_csv_formatted(data_scaled,file.path(cfg$paths$trim_inputs, "y.csv"),          digits = 22)
  write_csv_formatted(X,          file.path(cfg$paths$trim_inputs, "X.csv"),          digits = 16)
  write_csv_formatted(X_rip,      file.path(cfg$paths$trim_inputs, "X_rip.csv"),      digits = 16)
  write_csv_formatted(X_eval,     file.path(cfg$paths$trim_inputs, "X_eval.csv"),     digits = 16)

  metadata <- list(
    df_centraline = df_centraline,
    df_observations_D0 = df_obs,
    n_obs_rip = n_obs_rip,
    locs = locs,
    X = X,
    X_eval = X_eval
  )
  saveRDS(metadata, file = file.path(cfg$paths$trim_inputs, "D0_metadata.rds"))
  cat("Step 01 complete: ", n, "stations,", length(data_scaled), "observations.\n")
  invisible(metadata)
}
