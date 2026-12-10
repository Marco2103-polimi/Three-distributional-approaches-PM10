ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

write_csv_formatted <- function(x, path, digits = 12L) {
  ensure_dir(dirname(path))
  d_eff <- min(as.integer(digits), 12L)
  write.csv(format(x, digits = d_eff, scientific = FALSE, trim = TRUE), file = path)
}

read_station_locations_scaled <- function(gpkg_path, lon_scale = 5 / 7) {
  df_stations <- sf::st_read(gpkg_path, quiet = TRUE)
  n_stations <- nrow(df_stations)
  locs <- matrix(nrow = n_stations, ncol = 2)

  for (i in seq_len(n_stations)) {
    pt <- sf::st_sfc(sf::st_point(df_stations$geom[i][[1]]), crs = 32632)
    locs[i, ] <- sf::st_transform(pt, crs = 4326)[[1]]
    if (isTRUE(lon_scale == 5 / 7)) {
      locs[i, 1] <- locs[i, 1] * 5 / 7
    } else {
      locs[i, 1] <- locs[i, 1] * lon_scale
    }
  }

  locs <- round(locs, 7L)
  list(df_stations = df_stations, locs = locs)
}

extract_station_first_values <- function(stacked_vec, n_obs_rip) {
  starts <- cumsum(c(1L, head(as.integer(n_obs_rip), -1L)))
  stacked_vec[starts]
}
