transform_density <- function(x) {
  sqrt(x) / 100
}

transform_altitude <- function(x, s = 300) {
  log10(1 + (x + 10) / s)
}

build_covariate_matrix <- function(dens, elev) {
  cbind(transform_density(dens), transform_altitude(elev))
}

expand_covariates_by_station <- function(X, n_obs_rip) {
  idx <- rep(seq_len(nrow(X)), times = as.integer(n_obs_rip))
  X[idx, , drop = FALSE]
}
