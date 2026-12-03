run_mqsr_fit <- function(cfg) {
  cat("=== Step 03 [MQSR]: Fitting 50-quantile MQSR-PDE model on D1 ===\n")
  ensure_dir(cfg$paths$outputs_mqsr)

  expected_cpp <- file.path(
    cfg$paths$outputs_mqsr,
    c("f_all.csv", "fn_all.csv", "beta_all.csv", "time.csv")
  )
  run_cpp_target(
    cfg = cfg,
    binary_name = "mqsr_fit",
    args_named = c(
      "mesh-dir" = cfg$paths$mesh_dir,
      "y"        = file.path(cfg$paths$d1_trimmed, "y.csv"),
      "locs"     = file.path(cfg$paths$d1_trimmed, "locs_rip.csv"),
      "X"        = file.path(cfg$paths$d1_trimmed, "X_rip.csv"),
      "out-dir"  = cfg$paths$outputs_mqsr
    ),
    expected_outputs = expected_cpp
  )

  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  n <- nrow(d1_meta$locs)
  n_star <- sum(d1_meta$n_obs_rip)
  h <- length(cfg$mqsr_alphas)
  X <- d1_meta$X
  q <- ncol(X)

  fn_rip <- read.csv(file.path(cfg$paths$outputs_mqsr, "fn_all.csv"), header = FALSE)$V1
  beta_mult <- read.csv(file.path(cfg$paths$outputs_mqsr, "beta_all.csv"), header = FALSE)$V1

  mu_mult <- numeric(h * n)
  for (j in seq_len(h)) {
    fn_alpha_rip <- fn_rip[((j - 1L) * n_star + 1L):(j * n_star)]
    fn_alpha <- extract_station_first_values(fn_alpha_rip, d1_meta$n_obs_rip)
    beta_alpha <- beta_mult[((j - 1L) * q + 1L):(j * q)]
    mu_mult[((j - 1L) * n + 1L):(j * n)] <- fn_alpha + as.vector(X %*% beta_alpha)
  }

  cat("Step 03 [MQSR] fit complete.\n")
  invisible(TRUE)
}
