run_mqsr_boot <- function(cfg,
                          boot_dir = cfg$paths$outputs_boot_mb,
                          resume = isTRUE(cfg$use_cache),
                          n_workers = min(12L, as.integer(cfg$cv_workers))) {
  B <- as.integer(cfg$boot_params$B)
  cat(sprintf("=== Step 06 [MQSR]: Parallel %d-replicate Moving-Block Bootstrap fit (nested station-level GCV) ===\n", B))

  grid_str <- paste(sprintf("%.2f", cfg$mqsr_gcv$log10_lambda_grid), collapse = ",")
  eps_str  <- as.character(cfg$mqsr_gcv$eps_power)
  rep_dirs <- file.path(boot_dir, sprintf("rep_%03d", seq_len(B)))
  jobs_fit <- lapply(seq_len(B), function(b) {
    rd <- rep_dirs[b]
    list(
      tag = sprintf("mqsr_b%03d", b),
      args_named = c(
        "mesh-dir"          = cfg$paths$mesh_dir,
        "y"                 = file.path(rd, "y_boot_trim.csv"),
        "locs"              = file.path(rd, "locs_rip_boot_trim.csv"),
        "X"                 = file.path(rd, "X_rip_boot_trim.csv"),
        "log10-lambda-grid" = grid_str,
        "gcv-eps-power"     = eps_str,
        "write-fn"          = "0",
        "out-dir"           = rd
      ),
      expected_outputs = file.path(rd, c("f_all.csv", "beta_all.csv", "gcv_scores.csv", "lambda_selected.csv"))
    )
  })

  run_cpp_parallel_jobs(
    cfg = cfg,
    binary_name = "mqsr_fit",
    jobs_list = jobs_fit,
    n_workers = as.integer(n_workers),
    log_prefix = "mqsr_boot",
    skip_existing = isTRUE(resume)
  )

  for (b in seq_len(B)) {
    rd <- rep_dirs[b]
    if (file.exists(file.path(rd, "f_all.csv")) && file.exists(file.path(rd, "beta_all.csv"))) {
      trim_csvs <- file.path(rd, c("y_boot_trim.csv", "locs_rip_boot_trim.csv", "X_rip_boot_trim.csv"))
      unlink(trim_csvs[file.exists(trim_csvs)])
    }
  }

  invisible(TRUE)
}
