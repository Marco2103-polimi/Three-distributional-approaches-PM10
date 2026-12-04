run_mqsr_boot <- function(cfg,
                          boot_dir = cfg$paths$outputs_boot_mb,
                          resume = TRUE,
                          n_workers = min(13L, as.integer(cfg$cv_workers))) {
  cat(sprintf("=== Step 06 [MQSR]: Parallel %d-replicate Moving-Block Bootstrap fit ===\n", cfg$boot_params$B))
  boot_idxs_csv <- file.path(boot_dir, "boot_idxs_glob.csv")
  if (!file.exists(boot_idxs_csv)) {
    stop("Bootstrap index file not found: ", boot_idxs_csv, ". Run bootstrap setup first.")
  }

  jobs_list <- lapply(seq_len(cfg$boot_params$B), function(b) {
    list(
      tag = sprintf("boot%02d", b),
      replicate = b - 1L,
      args_named = c(
        "mesh-dir"  = cfg$paths$mesh_dir,
        "y"         = file.path(cfg$paths$d1_trimmed, "y.csv"),
        "locs"      = file.path(cfg$paths$d1_trimmed, "locs_rip.csv"),
        "X"         = file.path(cfg$paths$d1_trimmed, "X_rip.csv"),
        "boot-idxs" = boot_idxs_csv,
        "out-dir"   = boot_dir
      ),
      expected_outputs = file.path(boot_dir, sprintf(c("f_all_%d.csv", "beta_all_%d.csv"), b - 1L))
    )
  })

  run_cpp_parallel_jobs(
    cfg = cfg,
    binary_name = "mqsr_boot",
    jobs_list = jobs_list,
    n_workers = as.integer(n_workers),
    log_prefix = "mqsr_boot",
    skip_existing = isTRUE(resume)
  )
}
