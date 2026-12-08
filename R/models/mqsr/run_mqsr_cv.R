run_mqsr_cv <- function(cfg, cv_dir = cfg$paths$outputs_cv_s30) {
  cat(sprintf("=== Step 05 [MQSR]: Parallel %d-fold Spatial CV fit (nested station-level GCV) ===\n",
              cfg$cv_params$n_fold))
  n_fold <- cfg$cv_params$n_fold
  grid_str <- paste(sprintf("%.2f", cfg$mqsr_gcv$log10_lambda_grid), collapse = ",")
  eps_str  <- as.character(cfg$mqsr_gcv$eps_power)

  jobs_list <- lapply(seq_len(n_fold), function(ind) {
    fold_dir <- file.path(cv_dir, paste0("fold", ind))
    list(
      tag = sprintf("fold%02d", ind),
      args_named = c(
        "mesh-dir"          = cfg$paths$mesh_dir,
        "y"                 = file.path(fold_dir, "y_train.csv"),
        "locs"              = file.path(fold_dir, "locs_rip_train.csv"),
        "X"                 = file.path(fold_dir, "X_rip_train.csv"),
        "log10-lambda-grid" = grid_str,
        "gcv-eps-power"     = eps_str,
        "write-fn"          = "0",
        "out-dir"           = fold_dir
      ),
      expected_outputs = file.path(fold_dir, c("f_all.csv", "beta_all.csv", "gcv_scores.csv", "lambda_selected.csv"))
    )
  })

  run_cpp_parallel_jobs(
    cfg = cfg,
    binary_name = "mqsr_cv",
    jobs_list = jobs_list,
    n_workers = cfg$cv_workers,
    log_prefix = "mqsr_cv"
  )
}
