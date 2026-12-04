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

  # NOTE: the previous version re-read fn_all.csv (~340 MB) here to build station-level
  # quantiles that were never used or saved; that dead code has been removed. fn_all.csv is
  # still written by the C++ target for backward compatibility.
  cat("Step 03 [MQSR] fit complete.\n")
  invisible(TRUE)
}
