run_mqsr_fit <- function(cfg) {
  cat("  Step 03 [MQSR]: Fitting model...\n")
  ensure_dir(cfg$paths$outputs_mqsr)

  grid_str <- paste(sprintf("%.2f", cfg$mqsr_gcv$log10_lambda_grid), collapse = ",")
  expected_cpp <- file.path(
    cfg$paths$outputs_mqsr,
    c("f_all.csv", "beta_all.csv", "time.csv", "gcv_scores.csv", "lambda_selected.csv")
  )
  run_cpp_target(
    cfg = cfg,
    binary_name = "mqsr_fit",
    args_named = c(
      "mesh-dir"          = cfg$paths$mesh_dir,
      "y"                 = file.path(cfg$paths$d1_trimmed, "y.csv"),
      "locs"              = file.path(cfg$paths$d1_trimmed, "locs_rip.csv"),
      "X"                 = file.path(cfg$paths$d1_trimmed, "X_rip.csv"),
      "log10-lambda-grid" = grid_str,
      "gcv-eps-power"     = as.character(cfg$mqsr_gcv$eps_power),
      "write-fn"          = "0",
      "out-dir"           = cfg$paths$outputs_mqsr
    ),
    expected_outputs = expected_cpp
  )

  if (exists("plot_mqsr_gcv", mode = "function")) {
    plot_mqsr_gcv(
      fit_dir = cfg$paths$outputs_mqsr,
      fig_dir = cfg$paths$paper_figures_extra,
      fig_dir_selected = cfg$paths$paper_figures_supp
    )
  }

  cat("  Step 03 [MQSR]: Complete.\n")
  invisible(TRUE)
}
