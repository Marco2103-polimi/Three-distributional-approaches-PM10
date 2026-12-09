run_step06_bootstrap_uq <- function(cfg) {
  cat("=== Step 06: Moving-block bootstrap Uncertainty Quantification ===\n")
  ensure_dir(cfg$paths$outputs_boot)
  ensure_dir(cfg$paths$outputs_boot_mb)

  boot_splits <- NULL
  if (isTRUE(cfg$run_steps$bootstrap_setup)) {
    boot_splits <- generate_mb_boot_splits(cfg, out_boot_dir = cfg$paths$outputs_boot_mb)
    run_trimming_boot(cfg, boot_dir = cfg$paths$outputs_boot_mb, resume = isTRUE(cfg$use_cache))
    build_boot_trimmed_replicate_datasets(cfg, boot_dir = cfg$paths$outputs_boot_mb)
  }
  if (isTRUE(cfg$run_steps$bootstrap_fit)) {
    run_cfrk_boot(cfg, boot_dir = cfg$paths$outputs_boot_mb, resume = isTRUE(cfg$use_cache))
    run_mqsr_boot(cfg, boot_dir = cfg$paths$outputs_boot_mb, resume = isTRUE(cfg$use_cache))
    evaluate_mqsr_boot(cfg, boot_dir = cfg$paths$outputs_boot_mb, resume = isTRUE(cfg$use_cache))
    run_bsa_frk_boot(cfg, boot_dir = cfg$paths$outputs_boot_mb, resume = isTRUE(cfg$use_cache))
    evaluate_all_boot_uq(cfg, boot_dir = cfg$paths$outputs_boot_mb)
    d1_sel_path <- file.path(cfg$paths$outputs_mqsr, "lambda_selected.csv")
    cv_sel_ok <- all(file.exists(file.path(cfg$paths$outputs_cv_s30, paste0("fold", seq_len(cfg$cv_params$n_fold)), "lambda_selected.csv")))
    boot_sel_ok <- all(file.exists(file.path(cfg$paths$outputs_boot_mb, sprintf("rep_%03d", seq_len(cfg$boot_params$B)), "lambda_selected.csv")))
    if (exists("plot_mqsr_gcv_nested_stability", mode = "function") && file.exists(d1_sel_path) && cv_sel_ok && boot_sel_ok) {
      plot_mqsr_gcv_nested_stability(
        d1_sel_path  = d1_sel_path,
        cv_dir       = cfg$paths$outputs_cv_s30,
        boot_dir     = cfg$paths$outputs_boot_mb,
        n_fold       = as.integer(cfg$cv_params$n_fold),
        B            = as.integer(cfg$boot_params$B),
        out_mqsr_dir = cfg$paths$outputs_mqsr,
        fig_dir      = cfg$paths$paper_figures_extra
      )
    }
  }

  cat("  Step 06 complete.\n")
  invisible(boot_splits)
}
