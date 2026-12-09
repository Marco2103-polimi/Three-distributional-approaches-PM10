run_step05_cv_analysis <- function(cfg) {
  cat("=== Step 05: Spatial block Cross-Validation (s-30-CV) ===\n")
  ensure_dir(cfg$paths$outputs_cv)
  ensure_dir(cfg$paths$outputs_cv_s30)

  # 1. Generate 30-fold spatial block splits on D0 and run per-fold quantile trimming
  generate_spatial_cv_splits(cfg, out_cv_dir = cfg$paths$outputs_cv_s30)
  run_trimming_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
  build_cv_trimmed_fold_datasets(cfg, cv_dir = cfg$paths$outputs_cv_s30)

  summaries <- list()

  # 2. MQSR CV across 30 folds in parallel
  if (isTRUE(cfg$run_steps$fit_mqsr)) {
    run_mqsr_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
    summaries[["MQSR"]] <- evaluate_mqsr_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  }

  # 3. CFRK CV across 30 folds in parallel (50 ug/m^3 main + 45 ug/m^3 supplementary p_2)
  if (isTRUE(cfg$run_steps$fit_cfrk)) {
    run_cfrk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
    summaries[["CFRK"]] <- evaluate_cfrk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
    run_cfrk_cv(
      cfg,
      cv_dir = cfg$paths$outputs_cv_s30,
      threshold = cfg$supp_exceedance_threshold,
      out_filename = "cfrk_prob_pred_45.rds"
    )
    evaluate_cfrk_cv_p45(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir_supp = cfg$paths$paper_figures_supp)
  }

  # 4. BSA-FRK CV across 30 folds in parallel
  if (isTRUE(cfg$run_steps$fit_bsa_frk)) {
    run_bsa_frk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
    summaries[["BSA-FRK"]] <- evaluate_bsa_frk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  }

  # 5. Pairwise unilateral Wilcoxon Bonferroni tables & supplementary p_2 RMSE boxplot
  cat("  Step 05: Generating CV summary tables and figures...\n")
  generate_cv_wilcoxon_bonferroni_tables(
    cv_dir = cfg$paths$outputs_cv_s30,
    fig_dir_supp = cfg$paths$paper_figures_supp
  )
  update_cv_p45_boxplot(
    cv_dir = cfg$paths$outputs_cv_s30,
    fig_dir_supp = cfg$paths$paper_figures_supp
  )
  generate_cv_summary_table(
    cv_dir = cfg$paths$outputs_cv_s30,
    fig_dir_supp = cfg$paths$paper_figures_supp
  )

  cat("  Step 05 complete.\n")
  invisible(summaries)
}
