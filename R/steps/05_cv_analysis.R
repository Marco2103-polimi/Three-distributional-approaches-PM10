run_step05_cv_analysis <- function(cfg) {
  cat("=== Step 05: Spatial block Cross-Validation (s-30-CV) ===\n")
  ensure_dir(cfg$paths$outputs_cv)
  ensure_dir(cfg$paths$outputs_cv_s30)

  # 1. Generate 30-fold spatial block splits and train/test CSVs
  generate_spatial_cv_splits(cfg, out_cv_dir = cfg$paths$outputs_cv_s30)

  summaries <- list()

  # 2. MQSR CV across 30 folds in parallel
  if (isTRUE(cfg$run_steps$fit_mqsr)) {
    run_mqsr_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
    summaries[["MQSR"]] <- evaluate_mqsr_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  }

  # 3. CFRK CV across 30 folds in parallel
  if (isTRUE(cfg$run_steps$fit_cfrk)) {
    run_cfrk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
    summaries[["CFRK"]] <- evaluate_cfrk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  }

  # 4. BSA-FRK CV across 30 folds in parallel
  if (isTRUE(cfg$run_steps$fit_bsa_frk)) {
    run_bsa_frk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
    summaries[["BSA-FRK"]] <- evaluate_bsa_frk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  }

  # 5. Pairwise unilateral Wilcoxon Bonferroni tables across available CV methods
  generate_cv_wilcoxon_bonferroni_tables(
    cv_dir = cfg$paths$outputs_cv_s30,
    fig_dir_supp = cfg$paths$paper_figures_supp
  )

  # Note: Competitor models (UBK, Frechet, Empirical) live separately under R/extra/competitors/.

  invisible(summaries)
}
