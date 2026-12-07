load_cached_mqsr_summary <- function(cfg) {
  mqsr_dir <- cfg$paths$outputs_mqsr
  p_exc_50  <- file.path(mqsr_dir, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds"))
  p_days_50 <- file.path(mqsr_dir, paste0("df_exceedance_", cfg$exceedance_days_limit, "days_", cfg$exceedance_threshold, ".rds"))
  p_exc_45  <- file.path(mqsr_dir, paste0("df_areal_solution-", cfg$supp_exceedance_threshold, ".rds"))
  p_days_45 <- file.path(mqsr_dir, paste0("df_exceedance_", cfg$supp_exceedance_days_limit, "days_", cfg$supp_exceedance_threshold, ".rds"))
  p_q95     <- file.path(mqsr_dir, "Q_95_areal.rds")
  p_who     <- file.path(mqsr_dir, "df_who_short.rds")
  p_show    <- file.path(mqsr_dir, "pdfs_imperia_parma_montichiari.rds")
  p_show2   <- file.path(mqsr_dir, "pdfs_trento_parma_montichiari.rds")
  if (!file.exists(p_exc_50) || !file.exists(p_days_50)) {
    return(NULL)
  }
  list(
    df_exc_prob    = readRDS(p_exc_50),
    df_exc_days    = readRDS(p_days_50),
    df_exc_prob_45 = if (file.exists(p_exc_45)) readRDS(p_exc_45) else NULL,
    df_exc_days_45 = if (file.exists(p_days_45)) readRDS(p_days_45) else NULL,
    df_q95         = if (file.exists(p_q95)) readRDS(p_q95) else NULL,
    df_who_short    = if (file.exists(p_who)) readRDS(p_who) else NULL,
    pdfs_showcase   = if (file.exists(p_show)) readRDS(p_show) else NULL,
    pdfs_showcase_2 = if (file.exists(p_show2)) readRDS(p_show2) else NULL
  )
}

run_step04_results_evaluation <- function(cfg) {
  cat("=== Step 04: Results evaluation ===\n")
  results_by_model <- list()

  if (isTRUE(cfg$run_steps$fit_mqsr) && file.exists(file.path(cfg$paths$outputs_mqsr, "f_all.csv"))) {
    results_by_model[["MQSR"]] <- evaluate_mqsr_results(cfg)
  } else {
    cached_mqsr <- load_cached_mqsr_summary(cfg)
    if (!is.null(cached_mqsr)) {
      results_by_model[["MQSR"]] <- cached_mqsr
    }
  }

  cfrk_50 <- file.path(cfg$paths$outputs_cfrk, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds"))
  if (file.exists(cfrk_50)) {
    results_by_model[["CFRK"]] <- evaluate_cfrk_results(cfg)
  }

  bsa_50 <- file.path(cfg$paths$outputs_bsa_frk, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds"))
  if (file.exists(bsa_50)) {
    results_by_model[["BSA-FRK"]] <- evaluate_bsa_frk_results(cfg)
  }

  if (length(results_by_model) > 0L) {
    generate_multimodel_paper_figures(cfg, results_by_model)
  }

  invisible(results_by_model)
}
