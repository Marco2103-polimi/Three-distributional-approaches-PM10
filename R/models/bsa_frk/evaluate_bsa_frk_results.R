evaluate_bsa_frk_results <- function(cfg, bsa_dir = cfg$paths$outputs_bsa_frk) {
  p_exc_50  <- file.path(bsa_dir, paste0("df_areal_solution-", cfg$exceedance_threshold, ".rds"))
  p_days_50 <- file.path(bsa_dir, paste0("df_exceedance_", cfg$exceedance_days_limit, "days_", cfg$exceedance_threshold, ".rds"))
  p_exc_45  <- file.path(bsa_dir, paste0("df_areal_solution-", cfg$supp_exceedance_threshold, ".rds"))
  p_days_45 <- file.path(bsa_dir, paste0("df_exceedance_", cfg$supp_exceedance_days_limit, "days_", cfg$supp_exceedance_threshold, ".rds"))
  p_q95     <- file.path(bsa_dir, "Q_95_areal.rds")
  p_who     <- file.path(bsa_dir, "df_who_short.rds")
  p_show    <- file.path(bsa_dir, "pdfs_imperia_parma_montichiari.rds")
  p_show2   <- file.path(bsa_dir, "pdfs_trento_parma_montichiari.rds")

  if (!file.exists(p_exc_50) || !file.exists(p_days_50)) {
    return(NULL)
  }

  df_exc_prob <- readRDS(p_exc_50)
  df_exc_days <- readRDS(p_days_50)
  df_exc_prob_45 <- if (file.exists(p_exc_45)) readRDS(p_exc_45) else NULL
  df_exc_days_45 <- if (file.exists(p_days_45)) readRDS(p_days_45) else NULL
  df_q95 <- if (file.exists(p_q95)) readRDS(p_q95) else NULL
  df_who_short <- if (file.exists(p_who)) readRDS(p_who) else NULL
  pdfs_showcase <- if (file.exists(p_show)) readRDS(p_show) else NULL
  pdfs_showcase_2 <- if (file.exists(p_show2)) readRDS(p_show2) else NULL

  cat(sprintf(
    "Step 04 [BSA-FRK]: Loaded summary (%d comuni, %d/%d non-compliant >%d days >%d ug/m^3)\n",
    nrow(df_exc_days),
    sum(df_exc_days$exceeds_days_limit, na.rm = TRUE),
    sum(!is.na(df_exc_days$exceeds_days_limit)),
    cfg$exceedance_days_limit,
    cfg$exceedance_threshold
  ))

  list(
    df_exc_prob    = df_exc_prob,
    df_exc_days    = df_exc_days,
    df_exc_prob_45 = df_exc_prob_45,
    df_exc_days_45 = df_exc_days_45,
    df_q95         = df_q95,
    df_who_short    = df_who_short,
    pdfs_showcase   = pdfs_showcase,
    pdfs_showcase_2 = pdfs_showcase_2
  )
}
