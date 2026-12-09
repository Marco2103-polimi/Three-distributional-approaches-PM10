run_step03_fit_models <- function(cfg) {
  cat("=== Step 03: Model estimation on D1 ===\n")
  if (isTRUE(cfg$run_steps$fit_mqsr)) {
    run_mqsr_fit(cfg)
  }
  if (isTRUE(cfg$run_steps$fit_cfrk)) {
    run_cfrk_fit(cfg)
  }
  if (isTRUE(cfg$run_steps$fit_bsa_frk)) {
    run_bsa_frk_fit(cfg)
  }

  cat("  Step 03 complete.\n")
  invisible(TRUE)
}
