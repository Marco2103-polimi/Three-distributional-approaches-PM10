run_step06_bootstrap_uq <- function(cfg) {
  cat("=== Step 06: Nested-trimming Moving-block bootstrap Uncertainty Quantification ===\n")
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
  }

  invisible(boot_splits)
}
