args_cmd <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_cmd, value = TRUE)
project_root <- if (length(file_arg) > 0L) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/", mustWork = TRUE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

source(file.path(project_root, "config.R"))
cfg <- get_project_config(project_root)

util_files <- list.files(file.path(project_root, "R/utils"), pattern = "\\.R$", full.names = TRUE)
for (f in sort(util_files)) source(f)

sens_files <- list.files(file.path(project_root, "R/extra/sensitivity"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
for (f in sort(sens_files)) source(f)

comp_files <- list.files(file.path(project_root, "R/extra/competitors"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
for (f in sort(comp_files)) source(f)

source(file.path(project_root, "R/models/cfrk/evaluate_cfrk_cv.R"))

any_run <- FALSE

if (isTRUE(cfg$extra_steps$trimming_cv_bias)) {
  any_run <- TRUE
  run_extra_trimming_cv_bias_check(cfg)
}

if (isTRUE(cfg$extra_steps$outlier_readdition)) {
  any_run <- TRUE
  run_extra_outlier_readdition_check(cfg)
}

if (isTRUE(cfg$extra_steps$competitors)) {
  any_run <- TRUE
  ubk_fit_res <- run_ubk_fit(cfg)
  run_ubk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, ubk_fit_res = ubk_fit_res)
  evaluate_ubk_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  run_frechet_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30)
  evaluate_frechet_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
  run_and_evaluate_empirical_cv(cfg, cv_dir = cfg$paths$outputs_cv_s30, fig_dir = cfg$paths$paper_figures_main)
}

if (!any_run) {
  cat("No extra analyses enabled in cfg$extra_steps (config.R).\n")
  cat("Available flags under cfg$extra_steps:\n")
  cat("  - trimming_cv_bias   :", isTRUE(cfg$extra_steps$trimming_cv_bias), "\n")
  cat("  - outlier_readdition :", isTRUE(cfg$extra_steps$outlier_readdition), "\n")
  cat("  - competitors        :", isTRUE(cfg$extra_steps$competitors), "\n")
}
