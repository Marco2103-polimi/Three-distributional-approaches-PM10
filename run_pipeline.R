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

source(file.path(project_root, "R/models/mqsr/run_mqsr_fit.R"))
source(file.path(project_root, "R/models/mqsr/plot_mqsr_gcv.R"))
source(file.path(project_root, "R/models/mqsr/evaluate_mqsr_results.R"))
source(file.path(project_root, "R/models/mqsr/run_mqsr_cv.R"))
source(file.path(project_root, "R/models/mqsr/evaluate_mqsr_cv.R"))
source(file.path(project_root, "R/models/mqsr/run_mqsr_boot.R"))
source(file.path(project_root, "R/models/mqsr/evaluate_mqsr_boot.R"))
source(file.path(project_root, "R/models/cfrk/cfrk_core.R"))
source(file.path(project_root, "R/models/cfrk/run_cfrk_fit.R"))
source(file.path(project_root, "R/models/cfrk/evaluate_cfrk_results.R"))
source(file.path(project_root, "R/models/cfrk/run_cfrk_cv.R"))
source(file.path(project_root, "R/models/cfrk/evaluate_cfrk_cv.R"))
source(file.path(project_root, "R/models/cfrk/run_cfrk_boot.R"))
source(file.path(project_root, "R/models/bsa_frk/bsa_frk_core.R"))
source(file.path(project_root, "R/models/bsa_frk/run_bsa_frk_fit.R"))
source(file.path(project_root, "R/models/bsa_frk/evaluate_bsa_frk_results.R"))
source(file.path(project_root, "R/models/bsa_frk/run_bsa_frk_cv.R"))
source(file.path(project_root, "R/models/bsa_frk/evaluate_bsa_frk_cv.R"))
source(file.path(project_root, "R/models/bsa_frk/run_bsa_frk_boot.R"))
source(file.path(project_root, "R/steps/01_prepare_D0.R"))
source(file.path(project_root, "R/steps/02_trimming_to_D1.R"))
source(file.path(project_root, "R/steps/03_fit_models.R"))
source(file.path(project_root, "R/steps/04_results_evaluation.R"))
source(file.path(project_root, "R/steps/05_cv_analysis.R"))
source(file.path(project_root, "R/steps/06_bootstrap_uq.R"))

if (isTRUE(cfg$run_steps$prepare_D0))         run_step01_prepare_D0(cfg)
if (isTRUE(cfg$run_steps$trimming_to_D1))     run_step02_trimming_to_D1(cfg)
if (isTRUE(cfg$run_steps$fit_mqsr) || isTRUE(cfg$run_steps$fit_cfrk) || isTRUE(cfg$run_steps$fit_bsa_frk)) {
  run_step03_fit_models(cfg)
}
if (isTRUE(cfg$run_steps$results_evaluation)) run_step04_results_evaluation(cfg)
if (isTRUE(cfg$run_steps$cv_analysis))        run_step05_cv_analysis(cfg)
if (isTRUE(cfg$run_steps$bootstrap_setup) || isTRUE(cfg$run_steps$bootstrap_fit)) {
  run_step06_bootstrap_uq(cfg)
}

rplots_stray <- file.path(cfg$project_root, "Rplots.pdf")
if (file.exists(rplots_stray)) unlink(rplots_stray)
