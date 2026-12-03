run_ubk_cv <- function(cfg, cv_dir = cfg$paths$outputs_cv_s30, ubk_fit_res = NULL) {
  up <- cfg$ubk_params
  n_fold <- cfg$cv_params$n_fold
  folds_path <- file.path(cv_dir, "folds_spatial.rds")
  if (!file.exists(folds_path)) {
    stop("Spatial CV folds not found: ", folds_path, ". Run generate_spatial_cv_splits(cfg) first.")
  }

  folds <- readRDS(folds_path)
  if (is.null(ubk_fit_res)) {
    ubk_data <- prepare_ubk_data(cfg)
    p_vgm <- file.path(cfg$paths$outputs_extra_ubk, "ubk_variogram_fit.rds")
    vgm_res <- if (file.exists(p_vgm)) readRDS(p_vgm) else fit_ubk_variogram(ubk_data$stations_km, vgm_model = up$vgm_model, up = up)
  } else {
    ubk_data <- ubk_fit_res$ubk_data
    vgm_res <- ubk_fit_res$vgm_fit
  }

  stations_km <- ubk_data$stations_km
  comuni_km <- ubk_data$comuni_km
  n_workers <- min(as.integer(cfg$cv_workers), n_fold)
  ubk_cv_dir <- file.path(cfg$paths$outputs_extra_ubk, "cv")
  ensure_dir(ubk_cv_dir)

  proj_root <- cfg$project_root
  cl <- parallel::makePSOCKcluster(n_workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(root_dir) {
    suppressPackageStartupMessages({
      library(sf)
      library(gstat)
    })
    source(file.path(root_dir, "R/utils/io_helpers.R"))
    source(file.path(root_dir, "R/extra/competitors/ubk/ubk_core.R"))
    TRUE
  }, proj_root)

  t0 <- proc.time()[[3L]]
  cat(sprintf("=== Extra [UBK %s]: Parallel %d-fold Spatial CV on %d workers ===\n",
              up$vgm_model, n_fold, n_workers))

  fold_res <- parallel::parLapplyLB(
    cl,
    seq_len(n_fold),
    function(ind, folds_list, st_km, com_km, vt_fit_arg, out_cv_root, up_arg) {
      fold_dir <- file.path(out_cv_root, paste0("fold", ind))
      ensure_dir(fold_dir)

      test_ids <- as.numeric(folds_list[[ind]])
      excluded <- com_km[as.numeric(com_km$id_area) %in% test_ids, , drop = FALSE]
      included <- st_km[!(as.numeric(st_km$id_area) %in% test_ids), , drop = FALSE]

      pred_df <- predict_ubk_gstat(
        included_sf = included,
        excluded_sf = excluded,
        vt_fit = vt_fit_arg,
        seed = up_arg$seed,
        jitter_factor = up_arg$jitter_factor
      )
      out_file <- file.path(fold_dir, "ubk_prob_pred.rds")
      saveRDS(pred_df, file = out_file)
      list(fold = ind, n_test_muni = nrow(pred_df), na_count = sum(is.na(pred_df$prob)))
    },
    folds_list = folds,
    st_km = stations_km,
    com_km = comuni_km,
    vt_fit_arg = vgm_res$vt_fit,
    out_cv_root = ubk_cv_dir,
    up_arg = up
  )

  missing <- vapply(seq_len(n_fold), function(ind) {
    !file.exists(file.path(ubk_cv_dir, paste0("fold", ind), "ubk_prob_pred.rds"))
  }, logical(1))
  if (any(missing)) {
    stop("UBK CV failed for fold(s): ", paste(which(missing), collapse = ", "))
  }

  na_tot <- sum(vapply(fold_res, function(x) x$na_count, integer(1)))
  if (na_tot > 0L) {
    stop("UBK CV produced ", na_tot, " NA prediction(s).")
  }

  elapsed <- proc.time()[[3L]] - t0
  cat(sprintf("[UBK %s] Completed %d-fold Spatial CV on %d workers in %.1fs.\n",
              up$vgm_model, n_fold, n_workers, elapsed))
  invisible(fold_res)
}
