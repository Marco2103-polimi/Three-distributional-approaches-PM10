get_project_config <- function(project_root = NULL) {
  if (is.null(project_root)) {
    project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  } else {
    project_root <- normalizePath(project_root, winslash = "/", mustWork = TRUE)
  }

  list(
    project_root = project_root,
    paths = list(
      d0_raw         = file.path(project_root, "data/D0_raw"),
      covariates     = file.path(project_root, "data/covariates"),
      geometries     = file.path(project_root, "data/geometries"),
      mesh_dir       = file.path(project_root, "data/geometries/mesh_canotto_inla"),
      d1_trimmed     = file.path(project_root, "data/D1_trimmed"),
      cpp_dir        = file.path(project_root, "cpp"),
      outputs_trim   = file.path(project_root, "outputs/trimming"),
      trim_inputs    = file.path(project_root, "outputs/trimming/inputs"),
      outputs_mqsr       = file.path(project_root, "outputs/mqsr"),
      outputs_cfrk       = file.path(project_root, "outputs/cfrk"),
      outputs_bsa_frk    = file.path(project_root, "outputs/bsa_frk"),
      cfrk_baus_rds      = file.path(project_root, "data/covariates/cfrk_grid_baus_1600m.rds"),
      cfrk_eudem_tif     = file.path(dirname(project_root), "CFRK_sources/data-nord/eudem_cut_nord.tif"),
      paper_figures      = file.path(project_root, "outputs/paper_figures"),
      paper_figures_main = file.path(project_root, "outputs/paper_figures/main"),
      paper_figures_supp = file.path(project_root, "outputs/paper_figures/supplementary"),
      paper_figures_extra = file.path(project_root, "outputs/paper_figures/extra"),
      outputs_cv         = file.path(project_root, "outputs/cv"),
      outputs_cv_s30     = file.path(project_root, "outputs/cv/s-30-CV"),
      outputs_boot       = file.path(project_root, "outputs/bootstrap"),
      outputs_boot_mb    = file.path(project_root, "outputs/bootstrap/mb-boot"),
      outputs_extra      = file.path(project_root, "outputs/extra"),
      outputs_extra_sens = file.path(project_root, "outputs/extra/sensitivity"),
      outputs_extra_cfrk_basis = file.path(project_root, "outputs/extra/sensitivity/cfrk_basis_sens"),
      outputs_extra_comp      = file.path(project_root, "outputs/extra/competitors"),
      outputs_extra_ubk       = file.path(project_root, "outputs/extra/competitors/ubk"),
      outputs_extra_frechet   = file.path(project_root, "outputs/extra/competitors/frechet"),
      outputs_extra_loc_frechet = file.path(project_root, "outputs/extra/competitors/loc_frechet"),
      outputs_extra_empirical = file.path(project_root, "outputs/extra/competitors/empirical"),
      logs                    = file.path(project_root, "log")
    ),
    cpp_mode = "auto",
    use_cache = FALSE,
    run_steps = list(
      prepare_D0         = TRUE,
      trimming_to_D1     = TRUE,
      fit_mqsr           = TRUE,
      fit_cfrk           = TRUE,
      fit_bsa_frk        = TRUE,
      results_evaluation = TRUE,
      cv_analysis        = TRUE,
      bootstrap_setup    = TRUE,
      bootstrap_fit      = TRUE
    ),
    lon_scale = 5 / 7,
    y_scale = 10,
    trim_alphas = c(0.01, 0.99),
    mqsr_alphas = seq(0.01, 0.99, by = 0.02),
    mqsr_gcv = list(
      log10_lambda_grid = seq(-8.0, -3.0, by = 0.25),
      eps_power = -1.0
    ),
    exceedance_threshold = 50,
    exceedance_days_limit = 35,
    supp_exceedance_threshold = 45,
    supp_exceedance_days_limit = 18,
    target_quantile = 0.95,
    who_target_quantile = 0.99,
    density_params = list(
      num_basis = 30L,
      scale_sd_denom = 8,
      lambda_reg = 5.0,
      n_points_support = 500L,
      n_points_pred_support = 500L,
      normalize_pdf = TRUE
    ),
    showcase_municipalities = list(
      Imperia     = list(id = "8031",  coords = c(8.039517, 43.889686), color = "#339933"),
      Parma       = list(id = "34027", coords = c(10.32700, 44.79400),  color = "#ebdb34"),
      Montichiari = list(id = "17113", coords = c(10.39799, 45.41317),  color = "darkred")
    ),
    cv_workers = 15L,
    cv_params = list(
      n_fold = 30L,
      grid_n = c(10L, 10L),
      seed = 123L,
      num_basis = 30L,
      scale_sd_denom = 8,
      lambda_reg = 5.0,
      n_points_support = 500L,
      n_points_pred_support = 500L,
      normalize_pdf = TRUE
    ),
    cv_showcase_municipalities = c("Milano", "Sondrio"),
    boot_params = list(
      B = 100L,
      block_L = 0.05,
      seed = 123L
    ),
    extra_steps = list(
      outlier_readdition    = FALSE,
      competitors           = FALSE,
      cv_empirical_coverage = FALSE,
      cfrk_basis_sens       = FALSE
    ),
    extra_params = list(
      alpha_sig = 0.05
    ),
    cfrk_params = list(
      baus_cellsize = 1600,
      grid_xnum     = 80L,
      grid_ynum     = 80L,
      basis_type    = "Gaussian",
      basis_nres    = 3L,
      n_em          = 200L,
      tol           = 0.01,
      obs_fs        = TRUE,
      k_type        = "block-exponential",
      zero_eps      = 0.01,
      seed          = 1L,
      crs_epsg      = 32632L
    ),
    ubk_params = list(
      vgm_model     = "Gau",
      vgm_psill     = 1,
      vgm_range     = 80,
      vgm_nugget    = 1,
      cressie       = TRUE,
      logit_eps     = 1e-5,
      jitter_factor = 0.01,
      seed          = 1L,
      crs_epsg      = 32632L
    ),
    empirical_params = list(
      K = 1L
    ),
    loc_frechet_params = list(
      bw_reg = c(0.5, 0.5),
      kernel_reg = "gauss"
    ),
    bsa_frk_params = list(
      hist_breaks             = seq(-0.035, 1.015, by = 0.05),
      spline_xcp              = seq(0, 1, by = 0.05),
      spline_k                = 3L,
      spline_l                = 2L,
      spline_alpha            = 10 ^ 6,
      spline_alpha_grid       = 10 ^ seq(3.5, 7, by = 0.1),
      spline_do_cv_error_plot = FALSE,
      # FALSE by default since robCompositions::smoothSplinesVal may exhibit some numerical issues
      spline_knots            = 7L,
      spline_num_points       = 5555L,
      spline_prior            = "perks",
      clr_nbasis              = 20L,
      clr_norder              = 4L,
      clr_lambda              = 1e-10,
      nharm                   = 4L,
      basis_regular           = 1L,
      basis_type              = "Gaussian",
      basis_nres              = 2L,
      k_type                  = "block-exponential",
      seed                    = 1L,
      crs_epsg                = 32632L
    )
  )
}
