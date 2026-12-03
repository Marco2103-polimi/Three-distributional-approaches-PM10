to_km_coords <- function(sf_obj, crs_epsg = 32632L) {
  x_utm <- if (!identical(sf::st_crs(sf_obj)$epsg, as.integer(crs_epsg))) {
    sf::st_transform(sf_obj, crs_epsg)
  } else {
    sf_obj
  }
  sf::st_geometry(x_utm) <- sf::st_geometry(x_utm) / 1000
  sf::st_crs(x_utm) <- sf::NA_crs_
  x_utm
}

prepare_ubk_data <- function(cfg) {
  up <- cfg$ubk_params
  d1_meta <- readRDS(file.path(cfg$paths$d1_trimmed, "D1_metadata.rds"))
  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  df_nodes_areas <- readRDS(file.path(cfg$paths$geometries, "df_nodesEval_areas_com.rds"))

  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1
  alt_eval  <- read.csv(file.path(cfg$paths$covariates, "altitude_northitaly_eval.csv"))$x
  X_eval <- build_covariate_matrix(dens_eval, alt_eval)

  unique_ids <- as.character(unique(df_nodes_areas$id_area))
  counts_area <- as.vector(table(df_nodes_areas$id_area)[unique_ids])
  cov_muni <- rowsum(X_eval, group = df_nodes_areas$id_area, reorder = FALSE)
  cov_muni <- cov_muni[unique_ids, , drop = FALSE] / counts_area

  sh_ids <- as.character(sh_area_north_geocoord$id_area)
  idx_muni <- match(sh_ids, unique_ids)
  if (anyNA(idx_muni)) {
    stop("Missing municipal covariate averages for ", sum(is.na(idx_muni)), " municipalities.")
  }

  comuni_sf <- sh_area_north_geocoord
  comuni_sf$densPOP21_trans <- unname(cov_muni[idx_muni, 1L])
  comuni_sf$altitude_trans <- unname(cov_muni[idx_muni, 2L])
  if (anyNA(comuni_sf$densPOP21_trans) || anyNA(comuni_sf$altitude_trans)) {
    stop("NA covariates found at municipal level in prepare_ubk_data().")
  }

  vec_locs_id_comuni <- map_stations_to_municipalities(
    locs = d1_meta$locs,
    sh_area = sh_area_north_geocoord,
    lon_scale = cfg$lon_scale
  )

  df_centraline <- d1_meta$df_centraline
  df_obs_d1 <- d1_meta$df_observations_D1
  station_codes <- as.character(df_centraline$air_quality_station_nat_code)
  vals_by_station <- split(df_obs_d1$values_numeric, as.character(df_obs_d1$air_quality_station_nat_code))

  emp_prob <- vapply(station_codes, function(sc) {
    mean(vals_by_station[[sc]] > cfg$exceedance_threshold)
  }, numeric(1))

  emp_prob_shifted <- pmin(pmax(emp_prob + up$logit_eps, 1e-12), 1 - 1e-12)
  emp_qlogis <- stats::qlogis(emp_prob_shifted)

  idx_st_muni <- match(as.character(vec_locs_id_comuni), sh_ids)
  stations_sf <- df_centraline
  stations_sf$nat_code <- station_codes
  stations_sf$id_area <- as.numeric(vec_locs_id_comuni)
  stations_sf$empirical_prob <- unname(emp_prob)
  stations_sf$empirical_prob_qlogis <- unname(emp_qlogis)
  stations_sf$densPOP21_trans <- comuni_sf$densPOP21_trans[idx_st_muni]
  stations_sf$altitude_trans <- comuni_sf$altitude_trans[idx_st_muni]

  stations_km <- to_km_coords(stations_sf, crs_epsg = up$crs_epsg)
  comuni_km <- to_km_coords(comuni_sf, crs_epsg = up$crs_epsg)

  list(
    stations_km = stations_km,
    comuni_km = comuni_km,
    vec_locs_id_comuni = vec_locs_id_comuni
  )
}

fit_ubk_variogram <- function(stations_km, vgm_model = "Gau", up = NULL) {
  suppressPackageStartupMessages(requireNamespace("gstat", quietly = TRUE))
  vt <- gstat::variogram(
    empirical_prob_qlogis ~ altitude_trans + densPOP21_trans,
    data = stations_km,
    cressie = isTRUE(up$cressie)
  )
  vt_fit <- gstat::fit.variogram(
    vt,
    gstat::vgm(
      psill  = up$vgm_psill,
      model  = vgm_model,
      range  = up$vgm_range,
      nugget = up$vgm_nugget
    )
  )
  list(
    vt        = vt,
    vt_fit    = vt_fit,
    vgm_model = vgm_model,
    singular  = isTRUE(attr(vt_fit, "singular")),
    sserr     = attr(vt_fit, "SSErr")
  )
}

plot_ubk_variogram <- function(vgm_obj, out_path) {
  suppressPackageStartupMessages(requireNamespace("gstat", quietly = TRUE))
  ensure_dir(dirname(out_path))

  vt_emp <- vgm_obj$vt
  emp_df <- data.frame(
    dist = vt_emp$dist,
    semivar = vt_emp[[3L]],
    np = vt_emp$np,
    stringsAsFactors = FALSE
  )

  max_d <- max(emp_df$dist, na.rm = TRUE)
  vl <- gstat::variogramLine(vgm_obj$vt_fit, maxdist = max_d, n = 200L)
  line_df <- data.frame(
    dist = vl$dist,
    semivar = vl[[2L]],
    stringsAsFactors = FALSE
  )

  sub_str <- sprintf(
    "Model: %s | SSErr=%.3f | nugget=%.3f | psill=%.3f | range=%.1f km",
    vgm_obj$vgm_model,
    vgm_obj$sserr,
    vgm_obj$vt_fit$psill[1L],
    vgm_obj$vt_fit$psill[2L],
    vgm_obj$vt_fit$range[2L]
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data = emp_df,
      ggplot2::aes(x = dist, y = semivar),
      size = 2.4,
      color = "grey25"
    ) +
    ggplot2::geom_line(
      data = line_df,
      ggplot2::aes(x = dist, y = semivar),
      color = "#1b9e77",
      linewidth = 1.15
    ) +
    ggplot2::labs(
      title = "UBK (logit): Empirical Cressie variogram and Gaussian fit",
      subtitle = sub_str,
      x = "Distance [km]",
      y = "Semivariance"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 13, face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10)
    )

  ggplot2::ggsave(filename = out_path, plot = p, device = "pdf", width = 9, height = 6)
  invisible(p)
}

predict_ubk_gstat <- function(included_sf,
                              excluded_sf,
                              vt_fit,
                              seed = 1L,
                              jitter_factor = 0.01) {
  suppressPackageStartupMessages(requireNamespace("gstat", quietly = TRUE))
  set.seed(seed)
  ukrig_wls <- gstat::gstat(
    g = NULL,
    id = "ABC",
    formula = empirical_prob_qlogis ~ altitude_trans + densPOP21_trans,
    data = sf::st_jitter(included_sf, factor = jitter_factor),
    model = vt_fit,
    set = list(gls = 1)
  )
  pred_sf <- suppressWarnings(stats::predict(ukrig_wls, newdata = excluded_sf))
  pred_logit <- as.numeric(pred_sf$ABC.pred)
  pred_prob <- stats::plogis(pred_logit)

  data.frame(
    id_area    = as.numeric(excluded_sf$id_area),
    pred_logit = pred_logit,
    pred_var   = as.numeric(pred_sf$ABC.var),
    prob       = pred_prob,
    stringsAsFactors = FALSE
  )
}
