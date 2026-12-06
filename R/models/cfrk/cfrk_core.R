cfrk_get_grid <- function(domain_sf, grid_xnum = 80L, grid_ynum = 80L, crs_epsg = 32632L) {
  limits <- as.numeric(sf::st_bbox(domain_sf))
  xmin <- limits[1L]
  ymin <- limits[2L]
  xmax <- limits[3L]
  ymax <- limits[4L]

  xstep <- (xmax - xmin) / grid_xnum
  ystep <- (ymax - ymin) / grid_ynum

  xlarge <- sp::GridTopology(
    cellcentre.offset = c(xmin - xstep, ymin - ystep),
    cellsize = c(xstep, ystep),
    cells.dim = c(grid_xnum + 2L, grid_ynum + 2L)
  )
  grid_sp <- sp::SpatialGrid(
    grid = xlarge,
    proj4string = sp::CRS(paste0("EPSG:", crs_epsg))
  )
  sp::coordnames(grid_sp) <- c("x", "y")

  grid_df <- as.data.frame(grid_sp)
  grid_pts_sf <- sf::st_as_sf(grid_df, coords = c("x", "y"), crs = crs_epsg)
  inside <- unlist(sf::st_contains(domain_sf, grid_pts_sf), use.names = FALSE)

  sp::SpatialPoints(
    coords = grid_df[inside, c("x", "y"), drop = FALSE],
    proj4string = sp::CRS(paste0("EPSG:", crs_epsg))
  )
}

cfrk_get_grid_baus <- function(domain_grid, cellsize = 1600, seed = 1L) {
  set.seed(seed)
  grid_baus <- FRK::auto_BAUs(
    manifold = FRK::plane(),
    cellsize = c(cellsize, cellsize),
    type = "grid",
    data = domain_grid,
    convex = -0.05,
    nonconvex_hull = FALSE
  )
  grid_baus$fs <- 1
  grid_baus
}

cfrk_subset_intersecting_grid <- function(grid_baus, comuni_sf) {
  pixels_sf <- sf::st_as_sf(methods::as(grid_baus, "SpatialPointsDataFrame"))
  polygons_sf <- sf::st_make_valid(comuni_sf)
  hits <- sf::st_intersects(pixels_sf, polygons_sf, sparse = TRUE)
  grid_baus[lengths(hits) > 0L, ]
}

cfrk_get_basis <- function(domain_grid, basis_type = "Gaussian", basis_nres = 3L, seed = 1L) {
  set.seed(seed)
  FRK::auto_basis(
    manifold = FRK::plane(),
    data = domain_grid,
    nres = basis_nres,
    type = basis_type,
    regular = 0
  )
}

cfrk_interp_pop_on_baus <- function(grid_baus1, eval_points_raw, dens_eval, crs_epsg = 32632L) {
  pts_df <- data.frame(
    lon = eval_points_raw[, 1L],
    lat = eval_points_raw[, 2L],
    density = as.numeric(dens_eval)
  )
  pts_sf <- sf::st_transform(
    sf::st_as_sf(pts_df, coords = c("lon", "lat"), crs = 4326),
    crs_epsg
  )
  coords_src <- sf::st_coordinates(pts_sf)
  bau_coords <- sp::coordinates(grid_baus1)

  interp_res <- akima::interp(
    x = coords_src[, 1L],
    y = coords_src[, 2L],
    z = pts_sf$density,
    linear = TRUE,
    extrap = FALSE,
    duplicate = "mean"
  )
  cov_pop <- fields::interp.surface(interp_res, bau_coords)

  idx_na <- which(is.na(cov_pop))
  if (length(idx_na) > 0L) {
    na_sf <- sf::st_as_sf(
      data.frame(x = bau_coords[idx_na, 1L], y = bau_coords[idx_na, 2L]),
      coords = c("x", "y"),
      crs = crs_epsg
    )
    nearest_idx <- sf::st_nearest_feature(na_sf, pts_sf)
    cov_pop[idx_na] <- pts_sf$density[nearest_idx]
  }

  if (exists("transform_density", mode = "function")) {
    transform_density(pmax(cov_pop, 0))
  } else {
    sqrt(pmax(cov_pop, 0)) / 100
  }
}

cfrk_interp_elev_on_baus <- function(grid_baus1, eudem_tif_path, crs_epsg = 32632L) {
  if (!file.exists(eudem_tif_path)) {
    stop("Required EU-DEM raster for building CFRK BAUs not found: ", eudem_tif_path)
  }

  r_orig <- terra::rast(eudem_tif_path)
  r_res <- terra::aggregate(r_orig, fact = 4, fun = mean)
  r_trans <- terra::app(r_res, fun = function(x) suppressWarnings(log10(1 + (10 + x) / 300)))

  bau_coords <- sp::coordinates(grid_baus1)
  grid_sf <- sf::st_as_sf(
    data.frame(x = bau_coords[, 1L], y = bau_coords[, 2L]),
    coords = c("x", "y"),
    crs = crs_epsg
  )
  grid_r_vect <- terra::project(terra::vect(grid_sf), terra::crs(r_trans))
  cov_elev <- terra::extract(r_trans, grid_r_vect)[, 2L]

  spdf_elev <- sp::SpatialPixelsDataFrame(
    points = sp::SpatialPoints(bau_coords, proj4string = sp::CRS(paste0("EPSG:", crs_epsg))),
    data = data.frame(value = cov_elev)
  )
  r_elev <- terra::rast(spdf_elev["value"])
  r_filled <- terra::focal(r_elev, w = matrix(1, 5L, 5L), fun = mean, na.policy = "only", fillvalue = NA)
  as.numeric(terra::extract(r_filled, bau_coords)[, 1L])
}

prepare_cfrk_baus_and_basis <- function(cfg, force_rebuild = NULL) {
  baus_rds <- cfg$paths$cfrk_baus_rds
  rebuilt_paths <- getOption("grins.cfrk_baus_rebuilt", character(0))
  if (is.null(force_rebuild)) {
    force_rebuild <- !isTRUE(cfg$use_cache) && !(baus_rds %in% rebuilt_paths)
  }

  if (!isTRUE(force_rebuild) && file.exists(baus_rds)) {
    return(readRDS(baus_rds))
  }

  if (!file.exists(cfg$paths$cfrk_eudem_tif)) {
    if (file.exists(baus_rds)) {
      message(sprintf(
        "[CFRK] EU-DEM raster not found at %s; loading pre-built BAUs from %s.",
        cfg$paths$cfrk_eudem_tif, baus_rds
      ))
      return(readRDS(baus_rds))
    }
    stop("Required EU-DEM raster for building CFRK BAUs not found: ", cfg$paths$cfrk_eudem_tif)
  }

  cp <- cfg$cfrk_params
  cat("[CFRK] Building 1600 m BAU grid, covariates, and 3-resolution Gaussian basis...\n")

  load(file.path(cfg$paths$geometries, "sh_area_north_geocoord.RData"))
  comuni_utm <- sf::st_transform(sh_area_north_geocoord, cp$crs_epsg)
  domain <- sf::st_sf(geometry = sf::st_union(comuni_utm))

  domain_grid <- cfrk_get_grid(
    domain_sf = domain,
    grid_xnum = cp$grid_xnum,
    grid_ynum = cp$grid_ynum,
    crs_epsg = cp$crs_epsg
  )
  grid_baus0 <- cfrk_get_grid_baus(domain_grid, cellsize = cp$baus_cellsize, seed = cp$seed)
  grid_baus1 <- cfrk_subset_intersecting_grid(grid_baus0, comuni_utm)

  eval_points_raw <- readRDS(file.path(cfg$paths$geometries, "EvalPoints_grid.rds"))
  dens_eval <- read.csv(file.path(cfg$paths$covariates, "density_northitaly_eval.csv"))$V1

  cov_pop <- cfrk_interp_pop_on_baus(grid_baus1, eval_points_raw, dens_eval, crs_epsg = cp$crs_epsg)
  cov_elev <- cfrk_interp_elev_on_baus(grid_baus1, cfg$paths$cfrk_eudem_tif, crs_epsg = cp$crs_epsg)

  discard_tiles <- is.na(cov_pop) | is.na(cov_elev)
  grid_baus <- grid_baus1[!discard_tiles, ]
  grid_baus$Popolazione.P1 <- cov_pop[!discard_tiles]
  grid_baus$Elevazione <- cov_elev[!discard_tiles]

  basis <- cfrk_get_basis(
    domain_grid = domain_grid,
    basis_type = cp$basis_type,
    basis_nres = cp$basis_nres,
    seed = cp$seed
  )

  baus_obj <- list(
    GridBAUs = grid_baus,
    basis = basis,
    domain = domain,
    crs_epsg = cp$crs_epsg
  )
  ensure_dir(dirname(baus_rds))
  saveRDS(baus_obj, file = baus_rds, compress = "xz")
  options(grins.cfrk_baus_rebuilt = unique(c(rebuilt_paths, baus_rds)))
  cat(sprintf(
    "[CFRK] Saved BAUs (%d cells) and basis (%d functions) to %s\n",
    nrow(sp::coordinates(grid_baus)), attributes(basis)$n, baus_rds
  ))
  baus_obj
}

build_cfrk_station_compositions <- function(df_obs,
                                            df_centraline,
                                            threshold = 50,
                                            zero_eps = 0.01,
                                            crs_epsg = 32632L) {
  station_codes <- as.character(df_centraline$air_quality_station_nat_code)
  obs_codes <- as.character(df_obs$air_quality_station_nat_code)

  keep_idx <- which(station_codes %in% unique(obs_codes))
  if (length(keep_idx) == 0L) {
    stop("No matching station observations found for CFRK compositional construction.")
  }

  st_sub <- df_centraline[keep_idx, , drop = FALSE]
  st_codes <- station_codes[keep_idx]

  vals_by_station <- split(df_obs$values_numeric, obs_codes)
  r2 <- vapply(st_codes, function(sc) mean(vals_by_station[[sc]] > threshold), numeric(1))
  r1 <- 1 - r2

  idx_zero_r2 <- which(r1 == 1)
  if (length(idx_zero_r2) > 0L) {
    r1[idx_zero_r2] <- 1 - zero_eps
    r2[idx_zero_r2] <- zero_eps
  }
  idx_zero_r1 <- which(r2 == 1)
  if (length(idx_zero_r1) > 0L) {
    r1[idx_zero_r1] <- zero_eps
    r2[idx_zero_r1] <- 1 - zero_eps
  }

  y1 <- as.numeric(compositions::ilr(cbind(r1, r2)))

  st_utm <- if (!identical(sf::st_crs(st_sub)$epsg, as.integer(crs_epsg))) {
    sf::st_transform(st_sub, crs_epsg)
  } else {
    st_sub
  }
  coords <- sf::st_coordinates(st_utm)[, 1:2, drop = FALSE]

  df_data <- data.frame(
    Y1 = y1,
    R1 = unname(r1),
    R2 = unname(r2),
    stationid = st_codes,
    stringsAsFactors = FALSE
  )

  spdf <- sp::SpatialPointsDataFrame(
    coords = coords,
    data = df_data,
    proj4string = sp::CRS(paste0("EPSG:", crs_epsg)),
    match.ID = FALSE
  )
  sp::coordnames(spdf) <- c("x", "y")
  spdf
}

fit_predict_cfrk_single <- function(data_spdf,
                                    GridBAUs,
                                    basis,
                                    comuni_utm,
                                    n_em = 200L,
                                    tol = 0.01,
                                    obs_fs = TRUE,
                                    k_type = "block-exponential",
                                    crs_epsg = 32632L,
                                    print_lik = FALSE) {
  s_model <- FRK::SRE(
    f = stats::as.formula("Y1 ~ Popolazione.P1 + Elevazione"),
    data = list(data_spdf),
    BAUs = GridBAUs,
    basis = basis,
    est_error = TRUE,
    average_in_BAU = FALSE,
    K_type = k_type
  )

  s_fit <- FRK::SRE.fit(
    s_model,
    n_EM = n_em,
    tol = tol,
    print_lik = print_lik
  )

  baus_pred <- FRK::predict(s_fit, obs_fs = obs_fs)
  pred_df <- methods::as(baus_pred, "data.frame")

  pred_spdf <- sp::SpatialPixelsDataFrame(
    points = as.matrix(pred_df[, c("x", "y")]),
    data = pred_df[, c("mu", "sd"), drop = FALSE],
    proj4string = sp::CRS(paste0("EPSG:", crs_epsg))
  )
  r_pred <- terra::rast(pred_spdf)

  ext_df <- exactextractr::exact_extract(r_pred, comuni_utm, fun = "mean", progress = FALSE)
  y1_muni <- as.numeric(ext_df$mean.mu)
  sd_muni <- as.numeric(ext_df$mean.sd)

  if (anyNA(y1_muni)) {
    stop("CFRK municipal aggregation produced ", sum(is.na(y1_muni)), " NA value(s).")
  }

  comp_muni <- compositions::ilrInv(matrix(y1_muni, ncol = 1L))
  r1_pred <- as.numeric(comp_muni[, 1L])
  r2_pred <- as.numeric(comp_muni[, 2L])

  df_exc_prob <- data.frame(
    id_area = as.numeric(comuni_utm$id_area),
    z = r2_pred,
    R1_pred = r1_pred,
    y1_mean = y1_muni,
    y1_sd = sd_muni,
    stringsAsFactors = FALSE
  )

  list(
    df_exc_prob = df_exc_prob,
    baus_pred_df = pred_df[, c("x", "y", "mu", "sd")],
    k_type = s_fit@K_type,
    n_basis = attributes(basis)$n,
    n_baus = nrow(pred_df),
    beta_hat = as.numeric(s_fit@alphahat)
  )
}
