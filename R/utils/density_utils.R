prob_sforamento_at_point <- function(threshold, quantiles_at_point, alphas) {
  if (is.na(min(quantiles_at_point))) {
    return(NA_real_)
  }
  if (length(alphas) != length(quantiles_at_point)) {
    stop("quantiles_at_point length (", length(quantiles_at_point),
         ") does not match alphas length (", length(alphas), ").")
  }

  idx_below <- which(quantiles_at_point < threshold)
  if (length(idx_below) == 0L) {
    return(1)
  }
  1 - alphas[idx_below[length(idx_below)]]
}

build_gaussian_basis <- function(support_min, support_max, num_basis = 10L, scale_sd_denom = 8) {
  span <- support_max - support_min
  half_n <- num_basis / 2
  mean_basis <- c(
    seq(support_min, support_min + 0.30 * span, length.out = half_n),
    seq(support_min + 0.35 * span, support_min + 0.95 * span, length.out = half_n)
  )
  sd_basis <- c(
    rep(span / (scale_sd_denom + 1), half_n),
    rep(span / scale_sd_denom, half_n)
  )
  list(mean_basis = mean_basis, sd_basis = sd_basis)
}

build_adaptive_gaussian_basis <- function(quantiles_p, num_basis = 50L, scale_sd_denom = 12) {
  start_support <- min(quantiles_p)
  end_support <- max(quantiles_p)
  span <- end_support - start_support
  half_n <- num_basis / 2
  mean_basis <- c(
    seq(start_support, start_support + 0.30 * span, length.out = half_n),
    seq(start_support + 0.35 * span, start_support + 0.95 * span, length.out = half_n)
  )
  local_spacing <- diff(c(start_support, quantiles_p, end_support))
  sd_basis <- vapply(seq_len(num_basis), function(k) {
    nearest_idx <- which.min(abs(quantiles_p - mean_basis[k]))
    max(local_spacing[nearest_idx] * 2, span / scale_sd_denom)
  }, numeric(1))
  list(mean_basis = mean_basis, sd_basis = sd_basis)
}

reconstruct_density_qp <- function(quantiles_p,
                                   alphas,
                                   mean_basis,
                                   sd_basis,
                                   start_prediction_support,
                                   end_prediction_support,
                                   n_points_support = 500L,
                                   n_points_pred_support = 500L,
                                   lambda_reg = 0.1,
                                   normalize_pdf = FALSE) {
  start_support <- min(quantiles_p)
  end_support <- max(quantiles_p)
  seq_x <- seq(start_support, end_support, length.out = n_points_support)
  seq_x_pred <- seq(start_prediction_support, end_prediction_support, length.out = n_points_pred_support)

  dim_basis <- length(mean_basis)
  B_quants <- vapply(seq_len(dim_basis), function(k) {
    pnorm(quantiles_p, mean = mean_basis[k], sd = sd_basis[k])
  }, numeric(length(quantiles_p)))

  B_quants_deriv <- vapply(seq_len(dim_basis), function(k) {
    dnorm(quantiles_p, mean = mean_basis[k], sd = sd_basis[k])
  }, numeric(length(quantiles_p)))

  B_seq_x <- vapply(seq_len(dim_basis), function(k) {
    pnorm(seq_x, mean = mean_basis[k], sd = sd_basis[k])
  }, numeric(n_points_support))

  B_seq_x_deriv <- vapply(seq_len(dim_basis), function(k) {
    dnorm(seq_x, mean = mean_basis[k], sd = sd_basis[k])
  }, numeric(n_points_support))

  B_seq_x_pred <- vapply(seq_len(dim_basis), function(k) {
    pnorm(seq_x_pred, mean = mean_basis[k], sd = sd_basis[k])
  }, numeric(n_points_pred_support))

  B_seq_x_pred_deriv <- vapply(seq_len(dim_basis), function(k) {
    dnorm(seq_x_pred, mean = mean_basis[k], sd = sd_basis[k])
  }, numeric(n_points_pred_support))

  if (is.null(lambda_reg)) {
    Dmat <- crossprod(B_quants)
  } else {
    D_smooth <- diff(diag(dim_basis), differences = 2)
    Dmat <- crossprod(B_quants) + lambda_reg * crossprod(D_smooth)
  }
  dvec <- as.vector(crossprod(B_quants, alphas))

  Amat <- t(rbind(rep(1, dim_basis), diag(dim_basis)))
  bvec <- c(1, rep(0, dim_basis))

  opt_result <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec, Amat = Amat, bvec = bvec, meq = 1)
  thetas <- opt_result$solution

  cdf <- as.vector(B_quants %*% thetas)
  dens <- as.vector(B_quants_deriv %*% thetas)
  cdf_seq_x <- as.vector(B_seq_x %*% thetas)
  dens_seq_x <- as.vector(B_seq_x_deriv %*% thetas)
  cdf_seq_x_pred <- as.vector(B_seq_x_pred %*% thetas)
  dens_seq_x_pred <- as.vector(B_seq_x_pred_deriv %*% thetas)

  if (isTRUE(normalize_pdf)) {
    a_pred <- cdf_seq_x_pred[1L]
    b_pred <- cdf_seq_x_pred[length(cdf_seq_x_pred)]
    C_pred <- b_pred - a_pred
    dens_seq_x_pred <- dens_seq_x_pred / C_pred
    cdf_seq_x_pred <- (cdf_seq_x_pred - a_pred) / C_pred

    a_supp <- cdf_seq_x[1L]
    b_supp <- cdf_seq_x[length(cdf_seq_x)]
    C_supp <- b_supp - a_supp
    dens_seq_x <- dens_seq_x / C_supp
    cdf_seq_x <- (cdf_seq_x - a_supp) / C_supp
    dens <- dens / C_supp
    cdf <- (cdf - a_supp) / C_supp
  }

  list(
    support_pred = seq_x_pred,
    dens = dens,
    dens_seq_x = dens_seq_x,
    dens_seq_x_pred = dens_seq_x_pred,
    cdf = cdf,
    cdf_seq_x_pred = cdf_seq_x_pred,
    quantiles_p = quantiles_p
  )
}
