#' Random or correlated effects SAR stochastic frontier for a panel group
#'
#' y_it = alpha + x_it'beta + rho sum_j w_ij y_jt + xbar_i'gamma + kappa_i
#'        + v_it - eta_i - u_it
#' (Glass, Kenjegalieva, Sickles and Weyman-Jones, 2018, Eqs. 1-2), with
#' kappa_i a normal random effect, eta_i half-normal time-invariant
#' inefficiency, u_it half-normal time-varying inefficiency and v_it
#' normal noise; xbar_i'gamma (the unit means of the time-varying
#' regressors) is present for unit_effects = "correlated". Estimated by
#' their three steps:
#'
#' 1. The one-way random effects SAR model (Eq. 3) by maximum
#'    likelihood on quasi-demeaned data (Eqs. 4-9). The frontier and
#'    variance parameters are concentrated out, leaving rho and the
#'    quasi-demeaning weight theta (Eqs. 10-13), which are maximised
#'    jointly; the log-Jacobian uses the eigenvalues of W.
#' 2. The time-varying residual is split into noise and u_it
#'    (Eqs. 14-16).
#' 3. The time-invariant residual is split into kappa_i and eta_i in
#'    the same way.
#'
#' The intercept is then moved up by E(u) + E(eta) (footnote 7). The
#' step 1 residual y - rho W y - z'b is divided between the two error
#' components by the random effects predictor: (1 - theta^2) times its
#' unit mean is time-invariant, the rest is time-varying. Steps 2 and 3
#' take the variance of each component from step 1 (Eq. 15); in
#' simulations this recovered the variances and efficiencies better
#' than the variance of the predicted residuals or raw unit means.
#'
#' Needs a balanced panel; `W` is the N x N weights matrix of the
#' group's units, with the unit ids as row names. The reported
#' log-likelihood and Hessian (in beta, gamma, log_sigma_e, theta, rho)
#' are those of step 1.
#'
#' @keywords internal
#' @noRd
.fit_sfa_spatial_panel_group <- function(formula, data, W, panel_info,
                                         unit_effects = "random",
                                         estimator = "bc88", sign = 1) {
  f_base <- formula(Formula::Formula(formula), rhs = 1)
  mf <- model.frame(f_base, data = data)
  y <- sign * as.numeric(model.response(mf))
  X <- model.matrix(f_base, data = mf)
  k <- ncol(X)
  if (!"(Intercept)" %in% colnames(X)) {
    stop("The spatial panel frontier needs an intercept: it absorbs the ",
         "means of the two inefficiency terms.", call. = FALSE)
  }

  id <- as.character(data[[panel_info$id]])
  tm <- data[[panel_info$time]]
  units <- rownames(W)
  periods <- sort(unique(tm))
  N <- length(units)
  TT <- length(periods)
  # Stack by period, units in the order of W
  ord <- order(match(tm, periods), match(id, units))
  if (length(y) != N * TT || TT < 2L ||
      !identical(id[ord], rep(units, TT))) {
    stop("The spatial panel frontier needs a balanced panel with at ",
         "least two periods: every unit of a group observed once in ",
         "every period, with no missing values.", call. = FALSE)
  }
  y <- y[ord]
  X <- X[ord, , drop = FALSE]
  ui <- rep(seq_len(N), TT)
  NT <- N * TT
  unit_mean <- function(a) (rowsum(a, ui) / TT)[ui, , drop = FALSE]

  # Correlated effects: unit means of the time-varying regressors
  Xbar <- unit_mean(X)
  tv <- colSums(abs(X - Xbar)) > 1e-10
  G <- Xbar[, tv & unit_effects == "correlated", drop = FALSE]
  if (ncol(G)) colnames(G) <- paste0("mean_", colnames(G))
  Z <- cbind(X, G)
  kz <- ncol(Z)

  Wy <- as.numeric(W %*% matrix(y, N, TT))
  ybar <- as.numeric(unit_mean(cbind(y)))
  Wybar <- as.numeric(unit_mean(cbind(Wy)))
  Zbar <- unit_mean(Z)
  ev <- eigen(W, only.values = TRUE)$values
  logdet <- function(rho) Re(sum(log(1 - rho * ev)))

  # ---- Step 1: random effects SAR, concentrated in (rho, theta) ----
  qd_resid <- function(rho, theta, b = NULL) {
    ys <- (y - rho * Wy) - (1 - theta) * (ybar - rho * Wybar)
    Zs <- Z - (1 - theta) * Zbar
    if (is.null(b)) stats::lm.fit(Zs, ys) else ys - as.numeric(Zs %*% b)
  }
  conc <- function(p) {
    e <- qd_resid(p[1], p[2])$residuals
    -NT / 2 * (log(2 * pi * sum(e^2) / NT) + 1) + TT * logdet(p[1]) +
      N * log(p[2])
  }
  # theta is profiled inside rho: two bounded one-dimensional searches
  best_theta <- function(rho) {
    stats::optimize(function(th) conc(c(rho, th)), c(1e-4, 1),
                    maximum = TRUE, tol = 1e-8)
  }
  re <- Re(ev)
  spatial_dep <- !all(abs(ev) < 1e-12)
  if (spatial_dep) {
    lo <- if (min(re) < 0) 1 / min(re) else -1
    rho <- stats::optimize(function(r) best_theta(r)$objective,
                           c(lo, 1 / max(re)) * (1 - 1e-6),
                           maximum = TRUE, tol = 1e-7)$maximum
  } else {
    rho <- 0   # no neighbours: rho is not identified
  }
  theta <- best_theta(rho)$maximum
  fit1 <- qd_resid(rho, theta)
  b <- fit1$coefficients
  sigma_e <- sqrt(sum(fit1$residuals^2) / NT)
  # theta^2 = sigma_e^2 / (T sigma_mu^2 + sigma_e^2)
  sigma_mu <- sigma_e * sqrt((1 - theta^2) / (TT * theta^2))

  full_ll <- function(p) {
    th <- p[kz + 2L]
    r <- if (spatial_dep) p[kz + 3L] else 0
    e <- qd_resid(r, th, p[seq_len(kz)])
    -NT / 2 * log(2 * pi) - NT * p[kz + 1L] -
      sum(e^2) / (2 * exp(2 * p[kz + 1L])) + TT * logdet(r) + N * log(th)
  }
  par <- c(b, log_sigma_e = log(sigma_e), theta = theta,
           if (spatial_dep) c(rho = rho))
  hessian <- numDeriv::hessian(full_ll, par)
  dimnames(hessian) <- list(names(par), names(par))

  # ---- Steps 2 and 3: split the two residual components ----
  resid <- (y - rho * Wy) - as.numeric(Z %*% b)
  e_unit <- (1 - theta^2) * as.numeric(rowsum(resid, ui) / TT)
  vary <- .flw_split(resid - e_unit[ui], sigma_e^2)
  inv <- .flw_split(e_unit, sigma_mu^2)

  # Frontier intercept: add back the means of the inefficiency terms
  beta <- b[seq_len(k)]
  beta["(Intercept)"] <- beta["(Intercept)"] + vary$mu + inv$mu
  par["(Intercept)"] <- beta["(Intercept)"]

  back <- order(ord)   # stacked order -> row order of `data`
  te_jlms <- (vary$te_jlms * inv$te_jlms[ui])[back]
  te_bc88 <- (vary$te_bc88 * inv$te_bc88[ui])[back]
  bc <- estimator == "bc88"

  res <- list(
    coefficients = beta,
    gamma = b[-seq_len(k)],
    rho = rho,
    theta = theta,
    sigma_v = vary$sigma_v,
    sigma_u = vary$sigma_u,
    sigma_kappa = inv$sigma_v,
    sigma_eta = inv$sigma_u,
    lambda = vary$lambda,
    logLik = full_ll(c(b, log(sigma_e), theta, if (spatial_dep) rho)),
    efficiency = if (bc) te_bc88 else te_jlms,
    efficiency_jlms = te_jlms,
    efficiency_bc88 = te_bc88,
    efficiency_varying = (if (bc) vary$te_bc88 else vary$te_jlms)[back],
    efficiency_invariant =
      (if (bc) inv$te_bc88 else inv$te_jlms)[ui][back],
    estimator = estimator,
    inefficiency = (vary$u_hat + inv$u_hat[ui])[back],
    fitted = as.numeric(X %*% beta)[back],
    residuals = (resid - vary$mu - inv$mu)[back],
    hessian = hessian,
    convergence = 0L,
    all_params = par,
    dist = "hnormal",
    nobs = NT,
    X = X[back, , drop = FALSE],
    y = y[back],
    W = W,
    spatial_lag = (rho * Wy)[back],
    # Long-run multiplier of the frontier, as in .fit_sfa_spatial_group()
    long_run = mean(rowSums(solve(diag(N) - rho * W))),
    unit_effects = unit_effects,
    panel_info = panel_info,
    unit_index = ui[back],
    time_index = rep(seq_len(TT), each = N)[back],
    n_firms = N,
    T_i = rep(TT, N)
  )

  # Cost frontier: flip the beta-type quantities (see .unflip_frontier);
  # gamma multiplies regressors too, rho does not change
  res$sign <- sign
  if (sign == -1) {
    res$coefficients <- -res$coefficients
    res$gamma <- -res$gamma
    res$fitted <- -res$fitted
    res$residuals <- -res$residuals
    res$y <- -res$y
    res$spatial_lag <- -res$spatial_lag
    res$all_params <- .flip_k(res$all_params, kz, sign)
    res$hessian <- .flip_k_mat(res$hessian, kz, sign)
  }
  res$effects <- .sar_effects(res, W, k)
  res
}


#' Split a zero-mean composed error into noise and half-normal inefficiency
#'
#' `e` = v - u + E(u), with v ~ N(0, sigma_v^2) and u ~ |N(0,
#' sigma_u^2)|, and `s2` the step 1 estimate of its variance. Maximises
#' the concentrated log-likelihood of Glass et al. (2018, Eq. 14) over
#' lambda = sigma_u / sigma_v, with sigma tied to `s2` by their Eq. 15
#' (the pseudo-likelihood of Fan, Li and Weersink, 1996), then predicts
#' u given eps = e - E(u) (Eq. 16).
#'
#' @return list with sigma_u, sigma_v, lambda, mu = E(u), u_hat and the
#'   JLMS and BC88 efficiencies.
#' @keywords internal
#' @noRd
.flw_split <- function(e, s2) {
  n <- length(e)
  if (s2 <= 0) {   # no variance in this component (theta = 1)
    one <- rep(1, n)
    return(list(sigma_u = 0, sigma_v = 0, lambda = 0, mu = 0,
                u_hat = 0 * one, te_jlms = one, te_bc88 = one))
  }
  parts <- function(lam) {
    sigma <- sqrt(s2 / (1 - 2 * lam^2 / (pi * (1 + lam^2))))
    sigma_u <- sigma * lam / sqrt(1 + lam^2)
    list(sigma = sigma, sigma_u = sigma_u,
         sigma_v = sigma / sqrt(1 + lam^2), mu = sigma_u * sqrt(2 / pi))
  }
  ll <- function(lam) {
    p <- parts(lam)
    eps <- e - p$mu
    -n * log(p$sigma) + sum(pnorm(-eps * lam / p$sigma, log.p = TRUE)) -
      sum(eps^2) / (2 * p$sigma^2)
  }
  lam <- stats::optimize(ll, c(0, 30), maximum = TRUE, tol = 1e-8)$maximum
  # Residuals skewed the wrong way: no inefficiency
  if (ll(0) >= ll(lam)) lam <- 0
  p <- parts(lam)
  if (lam == 0) {
    one <- rep(1, n)
    return(list(sigma_u = 0, sigma_v = p$sigma_v, lambda = 0, mu = 0,
                u_hat = 0 * one, te_jlms = one, te_bc88 = one))
  }
  eps <- e - p$mu
  mu_star <- -eps * p$sigma_u^2 / p$sigma^2
  sigma_star <- p$sigma_u * p$sigma_v / p$sigma
  u_hat <- pmax(mu_star + sigma_star * .safe_mills(mu_star / sigma_star), 0)
  te_jlms <- exp(-u_hat)
  list(sigma_u = p$sigma_u, sigma_v = p$sigma_v, lambda = lam, mu = p$mu,
       u_hat = u_hat, te_jlms = te_jlms,
       te_bc88 = .bc88_te(mu_star, sigma_star, te_jlms))
}


#' Validate panel weights and order them by unit
#'
#' `W` is N x N for the N units in `ids`. With row names (or the region
#' ids of a listw) it is matched to the units by name; without, its
#' rows are taken to follow the order in which the units first appear
#' in the data.
#'
#' @keywords internal
#' @noRd
.spatial_panel_weights <- function(W, ids) {
  rn <- if (inherits(W, "listw")) {
    attr(W$neighbours, "region.id")
  } else {
    rownames(W)
  }
  W <- .spatial_weights(W, length(ids), "the number of panel units")
  if (!is.null(rn)) {
    m <- match(ids, rn)
    if (anyNA(m)) {
      stop("The row names of 'spatial$W' do not cover all panel units.",
           call. = FALSE)
    }
    W <- W[m, m, drop = FALSE]
  }
  dimnames(W) <- list(ids, ids)
  W
}
