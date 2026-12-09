#' Simulate Metafrontier Data
#'
#' Generates synthetic data from a known metafrontier data-generating
#' process. Each group frontier lies weakly below the metafrontier,
#' consistent with groups facing different restrictions of a common
#' metatechnology (Battese, Rao and O'Donnell, 2004). Useful for Monte
#' Carlo simulations, package testing, and teaching.
#'
#' @param n_groups integer. Number of technology groups (default 2).
#' @param n_per_group integer or integer vector. Number of observations
#'   per group. If a single value, the same number is used for all
#'   groups. If a vector, must be of length \code{n_groups}.
#' @param n_inputs integer. Number of input variables (default 2).
#' @param beta_meta numeric vector. Metafrontier coefficients
#'   (including intercept). Length must be \code{n_inputs + 1}.
#'   Default: \code{c(1.0, seq(0.5, 0.2, length.out = n_inputs))},
#'   i.e. \code{c(1.0, 0.5, 0.2)} for the default two inputs. Ignored
#'   when \code{beta_groups} is supplied.
#' @param tech_gap numeric vector of length \code{n_groups}. The
#'   technology gap for each group, defined as the reduction in the
#'   intercept relative to the metafrontier. Default: evenly spaced
#'   from 0 to 0.5. Ignored (with a warning) when \code{beta_groups}
#'   is supplied.
#' @param sigma_u numeric vector of length \code{n_groups}. Standard
#'   deviation of the half-normal inefficiency term for each group.
#'   Default: \code{rep(0.3, n_groups)}.
#' @param sigma_v numeric. Standard deviation of the symmetric noise
#'   term. Default: 0.2.
#' @param seed integer or \code{NULL}. Random seed for
#'   reproducibility.
#' @param beta_groups optional group-specific frontier coefficients,
#'   including slopes: either an \code{n_groups} x \code{(n_inputs + 1)}
#'   numeric matrix (one row per group) or a list of \code{n_groups}
#'   numeric vectors of length \code{n_inputs + 1}. When supplied, it
#'   replaces the intercept-shift construction based on
#'   \code{tech_gap}; see Details. Default \code{NULL} (intercept-shift
#'   design).
#' @param input_means optional \code{n_groups} x \code{n_inputs} numeric
#'   matrix of per-group mean log-input levels. When supplied, the
#'   log-inputs for group \code{g} are drawn from a normal distribution
#'   centred at \code{input_means[g, ]}; see Details. Default
#'   \code{NULL} (identical uniform inputs across groups).
#' @param input_corr optional \code{n_inputs} x \code{n_inputs}
#'   correlation matrix for the log-inputs. When supplied, the
#'   log-inputs are drawn from a multivariate normal distribution with
#'   this correlation structure; see Details. Default \code{NULL}
#'   (independent inputs).
#' @param frontier character. \code{"production"} (default) or
#'   \code{"cost"}. For a cost frontier the column \code{log_y} holds
#'   log cost, generated as \eqn{x_i^\top \beta_g + v_i + u_i}; group
#'   cost frontiers lie on or above the metafrontier (the intercept is
#'   raised by \code{tech_gap}), and \code{true_tgr} is the ratio of
#'   minimum costs, \code{exp(-tech_gap[g])} in the default design.
#' @param selection optional list \code{list(gamma = c(g0, g1), rho = )}
#'   for a Greene (2010) sample-selection design: a selection regressor
#'   \code{z1 ~ N(0, 1)} and indicator \code{d = 1(g0 + g1 z1 + w > 0)},
#'   with \code{corr(w, v) = rho}; \code{log_y} is \code{NA} when
#'   \code{d = 0}. Default \code{NULL} (no selection).
#' @param spatial optional list \code{list(rho = , k = 5)} for a
#'   spatial-autoregressive design: units get random coordinates in the
#'   unit square, \code{W} is the row-standardised k-nearest-neighbour
#'   matrix within each group, and \eqn{\log y = (I - \rho W_g)^{-1}
#'   (x'\beta_g + v \mp u)}. The block-diagonal n x n matrix is returned
#'   as \code{W}, and \code{true_tgr} is the gap between the long-run
#'   frontiers \eqn{x'\beta_g / (1 - \rho)}: \code{exp(-tech_gap[g] /
#'   (1 - rho))} in the default design. Default \code{NULL} (no spatial
#'   dependence).
#'
#' @details
#' By default the group frontiers share the metafrontier slopes and
#' differ only in their intercepts, so the true technology gap ratio
#' (TGR) is constant within each group and equals
#' \code{exp(-tech_gap[g])}. When \code{beta_groups} is supplied the
#' group frontiers may differ in their slopes, in which case no single
#' log-linear metafrontier envelops all groups: the tightest log-linear
#' envelope is then a pseudo-true quantity. The returned
#' \code{true_tgr} is instead computed observation by observation
#' against the pointwise maximum over the group frontiers,
#' \eqn{TGR_i = \exp(x_i^\top \beta_g - \max_j x_i^\top \beta_j)}, which is
#' guaranteed to lie in (0, 1]. The true group frontier for each firm
#' is \eqn{x_i^\top \beta_g}, \code{true_te} is generated exactly as in the
#' default design, and \code{true_te_star = true_te * true_tgr}. In
#' this case \code{params$beta_meta} is \code{NULL} and
#' \code{params$beta_groups} holds the supplied coefficients.
#'
#' By default the log-inputs are drawn i.i.d. from a uniform
#' distribution on \code{[0, 5]}, identically across groups. Supplying
#' \code{input_means} and/or \code{input_corr} switches to normal
#' log-inputs with standard deviation \code{5 / sqrt(12)} (matching the
#' spread of the uniform draws), centred at \code{input_means[g, ]}
#' (2.5 for every group and input when \code{input_means} is
#' \code{NULL}). When \code{input_corr} is supplied the draws are
#' multivariate normal with that correlation matrix; when it is
#' \code{NULL} but \code{input_means} is given, the inputs are drawn
#' independently.
#'
#' @return A list with components:
#'   \describe{
#'     \item{data}{a data frame with columns \code{log_y}, \code{log_x1},
#'       \code{log_x2}, ..., \code{group}, and the true underlying values}
#'     \item{params}{a list of the true parameters used for generation}
#'   }
#'
#' @examples
#' sim <- simulate_metafrontier(n_groups = 3, n_per_group = 200,
#'                              sigma_u = c(0.2, 0.4, 0.3))
#' str(sim$data)
#' table(sim$data$group)
#'
#' # The true metafrontier coefficients
#' sim$params$beta_meta
#'
#' # Group-specific slopes: per-observation true TGR
#' sim2 <- simulate_metafrontier(
#'   beta_groups = rbind(c(1.0, 0.5, 0.2), c(0.9, 0.6, 0.1))
#' )
#' range(sim2$data$true_tgr)
#'
#' @export
simulate_metafrontier <- function(n_groups = 2L,
                                  n_per_group = 100L,
                                  n_inputs = 2L,
                                  beta_meta = NULL,
                                  tech_gap = NULL,
                                  sigma_u = NULL,
                                  sigma_v = 0.2,
                                  seed = NULL,
                                  beta_groups = NULL,
                                  input_means = NULL,
                                  input_corr = NULL,
                                  frontier = c("production", "cost"),
                                  selection = NULL,
                                  spatial = NULL) {

  frontier <- match.arg(frontier)
  sign <- if (frontier == "cost") -1 else 1
  if (!is.null(seed)) set.seed(seed)

  custom_betas <- !is.null(beta_groups)

  if (custom_betas) {
    if (!is.null(tech_gap)) {
      warning("'tech_gap' is ignored when 'beta_groups' is supplied.",
              call. = FALSE)
      tech_gap <- NULL
    }
    if (is.matrix(beta_groups)) {
      if (nrow(beta_groups) != n_groups ||
          ncol(beta_groups) != n_inputs + 1L) {
        stop("'beta_groups' must be an n_groups x (n_inputs + 1) matrix.",
             call. = FALSE)
      }
      beta_groups <- lapply(seq_len(n_groups),
                            function(g) as.numeric(beta_groups[g, ]))
    } else if (is.list(beta_groups)) {
      if (length(beta_groups) != n_groups ||
          !all(lengths(beta_groups) == n_inputs + 1L)) {
        stop("'beta_groups' must be a list of n_groups vectors of length n_inputs + 1.",
             call. = FALSE)
      }
      beta_groups <- lapply(beta_groups, as.numeric)
    } else {
      stop("'beta_groups' must be a matrix or a list of numeric vectors.",
           call. = FALSE)
    }
    beta_meta <- NULL
  } else {
    # Default metafrontier coefficients
    if (is.null(beta_meta)) {
      beta_meta <- c(1.0, seq(0.5, 0.2, length.out = n_inputs))
    }
    if (length(beta_meta) != n_inputs + 1L) {
      stop("'beta_meta' must have length n_inputs + 1.", call. = FALSE)
    }

    # Default technology gaps
    if (is.null(tech_gap)) {
      tech_gap <- seq(0, 0.5, length.out = n_groups)
    }
    if (length(tech_gap) != n_groups) {
      stop("'tech_gap' must have length n_groups.", call. = FALSE)
    }
  }

  # Default inefficiency SDs
  if (is.null(sigma_u)) {
    sigma_u <- rep(0.3, n_groups)
  }
  if (length(sigma_u) != n_groups) {
    stop("'sigma_u' must have length n_groups.", call. = FALSE)
  }

  # Handle per-group sample sizes
  if (length(n_per_group) == 1L) {
    n_per_group <- rep(n_per_group, n_groups)
  }
  if (length(n_per_group) != n_groups) {
    stop("'n_per_group' must be scalar or length n_groups.", call. = FALSE)
  }

  n_total <- sum(n_per_group)

  # Input distribution: legacy i.i.d. uniform, or (correlated) normal
  gaussian_inputs <- !is.null(input_means) || !is.null(input_corr)
  sd_x <- 5 / sqrt(12)  # matches the spread of runif(0, 5)
  chol_corr <- NULL
  if (gaussian_inputs) {
    if (is.null(input_means)) {
      input_means <- matrix(2.5, nrow = n_groups, ncol = n_inputs)
    }
    input_means <- as.matrix(input_means)
    if (nrow(input_means) != n_groups || ncol(input_means) != n_inputs ||
        !is.numeric(input_means)) {
      stop("'input_means' must be an n_groups x n_inputs numeric matrix.",
           call. = FALSE)
    }
    if (!is.null(input_corr)) {
      input_corr <- as.matrix(input_corr)
      if (nrow(input_corr) != n_inputs || ncol(input_corr) != n_inputs ||
          !isSymmetric(unname(input_corr)) ||
          any(abs(diag(input_corr) - 1) > 1e-8)) {
        stop("'input_corr' must be a symmetric n_inputs x n_inputs correlation matrix with unit diagonal.",
             call. = FALSE)
      }
      chol_corr <- tryCatch(
        chol(input_corr),
        error = function(e) {
          stop("'input_corr' must be positive definite: Cholesky factorisation failed.",
               call. = FALSE)
        }
      )
    }
  }

  # Generate data
  frames <- vector("list", n_groups)
  group_names <- paste0("G", seq_len(n_groups))

  W_list <- vector("list", n_groups)

  # Group-specific betas: shift intercept by tech_gap (unless supplied)
  if (!custom_betas) {
    beta_groups <- vector("list", n_groups)
  }

  for (g in seq_len(n_groups)) {
    n_g <- n_per_group[g]

    # Generate inputs (log scale)
    if (gaussian_inputs) {
      Z <- matrix(stats::rnorm(n_g * n_inputs),
                  nrow = n_g, ncol = n_inputs)
      if (!is.null(chol_corr)) Z <- Z %*% chol_corr
      X_inputs <- sweep(Z * sd_x, 2, input_means[g, ], "+")
    } else {
      X_inputs <- matrix(stats::runif(n_g * n_inputs, 0, 5),
                         nrow = n_g, ncol = n_inputs)
    }
    colnames(X_inputs) <- paste0("log_x", seq_len(n_inputs))

    # Design matrix with intercept
    X <- cbind(1, X_inputs)

    if (custom_betas) {
      beta_g <- beta_groups[[g]]
      # Frontier of every group at these inputs, for the pointwise envelope
      XB <- matrix(vapply(beta_groups,
                          function(b) as.numeric(X %*% b),
                          numeric(n_g)),
                   nrow = n_g)
      frontier_y <- XB[, g]
    } else {
      # Group-specific frontier = metafrontier -/+ tech_gap (intercept
      # only): below the production metafrontier, above the cost one
      beta_g <- beta_meta
      beta_g[1] <- beta_meta[1] - sign * tech_gap[g]
      beta_groups[[g]] <- beta_g

      # Frontier output
      frontier_y <- X %*% beta_g
    }

    # Noise and inefficiency; under selection the noise is correlated
    # with the selection error w
    if (is.null(selection)) {
      v <- stats::rnorm(n_g, 0, sigma_v)
    } else {
      z1 <- stats::rnorm(n_g)
      w <- stats::rnorm(n_g)
      rho <- selection$rho
      v <- sigma_v * (rho * w + sqrt(1 - rho^2) * stats::rnorm(n_g))
      d <- as.numeric(selection$gamma[1] + selection$gamma[2] * z1 + w > 0)
    }
    u <- abs(stats::rnorm(n_g, 0, sigma_u[g]))

    # Observed output (or cost: inefficiency raises it)
    log_y <- as.numeric(frontier_y + v - sign * u)
    if (!is.null(spatial)) {
      # SAR outcome with row-standardised kNN weights within the group
      k_nn <- if (is.null(spatial$k)) 5L else spatial$k
      coords <- matrix(stats::runif(2 * n_g), n_g, 2)
      dmat <- as.matrix(stats::dist(coords))
      W_list[[g]] <- t(apply(dmat, 1, function(r) {
        w <- numeric(n_g)
        w[order(r)[1L + seq_len(k_nn)]] <- 1 / k_nn
        w
      }))
      log_y <- as.numeric(solve(diag(n_g) - spatial$rho * W_list[[g]],
                                log_y))
    }

    # True values
    true_te <- exp(-u)
    if (custom_betas) {
      # TGR against the pointwise maximum (cost: minimum) over group
      # frontiers, in (0, 1]
      envelope <- sign * apply(sign * XB, 1, max)
      true_tgr <- exp(sign * (frontier_y - envelope))
    } else {
      true_tgr <- exp(-tech_gap[g])  # constant for intercept-shift DGP
    }
    # Spatial: gap between long-run frontiers x'beta / (1 - rho)
    if (!is.null(spatial)) true_tgr <- true_tgr^(1 / (1 - spatial$rho))

    df_g <- data.frame(
      X_inputs,
      log_y = log_y,
      group = group_names[g],
      true_te = true_te,
      true_tgr = true_tgr,
      true_te_star = true_te * true_tgr,
      true_u = u,
      true_v = v,
      stringsAsFactors = FALSE
    )
    if (!is.null(selection)) {
      df_g$z1 <- z1
      df_g$d <- d
      df_g$log_y[d == 0] <- NA
    }

    frames[[g]] <- df_g
  }

  data <- do.call(rbind, frames)
  rownames(data) <- NULL
  data$group <- factor(data$group, levels = group_names)

  params <- list(
    beta_meta = beta_meta,
    beta_groups = setNames(beta_groups, group_names),
    tech_gap = if (custom_betas) NULL else setNames(tech_gap, group_names),
    sigma_u = setNames(sigma_u, group_names),
    sigma_v = sigma_v,
    n_groups = n_groups,
    n_per_group = setNames(n_per_group, group_names),
    frontier = frontier,
    selection = selection,
    spatial = spatial
  )

  out <- list(data = data, params = params)
  if (!is.null(spatial)) {
    # Block-diagonal weights in data order: no links between groups
    W <- matrix(0, n_total, n_total)
    ends <- cumsum(n_per_group)
    for (g in seq_len(n_groups)) {
      idx <- (ends[g] - n_per_group[g] + 1L):ends[g]
      W[idx, idx] <- W_list[[g]]
    }
    out$W <- W
  }
  out
}


#' Simulate Panel Metafrontier Data
#'
#' @description
#' Generates a simulated panel dataset with known metafrontier
#' parameters for Monte Carlo studies and testing. Implements
#' the Battese-Coelli 1992 DGP with time-varying inefficiency.
#'
#' @param n_groups integer. Number of technology groups.
#' @param n_firms_per_group integer. Number of firms per group.
#' @param n_periods integer. Number of time periods.
#' @param beta_meta numeric vector. Metafrontier coefficients.
#' @param tech_gap numeric vector of group technology gaps.
#' @param sigma_u numeric. Standard deviation of the firm effect.
#' @param sigma_v numeric. Standard deviation of noise.
#' @param eta numeric. Time-decay parameter for BC92.
#' @param seed integer or NULL. Random seed.
#' @param attrition numeric in [0, 0.5]. Probability that each
#'   firm-period observation after a firm's first period is dropped
#'   independently, producing an unbalanced panel. Every firm's first
#'   period is always kept, so all firms remain in the data. The
#'   attrition draws are made after all other random numbers, so
#'   \code{attrition = 0} (the default) reproduces legacy balanced
#'   datasets exactly for the same seed. The realised share of at-risk
#'   observations dropped is stored in \code{params$attrition_share}.
#' @param spatial optional list \code{list(rho = , k = 5, sigma_eta =
#'   0.3, sigma_kappa = 0.2, gamma = 0)} for the spatial panel design of
#'   Glass, Kenjegalieva, Sickles and Weyman-Jones (2018) in place of
#'   BC92: firms get random coordinates, \code{W} is the row-standardised
#'   k-nearest-neighbour matrix within each group, and \eqn{\log y_t =
#'   (I - \rho W_g)^{-1} (x_t'\beta_g + \bar{x}'\gamma + \kappa + v_t -
#'   \eta - u_t)}, with a random effect \eqn{\kappa} (standard deviation
#'   \code{sigma_kappa}), half-normal time-invariant inefficiency
#'   \eqn{\eta} (\code{sigma_eta}) and half-normal time-varying
#'   inefficiency \eqn{u_t} (\code{sigma_u}). A non-zero \code{gamma}
#'   makes the unit effects correlated with the unit means of the
#'   inputs. \code{eta} is not used and the panel is balanced. The
#'   result gains the N x N matrix \code{W} (row names are the firm
#'   ids) and the columns \code{true_eta} and \code{true_te =
#'   exp(-true_u - true_eta)}; \code{true_tgr} is the gap between the
#'   long-run frontiers, \code{exp(-tech_gap[g] / (1 - rho))}. Default
#'   \code{NULL}.
#'
#' @return A list with components:
#'   \describe{
#'     \item{data}{data frame with columns: \code{firm}, \code{year},
#'       \code{group}, \code{log_y}, \code{log_x1}, \code{log_x2},
#'       \code{true_te}, \code{true_u}, \code{true_v}}
#'     \item{params}{list of true parameter values used in generation,
#'       including \code{attrition} and the realised
#'       \code{attrition_share}}
#'   }
#'
#' @examples
#' sim <- simulate_panel_metafrontier(
#'   n_groups = 2, n_firms_per_group = 20,
#'   n_periods = 5, seed = 42
#' )
#' head(sim$data)
#' str(sim$params)
#'
#' # An unbalanced panel with roughly 20% attrition
#' sim_unbal <- simulate_panel_metafrontier(seed = 42, attrition = 0.2)
#' table(table(sim_unbal$data$firm))
#'
#' @export
simulate_panel_metafrontier <- function(n_groups = 2,
                                        n_firms_per_group = 30,
                                        n_periods = 5,
                                        beta_meta = c(1.0, 0.5, 0.3),
                                        tech_gap = NULL,
                                        sigma_u = 0.3,
                                        sigma_v = 0.2,
                                        eta = 0.05,
                                        seed = NULL,
                                        attrition = 0,
                                        spatial = NULL) {

  if (!is.numeric(attrition) || length(attrition) != 1L ||
      is.na(attrition) || attrition < 0 || attrition > 0.5) {
    stop("'attrition' must be a single number in [0, 0.5].", call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  if (!is.null(spatial)) {
    if (attrition > 0) {
      stop("'spatial' generates a balanced panel; use attrition = 0.",
           call. = FALSE)
    }
    return(.simulate_spatial_panel(n_groups, n_firms_per_group, n_periods,
                                   beta_meta, tech_gap, sigma_u, sigma_v,
                                   spatial))
  }

  n_inputs <- length(beta_meta) - 1
  if (is.null(tech_gap)) {
    tech_gap <- seq(0, 0.5, length.out = n_groups)
  }
  if (length(sigma_u) == 1) sigma_u <- rep(sigma_u, n_groups)

  group_names <- paste0("G", seq_len(n_groups))
  frames <- list()

  for (j in seq_len(n_groups)) {
    beta_j <- beta_meta
    beta_j[1] <- beta_j[1] - tech_gap[j]

    # Firm-level effects
    u_i <- abs(rnorm(n_firms_per_group, 0, sigma_u[j]))

    for (f in seq_len(n_firms_per_group)) {
      for (t in seq_len(n_periods)) {
        # Time-varying inefficiency: u_it = u_i * exp(-eta*(t-T))
        u_it <- u_i[f] * exp(-eta * (t - n_periods))

        # Input draws
        x_vals <- rnorm(n_inputs, mean = 1, sd = 0.5)
        x_row <- c(1, x_vals)

        # Frontier value
        frontier_val <- sum(beta_j * x_row)
        v_it <- rnorm(1, 0, sigma_v)
        y_it <- frontier_val + v_it - u_it

        row <- data.frame(
          log_y = y_it,
          firm = paste0(group_names[j], "_F", f),
          year = t,
          group = group_names[j],
          true_u = u_it,
          true_te = exp(-u_it),
          stringsAsFactors = FALSE
        )
        for (inp in seq_len(n_inputs)) {
          row[[paste0("log_x", inp)]] <- x_vals[inp]
        }
        frames <- c(frames, list(row))
      }
    }
  }

  data <- do.call(rbind, frames)
  rownames(data) <- NULL
  data$group <- factor(data$group, levels = group_names)

  # True TGR
  X_mat <- cbind(1, as.matrix(data[, paste0("log_x", seq_len(n_inputs))]))
  meta_frontier <- X_mat %*% beta_meta
  group_frontier <- numeric(nrow(data))
  for (j in seq_len(n_groups)) {
    idx <- data$group == group_names[j]
    beta_j <- beta_meta
    beta_j[1] <- beta_j[1] - tech_gap[j]
    group_frontier[idx] <- X_mat[idx, ] %*% beta_j
  }
  data$true_tgr <- exp(group_frontier - meta_frontier)

  # Attrition: drop post-first-period observations independently. Drawn
  # after all other random numbers so attrition = 0 reproduces legacy
  # datasets exactly for the same seed.
  attrition_share <- 0
  if (attrition > 0 && n_periods > 1) {
    at_risk <- which(data$year > 1)
    dropped <- at_risk[stats::runif(length(at_risk)) < attrition]
    attrition_share <- length(dropped) / length(at_risk)
    if (length(dropped) > 0) {
      data <- data[-dropped, , drop = FALSE]
      rownames(data) <- NULL
    }
  }

  params <- list(
    beta_meta = beta_meta,
    tech_gap = setNames(tech_gap, group_names),
    sigma_u = setNames(sigma_u, group_names),
    sigma_v = sigma_v,
    eta = eta,
    n_groups = n_groups,
    n_firms_per_group = n_firms_per_group,
    n_periods = n_periods,
    attrition = attrition,
    attrition_share = attrition_share
  )

  list(data = data, params = params)
}


#' Spatial panel DGP of simulate_panel_metafrontier(spatial = )
#'
#' log y_t = (I - rho W_g)^-1 (x_t'beta_g + xbar'gamma + kappa + v_t
#'           - eta - u_t), the random (gamma = 0) or correlated effects
#' SAR frontier of Glass et al. (2018, Eq. 1).
#'
#' @keywords internal
#' @noRd
.simulate_spatial_panel <- function(n_groups, n_firms, n_periods, beta_meta,
                                    tech_gap, sigma_u, sigma_v, spatial) {
  opt <- list(k = 5L, sigma_eta = 0.3, sigma_kappa = 0.2, gamma = 0)
  opt[names(spatial)] <- spatial
  rho <- opt$rho
  if (is.null(rho)) stop("'spatial$rho' is required.", call. = FALSE)

  n_inputs <- length(beta_meta) - 1L
  if (is.null(tech_gap)) tech_gap <- seq(0, 0.5, length.out = n_groups)
  sigma_u <- rep_len(sigma_u, n_groups)
  gamma <- rep_len(opt$gamma, n_inputs)
  group_names <- paste0("G", seq_len(n_groups))
  x_names <- paste0("log_x", seq_len(n_inputs))
  n_all <- n_groups * n_firms
  W <- matrix(0, n_all, n_all)
  frames <- vector("list", n_groups)

  for (j in seq_len(n_groups)) {
    firms <- paste0(group_names[j], "_F", seq_len(n_firms))
    # Row-standardised k-nearest-neighbour weights within the group
    dmat <- as.matrix(stats::dist(matrix(stats::runif(2 * n_firms),
                                         n_firms, 2)))
    W_g <- t(apply(dmat, 1, function(r) {
      w <- numeric(n_firms)
      w[order(r)[1L + seq_len(opt$k)]] <- 1 / opt$k
      w
    }))
    rows <- (j - 1L) * n_firms + seq_len(n_firms)
    W[rows, rows] <- W_g

    # Inputs with a unit-specific level, so their unit means vary
    level <- stats::rnorm(n_firms, 1, 0.3)
    X <- matrix(level + stats::rnorm(n_firms * n_periods * n_inputs, 0, 0.5),
                n_firms * n_periods, n_inputs, dimnames = list(NULL, x_names))
    xbar <- rowsum(X, rep(seq_len(n_firms), n_periods)) / n_periods
    kappa <- stats::rnorm(n_firms, 0, opt$sigma_kappa)
    eta <- abs(stats::rnorm(n_firms, 0, opt$sigma_eta))
    u <- abs(stats::rnorm(n_firms * n_periods, 0, sigma_u[j]))
    v <- stats::rnorm(n_firms * n_periods, 0, sigma_v)

    # Rows are stacked by period: firm 1..N in period 1, then period 2, ...
    rhs <- beta_meta[1] - tech_gap[j] + as.numeric(X %*% beta_meta[-1]) +
      as.numeric(xbar %*% gamma) + kappa + v - eta - u
    log_y <- solve(diag(n_firms) - rho * W_g, matrix(rhs, n_firms, n_periods))

    frames[[j]] <- data.frame(
      log_y = as.numeric(log_y),
      firm = rep(firms, n_periods),
      year = rep(seq_len(n_periods), each = n_firms),
      group = group_names[j],
      X,
      true_u = u,
      true_eta = rep(eta, n_periods),
      true_te = exp(-u - eta),
      # Gap between the long-run frontiers x'beta / (1 - rho)
      true_tgr = exp(-tech_gap[j] / (1 - rho)),
      stringsAsFactors = FALSE
    )
  }

  data <- do.call(rbind, frames)
  rownames(data) <- NULL
  data$group <- factor(data$group, levels = group_names)
  ids <- unique(data$firm)
  dimnames(W) <- list(ids, ids)

  list(
    data = data,
    params = list(
      beta_meta = beta_meta,
      tech_gap = setNames(tech_gap, group_names),
      sigma_u = setNames(sigma_u, group_names),
      sigma_v = sigma_v,
      n_groups = n_groups,
      n_firms_per_group = n_firms,
      n_periods = n_periods,
      spatial = opt
    ),
    W = W
  )
}
