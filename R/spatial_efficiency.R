#' Direct, Indirect and Total Efficiencies of a Spatial Metafrontier
#'
#' @description
#' Applies the spatial efficiency multiplier of Glass, Kenjegalieva,
#' Sickles and Weyman-Jones (2018) to the group efficiencies of a
#' metafrontier fitted with \code{spatial}. The efficiency a unit has
#' against its group frontier (its own efficiency, from the structural
#' form \eqn{y = \rho W y + x'\beta + v - u}) is carried through
#' \eqn{(I - \rho_g W_g)^{-1}} to give the efficiencies of the reduced
#' form, which include feedback and the spillovers a unit receives from
#' and sends to the other units of its group.
#'
#' @param object a \code{"metafrontier"} object fitted with
#'   \code{spatial}.
#' @param component character. For spatial panel fits, which efficiency
#'   to use: \code{"gross"} (default) for the gross time-varying
#'   efficiency, \code{"varying"} for the net time-varying efficiency
#'   or \code{"invariant"} for the net time-invariant efficiency.
#'   Cross-sectional fits have the single efficiency \code{"gross"}.
#' @param max_order optional non-negative integer. If given, the
#'   efficiencies are also partitioned by the order of the neighbours
#'   they come through (order 0 is the unit itself, order 1 its
#'   neighbours, and so on up to \code{max_order}).
#'
#' @details
#' With \eqn{S = (I - \rho_g W_g)^{-1}} and \eqn{E} the vector of own
#' efficiencies of a group in one period, the spillover that unit
#' \eqn{i} receives from unit \eqn{j} is \eqn{S_{ij} E_j} (Glass et al.,
#' 2018, Eq. 19). The columns returned are:
#' \describe{
#'   \item{own}{\eqn{E_i}.}
#'   \item{direct}{\eqn{S_{ii} E_i}: own efficiency with feedback.}
#'   \item{indirect_in, total_in}{the spillovers unit \eqn{i} imports,
#'     \eqn{\sum_{j \ne i} S_{ij} E_j}, and their sum with
#'     \code{direct}.}
#'   \item{indirect_out, total_out}{the spillovers unit \eqn{i} exports,
#'     \eqn{\sum_{j \ne i} S_{ji} E_i}, and their sum with
#'     \code{direct}. They differ from the imports unless \eqn{W_g} is
#'     symmetric.}
#'   \item{rel_*}{each of the five reduced-form measures divided by its
#'     maximum in the group and period, the normalisation of Schmidt
#'     and Sickles (1984) used by Glass, Kenjegalieva and Sickles
#'     (2016); in (0, 1] for positive spillovers, and \code{NA} where
#'     that maximum is not positive (for example the indirect measures
#'     when \eqn{\rho_g = 0}).}
#' }
#' The measures other than \code{own} are not bounded by one: they are
#' own efficiencies scaled by the spillovers, and are to be compared
#' with each other, not with the own-efficiency frontier.
#'
#' The partition uses \eqn{S = I + \rho W + \rho^2 W^2 + \dots} (Eq.
#' 20); the terms up to \code{max_order} do not add up to the total
#' unless the remaining ones are negligible.
#'
#' The weights are those of the unit's own group, so the efficiencies
#' are relative to the group frontiers and there are no spillovers
#' between groups.
#'
#' @return A data frame with one row per observation, in the row order
#'   of the fitted data: \code{group}, the panel id and time columns
#'   (panel fits), \code{own}, \code{direct}, \code{indirect_in},
#'   \code{indirect_out}, \code{total_in}, \code{total_out} and the
#'   five \code{rel_} columns. With \code{max_order}, the attribute
#'   \code{"partition"} holds an array of dimension observations x
#'   orders x measures.
#'
#' @references
#' Glass, A.J., Kenjegalieva, K., Sickles, R.C. and Weyman-Jones, T.
#' (2018). The spatial efficiency multiplier and common correlated
#' effects in a spatial autoregressive stochastic frontier model.
#' Working paper.
#'
#' Glass, A.J., Kenjegalieva, K. and Sickles, R.C. (2016). A spatial
#' autoregressive stochastic frontier model for panel data with
#' asymmetric efficiency spillovers. \emph{Journal of Econometrics},
#' 190(2), 289--300. \doi{10.1016/j.jeconom.2015.06.011}
#'
#' Schmidt, P. and Sickles, R.C. (1984). Production frontiers and panel
#' data. \emph{Journal of Business & Economic Statistics}, 2(4),
#' 367--374. \doi{10.1080/07350015.1984.10509410}
#'
#' @examples
#' sim <- simulate_metafrontier(n_groups = 2, n_per_group = 60, seed = 1,
#'                              spatial = list(rho = 0.3, k = 4))
#' fit <- metafrontier(log_y ~ log_x1 + log_x2, data = sim$data,
#'                     group = "group", spatial = list(W = sim$W))
#' eff <- spatial_efficiencies(fit, max_order = 2)
#' head(eff)
#' # Share of the imported total that arrives within two orders
#' summary(rowSums(attr(eff, "partition")[, , "total_in"]) / eff$total_in)
#'
#' @seealso \code{\link{metafrontier}}, \code{\link{efficiencies}}
#' @export
spatial_efficiencies <- function(object,
                                 component = c("gross", "varying",
                                               "invariant"),
                                 max_order = NULL) {
  if (!inherits(object, "metafrontier") || is.null(object$spatial)) {
    stop("'object' must be a metafrontier fitted with 'spatial'.",
         call. = FALSE)
  }
  component <- match.arg(component)
  field <- if (component == "gross") {
    "efficiency"
  } else {
    paste0("efficiency_", component)
  }
  measures <- c("direct", "indirect_in", "indirect_out", "total_in",
                "total_out")
  # The five measures of own efficiencies E carried through M
  spill <- function(M, E) {
    direct <- diag(M) * E
    total_in <- as.numeric(M %*% E)
    total_out <- colSums(M) * E
    cbind(direct, total_in - direct, total_out - direct, total_in,
          total_out)
  }

  n <- length(object$te_group)
  own <- numeric(n)
  abs_eff <- rel_eff <- matrix(NA_real_, n, 5L,
                               dimnames = list(NULL, measures))
  if (!is.null(max_order)) {
    part <- array(NA_real_, c(n, max_order + 1L, 5L),
                  list(NULL, paste0("order", 0:max_order), measures))
  }
  panel_info <- NULL

  for (g in object$groups) {
    gm <- object$group_models[[g]]
    rows <- which(object$group_vec == g)
    E_g <- gm[[field]]
    if (is.null(E_g)) {
      stop("component = \"", component, "\" is available for spatial ",
           "panel fits only.", call. = FALSE)
    }
    N <- nrow(gm$W)
    S <- solve(diag(N) - gm$rho * gm$W)
    # A cross-section is one period with the units in row order
    unit <- if (is.null(gm$unit_index)) seq_len(N) else gm$unit_index
    time <- if (is.null(gm$time_index)) rep(1L, N) else gm$time_index
    panel_info <- gm$panel_info

    for (r in split(seq_along(rows), time)) {
      r <- r[order(unit[r])]   # units in the order of W
      E <- E_g[r]
      own[rows[r]] <- E
      a <- spill(S, E)
      abs_eff[rows[r], ] <- a
      top <- apply(a, 2, max)
      top[top <= 0] <- NA   # no positive spillovers: no relative measure
      rel_eff[rows[r], ] <- sweep(a, 2, top, "/")
      if (!is.null(max_order)) {
        M <- diag(N)
        for (h in 0:max_order) {
          part[rows[r], h + 1L, ] <- spill(M, E)
          M <- gm$rho * (M %*% gm$W)
        }
      }
    }
  }

  colnames(rel_eff) <- paste0("rel_", measures)
  out <- data.frame(group = object$group_vec, stringsAsFactors = FALSE)
  if (!is.null(panel_info)) {
    out <- cbind(out, object$data[c(panel_info$id, panel_info$time)])
  }
  out <- cbind(out, own = own, abs_eff, rel_eff)
  rownames(out) <- NULL
  if (!is.null(max_order)) attr(out, "partition") <- part
  out
}
