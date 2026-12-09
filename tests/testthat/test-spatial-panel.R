# Random and correlated effects SAR panel frontiers and the spatial
# efficiency multiplier (Glass, Kenjegalieva, Sickles and Weyman-Jones,
# 2018)

pan <- list(id = "firm", time = "year")
f <- log_y ~ log_x1 + log_x2
sp_pan <- simulate_panel_metafrontier(
  n_groups = 2, n_firms_per_group = 60, n_periods = 6, seed = 3,
  spatial = list(rho = 0.4, k = 4)
)
fit_pan <- metafrontier(f, data = sp_pan$data, group = "group", panel = pan,
                        spatial = list(W = sp_pan$W))

test_that("the spatial panel simulator returns a balanced panel and unit weights", {
  expect_equal(nrow(sp_pan$data), 2 * 60 * 6)
  expect_equal(dim(sp_pan$W), c(120, 120))
  expect_equal(rownames(sp_pan$W), unique(sp_pan$data$firm))
  # No spillovers between groups, row-standardised within
  expect_equal(sum(sp_pan$W[1:60, 61:120]), 0)
  expect_equal(unname(rowSums(sp_pan$W)), rep(1, 120))
  expect_equal(sp_pan$data$true_te,
               exp(-sp_pan$data$true_u - sp_pan$data$true_eta))
  expect_error(simulate_panel_metafrontier(attrition = 0.1,
                                           spatial = list(rho = 0.3)),
               "balanced")
})

test_that("the random effects SAR frontier recovers its parameters", {
  skip_on_cran()
  sim <- simulate_panel_metafrontier(
    n_groups = 2, n_firms_per_group = 150, n_periods = 10, seed = 11,
    sigma_u = 0.3, sigma_v = 0.2,
    spatial = list(rho = 0.4, k = 5, sigma_eta = 0.3, sigma_kappa = 0.2)
  )
  fit <- metafrontier(f, data = sim$data, group = "group", panel = pan,
                      spatial = list(W = sim$W))
  for (g in c("G1", "G2")) {
    gm <- fit$group_models[[g]]
    expect_equal(gm$rho, 0.4, tolerance = 0.15)
    expect_equal(unname(gm$coefficients[-1]), c(0.5, 0.3), tolerance = 0.1)
    expect_equal(gm$sigma_v, 0.2, tolerance = 0.15)
    expect_equal(gm$sigma_u, 0.3, tolerance = 0.25)
    expect_equal(gm$sigma_kappa, 0.2, tolerance = 0.5)
    # Gross efficiency is the product of its two parts
    expect_equal(gm$efficiency,
                 gm$efficiency_varying * gm$efficiency_invariant)
    expect_true(all(gm$efficiency > 0 & gm$efficiency <= 1))
    # Row-standardised W: total effect = beta / (1 - rho)
    expect_equal(gm$effects$total,
                 unname(gm$coefficients[-1]) / (1 - gm$rho),
                 tolerance = 1e-6)
    expect_true(all(gm$effects$se_total > 0))
    expect_identical(tail(names(gm$all_params), 3),
                     c("log_sigma_e", "theta", "rho"))
  }
  expect_gt(cor(fit$te_group, sim$data$true_te), 0.5)
  expect_true(all(fit$tgr > 0 & fit$tgr <= 1))
  expect_equal(fit$te_meta, fit$te_group * fit$tgr)
})

test_that("row order and the labelling of W do not change the fit", {
  set.seed(1)
  shuffled <- sp_pan$data[sample(nrow(sp_pan$data)), ]
  fit_s <- metafrontier(f, data = shuffled, group = "group", panel = pan,
                        spatial = list(W = sp_pan$W))
  back <- match(paste(sp_pan$data$firm, sp_pan$data$year),
                paste(shuffled$firm, shuffled$year))
  # The units reach W in another order, so agreement is to optimiser tolerance
  expect_equal(fit_s$te_group[back], fit_pan$te_group, tolerance = 1e-5)
  expect_equal(fit_s$tgr[back], fit_pan$tgr, tolerance = 1e-5)
  expect_equal(fit_s$group_models$G1$rho, fit_pan$group_models$G1$rho,
               tolerance = 1e-5)

  # Without row names W follows the order in which the units appear
  fit_u <- metafrontier(f, data = sp_pan$data, group = "group", panel = pan,
                        spatial = list(W = unname(sp_pan$W)))
  expect_equal(fit_u$te_group, fit_pan$te_group)
})

test_that("an empty W gives the non-spatial random effects frontier", {
  W0 <- sp_pan$W * 0
  fit0 <- metafrontier(f, data = sp_pan$data, group = "group", panel = pan,
                       spatial = list(W = W0))
  gm <- fit0$group_models$G1
  expect_equal(gm$rho, 0)
  expect_false("rho" %in% names(gm$all_params))
  expect_equal(gm$long_run, 1)
  eff <- spatial_efficiencies(fit0)
  expect_equal(eff$direct, eff$own)
  expect_equal(eff$indirect_in, rep(0, nrow(eff)))
  expect_true(all(is.na(eff$rel_indirect_in)))
})

test_that("correlated effects add the unit means and absorb their correlation", {
  skip_on_cran()
  sim <- simulate_panel_metafrontier(
    n_groups = 2, n_firms_per_group = 150, n_periods = 3, seed = 7,
    spatial = list(rho = 0.3, k = 5, gamma = 1)
  )
  fit_c <- metafrontier(f, data = sim$data, group = "group", panel = pan,
                        spatial = list(W = sim$W,
                                       unit_effects = "correlated"))
  fit_r <- metafrontier(f, data = sim$data, group = "group", panel = pan,
                        spatial = list(W = sim$W))
  gm <- fit_c$group_models$G1
  expect_identical(names(gm$gamma), c("mean_log_x1", "mean_log_x2"))
  expect_equal(unname(gm$gamma), c(1, 1), tolerance = 0.25)
  expect_length(fit_r$group_models$G1$gamma, 0)
  # Ignoring the correlation biases the slopes of the random effects fit
  err <- function(fit) {
    max(abs(fit$group_models$G1$coefficients[-1] - c(0.5, 0.3)))
  }
  expect_lt(err(fit_c), err(fit_r))
})

test_that("cost frontiers and the stochastic metafrontier work with spatial panels", {
  d <- sp_pan$data
  d$log_c <- -d$log_y   # a cost frontier is the production one mirrored
  fit_c <- metafrontier(log_c ~ log_x1 + log_x2, data = d, group = "group",
                        panel = pan, spatial = list(W = sp_pan$W),
                        frontier = "cost")
  expect_equal(fit_c$group_models$G1$coefficients,
               -fit_pan$group_models$G1$coefficients)
  expect_equal(fit_c$group_models$G1$rho, fit_pan$group_models$G1$rho)
  expect_equal(fit_c$te_group, fit_pan$te_group)
  expect_equal(fit_c$tgr, fit_pan$tgr, tolerance = 1e-6)

  fit_s <- metafrontier(f, data = sp_pan$data, group = "group", panel = pan,
                        spatial = list(W = sp_pan$W),
                        meta_type = "stochastic")
  expect_true(all(fit_s$tgr > 0 & fit_s$tgr <= 1))
  expect_s3_class(summary(fit_pan), "summary.metafrontier")
  expect_true(all(check_convergence(fit_pan)$converged))
})

test_that("unbalanced panels and unsupported options fail loudly", {
  d <- sp_pan$data
  W <- sp_pan$W
  expect_error(metafrontier(f, data = d[-5, ], group = "group", panel = pan,
                            spatial = list(W = W)), "balanced")
  d_na <- d
  d_na$log_x1[9] <- NA
  expect_error(metafrontier(f, data = d_na, group = "group", panel = pan,
                            spatial = list(W = W)), "balanced")
  expect_error(metafrontier(f, data = d, group = "group", panel = pan,
                            spatial = list(W = W[-1, -1])), "panel units")
  W_bad <- W
  rownames(W_bad)[1] <- "nobody"
  expect_error(metafrontier(f, data = d, group = "group", panel = pan,
                            spatial = list(W = W_bad)), "row names")
  expect_error(metafrontier(f, data = d, group = "group", panel = pan,
                            spatial = list(W = W), dist = "exponential"),
               "hnormal")
  expect_error(metafrontier(f, data = d, group = "group", panel = pan,
                            spatial = list(W = W, unit_effects = "fixed")),
               "should be one of")
  d_two <- d
  d_two$group <- as.character(d_two$group)
  d_two$group[d_two$firm == "G1_F1" & d_two$year == 1] <- "G2"
  expect_error(metafrontier(f, data = d_two, group = "group", panel = pan,
                            spatial = list(W = W)), "single group")
})

test_that("the spatial efficiency multiplier reproduces S E", {
  eff <- spatial_efficiencies(fit_pan, max_order = 30)
  expect_equal(nrow(eff), nrow(sp_pan$data))
  expect_equal(eff$firm, sp_pan$data$firm)
  expect_equal(eff$own, fit_pan$te_group)

  # One group and period by hand
  gm <- fit_pan$group_models$G2
  r <- which(sp_pan$data$group == "G2" & sp_pan$data$year == 3)
  r <- r[match(rownames(gm$W), sp_pan$data$firm[r])]
  S <- solve(diag(60) - gm$rho * gm$W)
  C <- S %*% diag(fit_pan$te_group[r])   # C[i, j]: spillover to i from j
  expect_equal(eff$direct[r], unname(diag(C)))
  expect_equal(eff$total_in[r], unname(rowSums(C)))
  expect_equal(eff$total_out[r], unname(colSums(C)))
  expect_equal(eff$indirect_in[r], unname(rowSums(C) - diag(C)))
  expect_equal(eff$indirect_out[r], unname(colSums(C) - diag(C)))
  # Imports and exports add up to the same total; kNN weights are not
  # symmetric, so unit by unit they differ
  expect_equal(sum(eff$total_in[r]), sum(eff$total_out[r]))
  expect_false(isTRUE(all.equal(eff$total_in[r], eff$total_out[r])))
  expect_equal(max(eff$rel_total_in[r]), 1)
  expect_true(all(eff$rel_direct > 0 & eff$rel_direct <= 1))

  # Partition by neighbour order: order 0 is own efficiency, and the
  # orders add up to the totals
  part <- attr(eff, "partition")
  expect_equal(dim(part), c(nrow(eff), 31L, 5L))
  expect_equal(part[, "order0", "direct"], eff$own)
  expect_equal(part[, "order0", "indirect_in"], rep(0, nrow(eff)))
  for (m in dimnames(part)[[3]]) {
    expect_equal(rowSums(part[, , m]), eff[[m]], tolerance = 1e-6)
  }

  # The two net components multiply to the gross own efficiency
  e_v <- spatial_efficiencies(fit_pan, "varying")
  e_i <- spatial_efficiencies(fit_pan, "invariant")
  expect_equal(e_v$own * e_i$own, eff$own)
})

test_that("the multiplier works for cross-sectional spatial fits", {
  sim <- simulate_metafrontier(n_groups = 2, n_per_group = 80, sigma_v = 0.1,
                               seed = 19, spatial = list(rho = 0.3, k = 4))
  fit <- metafrontier(f, data = sim$data, group = "group",
                      spatial = list(W = sim$W))
  eff <- spatial_efficiencies(fit)
  expect_named(eff, c("group", "own", "direct", "indirect_in",
                      "indirect_out", "total_in", "total_out",
                      "rel_direct", "rel_indirect_in", "rel_indirect_out",
                      "rel_total_in", "rel_total_out"))
  expect_equal(eff$own, fit$te_group)
  gm <- fit$group_models$G1
  expect_equal(eff$total_in[1:80],
               as.numeric(solve(diag(80) - gm$rho * gm$W, gm$efficiency)))
  expect_error(spatial_efficiencies(fit, "invariant"), "panel fits only")
  fit_ns <- metafrontier(f, data = sim$data, group = "group")
  expect_error(spatial_efficiencies(fit_ns), "fitted with 'spatial'")
})

test_that("inference that needs the full likelihood stops for spatial panels", {
  expect_error(boot_tgr(fit_pan, R = 3, progress = FALSE), "spatial panel")
  expect_error(poolability_test(fit_pan), "spatial panel")
})
