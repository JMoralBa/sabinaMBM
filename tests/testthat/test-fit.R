# Model fits with real INLA runs: heavy in memory and time, so they are skipped
# on CI runners (they are killed) and run locally or on the cluster instead.
test_that("regional-only and coupled architectures fit", {
  skip_on_cran(); skip_on_ci(); skip_if_not_installed("INLA")
  sel <- get_sel(); mesh <- get_mesh(sel)
  expect_valid_fit(fit_mbm(sel, mesh, coupling.intercept = NULL, coupling.covariates = NULL, priors = pri_re))
  expect_valid_fit(fit_mbm(sel, mesh, coupling.intercept = "unpooled", coupling.covariates = "unpooled"))
  expect_valid_fit(fit_mbm(sel, mesh, coupling.intercept = "unpooled", coupling.covariates = "nested_shrinkage"))
  expect_valid_fit(fit_mbm(sel, mesh, coupling.intercept = "unpooled", coupling.covariates = "scale_decomposed"))
  expect_valid_fit(fit_mbm(sel, mesh, coupling.intercept = "bayesian_feedback", coupling.covariates = "bayesian_feedback"))
})

test_that("ordered_hierarchical estimates the scaling factors", {
  skip_on_cran(); skip_on_ci(); skip_if_not_installed("INLA")
  sel <- get_sel(); mesh <- get_mesh(sel)
  m <- fit_mbm(sel, mesh, coupling.intercept = "ordered_hierarchical", coupling.covariates = "ordered_hierarchical")
  expect_valid_fit(m)
  hp <- names(m$marginals$hyperpar)
  expect_true("Beta for IRegional" %in% hp)
  b_cov <- grep("^Beta for .*RE_oh$", hp, value = TRUE)
  expect_gt(length(b_cov), 0)
  means <- vapply(b_cov, function(b) INLA::inla.emarginal(identity, m$marginals$hyperpar[[b]]), numeric(1))
  expect_true(all(is.finite(means)))
  expect_false(all(abs(means - 1) < 1e-8))
})

test_that("nested_shrinkage reports implied regional coefficients", {
  skip_on_cran(); skip_on_ci(); skip_if_not_installed("INLA")
  sel <- get_sel(); mesh <- get_mesh(sel)
  m <- fit_mbm(sel, mesh, coupling.intercept = "unpooled", coupling.covariates = "nested_shrinkage")
  fe <- m$Summary[["Fixed effects"]]
  imp <- fe[grepl("RE_implied$", fe$coef), ]
  shared <- intersect(sel$Selected.Variables.Global, sel$Selected.Variables.Regional)
  expect_equal(nrow(imp), length(shared))
  expect_true(all(is.finite(imp$estimate)))
  expect_true(all(imp$`2.5%` <= imp$estimate & imp$estimate <= imp$`97.5%`))
  expect_true(all(imp$Coupling == "nested_shrinkage"))
  if(nrow(imp) > 1) expect_gt(stats::sd(imp$estimate), 0)
})

test_that("RW2 effects fit", {
  skip_on_cran(); skip_on_ci(); skip_if_not_installed("INLA")
  sel <- get_sel(); mesh <- get_mesh(sel)
  v <- sel$Selected.Variables.Regional[1]
  ce <- list(regional = setNames(list(list(model = "rw2", u = 0.5, alpha = 0.01)), v), default = "linear")
  expect_valid_fit(fit_mbm(sel, mesh, coupling.intercept = NULL, coupling.covariates = NULL,
                           covariate.effects = ce, priors = pri_re))
})

test_that("the same seed gives the same predictions", {
  skip_on_cran(); skip_on_ci(); skip_if_not_installed("INLA")
  sel <- get_sel(); mesh <- get_mesh(sel)
  # Exact reproducibility also requires a single thread: with n.threads > 1 the
  # parallel reduction order varies and predictions differ in the 6th decimal.
  m1 <- fit_mbm(sel, mesh, coupling.intercept = NULL, coupling.covariates = NULL, priors = pri_re, n.threads = 1)
  m2 <- fit_mbm(sel, mesh, coupling.intercept = NULL, coupling.covariates = NULL, priors = pri_re, n.threads = 1)
  expect_equal(pred_values(m1), pred_values(m2))
})

test_that("projections, cross-validation, summary and plot work", {
  skip_on_cran(); skip_on_ci(); skip_if_not_installed("INLA")
  sel <- get_sel(); mesh <- get_mesh(sel)
  m <- fit_mbm(sel, mesh, coupling.intercept = NULL, coupling.covariates = NULL, priors = pri_re,
               proj.new.env = TRUE, cv.folds = 2)
  expect_valid_fit(m)
  expect_gt(length(m$new.projections), 0)
  expect_length(m$CV$metric_folds, 2)
  expect_output(summary(m))
  p <- plot(m, which = "pred", layer = "mean")
  expect_true(inherits(p, "ggplot") || inherits(p, "patchwork") || is.null(p))
})
