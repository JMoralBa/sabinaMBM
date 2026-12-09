# Unit tests for internal helpers and for input validation that happens before
# any model is fitted. Nothing here calls INLA, so they run in seconds and are
# not skipped on CRAN or on CI runners.

test_that(".auc_binary returns NA when only one class is present", {
  p <- seq(0.1, 1, by = 0.1)
  expect_true(is.na(.auc_binary(rep(1, 10), p)))
  expect_true(is.na(.auc_binary(rep(0, 10), p)))
})

test_that(".auc_binary uses a fixed orientation and drops missing values", {
  y <- c(0, 0, 0, 0, 1, 1, 1, 1)
  p <- c(0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9)
  expect_equal(.auc_binary(y, p), 1)
  # A perfectly inverted predictor must score 0, not 1: pROC's automatic
  # direction would flip it and hide the error.
  expect_equal(.auc_binary(y, 1 - p), 0)
  # Missing observations and non-finite predictions are dropped, not counted.
  expect_equal(.auc_binary(c(y, 1, 0), c(p, NA, NaN)), 1)
  expect_equal(.auc_binary(c(y, NA), c(p, 0.5)), 1)
})

test_that(".pred_with_geometry replicates a location-free prediction", {
  locations <- sf::st_sf(
    id = 1:3,
    geometry = sf::st_sfc(sf::st_point(c(0, 0)), sf::st_point(c(1, 0)), sf::st_point(c(0, 1)))
  )
  out <- .pred_with_geometry(data.frame(mean = 0.5, sd = 0.1), locations)
  expect_s3_class(out, "sf")
  expect_identical(nrow(out), 3L)
  expect_true(all(out$mean == 0.5))
  # An sf input already carries its geometry and is returned unchanged.
  expect_identical(.pred_with_geometry(out, locations), out)
})

test_that(".signif_vars handles an empty summary.fixed", {
  # Every covariate effect is a random (iid/copy) term: summary.fixed is empty
  # and there is nothing to recover, so the helper must return NULL quietly.
  expect_null(.signif_vars(list(summary.fixed = NULL, summary.random = list())))
  expect_null(.signif_vars(list(summary.fixed = data.frame(), summary.random = list())))
})

test_that("DESCRIPTION declares the INLA repository", {
  d <- read.dcf(system.file("DESCRIPTION", package = "sabinaMBM"))
  expect_true("Additional_repositories" %in% colnames(d))
  expect_match(d[1, "Additional_repositories"], "inla.r-inla-download.org", fixed = TRUE)
})

test_that("bayesian_feedback stops when the global effect is dropped or RW2", {
  # Without a linear global effect there is no global posterior to transfer, so
  # the model must stop while building the formula instead of silently using
  # the placeholder prior.
  sel <- get_sel()
  v <- intersect(sel$Selected.Variables.Global, sel$Selected.Variables.Regional)[1]
  skip_if(is.na(v), "fixture has no covariate shared by both scales")
  mesh <- get_mesh(sel)
  bf_call <- function(effects) {
    do.call(MBM.Modelling, c(list(sel, spde.mesh = mesh,
                                  coupling.intercept = "bayesian_feedback",
                                  coupling.covariates = "bayesian_feedback",
                                  covariate.effects = effects,
                                  proj.new.env = FALSE, verbose = FALSE, n.threads = 1), pri))
  }
  expect_error(
    suppressWarnings(bf_call(list(global = setNames(list("drop"), v), default = "linear"))),
    "no global posterior"
  )
  # A regional RW2 curve has no linear coefficient to receive the transfer.
  expect_error(
    suppressWarnings(bf_call(list(regional = setNames(list(list(model = "rw2")), v), default = "linear"))),
    "Supported for 'linear' only"
  )
})
