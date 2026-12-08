test_that("jmbm_obj must be an nsdm.vinput object", {
  expect_error(MBM.Modelling(jmbm_obj = list()), "nsdm.vinput")
})

test_that("invalid coupling.intercept is rejected", {
  sel <- get_sel()
  expect_error(MBM.Modelling(sel, coupling.intercept = "foo", verbose = FALSE), "coupling.intercept")
})

test_that("SPDE priors require a mesh", {
  sel <- get_sel()
  expect_error(MBM.Modelling(sel, regional.pcprior.range = c(1.5, 0.05), regional.pcprior.sigma = c(1.5, 0.01),
                             verbose = FALSE), "spde.mesh")
})

test_that("incomplete prior pairs are rejected", {
  sel <- get_sel(); mesh <- get_mesh(sel)
  expect_error(MBM.Modelling(sel, spde.mesh = mesh, regional.pcprior.range = c(1.5, 0.05), verbose = FALSE),
               "Incomplete priors")
  expect_error(MBM.Modelling(sel, spde.mesh = mesh, shared.pcprior.sigma = c(0.3, 0.01), verbose = FALSE),
               "Incomplete priors")
})

test_that("S_shared is not allowed in regional-only models", {
  sel <- get_sel(); mesh <- get_mesh(sel)
  expect_error(do.call(MBM.Modelling, c(list(sel, spde.mesh = mesh, coupling.intercept = NULL,
                                             coupling.covariates = NULL, verbose = FALSE), pri)), "not allowed")
})

test_that("invalid seed is rejected", {
  sel <- get_sel()
  expect_error(MBM.Modelling(sel, seed = -3, verbose = FALSE), "seed")
  expect_error(MBM.Modelling(sel, seed = 1.5, verbose = FALSE), "seed")
})

test_that("invalid covariate.effects entries are rejected", {
  sel <- get_sel()
  expect_error(MBM.Modelling(sel, covariate.effects = list(foo = "linear"), verbose = FALSE), "Invalid entries")
})

test_that("bayesian_feedback cannot be mixed with other couplings", {
  sel <- get_sel()
  expect_error(MBM.Modelling(sel, coupling.intercept = "bayesian_feedback", coupling.covariates = "unpooled",
                             verbose = FALSE), "bayesian_feedback")
})

test_that("create_mesh requires an nsdm.vinput object and returns a mesh", {
  expect_error(create_mesh(list()), "nsdm.vinput")
  sel <- get_sel()
  mesh <- get_mesh(sel)
  expect_true(inherits(mesh, c("inla.mesh", "fm_mesh_2d")))
  expect_gt(mesh$n, 0)
})
