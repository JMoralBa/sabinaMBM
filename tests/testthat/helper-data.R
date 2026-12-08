# fixtures
case_file <- function(f) testthat::test_path("fixtures", f)

get_sel <- function() {
  f <- case_file("mySelvars.rds")
  testthat::skip_if_not(file.exists(f), "test fixture not available")
  readRDS(f)
}

# coarse mesh
get_mesh <- function(sel) {
  if (is.null(.mbm_test_env$mesh)) {
    .mbm_test_env$mesh <- suppressWarnings(suppressMessages(
      create_mesh(nsdm_obj = sel, edge = c(4, 15), offset = c(2, 8), boundary.method = "raster_mask", plot = FALSE)))
  }
  .mbm_test_env$mesh
}
.mbm_test_env <- new.env()

pri <- list(shared.pcprior.range = c(15, 0.05), shared.pcprior.sigma = c(0.3, 0.01),
            regional.pcprior.range = c(1.5, 0.05), regional.pcprior.sigma = c(1.5, 0.01))
pri_re <- pri[c("regional.pcprior.range", "regional.pcprior.sigma")]

# fast fit
fit_mbm <- function(sel, mesh, ..., priors = pri) {
  args <- utils::modifyList(c(list(jmbm_obj = sel, spde.mesh = mesh, proj.new.env = FALSE, inla.int.strategy = "eb",
                                   n.threads = 2, seed = 1, verbose = FALSE), priors), list(...), keep.null = TRUE)
  suppressWarnings(suppressMessages(do.call(MBM.Modelling, args)))
}

pred_values <- function(m) {
  r <- terra::unwrap(m$current.projections$pred)
  r <- if ("mean" %in% names(r)) r[["mean"]] else r[[1]]
  terra::values(r, na.rm = TRUE)
}

expect_valid_fit <- function(m) {
  testthat::expect_s3_class(m, "jmbm.inlabru")
  v <- pred_values(m)
  testthat::expect_true(length(v) > 0)
  testthat::expect_true(all(v >= 0 & v <= 1))
  testthat::expect_false(is.null(m$Summary))
}
