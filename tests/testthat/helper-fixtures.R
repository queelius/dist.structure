# ==========================================================================
# Test fixtures
# ==========================================================================

iid_exp_components <- function(m, rate = 1) {
  replicate(m, algebraic.dist::exponential(rate), simplify = FALSE)
}


# Log-logistic lifetime with scale 1: P(T > t) = 1 / (1 + t^shape). The mean is
# finite for shape > 1 and the variance for shape > 2.
loglogistic <- function(shape) {
  structure(list(shape = shape),
            class = c("test_loglogistic", "univariate_dist", "continuous_dist",
                      "dist"))
}
registerS3method(
  "surv", "test_loglogistic",
  function(x, ...) function(t, ...) 1 / (1 + pmax(t, 0)^x$shape),
  envir = asNamespace("algebraic.dist"))
registerS3method(
  "sup", "test_loglogistic",
  function(x) algebraic.dist::interval$new(0, Inf),
  envir = asNamespace("algebraic.dist"))
registerS3method(
  "sampler", "test_loglogistic",
  function(x, ...) function(n = 1, ...) (1 / stats::runif(n) - 1)^(1 / x$shape),
  envir = asNamespace("algebraic.dist"))
