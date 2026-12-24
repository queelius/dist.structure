# ==========================================================================
# Distribution interface: dist_structure IS-A dist
# ==========================================================================


test_that("series_dist objects are dists", {
  sys <- series_dist(iid_exp_components(3))
  expect_true(algebraic.dist::is_dist(sys))
  expect_s3_class(sys, "dist_structure")
  expect_s3_class(sys, "dist")
})


test_that("surv(series_dist) equals product of component survs", {
  # Series of 3 iid Exp(1): S_sys(t) = exp(-3t)
  sys <- series_dist(iid_exp_components(3, rate = 1))
  S <- algebraic.dist::surv(sys)
  for (ti in c(0.1, 0.5, 1.0, 2.0)) {
    expect_equal(S(ti), exp(-3 * ti), tolerance = 1e-10)
  }
})


test_that("surv(parallel_dist) equals 1 - product of component cdfs", {
  # Parallel of 3 iid Exp(1): F_sys(t) = (1 - exp(-t))^3, S = 1 - F
  sys <- parallel_dist(iid_exp_components(3, rate = 1))
  S <- algebraic.dist::surv(sys)
  for (ti in c(0.1, 0.5, 1.0, 2.0)) {
    expect_equal(S(ti), 1 - (1 - exp(-ti))^3, tolerance = 1e-10)
  }
})


test_that("cdf equals 1 - surv", {
  sys <- series_dist(iid_exp_components(2))
  S <- algebraic.dist::surv(sys)
  F_fn <- algebraic.dist::cdf(sys)
  for (ti in c(0.3, 0.7, 1.5)) {
    expect_equal(F_fn(ti), 1 - S(ti), tolerance = 1e-12)
  }
})


test_that("sampler returns the right number of samples", {
  sys <- series_dist(iid_exp_components(3, rate = 1))
  samp <- algebraic.dist::sampler(sys)
  withr::local_seed(1)
  x <- samp(100)
  expect_length(x, 100L)
  expect_true(all(x >= 0))
})


test_that("sampler of series iid Exp(rate) has approximately the right mean", {
  # Series of m iid Exp(rate) is Exp(m * rate). Mean = 1/(m*rate).
  m <- 3L
  rate <- 2
  sys <- series_dist(iid_exp_components(m, rate = rate))
  withr::local_seed(42)
  x <- algebraic.dist::sampler(sys)(10000)
  expected_mean <- 1 / (m * rate)
  expect_equal(mean(x), expected_mean, tolerance = 0.05)
})


test_that("sampler of parallel iid has mean close to harmonic-series formula", {
  # Max of m iid Exp(1): E[max] = 1 + 1/2 + ... + 1/m
  m <- 4L
  sys <- parallel_dist(iid_exp_components(m, rate = 1))
  withr::local_seed(42)
  x <- algebraic.dist::sampler(sys)(10000)
  expected_mean <- sum(1 / (1:m))
  expect_equal(mean(x), expected_mean, tolerance = 0.05)
})


test_that("surv consistent with reliability identity S_sys(t) = R(S(t))", {
  sys <- bridge_dist(iid_exp_components(5, rate = 1))
  S_sys <- algebraic.dist::surv(sys)
  for (ti in c(0.2, 0.8, 1.5)) {
    # Manual computation
    p <- exp(-ti)
    expected <- reliability(sys, p)
    expect_equal(S_sys(ti), expected, tolerance = 1e-10)
  }
})


test_that("mean, variance, density and quantiles hold for a general topology in any unit", {
  # The bridge lifetime is a mixture of order statistics of iid exponentials,
  # weighted by its signature, which gives the exact moments.
  signature <- c(0, 1/5, 3/5, 1/5, 0)
  os_mean <- cumsum(1 / (5:1))
  os_var <- cumsum(1 / (5:1)^2)
  exact_mean <- sum(signature * os_mean)
  exact_var <- sum(signature * (os_var + os_mean^2)) - exact_mean^2

  for (unit in c(1e-6, 1, 1e6)) {
    sys <- bridge_dist(iid_exp_components(5, rate = 1 / unit))
    expect_equal(mean(sys) / unit, exact_mean, tolerance = 1e-6)
    expect_equal(vcov(sys) / unit^2, exact_var, tolerance = 1e-6)

    p <- c(0.01, 0.5, 0.99)
    q <- algebraic.dist::inv_cdf(sys)(p)
    expect_equal(algebraic.dist::cdf(sys)(q), p, tolerance = 1e-8)
    expect_equal(stats::integrate(density(sys), q[1], q[3])$value, 0.98,
                 tolerance = 1e-5)
  }
})


test_that("moments and support follow components that are not lifetimes from zero", {
  sys <- series_dist(list(algebraic.dist::normal(100, 1),
                          algebraic.dist::normal(100, 1)))
  expect_equal(mean(sys), 100 - 1 / sqrt(pi), tolerance = 1e-8)
  expect_equal(vcov(sys), 1 - 1 / pi, tolerance = 1e-6)

  bounded <- parallel_dist(list(algebraic.dist::uniform_dist(1, 2),
                                algebraic.dist::uniform_dist(0, 3)))
  s <- algebraic.dist::sup(bounded)
  expect_equal(c(algebraic.dist::infimum(s), algebraic.dist::supremum(s)),
               c(1, 3))
})


test_that("moments of heavy-tailed systems are exact when finite and an error when not", {
  # k-th moment of the shorter-lived of n log-logistic components, scale 1
  shortest <- function(shape, k, n) (k / shape) * beta(k / shape, n - k / shape)
  longest <- function(shape, k) 2 * shortest(shape, k, 1) - shortest(shape, k, 2)
  pair <- function(shape) list(loglogistic(shape), loglogistic(shape))
  # The same parallel pair with and without its own surv() method
  any_of <- function(shape) coherent_dist(min_paths = list(1L, 2L), components = pair(shape))

  # In parallel the tail is that of one component, in series its square.
  for (parallel in list(function(b) parallel_dist(pair(b)), any_of)) {
    expect_equal(mean(parallel(1.01)), longest(1.01, 1), tolerance = 1e-6)
    expect_equal(vcov(parallel(2.01)), longest(2.01, 2) - longest(2.01, 1)^2,
                 tolerance = 1e-6)
    for (shape in c(0.99, 1)) expect_error(mean(parallel(shape)))
    for (shape in c(1.99, 2)) expect_error(vcov(parallel(shape)))
  }
  series <- function(b) series_dist(pair(b))
  expect_equal(mean(series(0.505)), shortest(0.505, 1, 2), tolerance = 1e-6)
  expect_equal(vcov(series(1.01)), shortest(1.01, 2, 2) - shortest(1.01, 1, 2)^2,
               tolerance = 1e-6)
  for (shape in c(0.495, 0.5)) expect_error(mean(series(shape)))
  for (shape in c(0.99, 1)) expect_error(vcov(series(shape)))

  # Light tails that vanish between two distances are not heavy
  far_apart <- parallel_dist(list(algebraic.dist::exponential(1),
                                  algebraic.dist::exponential(1e-3)))
  expect_equal(vcov(far_apart), 2 + 2e6 - 2 / 1.001^2 - mean(far_apart)^2,
               tolerance = 1e-6)
})
