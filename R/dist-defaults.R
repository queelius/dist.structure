# ==========================================================================
# Distribution defaults on `dist_structure`
# ==========================================================================
#
# System-level distribution methods composed from component distributions
# and topology. Implementors override for closed-form speed.
# ==========================================================================


#' System survival via reliability composition
#'
#' Returns a closure `function(t, ...)` where `surv(x)(t)` equals
#' `reliability(x, surv(component(x, j))(t) for each j)`. This is the
#' classical identity `S_sys(t) = R(S(t))` realized as a composition.
#'
#' @rdname dist_structure
#' @param x A [dist_structure] object.
#' @param ... Ignored.
#' @export
surv.dist_structure <- function(x, ...) {
  m <- ncomponents(x)
  comp_surv_fns <- lapply(seq_len(m), function(j) {
    algebraic.dist::surv(component(x, j))
  })
  function(t, ...) {
    vapply(t, function(ti) {
      ps <- vapply(comp_surv_fns, function(S_j) S_j(ti), numeric(1L))
      reliability(x, ps)
    }, numeric(1L))
  }
}


#' System CDF: `1 - surv(x)(t)`
#'
#' @rdname dist_structure
#' @export
cdf.dist_structure <- function(x, ...) {
  S <- algebraic.dist::surv(x)
  function(t, ...) 1 - S(t, ...)
}


#' System sampler via component samplers and system_lifetime
#'
#' Returns a closure `function(n, ...)` that draws `n` system lifetimes by
#' sampling each component independently and applying [system_lifetime()]
#' to combine.
#'
#' @rdname dist_structure
#' @export
sampler.dist_structure <- function(x, ...) {
  m <- ncomponents(x)
  comp_samplers <- lapply(seq_len(m), function(j) {
    algebraic.dist::sampler(component(x, j))
  })
  function(n, ...) {
    comp_matrix <- sample_component_matrix(comp_samplers, n)
    apply(comp_matrix, 1L, function(times) system_lifetime(x, times))
  }
}


#' System support, density, quantiles, mean and variance
#'
#' The remaining distribution methods are also derived from the components
#' and the topology:
#'
#' - `sup()`: the interval between the system lifetimes obtained when every
#'   component sits at the lower, or upper, end of its own support.
#' - `density()`: the sum over components of the component density times the
#'   probability that the component is critical, which is exact.
#' - `inv_cdf()`: the time at which `surv(x)` crosses `1 - p`, found
#'   numerically.
#' - `mean()` and `vcov()`: integrals of the survival function between
#'   quantiles, so the unit of time does not affect their accuracy. They stop
#'   with an error when the mean or the variance is infinite. That is judged from
#'   how fast the survival function of each component falls far in its tail. For
#'   example, two components whose survival falls like `1 / t^2` have an infinite
#'   variance in parallel and a finite one in series. For some very heavy tails
#'   the mean or variance is finite but the integral cannot be computed, and that
#'   is an error too.
#'
#' @rdname dist_structure
#' @importFrom algebraic.dist sup
#' @export
sup.dist_structure <- function(x) {
  components <- lapply(seq_len(ncomponents(x)), function(j) component(x, j))
  # The lifetime increases with every component lifetime, and equals the
  # longest-lasting minimal path, where a path lasts as long as its weakest
  # component.
  system_at <- function(times) {
    max(vapply(min_paths(x), function(P) min(times[P]), numeric(1L)))
  }
  bound <- function(end) {
    system_at(vapply(components, function(d) end(algebraic.dist::sup(d)),
                     numeric(1L)))
  }
  algebraic.dist::interval$new(lower = bound(algebraic.dist::infimum),
                               upper = bound(algebraic.dist::supremum))
}


#' @rdname dist_structure
#' @importFrom stats density
#' @export
density.dist_structure <- function(x, ...) {
  idx <- seq_len(ncomponents(x))
  components <- lapply(idx, function(j) component(x, j))
  surv_fns <- lapply(components, algebraic.dist::surv)
  dens_fns <- lapply(components, stats::density)
  critical <- lapply(idx, function(j) critical_states(x, j))
  function(t, log = FALSE, ...) {
    vals <- vapply(t, function(ti) {
      S <- vapply(surv_fns, function(S_j) S_j(ti), numeric(1L))
      f <- vapply(dens_fns, function(f_j) f_j(ti), numeric(1L))
      p_critical <- vapply(idx, function(j) {
        sum(state_probabilities(critical[[j]], S[-j], 1 - S[-j]))
      }, numeric(1L))
      sum(f * p_critical)
    }, numeric(1L))
    if (isTRUE(log)) log(vals) else vals
  }
}


#' @rdname dist_structure
#' @importFrom algebraic.dist inv_cdf
#' @export
inv_cdf.dist_structure <- function(x, ...) {
  S <- algebraic.dist::surv(x)
  support <- algebraic.dist::sup(x)
  lower <- algebraic.dist::infimum(support)
  upper <- algebraic.dist::supremum(support)
  # Search on a scale that covers every order of magnitude: log time above a
  # finite lower bound, and a signed log when there is none.
  time_at <- if (is.finite(lower)) {
    function(y) min(lower + exp(y), upper)
  } else {
    function(y) min(sinh(y), upper)
  }
  quantile_at <- function(p) {
    if (is.na(p) || p < 0 || p > 1) return(NaN)
    if (p == 0) return(lower)
    if (p == 1) return(upper)
    excess <- function(y) S(time_at(y)) - (1 - p)
    lo <- -1
    while (lo > -700 && excess(lo) < 0) lo <- 2 * lo
    hi <- 1
    while (hi < 700 && excess(hi) > 0) hi <- 2 * hi
    if (excess(lo) < 0) return(lower)
    if (excess(hi) > 0) return(upper)
    time_at(stats::uniroot(excess, c(lo, hi), tol = 1e-12)$root)
  }
  function(p, ...) vapply(p, quantile_at, numeric(1L))
}


# Internal: integral of weight(|t - center|) * P(T is further from the center
# than t, on the same side), returned separately below and above `center`.
# With weight 1 the difference of the two sides is E[T] - center; with weight
# 2d their sum is E[(T - center)^2].
tail_integrals <- function(x, center, quantiles, weight) {
  S <- algebraic.dist::surv(x)
  support <- algebraic.dist::sup(x)
  lower <- algebraic.dist::infimum(support)
  upper <- algebraic.dist::supremum(support)
  spread <- diff(range(quantiles))
  # Survival values carry rounding error of about 1e-16, so an error that is
  # negligible next to the spread of the distribution is accepted.
  abs_tol <- 1e-10 * spread * weight(spread)
  # Sum over the pieces between consecutive break points, each measured in
  # spreads from `center` so that infinite pieces and units are harmless.
  integral <- function(f, from, to) {
    inside <- quantiles[quantiles > from & quantiles < to]
    breaks <- (c(from, inside, to) - center) / spread
    pieces <- Map(function(a, b) {
      stats::integrate(function(u) f(center + spread * u) * spread, a, b,
                       subdivisions = 1000L, rel.tol = 1e-8,
                       abs.tol = abs_tol)$value
    }, breaks[-length(breaks)], breaks[-1L])
    sum(unlist(pieces))
  }
  c(below = if (lower < center) {
      integral(function(t) weight(center - t) * (1 - S(t)), lower, center)
    } else 0,
    above = if (upper > center) {
      integral(function(t) weight(t - center) * S(t), center, upper)
    } else 0)
}


# Internal: the power a for which a tail probability falls like d^-a far out, or
# Inf if it falls faster than any power that matters here. `tail_prob(d)` is the
# probability beyond the distance d, and `spread` sets the scale.
tail_index <- function(tail_prob, spread) {
  d <- spread * 10^c(seq(2, 20, by = 2), seq(28, 300, by = 8))
  d <- d[is.finite(d)]
  p <- vapply(d, function(di) {
    tryCatch(suppressWarnings(as.numeric(tail_prob(di))),
             error = function(e) NA_real_)
  }, numeric(1L))
  # A numerical survival function can fail this far out. Stop at the first sign.
  falling <- cumprod(!is.na(p) & p <= c(1, p[-length(p)])) == 1
  d <- d[falling]
  p <- p[falling]
  # A survival computed as 1 - cdf has rounding error of about 1e-16, and
  # numbers below 1e-300 lose digits.
  exact <- which(p > 1e-13 | (p > 1e-300 & p < 1e-17))
  if (length(exact) < 2L) return(Inf)
  last <- exact[length(exact)]
  previous <- exact[length(exact) - 1L]
  slope <- log(p[previous] / p[last]) / log(d[last] / d[previous])
  # A light tail can drop to 0 between two distances, so the slope before the
  # drop says little. The drop itself then gives a lower bound.
  zero <- which(p == 0)
  drop <- if (length(zero) == 0L) {
    -Inf
  } else {
    log(p[last] / 1e-16) / log(d[zero[1L]] / d[last])
  }
  max(slope, drop)
}


# Internal: stop unless E|T|^order is finite. The system outlasts t if all
# components of some minimal path do, so its tail falls as fast as that of the
# slowest path, and along a path the indices of the components add up. On the
# left the same holds for minimal cuts.
require_finite_moment <- function(x, order, center, spread) {
  components <- lapply(seq_len(ncomponents(x)), function(j) {
    component_survival(component(x, j))
  })
  slowest <- function(sets, tail_of) {
    index <- vapply(components, function(S) tail_index(tail_of(S), spread),
                    numeric(1L))
    min(vapply(sets, function(set) sum(index[set]), numeric(1L)))
  }
  support <- algebraic.dist::sup(x)
  if (is.infinite(algebraic.dist::supremum(support))) {
    stop_if_infinite(slowest(min_paths(x), function(S) function(d) S(center + d)),
                     order)
  }
  if (is.infinite(algebraic.dist::infimum(support))) {
    stop_if_infinite(slowest(min_cuts(x), function(S) function(d) 1 - S(center - d)),
                     order)
  }
}


# Internal: a tail that falls like d^-index has moments of lower order only.
stop_if_infinite <- function(index, order) {
  if (index <= order + 1e-6) {
    stop("The ", c("mean", "variance")[order], " of this system is infinite or ",
         "undefined, because its distribution has too heavy a tail.",
         call. = FALSE)
  }
}


# Break points between which the survival function is integrated.
bulk_quantiles <- function(x) {
  algebraic.dist::inv_cdf(x)(c(0.001, 0.05, 0.5, 0.95, 0.999))
}


#' @rdname dist_structure
#' @export
mean.dist_structure <- function(x, ...) {
  q <- bulk_quantiles(x)
  require_finite_moment(x, 1, q[3L], diff(range(q)))
  sides <- tail_integrals(x, q[3L], q, function(d) 1)
  q[3L] + sides[["above"]] - sides[["below"]]
}


#' @rdname dist_structure
#' @param object A [dist_structure] object.
#' @importFrom stats vcov
#' @export
vcov.dist_structure <- function(object, ...) {
  q <- bulk_quantiles(object)
  require_finite_moment(object, 2, q[3L], diff(range(q)))
  sum(tail_integrals(object, mean(object), q, function(d) 2 * d))
}
