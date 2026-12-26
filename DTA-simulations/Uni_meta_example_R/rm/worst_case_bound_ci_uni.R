# =====================================================================
#  Worst-case bias bounds, confidence intervals and P-values under
#  publication bias for the UNIVARIATE normal-normal random-effects model
#      y_i ~ N(theta, sigma_i^2),  sigma_i^2 = v_i + tau^2   (tau^2 fixed)
#
#  Univariate counterpart of R/worst_case_bound_ci.R.
#  It reuses the generic solvers of R/wc-gen.R (source that file first)
#      wc_solve(), wc_bias(), wc_ci(), wc_pvalue()
#  and only replaces the set-up, the point set and the driver:
#    - selection function a(y, sigma) unspecified; b(sigma) = P(selected | sigma)
#      non-increasing in sigma (the only ordering in one dimension)
#    - d_ik = h_i z_k with h_i = sigma_i^{-1} / Wbar, Wbar = mean(sigma_i^{-2})
#    - reparameterisation r_ik = p_ik / p_i, w_i = 1 / p_i
#    - constraint on the marginal selection probability p:
#        "A3#": mean(1 / p_i) = 1 / p   (default; convex: LP / SOCP, global optimum)
#        "A3" : mean(p_i) >= p           (Zhou et al., 2024; non-convex in w_i,
#               solved by the convex-concave procedure in wc-gen.R: local optimum,
#               never narrower than "A3#", and increasing with K)
#    - bias bounds, worst-case CI, worst-case P-values
#
#  Closed-form check: under "A3#", max bias = Copas & Jackson (2004) bound, cj_bound().
# =====================================================================

.check_wc_solver <- function() {
  if (!exists("wc_solve", mode = "function")) {
    stop(
      "source R/wc-gen.R as well (wc_solve(), wc_bias(), wc_ci(), wc_pvalue() are needed)"
    )
  }
  if (!"constraint" %in% names(formals(wc_solve))) {
    stop(
      "wc_solve() has no 'constraint' argument: source the current R/wc-gen.R ",
      "after R/worst_case_bound_ci.R"
    )
  }
}

# ---------------------------------------------------------------------
# Data (y, v) and GLS estimate with tau^2 fixed
# ---------------------------------------------------------------------

#' Input data: a data frame with columns
#'   y : effect estimate (e.g. log odds ratio)
#'   v : within-study variance of y
uni_prepare <- function(dat) {
  data.frame(y = dat$y, ssq = dat$v)
}

#' GLS estimate of theta with tau^2 fixed:  theta_hat = sum(w y) / sum(w), w = 1/(v + tau2)
gls_theta_uni <- function(d, tau2) {
  w <- 1 / (d$ssq + tau2)
  list(theta = sum(w * d$y) / sum(w), Wsum = sum(w), se = sqrt(1 / sum(w)))
}

# ---------------------------------------------------------------------
# Point set: sum w z = 0, sum w z^2 = 1 exactly
# ---------------------------------------------------------------------

make_points_uni <- function(K, type = c("sobol", "grid", "iid"), seed = 2000) {
  type <- match.arg(type)
  if (type == "sobol") {
    stopifnot(K %% 2 == 0)
    z <- qnorm(as.vector(
      qrng::sobol(K / 2, d = 1, randomize = "digital.shift", seed = seed)
    ))
    z <- c(z, -z) # symmetrise -> mean exactly 0
  } else if (type == "grid") {
    z <- qnorm((seq_len(K) - 0.5) / K) # deterministic midpoint quantiles
  } else {
    set.seed(seed)
    z <- rnorm(K)
    z <- z - mean(z)
  }
  z <- z / sqrt(mean(z^2)) # unit variance -> p = 1 reproduces the Wald CI
  list(z = z, omega = rep(1 / K, K), type = type)
}

# ---------------------------------------------------------------------
# Problem set-up (same structure as wc_setup(), with c = 1)
# ---------------------------------------------------------------------

#' var_extra: extra variance on the theta scale added to every s^2/N
#'            (e.g. uncertainty of tau^2); 0 reproduces the tau-fixed method.
wc_setup_uni <- function(d, fit, pts, var_extra = 0) {
  N <- nrow(d)
  sigsq <- d$ssq + fit$tau2
  ord <- order(sigsq) # ascending sigma -> w non-decreasing
  Wbar <- mean(1 / sigsq)
  h <- (1 / sqrt(sigsq)) / Wbar # h_i = sigma_i^{-1} / Wbar
  D <- outer(h[ord], pts$z) # N x K, d_ik = h_i z_k (sorted)
  list(
    D = D,
    omega = pts$omega,
    N = N,
    K = ncol(D),
    idx = sigsq[ord],
    ord = ord,
    est = fit$theta,
    cvec = 1,
    c0 = N * var_extra
  )
}

# ---------------------------------------------------------------------
# One-sided worst-case P-value for H0: theta <= theta0 vs H1: theta > theta0
#   P1 = Phi(-t*), t* = level at which the worst-case one-sided lower limit
#   reaches theta0. If even the bias-adjusted point estimate is <= theta0
#   (lower limit at t = 0), P1 >= 0.5 and 0.5 is returned as a lower bound.
# ---------------------------------------------------------------------

wc_pvalue_greater <- function(su, p, theta0 = 0, tmax = 20, tol = 1e-4, ...) {
  a <- su$est - theta0
  kap <- function(t) t / sqrt(su$N)
  inside <- function(t) {
    # lower limit <= theta0 ?
    lo <- wc_solve(su, p, sgn_u = -1, coef_s = -kap(t), ...)
    a + (-lo$ubar - kap(t) * lo$s) <= 0
  }
  if (inside(0)) {
    return(list(Tmin = 0, P = 0.5))
  }
  lo <- 0
  hi <- tmax
  if (!inside(hi)) {
    return(list(Tmin = hi, P = pnorm(-hi)))
  }
  while (hi - lo > tol) {
    mid <- (lo + hi) / 2
    if (inside(mid)) hi <- mid else lo <- mid
  }
  list(Tmin = hi, P = pnorm(-hi))
}

# ---------------------------------------------------------------------
# Closed-form Copas & Jackson (2004) bias bound (check for the LP)
#   max bias = sigma_bar phi(qnorm(p)) / p,  sigma_bar = mean(1/sigma) / mean(1/sigma^2)
# ---------------------------------------------------------------------

# cj_bound <- function(v, tau2, p) {
#   sig <- sqrt(v + tau2)
#   mean(1 / sig) / mean(1 / sig^2) * dnorm(qnorm(p)) / p
# }

# ---------------------------------------------------------------------
# Driver: all p
# ---------------------------------------------------------------------

#' dat   : data frame with y, v
#' tau2  : between-study variance (fixed, e.g. REML estimate)
#' theta : estimate used as theta_hat; default GLS with tau2
#' theta0: null value for the P-values (e.g. 0 for a log odds ratio)
#' constraint: "A3#" (mean(1/p_i) = 1/p) or "A3" (mean(p_i) >= p)
#' ...   : further arguments to wc_solve(), e.g. ccp_maxit, ccp_starts, spike_m (for "A3")
#' Output columns (theta scale):
#'   bias_L, bias_U : bias-corrected range  [theta_hat - max b, theta_hat - min b]
#'   ci_L, ci_U     : worst-case two-sided 100(1 - alpha)% CI
#'   ci1_L, ci1_U   : worst-case one-sided 100(1 - alpha)% limits (z_alpha)
#'   P              : worst-case two-sided P-value for H0: theta = theta0
#'   P1             : worst-case one-sided P-value for H0: theta <= theta0 (>= 0.5 reported as 0.5)
#'   cj_bound       : closed-form Copas-Jackson bias bound (should equal bias_max)
wc_uni_analysis <- function(
  dat,
  tau2,
  theta = NULL,
  p_grid = seq(1, 0.1, by = -0.1),
  K = 2000,
  points = "sobol",
  seed = 2026,
  variance = "conditional",
  alpha = 0.05,
  theta0 = 0,
  pvalue = FALSE,
  verbose = FALSE,
  constraint = c("A3#", "A3"),
  ...
) {
  constraint <- match.arg(constraint)
  .check_wc_solver()
  d <- uni_prepare(dat)
  g <- gls_theta_uni(d, tau2)
  fit <- list(
    theta = if (is.null(theta)) g$theta else theta,
    tau2 = tau2,
    se = g$se
  )
  pts <- make_points_uni(K, points, seed)
  su <- wc_setup_uni(d, fit, pts)
  out <- list()
  for (p in p_grid) {
    t0 <- Sys.time()
    bb <- wc_bias(su, p, variance = variance, constraint = constraint, ...)
    ci <- wc_ci(
      su,
      p,
      z = qnorm(1 - alpha / 2),
      variance = variance,
      constraint = constraint,
      ...
    )
    # ci1 <- wc_ci(su, p, z = qnorm(1 - alpha), variance = variance,
    #              constraint = constraint, ...)
    pv <- if (pvalue) {
      wc_pvalue(su, p, theta0, variance = variance, constraint = constraint, ...)
    } else {
      list(Tmin = NA, P = NA)
    }
    pv1 <- if (pvalue) {
      wc_pvalue_greater(
        su,
        p,
        theta0,
        variance = variance,
        constraint = constraint,
        ...
      )
    } else {
      list(Tmin = NA, P = NA)
    }
    row <- data.frame(
      p = p,
      K = K,
      points = points,
      variance = variance,
      constraint = constraint,
      tau2 = tau2,
      theta_hat = fit$theta,
      se = fit$se,
      bias_min = as.numeric(bb["umin"]),
      bias_max = as.numeric(bb["umax"]),
      # cj_bound = cj_bound(d$ssq, tau2, p),
      bias_L = fit$theta - as.numeric(bb["umax"]),
      bias_U = fit$theta - as.numeric(bb["umin"]),
      ci_L = fit$theta + ci$L,
      ci_U = fit$theta + ci$U,
      # ci1_L = fit$theta + ci1$L,
      # ci1_U = fit$theta + ci1$U,
      Tmin = pv$Tmin,
      P = pv$P,
      # Tmin1 = pv1$Tmin,
      # P1 = pv1$P,
      status.min = ci$status[1],
      status.max = ci$status[2],
      #paste(c(bb[c("status_min", "status_max")], ci$status, ci1$status), collapse = ""),
      sec = as.numeric(difftime(Sys.time(), t0, units = "secs"))
    )
    if (verbose) {
      cat(sprintf(
        "%s p=%.1f  bias max %.4f  CI [%.4f, %.4f]  P=%.4f  %.1fs\n",
        constraint,
        p,
        row$bias_max,
        row$ci_L,
        row$ci_U,
        row$P,
        row$sec
      ))
    }
    out[[length(out) + 1]] <- row
  }
  res <- do.call(rbind, out)
  attr(res, "fit") <- fit
  res
}
