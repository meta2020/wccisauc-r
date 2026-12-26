## =====================================================================
##  Worst-case bias bounds, confidence intervals and P-values under
##  publication bias for the UNIVARIATE normal-normal random-effects model
##      y_i ~ N(theta, sigma_i^2),  sigma_i^2 = v_i + tau^2   (tau^2 fixed)
##  theta_hat, its SE and tau^2 come from metafor::rma.uni().
##
##  Univariate counterpart of R/worst_case_bound_ci.R.
##  It reuses the generic solvers of R/wc-gen.R (source that file first)
##      wc_solve(), wc_bias(), wc_ci(), wc_pvalue()
##  and only replaces the set-up, the point set and the driver:
##    - selection function a(y, sigma) unspecified; b(sigma) = P(selected | sigma)
##      non-increasing in sigma (the only ordering in one dimension)
##    - d_ik = h_i z_k with h_i = sigma_i^{-1} / Wbar, Wbar = mean(sigma_i^{-2})
##    - reparameterisation r_ik = p_ik / p_i, w_i = 1 / p_i
##    - constraint on the marginal selection probability p:
##        "A3#": mean(1 / p_i) <= 1 / p   (default; convex: LP / SOCP, global optimum;
##               equality gives the same optimum, Proposition 2(d))
##        "A3" : mean(p_i) >= p           (Zhou et al., 2024; non-convex in w_i,
##               solved by the convex-concave procedure in wc-gen.R: local optimum,
##               never narrower than "A3#", and increasing with K)
##    - bias bounds, worst-case CI and worst-case P-value,
##      two-sided or one-sided (alternative = "two.sided", "greater", "less")
## =====================================================================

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

## ---------------------------------------------------------------------
## Data (y, v) and the random-effects estimate from metafor::rma.uni()
## ---------------------------------------------------------------------

##' Input data: a data frame with columns
##'   y : effect estimate (e.g. log odds ratio)
##'   v : within-study variance of y
uni_prepare <- function(dat) {
  data.frame(y = dat$y, ssq = dat$v)
}

##' Random-effects meta-analysis with metafor::rma.uni()
##'   tau2 = NULL   : tau^2 estimated by `method` ("ML", "REML", "DL", ...)
##'   tau2 = number : tau^2 fixed at this value (e.g. 0 for the common-effect model)
##' theta_hat = sum(w y) / sum(w), w = 1/(v + tau2), and se = sqrt(1 / sum(w)),
##' as used by the worst-case method.
meta_fit_uni <- function(d, tau2 = NULL, method = "ML") {
  if (!requireNamespace("metafor", quietly = TRUE)) {
    stop("package 'metafor' is needed")
  }
  m <- if (is.null(tau2)) {
    metafor::rma.uni(yi = d$y, vi = d$ssq, method = method)
  } else {
    metafor::rma.uni(yi = d$y, vi = d$ssq, tau2 = tau2)
  }
  list(
    theta = as.numeric(m$b),
    se = as.numeric(m$se),
    tau2 = as.numeric(m$tau2),
    ci = c(as.numeric(m$ci.lb), as.numeric(m$ci.ub)),
    method = if (is.null(tau2)) method else "tau2 fixed",
    rma = m
  )
}

## ---------------------------------------------------------------------
## Point set: sum w z = 0, sum w z^2 = 1 exactly
## ---------------------------------------------------------------------

make_points_uni <- function(K, type = c("sobol", "grid", "iid"), seed = 2000) {
  type <- match.arg(type)
  if (type == "sobol") {
    stopifnot(K %% 2 == 0)
    z <- qnorm(as.vector(
      qrng::sobol(K / 2, d = 1, randomize = "digital.shift", seed = seed)
    ))
    z <- c(z, -z) ## symmetrise -> mean exactly 0
  } else if (type == "grid") {
    z <- qnorm((seq_len(K) - 0.5) / K) ## deterministic midpoint quantiles
  } else {
    set.seed(seed)
    z <- rnorm(K)
    z <- z - mean(z)
  }
  z <- z / sqrt(mean(z^2)) ## unit variance -> p = 1 reproduces the Wald CI
  list(z = z, omega = rep(1 / K, K), type = type)
}

## ---------------------------------------------------------------------
## Problem set-up (same structure as wc_setup(), with c = 1)
## ---------------------------------------------------------------------

##' var_extra: extra variance on the theta scale added to every s^2/N
##'            (e.g. uncertainty of tau^2); 0 reproduces the tau-fixed method.
wc_setup_uni <- function(d, fit, pts, var_extra = 0) {
  N <- nrow(d)
  sigsq <- d$ssq + fit$tau2
  ord <- order(sigsq) ## ascending sigma -> w non-decreasing
  Wbar <- mean(1 / sigsq)
  h <- (1 / sqrt(sigsq)) / Wbar ## h_i = sigma_i^{-1} / Wbar
  D <- outer(h[ord], pts$z) ## N x K, d_ik = h_i z_k (sorted)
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

## ---------------------------------------------------------------------
## One-sided worst-case P-values
##   "greater": H0: theta <= theta0 vs H1: theta > theta0
##              P = Phi(-t*), t* = level at which the worst-case one-sided
##              LOWER limit reaches theta0
##   "less":    H0: theta >= theta0 vs H1: theta < theta0
##              P = Phi(-t*), t* = level at which the worst-case one-sided
##              UPPER limit reaches theta0
##   If the limit at t = 0 (the bias-adjusted point estimate) is already on the
##   wrong side of theta0, P >= 0.5 and 0.5 is returned as a lower bound.
## ---------------------------------------------------------------------

wc_pvalue_one <- function(
  su,
  p,
  theta0 = 0,
  alternative = c("greater", "less"),
  tmax = 20,
  tol = 1e-4,
  ...
) {
  alternative <- match.arg(alternative)
  a <- su$est - theta0
  kap <- function(t) t / sqrt(su$N)
  inside <- function(t) {
    if (alternative == "greater") {
      ## lower limit <= theta0 ?
      lo <- wc_solve(su, p, sgn_u = -1, coef_s = -kap(t), ...)
      a + (-lo$ubar - kap(t) * lo$s) <= 0
    } else {
      ## upper limit >= theta0 ?
      hi <- wc_solve(su, p, sgn_u = +1, coef_s = -kap(t), ...)
      a + (-hi$ubar + kap(t) * hi$s) >= 0
    }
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

##' kept for backward compatibility
wc_pvalue_greater <- function(su, p, theta0 = 0, ...) {
  wc_pvalue_one(su, p, theta0, alternative = "greater", ...)
}

## ---------------------------------------------------------------------
## Driver: all p
## ---------------------------------------------------------------------

##' dat   : data frame with y, v
##' tau2  : between-study variance; NULL (default) = estimated by rma.uni(method = method),
##'         a number = fixed at that value. It is then treated as fixed by the worst-case method.
##' method: tau^2 estimator passed to metafor::rma.uni() when tau2 = NULL
##' theta : estimate used as theta_hat; default = rma.uni() estimate
##' theta0: null value for the P-values (e.g. 0 for a log odds ratio)
##' alternative:
##'   "two.sided": two-sided 100(1 - alpha)% WCCI [ci_L, ci_U] (z_{alpha/2})
##'                and two-sided P-value for H0: theta = theta0
##'   "greater"  : one-sided 100(1 - alpha)% WCCI [ci_L, Inf) (z_alpha)
##'                and P-value for H0: theta <= theta0 vs H1: theta > theta0
##'   "less"     : one-sided 100(1 - alpha)% WCCI (-Inf, ci_U] (z_alpha)
##'                and P-value for H0: theta >= theta0 vs H1: theta < theta0
##'                (e.g. a log odds ratio where benefit is negative)
##'   One-sided P-values >= 0.5 are reported as 0.5.
##' constraint: "A3#" (mean(1/p_i) <= 1/p) or "A3" (mean(p_i) >= p)
##' ...   : further arguments to wc_solve(), e.g. ccp_maxit, ccp_starts, spike_m (for "A3")
##' Output columns (theta scale):
##'   bias_L, bias_U : bias-corrected range  [theta_hat - max b, theta_hat - min b]
##'   ci_L, ci_U     : worst-case CI (one limit infinite if one-sided)
##'   Tmin, P        : worst-case test statistic and P-value (if pvalue = TRUE)
##' The rma.uni() fit is returned as attr(result, "fit")$rma.
wc_uni_analysis <- function(
  dat,
  tau2 = NULL,
  method = "ML",
  theta = NULL,
  p_grid = seq(1, 0.1, by = -0.1), ## sensitivy parameters
  K = 2000,
  points = "sobol",
  seed = 2026,
  variance = "unconditional", ## B2 - B1^2, as in Henmi, Copas & Eguchi (2007)
  alpha = 0.05,
  alternative = c("two.sided", "greater", "less"),
  theta0 = 0,
  pvalue = FALSE,
  verbose = FALSE,
  constraint = c("A3#", "A3"),
  ...
) {
  alternative <- match.arg(alternative)
  constraint <- match.arg(constraint)
  .check_wc_solver()
  d <- uni_prepare(dat)
  fit <- meta_fit_uni(d, tau2 = tau2, method = method) ## meta-analysis using rma
  if (!is.null(theta)) {
    fit$theta <- as.numeric(theta)
  }
  tau2 <- fit$tau2
  pts <- make_points_uni(K, points, seed)
  su <- wc_setup_uni(d, fit, pts)
  z <- if (alternative == "two.sided") {
    qnorm(1 - alpha / 2)
  } else {
    qnorm(1 - alpha)
  }
  kappa <- z / sqrt(su$N)
  out <- list()
  for (p in p_grid) {
    t0 <- Sys.time()
    bb <- wc_bias(su, p, variance = variance, constraint = constraint, ...)
    ## confidence limits: solve only the side(s) needed
    lo <- hi <- NULL
    if (alternative != "less") {
      lo <- wc_solve(
        su,
        p,
        sgn_u = -1,
        coef_s = -kappa,
        variance = variance,
        constraint = constraint,
        ...
      ) ## min -ubar - kappa s
    }
    if (alternative != "greater") {
      hi <- wc_solve(
        su,
        p,
        sgn_u = +1,
        coef_s = -kappa,
        variance = variance,
        constraint = constraint,
        ...
      ) ## min  ubar - kappa s
    }
    ci_L <- if (is.null(lo)) -Inf else fit$theta - lo$ubar - kappa * lo$s
    ci_U <- if (is.null(hi)) Inf else fit$theta - hi$ubar + kappa * hi$s
    pv <- if (!pvalue) {
      list(Tmin = NA, P = NA)
    } else if (alternative == "two.sided") {
      wc_pvalue(
        su,
        p,
        theta0,
        variance = variance,
        constraint = constraint,
        ...
      )
    } else {
      wc_pvalue_one(
        su,
        p,
        theta0,
        alternative = alternative,
        variance = variance,
        constraint = constraint,
        ...
      )
    }
    row <- data.frame(
      p = p,
      K = K,
      points = points,
      variance = variance,
      constraint = constraint,
      alternative = alternative,
      alpha = alpha,
      tau2_method = fit$method,
      tau2 = tau2,
      theta_hat = fit$theta,
      se = fit$se,
      bias_min = as.numeric(bb["umin"]),
      bias_max = as.numeric(bb["umax"]),
      bias_L = fit$theta - as.numeric(bb["umax"]),
      bias_U = fit$theta - as.numeric(bb["umin"]),
      ci_L = ci_L,
      ci_U = ci_U,
      Tmin = pv$Tmin,
      P = pv$P,
      status = paste(
        c(bb[c("status_min", "status_max")], lo$status, hi$status),
        collapse = ""
      ),
      sec = as.numeric(difftime(Sys.time(), t0, units = "secs"))
    )
    if (verbose) {
      cat(sprintf(
        "%s %s p=%.1f  bias [%.4f, %.4f]  CI [%.4f, %.4f]  P=%.3g  %.1fs\n",
        constraint,
        alternative,
        p,
        row$bias_L,
        row$bias_U,
        row$ci_L,
        row$ci_U,
        row$P,
        row$sec
      ))
    }
    out[[length(out) + 1]] <- row
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  attr(res, "fit") <- fit
  res
}
