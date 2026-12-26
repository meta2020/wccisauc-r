# =====================================================================
#  Worst-case confidence intervals and P-values for the SROC curve / SAUC
#  under publication bias (draft: biometrics_sauc_pb.tex)
#
#  Implements Sections 3.1-3.5 of the draft:
#    - Reitsma model fitted by mixmeta::mixmeta(method = "ml");
#      Omega is then fixed at its ML estimate
#    - symmetrised + whitened randomised Sobol point set  (eq. moments)
#    - reparameterisation r_ik = p_ik / p_i, w_i = 1 / p_i  (F_p, D1'-D4')
#    - bias bounds (LP), worst-case CI (SOCP), worst-case P-value
#    - SROC bands and SAUC interval via Lemma 1 (no delta method)
#
#  Solver: ECOSolveR (CRAN), problem passed in ECOS standard conic form
#      min c'x  s.t.  A x = b,  h - G x in R_+^l x SOC(q)
#  Optional switches for the planned ablation:
#      variance = "conditional" (paper) | "unconditional"
#      points   = "sobol" (paper)       | "iid"
# =====================================================================

# suppressPackageStartupMessages({
#   library(ECOSolveR)
#   library(Matrix)
# })

# ---------------------------------------------------------------------
# Data (y1, y2, v1, v2), Reitsma model fit (mixmeta) and GLS helpers
# ---------------------------------------------------------------------

#' Input data: a data frame with columns
#'   y1, y2 : logit sensitivity / logit specificity
#'   v1, v2 : within-study variances of y1 / y2
#' (internally renamed to s1sq, s2sq)
dta_prepare <- function(dat) {
  data.frame(
    y1 = dat$y1,
    y2 = dat$y2,
    s1sq = dat$v1,
    s2sq = dat$v2
  )
}

#' Reitsma model by mixmeta::mixmeta(): bivariate random-effects meta-analysis
#' of (y1, y2) with within-study covariance diag(v1, v2).
#'   method: "ml" (default), "reml", ... (passed to mixmeta)
#' Returns theta (logit sens, logit spec), Omega (= Psi), vcov of theta, loglik.
meta_fit_dta <- function(dat, method = "ml") {
  if (!requireNamespace("mixmeta", quietly = TRUE)) {
    stop("package 'mixmeta' is needed")
  }
  d <- dta_prepare(dat)
  m <- mixmeta::mixmeta(
    cbind(y1, y2),
    S = cbind(s1sq, rep(0, nrow(d)), s2sq), # diag(v1, v2): (var1, cov, var2)
    data = d,
    method = method
  )
  Om <- unname(m$Psi)
  list(
    theta = unname(drop(m$coefficients)),
    Omega = Om,
    vcov = unname(m$vcov),
    loglik = as.numeric(m$logLik),
    converged = isTRUE(m$converged),
    method = method,
    mixmeta = m
  )
}

.Sigma_list <- function(d, Om) {
  lapply(seq_len(nrow(d)), function(i) {
    matrix(c(d$s1sq[i] + Om[1, 1], Om[1, 2], Om[1, 2], d$s2sq[i] + Om[2, 2]), 2)
  })
}

#' GLS estimate of theta with Omega fixed:  theta_hat = Wbar^{-1} mean(Sigma_i^{-1} y_i)
gls_theta <- function(d, Om) {
  a <- d$s1sq + Om[1, 1]
  b <- Om[1, 2]
  cc <- d$s2sq + Om[2, 2]
  det <- a * cc - b^2
  i11 <- cc / det
  i12 <- -b / det
  i22 <- a / det # Sigma_i^{-1}, vectorised over i
  W <- matrix(c(sum(i11), sum(i12), sum(i12), sum(i22)), 2)
  Wy <- c(sum(i11 * d$y1 + i12 * d$y2), sum(i12 * d$y1 + i22 * d$y2))
  list(theta = drop(solve(W, Wy)), Wsum = W)
}

# ---------------------------------------------------------------------
# SROC / SAUC  (Lemma 1: SAUC = A_lambda(gamma))
#   A_lambda() and sroc_curve() are defined in R/sauc.R; source that file too.
# ---------------------------------------------------------------------

# ---------------------------------------------------------------------
# Uncertainty of lambda_hat = tau12 / tau2^2  (delta method)
#   SAUC = A_lambda(theta1 - lambda theta2) depends on lambda to first order.
#   On the gamma scale the extra variance is  delta^2 Var(lambda_hat),
#   delta = (d SAUC / d lambda) / A'_lambda(gamma).
# ---------------------------------------------------------------------

#' delta = (dSAUC/dlambda) / A'_lambda(gamma), with dSAUC/dlambda = int F(1-F)(-theta2 - logit x) dx
lambda_delta <- function(theta, lambda) {
  g <- theta[1] - lambda * theta[2]
  Fx <- function(x) {
    plogis(g - lambda * qlogis(x))
  }
  Ap <- integrate(
    function(x) {
      Fx(x) * (1 - Fx(x))
    },
    0,
    1,
    rel.tol = 1e-10,
    subdivisions = 1000L
  )$value
  dS <- integrate(
    function(x) {
      Fx(x) * (1 - Fx(x)) * (-theta[2] - qlogis(x))
    },
    0,
    1,
    rel.tol = 1e-10,
    subdivisions = 1000L
  )$value
  dS / Ap
}

#' Var(lambda_hat) by the delta method from the information for (tau1^2, tau12, tau2^2).
#'   "fisher_ml"  : expected information, ML      I_ab = 1/2 sum_i tr(S_i^-1 D_a S_i^-1 D_b)
#'   "fisher_reml": expected information, REML    I_ab = 1/2 tr(P D_a P D_b)
#'   "hessian"    : numerical Hessian of the profile likelihood (Cholesky parameters)
var_lambda <- function(
  d,
  fit,
  method = c("fisher_ml", "fisher_reml", "hessian")
) {
  method <- match.arg(method)
  Om <- fit$Omega
  t12 <- Om[1, 2]
  t2 <- Om[2, 2]
  Dl <- list(
    matrix(c(1, 0, 0, 0), 2),
    matrix(c(0, 1, 1, 0), 2),
    matrix(c(0, 0, 0, 1), 2)
  )
  if (method == "hessian") {
    nll <- function(par) {
      L <- matrix(c(exp(par[1]), par[2], 0, exp(par[3])), 2)
      O <- L %*% t(L)
      th <- gls_theta(d, O)$theta
      a <- d$s1sq + O[1, 1]
      b <- O[1, 2]
      cc <- d$s2sq + O[2, 2]
      det <- a * cc - b^2
      e1 <- d$y1 - th[1]
      e2 <- d$y2 - th[2]
      0.5 * sum(log(det) + (cc * e1^2 - 2 * b * e1 * e2 + a * e2^2) / det)
    }
    L <- t(chol(Om))
    par <- c(log(L[1, 1]), L[2, 1], log(L[2, 2]))
    V <- try(solve(optimHess(par, nll)), silent = TRUE)
    if (inherits(V, "try-error")) {
      return(NA)
    }
    lamf <- function(q) {
      l1 <- exp(q[1])
      l2 <- q[2]
      l3 <- exp(q[3])
      l1 * l2 / (l2^2 + l3^2)
    }
    gr <- sapply(1:3, function(j) {
      e <- replace(numeric(3), j, 1e-5)
      (lamf(par + e) - lamf(par - e)) / 2e-5
    })
    return(drop(t(gr) %*% V %*% gr))
  }
  Si <- .Sigma_list(d, Om)
  Sinv <- lapply(Si, solve)
  I <- matrix(0, 3, 3)
  if (method == "fisher_ml") {
    for (S in Sinv) {
      for (a in 1:3) {
        for (b in a:3) {
          I[a, b] <- I[a, b] + 0.5 * sum(diag(S %*% Dl[[a]] %*% S %*% Dl[[b]]))
        }
      }
    }
  } else {
    N <- nrow(d)
    Vinv <- as.matrix(Matrix::bdiag(Sinv))
    X <- kronecker(rep(1, N), diag(2))
    P <- Vinv - Vinv %*% X %*% solve(t(X) %*% Vinv %*% X, t(X) %*% Vinv)
    Db <- lapply(Dl, function(D) {
      kronecker(diag(N), D)
    })
    for (a in 1:3) {
      for (b in a:3) {
        I[a, b] <- 0.5 * sum(diag(P %*% Db[[a]] %*% P %*% Db[[b]]))
      }
    }
  }
  I[lower.tri(I)] <- t(I)[lower.tri(I)]
  V <- try(solve(I), silent = TRUE)
  if (inherits(V, "try-error")) {
    return(NA)
  }
  gr <- c(0, 1 / t2, -t12 / t2^2)
  drop(t(gr) %*% V %*% gr)
}

# ---------------------------------------------------------------------
# Point set (eq. moments): sum w z = 0, sum w z z' = I exactly
# ---------------------------------------------------------------------

make_points <- function(K, type = c("sobol", "iid"), seed = 2000) {
  type <- match.arg(type)
  if (type == "sobol") {
    stopifnot(K %% 2 == 0)
    U <- qrng::sobol(K / 2, d = 2, randomize = "digital.shift", seed = seed)
    Z <- qnorm(U)
    Z <- rbind(Z, -Z) # symmetrise -> mean exactly 0
    S <- crossprod(Z) / K
    e <- eigen(S, symmetric = TRUE)
    Z <- Z %*% (e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors)) # whiten
  } else {
    set.seed(seed)
    Z <- matrix(rnorm(2 * K), K, 2) # no symmetrisation / whitening
  }
  list(Z = Z, omega = rep(1 / K, K), type = type)
}

# ---------------------------------------------------------------------
# Problem set-up for a contrast c
# ---------------------------------------------------------------------

#' assumption: 1 = (beta1,beta2)=(1,1); 2 = (1,0); 3 = (0,1)
#' var_extra: extra variance on the c'theta scale added to every s^2/N (e.g. delta^2 Var(lambda_hat));
#'            0 reproduces the Omega-fixed method.
wc_setup <- function(d, fit, cvec, pts, assumption = 3, var_extra = 0) {
  beta <- switch(
    as.character(assumption),
    "1" = c(1, 1), ## selection driven by lnDOR
    "2" = c(1, 0), ## selection driven by Se
    "3" = c(0, 1) ## selection driven by Sp
  )
  Om <- fit$Omega
  N <- nrow(d)
  sig1sq <- d$s1sq + Om[1, 1]
  sig2sq <- d$s2sq + Om[2, 2]
  idx <- beta[1] * sig1sq + beta[2] * sig2sq
  ord <- order(idx) # ascending index -> w non-decreasing
  Si <- .Sigma_list(d, Om)
  Wbar <- Reduce(`+`, lapply(Si, solve)) / N
  a <- solve(Wbar, cvec) # Wbar^{-1} c
  H <- t(sapply(Si, function(S) {
    # h_i = Sigma_i^{-1/2} Wbar^{-1} c
    e <- eigen(S, symmetric = TRUE)
    drop(e$vectors %*% diag(1 / sqrt(e$values)) %*% t(e$vectors) %*% a)
  }))
  D <- H[ord, , drop = FALSE] %*% t(pts$Z) # N x K, d_ik = h_i' z_k (sorted)
  list(
    D = D,
    omega = pts$omega,
    N = N,
    K = ncol(D),
    idx = idx[ord],
    ord = ord,
    est = sum(cvec * fit$theta),
    cvec = cvec,
    c0 = N * var_extra
  ) # s^2 -> s^2 + c0 (still an SOCP)
}

# ---------------------------------------------------------------------
# wc_solve(), wc_bias(), wc_ci() and wc_pvalue() are defined in R/wc-gen.R,
# which supports both constraint = "A3#" (convex) and constraint = "A3".
# Source R/wc-gen.R together with this file.
# ---------------------------------------------------------------------

# ---------------------------------------------------------------------
# Driver: all p for one assumption, SAUC-scale output
# ---------------------------------------------------------------------

#' dat                  : data frame with y1, y2, v1, v2
#' method               : estimation method of mixmeta::mixmeta() ("ml" default, "reml", ...)
#' theta1, theta2       : (logit sens, logit spec) used as theta_hat;
#'                        NULL (default) = mixmeta estimate
#' tau11, tau22, tau12  : between-study variances / covariance (Omega), on the variance scale;
#'                        NULL (default) = mixmeta estimate (Psi). Omega is then held fixed.
#'                        Any value supplied overrides the mixmeta estimate.
#' lambda               : SROC slope; NULL (default) = tau12 / tau22
#' alternative          : test of H0: SAUC = 0.5, i.e. gamma = 0 (Lemma 1)
#'   "two.sided": two-sided 100(1 - alpha)% WCCI [ci_L, ci_U] (z_{alpha/2});
#'                P for H0: SAUC = 0.5
#'   "greater"  : one-sided 100(1 - alpha)% WCCI [ci_L, Inf) (z_alpha),
#'                i.e. SAUC in [SAUC_ciL, 1];
#'                P for H0: SAUC <= 0.5 vs H1: SAUC > 0.5 (better than chance)
#'   "less"     : one-sided 100(1 - alpha)% WCCI (-Inf, ci_U] (z_alpha),
#'                i.e. SAUC in [0, SAUC_ciU];
#'                P for H0: SAUC >= 0.5 vs H1: SAUC < 0.5
#'   One-sided P-values >= 0.5 are reported as 0.5.
#' The mixmeta fit is returned as attr(result, "fit")$mixmeta.
wc_sauc_analysis <- function(
  dat,
  method = "ml",
  theta1 = NULL,
  theta2 = NULL,
  tau11 = NULL,
  tau22 = NULL,
  tau12 = NULL,
  p_grid = seq(1, 0.1, by = -0.1),
  K = 2000,
  assumptions = 1:3,
  points = "sobol",
  seed = 2026,
  variance = "conditional",
  lambda = NULL,
  alpha = 0.05,
  alternative = c("two.sided", "greater", "less"),
  pvalue = FALSE,
  verbose = FALSE,
  lambda_var = c("none", "fisher_ml", "fisher_reml", "hessian"),
  constraint = c("A3#", "A3"),
  ...
) {
  # ...: further arguments to wc_solve(), e.g. ccp_maxit, ccp_starts, spike_m (for "A3")
  lambda_var <- match.arg(lambda_var)
  constraint <- match.arg(constraint)
  alternative <- match.arg(alternative)
  if (
    !exists("wc_solve", mode = "function") ||
      !exists("wc_pvalue_one", mode = "function")
  ) {
    stop(
      "source the current R/wc-gen.R as well ",
      "(wc_solve(), wc_bias(), wc_pvalue(), wc_pvalue_one())"
    )
  }
  if (!exists("A_lambda", mode = "function")) {
    stop("source R/sauc.R as well (A_lambda() is needed)")
  }
  d <- dta_prepare(dat)

  # ---- Reitsma model by mixmeta; user-supplied values override the estimates
  mf <- meta_fit_dta(dat, method = method)
  if (!mf$converged) {
    warning("mixmeta did not converge")
  }
  if (is.null(theta1)) {
    theta1 <- mf$theta[1]
  }
  if (is.null(theta2)) {
    theta2 <- mf$theta[2]
  }
  if (is.null(tau11)) {
    tau11 <- mf$Omega[1, 1]
  }
  if (is.null(tau22)) {
    tau22 <- mf$Omega[2, 2]
  }
  if (is.null(tau12)) {
    tau12 <- mf$Omega[1, 2]
  }
  if (is.null(lambda)) {
    lambda <- tau12 / tau22
  }
  Om <- matrix(c(tau11, tau12, tau12, tau22), 2, 2)
  if (any(eigen(Om, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
    stop(sprintf(
      "Omega is not PD: tau11=%.4g tau22=%.4g tau12=%.4g (rho=%.4g)",
      tau11,
      tau22,
      tau12,
      tau12 / sqrt(tau11 * tau22)
    ))
  }
  fit <- list(
    theta = c(theta1, theta2),
    Omega = Om,
    loglik = mf$loglik,
    tau1sq = tau11,
    tau12 = tau12,
    tau2sq = tau22,
    method = method,
    mixmeta = mf$mixmeta
  )

  ctil <- c(1, -lambda)
  gamma_hat <- sum(ctil * fit$theta)
  var_extra <- 0
  v_lam <- NA
  delta <- NA
  if (lambda_var != "none") {
    # uncertainty of lambda_hat (delta method)
    v_lam <- var_lambda(d, fit, lambda_var)
    delta <- lambda_delta(fit$theta, lambda)
    if (
      !is.finite(v_lam) ||
        v_lam < 0
    ) {
      stop("Var(lambda_hat) could not be computed")
    }
    var_extra <- delta^2 * v_lam
  }
  pts <- make_points(K, points, seed)
  z <- if (alternative == "two.sided") {
    qnorm(1 - alpha / 2)
  } else {
    qnorm(1 - alpha)
  }
  out <- list()
  for (as in assumptions) {
    su <- wc_setup(d, fit, ctil, pts, as, var_extra = var_extra)
    for (p in p_grid) {
      t0 <- Sys.time()
      bb <- wc_bias(su, p, variance = variance, constraint = constraint, ...)
      # confidence limits on the gamma scale: solve only the side(s) needed
      kappa <- z / sqrt(su$N)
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
        ) # min -ubar - kappa s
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
        ) # min  ubar - kappa s
      }
      ci <- list(
        L = if (is.null(lo)) -Inf else -lo$ubar - kappa * lo$s,
        U = if (is.null(hi)) Inf else -hi$ubar + kappa * hi$s,
        status = c(
          if (is.null(lo)) NA else lo$status,
          if (is.null(hi)) NA else hi$status
        )
      )
      pv <- if (!pvalue) {
        list(Tmin = NA, P = NA)
      } else if (alternative == "two.sided") {
        wc_pvalue(su, p, 0, variance = variance, constraint = constraint, ...)
      } else {
        wc_pvalue_one(
          su,
          p,
          0,
          alternative = alternative,
          variance = variance,
          constraint = constraint,
          ...
        )
      }
      row <- data.frame(
        assumption = as,
        p = p,
        K = K,
        points = points,
        variance = variance,
        constraint = constraint,
        alternative = alternative,
        alpha = alpha,
        method = method,
        theta1 = theta1,
        theta2 = theta2,
        tau11 = tau11,
        tau22 = tau22,
        tau12 = tau12,
        lambda_var = lambda_var,
        lambda = lambda,
        sd_lambda = sqrt(v_lam),
        delta = delta,
        var_extra = var_extra,
        gamma_hat = gamma_hat,
        bias_L = gamma_hat - as.numeric(bb["umax"]),
        bias_U = gamma_hat - as.numeric(bb["umin"]),
        ci_L = gamma_hat + ci$L,
        ci_U = gamma_hat + ci$U,
        SAUC = A_lambda(gamma_hat, lambda),
        SAUC_biasL = A_lambda(gamma_hat - as.numeric(bb["umax"]), lambda),
        SAUC_biasU = A_lambda(gamma_hat - as.numeric(bb["umin"]), lambda),
        SAUC_ciL = A_lambda(gamma_hat + ci$L, lambda),
        SAUC_ciU = A_lambda(gamma_hat + ci$U, lambda),
        Tmin = pv$Tmin,
        P = pv$P,
        status.min = ci$status[1],
        status.max = ci$status[2],

        # lower, upper: one string, one row
        #   paste(
        #   c(bb[c("status_min", "status_max")], ci$status), ## ci1$status),
        #   collapse = ""
        # ),
        sec = as.numeric(difftime(Sys.time(), t0, units = "secs"))
      )
      if (verbose) {
        cat(
          sprintf(
            "%s as=%d p=%.1f  SAUC CI [%.4f, %.4f] bias [%.4f, %.4f]  P=%.2e %.1fs\n",
            alternative,
            as,
            p,
            row$SAUC_ciL,
            row$SAUC_ciU,
            row$SAUC_biasL,
            row$SAUC_biasU,
            row$P,
            # row$status,
            row$sec
          )
        )
      }
      out[[length(out) + 1]] <- row
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  attr(res, "fit") <- fit
  res
}
