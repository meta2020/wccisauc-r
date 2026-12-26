# =====================================================================
#  Worst-case confidence intervals and P-values for the SROC curve / SAUC
#  under publication bias (draft: biometrics_sauc_pb.tex)
#
#  Implements Sections 3.1-3.5 of the draft:
#    - Reitsma model, Omega fixed at ML estimate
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
# Data (y1, y2, v1, v2) and GLS helpers (Omega supplied by the user, e.g. from mixmeta)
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
# ---------------------------------------------------------------------

A_lambda <- function(gamma, lambda) {
  sapply(gamma, function(g) {
    if (!is.finite(g)) {
      return(as.numeric(g > 0))
    }
    if (abs(g) > 50 + 50 * abs(lambda)) {
      # integrand essentially 0 or 1 except near x = 0, 1
      return(
        integrate(
          function(x) {
            plogis(g - lambda * qlogis(x))
          },
          0,
          1,
          subdivisions = 2000L,
          stop.on.error = FALSE
        )$value
      )
    }
    integrate(
      function(x) {
        plogis(g - lambda * qlogis(x))
      },
      0,
      1,
      rel.tol = 1e-10,
      subdivisions = 1000L,
      stop.on.error = FALSE
    )$value
  })
}

sroc <- function(x, gamma, lambda) {
  plogis(gamma - lambda * qlogis(x))
}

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

#' assumption: 1 = (beta1,beta2)=(1,0); 2 = (0,1); 3 = (1,1)
#' var_extra: extra variance on the c'theta scale added to every s^2/N (e.g. delta^2 Var(lambda_hat));
#'            0 reproduces the Omega-fixed method.
wc_setup <- function(d, fit, cvec, pts, assumption = 3, var_extra = 0) {
  beta <- switch(
    as.character(assumption),
    "1" = c(1, 0),
    "2" = c(0, 1),
    "3" = c(1, 1)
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


#' Worst-case P-value for H0: c'theta = gamma0.
#' T(r) = sqrt(N) (c'theta_hat - gamma0 - ubar) / s(r);  P = 2 Phi(-min |T|).
#' min|T| <= t  <=>  gamma0 lies in the CI built with z = t (convexity argument),
#' so min|T| is found by bisection on t using the CI SOCPs.
wc_pvalue <- function(su, p, gamma0 = 0, tmax = 20, tol = 1e-4, ...) {
  a <- su$est - gamma0
  kap <- function(t) {
    t / sqrt(su$N)
  }
  # only the side facing gamma0 matters: a > 0 -> lower limit, a < 0 -> upper limit
  inside <- function(t) {
    if (a >= 0) {
      lo <- wc_solve(su, p, sgn_u = -1, coef_s = -kap(t), ...)
      a + (-lo$ubar - kap(t) * lo$s) <= 0
    } else {
      hi <- wc_solve(su, p, sgn_u = +1, coef_s = -kap(t), ...)
      a + (-hi$ubar + kap(t) * hi$s) >= 0
    }
  }
  if (inside(0)) {
    return(list(Tmin = 0, P = 1))
  }
  lo <- 0
  hi <- tmax
  if (!inside(hi)) {
    return(list(Tmin = hi, P = 2 * pnorm(-hi)))
  }
  while (hi - lo > tol) {
    mid <- (lo + hi) / 2
    if (inside(mid)) {
      hi <- mid
    } else {
      lo <- mid
    }
  }
  list(Tmin = hi, P = 2 * pnorm(-hi))
}

# ---------------------------------------------------------------------
# Driver: all p for one assumption, SAUC-scale output
# ---------------------------------------------------------------------

#' theta1, theta2       : (logit sens, logit spec) used as theta_hat
#' tau11, tau22, tau12  : between-study variances / covariance (Omega), on the variance scale
#' lambda               : SROC slope; default tau12 / tau22
wc_sauc_analysis <- function(
  dat,
  theta1,
  theta2,
  tau11,
  tau22,
  tau12,
  p_grid = seq(1, 0.1, by = -0.1),
  K = 2000,
  assumptions = 1:3,
  points = "sobol",
  seed = 2026,
  variance = "conditional",
  lambda = tau12 / tau22,
  alpha = 0.05,
  pvalue = TRUE,
  verbose = FALSE,
  lambda_var = c("none", "fisher_ml", "fisher_reml", "hessian")
) {
  lambda_var <- match.arg(lambda_var)
  d <- dta_prepare(dat)

  # ---- parameters supplied by the user (no Reitsma estimation)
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
    loglik = NA,
    tau1sq = tau11,
    tau12 = tau12,
    tau2sq = tau22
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
  out <- list()
  for (as in assumptions) {
    su <- wc_setup(d, fit, ctil, pts, as, var_extra = var_extra)
    for (p in p_grid) {
      t0 <- Sys.time()
      bb <- wc_bias(su, p, variance = variance)
      ci <- wc_ci(su, p, z = qnorm(1 - alpha / 2), variance = variance)
      # ci1 <- wc_ci(su, p, z = qnorm(1 - alpha), variance = variance) # one-sided lower
      pv <- if (pvalue) {
        wc_pvalue(su, p, 0, variance = variance)
      } else {
        list(Tmin = NA, P = NA)
      }
      row <- data.frame(
        assumption = as,
        p = p,
        K = K,
        points = points,
        variance = variance,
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
        # ci1_L = gamma_hat + ci1$L,
        SAUC = A_lambda(gamma_hat, lambda),
        SAUC_biasL = A_lambda(gamma_hat - as.numeric(bb["umax"]), lambda),
        SAUC_biasU = A_lambda(gamma_hat - as.numeric(bb["umin"]), lambda),
        SAUC_ciL = A_lambda(gamma_hat + ci$L, lambda),
        SAUC_ciU = A_lambda(gamma_hat + ci$U, lambda),
        # SAUC_ci1L = A_lambda(gamma_hat + ci1$L, lambda),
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
            "as=%d p=%.1f  SAUC CI [%.4f, %.4f] bias [%.4f, %.4f]  P=%.2e %.1fs\n",
            as,
            p,
            row$SAUC_ciL,
            row$SAUC_ciU,
            # row$SAUC_ci1L,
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
  attr(res, "fit") <- fit
  res
}
