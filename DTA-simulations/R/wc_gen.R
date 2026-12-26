# =====================================================================
#
# Generic conic solvers for worst-case bound methods
#
# Two versions of the constraint on the marginal selection probability p:
#
#   constraint = "A3#"  N^{-1} sum_i 1/p_i <= 1/p   (default; (C3#)/(D3#) of the paper)
#                       empirical counterpart of E_O{1/b} = 1/p* <= 1/p for any
#                       assumed p <= p* (p is a lower bound on the true MSP p*).
#                       Imposing it with equality gives the same optimum
#                       (Proposition 2(d)), but the inequality keeps the true
#                       selection function feasible when p < p* (Theorem 1).
#                       -> linear in w_i = 1/p_i: the problem is an LP / SOCP
#                          and is solved to global optimality.
#
#   constraint = "A3"   N^{-1} sum_i p_i   >= p     (Zhou et al., 2024)
#                       -> N^{-1} sum_i 1/w_i >= p is NOT convex in w.
#                          Solved by the convex-concave procedure (CCP):
#                          at each step the constraint is replaced by its
#                          linearisation at the current w^(t),
#                              N^{-1} sum_i w_i / (w_i^(t))^2 <= N^{-1} sum_i 2 / w_i^(t) - p,
#                          which is a convex inner approximation, so every
#                          iterate is feasible for (A3) and the objective
#                          never gets worse. The result is a local optimum.
#                          The first start is the (A3#) solution, which is
#                          feasible for (A3) by Jensen's inequality
#                          (mean(1/p_i) <= 1/p implies mean(p_i) >= p), so the
#                          (A3) bounds are never narrower than the (A3#) bounds.
#
# =====================================================================

# ---------------------------------------------------------------------
# One conic solve over the feasible set
#   objective: sgn_u * ubar + coef_s * s   (minimised)
#   variance = "conditional":   s^2 + (1/N) sum u_i^2 <= vbar
#   variance = "unconditional": s^2 + ubar^2          <= vbar
#   with_cone = FALSE gives the LP for the bias bounds
#   constraint on w (one linear inequality):  sum_i a4_i w_i <= h4
#     (A3#): a4 = 1/N,          h4 = 1/p   i.e. N^{-1} sum_i w_i <= 1/p
#     (A3) linearised at w^(t): a4 = 1/(N w_t^2), h4 = mean(2/w_t) - p
# ---------------------------------------------------------------------

.wc_conic <- function(
  su,
  sgn_u,
  coef_s,
  a4,
  h4,
  with_cone = TRUE,
  variance = c("conditional", "unconditional"),
  tol = 1e-7,
  maxit = 500L,
  monotone = TRUE
) {
  variance <- match.arg(variance)
  N <- su$N
  K <- su$K
  om <- su$omega
  D <- su$D
  c0 <- if (is.null(su$c0)) {
    0
  } else {
    su$c0
  } # extra variance c0: s^2 + (1/N) sum u^2 <= vbar + c0  (conditional)
  nr <- N * K
  # variable order: r (i-major: (i-1)*K + k), w (N), s (1)
  ir <- function(i) {
    (i - 1) * K + seq_len(K)
  }
  iw <- nr + seq_len(N)
  is <- nr + N + 1
  nx <- nr + N + 1

  # ---- linear inequalities  G x <= h
  rows <- list()
  cols <- list()
  vals <- list()
  h <- c()
  nrow_l <- 0
  add <- function(r, c, v) {
    rows[[length(rows) + 1]] <<- r
    cols[[length(cols) + 1]] <<- c
    vals[[length(vals) + 1]] <<- v
  }
  # (1) -r <= 0
  add(seq_len(nr), seq_len(nr), rep(-1, nr))
  h <- c(h, rep(0, nr))
  nrow_l <- nr
  # (2) r_ik - w_i <= 0
  rr <- nrow_l + seq_len(nr)
  add(rr, seq_len(nr), rep(1, nr))
  add(rr, rep(iw, each = K), rep(-1, nr))
  h <- c(h, rep(0, nr))
  nrow_l <- nrow_l + nr
  # (3) -w_i <= -1
  add(nrow_l + seq_len(N), iw, rep(-1, N))
  h <- c(h, rep(-1, N))
  nrow_l <- nrow_l + N
  # (4) sum_i a4_i w_i <= h4   [(A3#): N^{-1} sum_i w_i <= 1/p, an inequality
  #     (in G x <= h, not in A x = b); or the linearised (A3)]
  add(rep(nrow_l + 1, N), iw, a4)
  h <- c(h, h4)
  nrow_l <- nrow_l + 1
  # (5) monotone chain w_i <= w_{i+1}; ties -> equality (added both ways)
  for (i in seq_len(N - 1)[monotone]) {
    add(rep(nrow_l + 1, 2), iw[c(i, i + 1)], c(1, -1))
    h <- c(h, 0)
    nrow_l <- nrow_l + 1
    if (isTRUE(all.equal(su$idx[i], su$idx[i + 1], tolerance = 1e-12))) {
      add(rep(nrow_l + 1, 2), iw[c(i, i + 1)], c(-1, 1))
      h <- c(h, 0)
      nrow_l <- nrow_l + 1
    }
  }
  # (6) -s <= 0
  add(nrow_l + 1, is, -1)
  h <- c(h, 0)
  nrow_l <- nrow_l + 1
  l_dim <- nrow_l

  # ---- second-order cone:  ||(2s, 2u/sqrt(N) | 2 ubar, vbar - 1)|| <= vbar + 1
  q_dim <- NULL
  if (with_cone) {
    vgrad_c <- unlist(lapply(seq_len(N), function(i) {
      ir(i)
    }))
    vgrad_v <- as.vector(om * t(D^2)) / N # i-major: d_ik^2 * omega / N
    base <- nrow_l
    add(rep(base + 1, nr), vgrad_c, -vgrad_v)
    h <- c(h, 1 + c0) # vbar + c0 + 1
    add(base + 2, is, -2)
    h <- c(h, 0) # 2 s
    if (variance == "conditional") {
      for (i in seq_len(N)) {
        # 2 u_i / sqrt(N)
        add(rep(base + 2 + i, K), ir(i), -(2 / sqrt(N)) * om * D[i, ])
      }
      h <- c(h, rep(0, N))
      last <- base + 3 + N
      q_dim <- N + 3
    } else {
      uc <- as.vector(om * t(D)) / N # 2 ubar
      add(rep(base + 3, nr), vgrad_c, -2 * uc)
      h <- c(h, 0)
      last <- base + 4
      q_dim <- 4
    }
    add(rep(last, nr), vgrad_c, -vgrad_v)
    h <- c(h, -1 + c0) # vbar + c0 - 1
  }
  G <- Matrix::sparseMatrix(
    i = unlist(rows),
    j = unlist(cols),
    x = unlist(vals),
    dims = c(length(h), nx)
  )

  # ---- equalities: sum_k omega_k r_ik = 1
  A <- Matrix::sparseMatrix(
    i = rep(seq_len(N), each = K),
    j = seq_len(nr),
    x = rep(om, N),
    dims = c(N, nx)
  )
  b <- rep(1, N)

  # ---- objective
  cobj <- numeric(nx)
  cobj[seq_len(nr)] <- sgn_u * as.vector(om * t(D)) / N
  cobj[is] <- coef_s

  dims <- list(
    l = l_dim,
    q = if (is.null(q_dim)) {
      NULL
    } else {
      as.integer(q_dim)
    },
    e = 0L
  )
  sol <- ECOSolveR::ECOS_csolve(
    c = cobj,
    G = G,
    h = h,
    dims = dims,
    A = A,
    b = b,
    control = ECOSolveR::ecos.control(
      maxit = maxit,
      feastol = tol,
      abstol = tol,
      reltol = tol,
      verbose = 0L
    )
  )
  x <- sol$x
  R <- matrix(x[seq_len(nr)], N, K, byrow = TRUE)
  u <- drop((R * D) %*% om)
  v <- drop((R * D^2) %*% om)
  s_true <- if (variance == "conditional") {
    sqrt(max(mean(v - u^2), 0) + c0)
  } else {
    sqrt(max(mean(v) - mean(u)^2, 0) + c0)
  }
  ubar <- mean(u)
  list(
    status = sol$retcodes[["exitFlag"]],
    infostring = sol$infostring,
    obj = sgn_u * ubar + coef_s * s_true, # objective evaluated at the solution
    ubar = ubar,
    s = s_true,
    w = x[iw],
    R = R,
    iter = sol$retcodes[["iter"]]
  )
}

# ---------------------------------------------------------------------
# wc_solve(): conic solve over F_p under (A3#) or (A3)
#   extra arguments for constraint = "A3":
#     ccp_maxit : maximum number of CCP iterations per start
#     ccp_tol   : stop when the objective improves by less than this
#     ccp_starts: "A3#"   start from the (A3#) solution (always used)
#                 "flat"  also start from w_i = 1/p for all i
#                 "spike" also start from points where the m least precise
#                         studies have p_i = 1/K and the others a common p_i,
#                         m in spike_m (default 1, 2, N/10, N/4). These are
#                         needed because CCP started at a flat w stays there:
#                         linearising (A3) at w_i = 1/p gives exactly (A3#).
#   Returned in addition: constraint, mean_p = N^{-1} sum_i 1/w_i,
#   mean_w = N^{-1} sum_i w_i, ccp_iter, ccp_start
# ---------------------------------------------------------------------

wc_solve <- function(
  su,
  p,
  sgn_u,
  coef_s,
  with_cone = TRUE,
  variance = c("conditional", "unconditional"),
  tol = 1e-7,
  maxit = 500L,
  monotone = TRUE,
  constraint = c("A3#", "A3"),
  ccp_maxit = 50L,
  ccp_tol = 1e-7,
  ccp_starts = c("A3#", "flat", "spike"),
  spike_m = NULL
) {
  variance <- match.arg(variance)
  constraint <- match.arg(constraint)
  N <- su$N
  solve1 <- function(a4, h4) {
    .wc_conic(
      su,
      sgn_u,
      coef_s,
      a4 = a4,
      h4 = h4,
      with_cone = with_cone,
      variance = variance,
      tol = tol,
      maxit = maxit,
      monotone = monotone
    )
  }
  finish <- function(sol, iter = 0L, start = NA_character_) {
    sol$constraint <- constraint
    sol$mean_p <- mean(1 / sol$w)
    sol$mean_w <- mean(sol$w)
    sol$ccp_iter <- iter
    sol$ccp_start <- start
    sol
  }

  # ---- (A3#): one convex solve with N^{-1} sum_i w_i <= 1/p
  sol0 <- solve1(rep(1 / N, N), 1 / p) # a4 = 1/N, h4 = 1/p
  if (constraint == "A3#") {
    return(finish(sol0))
  }

  # ---- (A3): convex-concave procedure from one or more feasible starts
  ccp <- function(wt, start_sol, start_name) {
    best <- start_sol
    it <- 0L
    for (it in seq_len(ccp_maxit)) {
      wt <- pmax(wt, 1) # guard against round-off below 1
      a4 <- 1 / (N * wt^2)
      h4 <- mean(2 / wt) - p
      sol <- solve1(a4, h4)
      if (sol$status < 0 || any(!is.finite(sol$w))) {
        break # solver failure: keep the last good iterate
      }
      improve <- if (is.null(best)) Inf else best$obj - sol$obj
      if (is.null(best) || sol$obj <= best$obj + 1e-10) {
        best <- sol
      }
      if (improve < ccp_tol) {
        break
      }
      wt <- sol$w
    }
    if (is.null(best)) {
      return(NULL)
    }
    finish(best, it, start_name)
  }
  ccp_starts <- match.arg(ccp_starts, several.ok = TRUE)
  res <- list(ccp(sol0$w, sol0, "A3#"))
  if ("flat" %in% ccp_starts) {
    res[[length(res) + 1]] <- ccp(rep(1 / p, N), NULL, "flat")
  }
  if ("spike" %in% ccp_starts && p < 1) {
    # last m studies in the (A4) order (least precise) get w = W (p_i = 1/W),
    # the others a common w = q chosen so that mean(1/w) = p
    W <- su$K
    ms <- if (is.null(spike_m)) {
      unique(pmin(c(1, 2, ceiling(N / 10), ceiling(N / 4)), N - 1))
    } else {
      spike_m
    }
    for (m in ms) {
      den <- N * p - m / W
      if (den <= 0) next
      q <- (N - m) / den
      if (q < 1 || q > W) next
      w0 <- c(rep(q, N - m), rep(W, m))
      res[[length(res) + 1]] <- ccp(w0, NULL, paste0("spike", m))
    }
  }
  res <- Filter(Negate(is.null), res)
  objs <- vapply(res, function(s) s$obj, numeric(1))
  res[[which.min(objs)]]
}

# ---------------------------------------------------------------------
# Worst-case quantities for one p
#   all accept ... = variance, constraint, tol, ccp_* etc.
# ---------------------------------------------------------------------

#' Bias bounds (LP under (A3#)): min / max of ubar = c' b_MC
wc_bias <- function(su, p, ...) {
  lo <- wc_solve(su, p, sgn_u = +1, coef_s = 0, with_cone = FALSE, ...)
  hi <- wc_solve(su, p, sgn_u = -1, coef_s = 0, with_cone = FALSE, ...)
  c(
    umin = lo$ubar,
    umax = hi$ubar,
    status_min = lo$status,
    status_max = hi$status
  )
}

#' CI limits (SOCP under (A3#)): L = min(-ubar - kappa s), U = max(-ubar + kappa s)
wc_ci <- function(su, p, z = qnorm(0.975), ...) {
  kappa <- z / sqrt(su$N)
  lo <- wc_solve(su, p, sgn_u = -1, coef_s = -kappa, ...) # min -ubar - kappa s
  hi <- wc_solve(su, p, sgn_u = +1, coef_s = -kappa, ...) # min  ubar - kappa s
  list(
    L = -lo$ubar - kappa * lo$s,
    U = -hi$ubar + kappa * hi$s,
    status = c(lo$status, hi$status),
    solL = lo,
    solU = hi
  )
}

#' Worst-case P-value for H0: c'theta = gamma0.
#' T(r) = sqrt(N) (c'theta_hat - gamma0 - ubar) / s(r);  P = 2 Phi(-min |T|).
#' min|T| <= t  <=>  gamma0 lies in the CI built with z = t, so min|T| is found
#' by bisection on t. Under (A3) each step is a CCP solve (local optimum).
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

#' One-sided worst-case P-value for c'theta = gamma0.
#'   "greater": H0: gamma <= gamma0 vs H1: gamma > gamma0
#'              P = Phi(-t*), t* = level at which the worst-case one-sided
#'              LOWER limit reaches gamma0
#'   "less":    H0: gamma >= gamma0 vs H1: gamma < gamma0
#'              P = Phi(-t*), t* = level at which the worst-case one-sided
#'              UPPER limit reaches gamma0
#' If the limit at t = 0 is already on the wrong side of gamma0, P >= 0.5 and
#' 0.5 is returned as a lower bound.
wc_pvalue_one <- function(
  su,
  p,
  gamma0 = 0,
  alternative = c("greater", "less"),
  tmax = 20,
  tol = 1e-4,
  ...
) {
  alternative <- match.arg(alternative)
  a <- su$est - gamma0
  kap <- function(t) {
    t / sqrt(su$N)
  }
  inside <- function(t) {
    if (alternative == "greater") {
      lo <- wc_solve(su, p, sgn_u = -1, coef_s = -kap(t), ...) # lower limit <= gamma0 ?
      a + (-lo$ubar - kap(t) * lo$s) <= 0
    } else {
      hi <- wc_solve(su, p, sgn_u = +1, coef_s = -kap(t), ...) # upper limit >= gamma0 ?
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
    if (inside(mid)) {
      hi <- mid
    } else {
      lo <- mid
    }
  }
  list(Tmin = hi, P = pnorm(-hi))
}
