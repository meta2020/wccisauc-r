## ==============================================
##
## Reitsma model with SAUC and SAUC.CI
## The estimates are the same with mixmeta
## Require: data with y1 y2 v1 v2
##
## ==============================================

reitsma_fit <- function(
  data = logit.data(correction(data)),
  ci.level = 0.95,
  show.warn.message = FALSE
) {
  n <- nrow(data)

  y1 <- data$y1
  y2 <- data$y2
  v1 <- data$v1
  v2 <- data$v2

  ##
  ##  optimization
  ##

  ## initial values

  sa.fc.init <- c(
    mu1 = 0,
    mu2 = 0,
    tau1 = 0.1,
    tau2 = 0.1,
    rho = -1
  )
  ## use estimate from mixmeta as initial values

  fit.m <- mixmeta::mixmeta(
    cbind(y1, y2),
    S = cbind(v1, rep(0, n), v2),
    method = "ml"
  )

  if (!inherits(fit.m, "try-error")) {
    if (fit.m$converged) {
      p1 <- sqrt(fit.m$Psi[1])
      p2 <- sqrt(fit.m$Psi[4])
      p.r <- fit.m$Psi[3] / (p1 * p2)

      sa.fc.init <- c(
        mu = unname(fit.m$coefficients),
        tau1 = p1,
        tau2 = p2,
        rho = p.r
      )
    }
  }

  eps <- .Machine$double.eps^0.5

  fn <- function(par) {
    .llk.p(
      par,
      y1,
      y2,
      v1,
      v2
    )
  }

  opt <- try(
    nlminb(
      sa.fc.init,
      fn,
      lower = c(-5, -5, eps, eps, -1),
      upper = c(5, 5, 3, 3, 1)
    ),
    silent = TRUE
  )

  if (!inherits(opt, "try-error")) {
    ##
    ##  OUTPUT: ALL PARAMETERS
    ##

    u1 <- opt$par[1]
    se <- plogis(u1)
    u2 <- opt$par[2]
    sp <- plogis(u2)
    t1 <- opt$par[3]
    t11 <- t1^2
    t2 <- opt$par[4]
    t22 <- t2^2
    r <- opt$par[5]
    t12 <- t1 * t2 * r

    ##
    ##  HESSIANS
    ##

    hes <- numDeriv::hessian(fn, opt$par)
    rownames(hes) <- colnames(hes) <- c(
      "mu1",
      "mu2",
      "tau1",
      "tau2",
      "rho"
    )

    ##
    ## SAUC CI
    ##
    # hes <- opt$num.hessian

    inv.I.fun.m <- solve(hes)

    opt$var.ml <- inv.I.fun.m

    var.matrix <- inv.I.fun.m[1:5, 1:5]
    par <- c(u1 = u1, u2 = u2, t1 = t1, t2 = t2, r = r)
    opt$sauc.ci <- SAUC.ci(par, var.matrix = var.matrix, ci.level = ci.level)

    ##
    ## mu1 CI -------------------------------------------------
    ##

    u1.se <- suppressWarnings(sqrt(inv.I.fun.m[1, 1]))
    u1.lb <- u1 + qnorm((1 - ci.level) / 2, lower.tail = TRUE) * u1.se
    u1.ub <- u1 + qnorm((1 - ci.level) / 2, lower.tail = FALSE) * u1.se

    opt$mu1.ci <- c(u1, u1.lb, u1.ub, se, plogis(u1.lb), plogis(u1.ub))
    names(opt$mu1.ci) <- c("mu1", "mu1.lb", "mu1.ub", "sens", "se.lb", "se.ub")

    ##
    ## mu2 CI -------------------------------------------------
    ##

    u2.se <- suppressWarnings(sqrt(inv.I.fun.m[2, 2]))
    u2.lb <- u2 + qnorm((1 - ci.level) / 2, lower.tail = TRUE) * u2.se
    u2.ub <- u2 + qnorm((1 - ci.level) / 2, lower.tail = FALSE) * u2.se

    opt$mu2.ci <- c(u2, u2.lb, u2.ub, sp, plogis(u2.lb), plogis(u2.ub))
    names(opt$mu2.ci) <- c("mu2", "mu2.lb", "mu2.ub", "spec", "sp.lb", "sp.ub")

    ## tau11
    opt$tau11 <- unname(t11)
    ## tau22
    opt$tau22 <- unname(t22)
    ## tau12
    opt$tau12 <- unname(t12)
  }

  opt
}


.llk.p <- function(
  par,
  y1,
  y2,
  v1,
  v2
) {
  u1 <- par[1]
  u2 <- par[2]
  t1 <- par[3]
  t2 <- par[4]
  r <- par[5]

  t11 <- t1^2
  t22 <- t2^2
  t12 <- t1 * t2 * r

  ##
  ##  llk of y|Sigma ----
  ##

  det.vec <- (v1 + t11) * (v2 + t22) - t12^2

  log.det.vec <- suppressWarnings(log(det.vec))

  f.l1 <- ((y1 - u1)^2 *
    (v2 + t22) -
    2 * (y2 - u2) * (y1 - u1) * t12 +
    (y2 - u2)^2 * (v1 + t11)) /
    det.vec +
    log.det.vec

  s.l1 <- -0.5 * sum(f.l1, na.rm = TRUE)

  return(-s.l1) ## NEGATIVE
}
