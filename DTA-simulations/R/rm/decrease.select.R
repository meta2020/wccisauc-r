##******************************************************************************
##
## HECKMAN-TYPE (COPAS-TYPE) SELECTION FOR DTA META-ANALYSIS
##
##   z_i = gamma0 + gamma1 / s_i + delta_i,   select study i if z_i > 0
##   delta_i ~ N(0, 1),  corr(delta_i, eps_i) = rho
##
## type = "lndor": s_i = sqrt(v1 + v2)  (SE of lnDOR = y1 + y2),
##                 eps_i = (s1 eps1 + s2 eps2) / s_i  (standardised lnDOR error)
## type = "sens" : s_i = sqrt(v1), eps_i = eps1
## type = "spec" : s_i = sqrt(v2), eps_i = eps2
##
## rho > 0: studies with a larger lnDOR (or sens / spec) than expected are more
## likely to be published -> upward bias of the SROC curve / SAUC.
##
## Since delta_i ~ N(0, 1) given s_i,
##   P(selected | s_i) = Phi(gamma0 + gamma1 / s_i),
## which is decreasing in s_i, so the assumption with
##   (beta1, beta2) = (1, 1) for "lndor", (1, 0) for "sens", (0, 1) for "spec"
## holds for the population selection.
##******************************************************************************

heckman.s <- function(pdata, type = c("lndor", "sens", "spec")) {}

heckman.eps <- function(pdata, type = c("lndor", "sens", "spec")) {}

#' marginal selection probability P(selected | s_i)
correct.sel.p <- function(pdata, gamma0, gamma1, type = "lndor") {
  type <- match.arg(type)

  pnorm(gamma0 + gamma1 / heckman.s(pdata, type))
}

#' draw the selection indicators
correct.select <- function(pdata, gamma0, gamma1, rho, type = "lndor") {
  type <- match.arg(type)
  heckman.eps <- switch(
    type,
    lndor = (sqrt(pdata$v1) * pdata$eps1 + sqrt(pdata$v2) * pdata$eps2) /
      sqrt(pdata$v1 + pdata$v2),
    sens = pdata$eps1,
    spec = pdata$eps2
  )

  heckman.s <- switch(
    type,
    lndor = sqrt(pdata$v1 + pdata$v2),
    sens = sqrt(pdata$v1),
    spec = sqrt(pdata$v2)
  )

  delta <- rho * heckman.eps + sqrt(1 - rho^2) * rnorm(nrow(pdata))
  zi <- (gamma0 + gamma1 / heckman.s + delta) > 0
}

#' gamma0 giving the target marginal selection probability p,
#' calibrated on one large population (no Monte Carlo averaging of roots)
heckman.gamma0 <- function(conf, gamma1, p = 0.7, type = "lndor", S.big = 1e5) {
  big <- with(
    conf,
    sim.pdata(S.big, theta1, theta2, tau11, tau22, tau12, mean.v)
  )
  uniroot(
    function(g0) mean(heckman.p(big, g0, gamma1, type)) - p,
    c(-10, 10),
    extendInt = "yes",
    tol = 1e-10
  )$root
}
