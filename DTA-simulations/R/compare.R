##******************************************************************************
##
## Simulation experiments
##
##******************************************************************************

comp <- function(
  set,
  row.n = 1,
  S = 20,
  ##
  sel.mech = c("SProc1", "SProc2", "SProc3"), ## selection mechanism: S1 S2 S3
  ##
  true.alpha = true.alpha,
  heckman.alpha = heckman.alpha,
  beta1 = 1, ## beta1 used in the hedge model (SProc 3)
  beta2 = 1, ## beta2 used in the hedge model (SProc 3)
  ##
  wc.assum = 1, ## assumption: 1 = (beta1,beta2)=(1,1); 2 = (1,0); 3 = (0,1)
  wc.constraint = c("A3#", "A3"), ## (A3#) mean(1/p_i) <= 1/p ; (A3) mean(p_i) >= p
  wc.K = 2000,
  ##
  dta.ci.var = c("conditional", "unconditional"),
  dta.ci.true.tau = FALSE, ## if TRUE, then use the true tau, otherwise use the estimate from the sdata
  tau.emtd = c("reml", "ml")
) {
  wc.constraint <- match.arg(wc.constraint)
  sel.mech <- match.arg(sel.mech)
  tau.emtd <- match.arg(tau.emtd)

  set <- set[row.n, ]
  sauc.true <- set$sauc
  gamma.true <- set$gam

  ##
  ## generate population and selection data
  ##

  if (sel.mech == "SProc1") {
    ##
    ## A. Select process 1:  selection by true de(in)creasing selection function
    ##

    set.alpha <- true.alpha[row.n, ] ## true.alpha

    pdata <- sim.pdata(
      set.i = set,
      S = S,
      true.select = "true",
      alpha0 = set.alpha$alpha0,
      alpha1 = set.alpha$alpha1,
      rho1 = set.alpha$rho1,
      rho2 = set.alpha$rho2,
      beta1 = set.alpha$beta1,
      beta2 = set.alpha$beta2
    )
    sdata <- pdata[pdata$z > 0, ]
    m.selection.p <- nrow(sdata) / nrow(pdata)
  } else if (sel.mech == "SProc2") {
    ##
    ## B. Select process 2:   selection by heckman-type selection function
    ##

    set.alpha <- heckman.alpha[row.n, ] ## heckman.alpha

    pdata <- sim.pdata(
      set.i = set,
      S = S,
      true.select = "heckman",
      alpha0 = set.alpha$alpha0,
      alpha1 = set.alpha$alpha1,
      alpha2 = set.alpha$alpha2,
      rho1 = set.alpha$rho1,
      rho2 = set.alpha$rho2
    )

    sdata <- pdata[pdata$z > 0, ]
    m.selection.p <- nrow(sdata) / nrow(pdata)
  } else {
    ##
    ## Select process 3:  selection by step function on the p-value of the lnDOR
    ##

    pdata <- sim.pdata.hedge(
      set.i = set,
      S = S,
      beta1 = beta1,
      beta2 = beta2,
      cutoff = c(0.05, 0.1),
      wi = c(0.9, 0.7, 0.4)
    )

    sdata <- pdata[pdata$z > 0, ]
    m.selection.p <- nrow(sdata) / nrow(pdata)
  }

  ##
  ##  worst-case analysis on sdata
  ##

  wc_sauc_analysis(
    dat = sdata,
    method = tau.emtd,
    theta1 = NULL, ## use default, mf$theta[1] from the sdata
    theta2 = NULL, ## use default, mf$theta[2] from the sdata
    tau11 = if (dta.ci.true.tau) set$tau11 else NULL, ## set as true value or estimates from sdata; for simulation only
    tau22 = if (dta.ci.true.tau) set$tau22 else NULL,
    tau12 = if (dta.ci.true.tau) set$tau12 else NULL,
    p_grid = m.selection.p,
    K = wc.K,
    assumptions = wc.assum,
    points = "sobol",
    seed = NULL,
    variance = dta.ci.var,
    lambda = if (dta.ci.true.tau) set$tau12 / set$tau22 else NULL, ## NULL: lambda from the estimated tau
    alpha = 0.05,
    alternative = "two.sided",
    pvalue = TRUE,
    verbose = FALSE,
    lambda_var = if (dta.ci.true.tau) {
      "none"
    } else if (tau.emtd == "reml") {
      "fisher_reml"
    } else {
      "hessian"
    },
    constraint = wc.constraint
  )
}
