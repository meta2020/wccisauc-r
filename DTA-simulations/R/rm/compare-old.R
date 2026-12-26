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
  sel.mech = c("SProc1", "SProc2", "SProc3")[1], ## selection mechanism: S1 S2 S3
  ##
  true.alpha = true.alpha,
  heckman.alpha = heckman.alpha,
  beta1 = 1, ## beta1 used in the hedge model (SProc 3)
  beta2 = 1, ## beta2 used in the hedge model (SProc 3)
  ##
  wc.assum = 1, ## assumption: 1 = (beta1,beta2)=(1,1); 2 = (1,0); 3 = (0,1)
  wc.constraint = c("A3#", "A3")[1], ## (A3#) mean(1/p_i) = 1/p ; (A3) mean(p_i) >= p
  wc.K = 2000,
  ##
  dta.ci.var = c("conditional", "unconditional")[1],
  dta.ci.true.tau = TRUE, ## if TRUE, then use the true tau, otherwise use the estimate from the sdata
  tau.emtd = c("reml", "ml")[1]
) {
  wc.constraint <- match.arg(wc.constraint)
  set <- set[row.n, ]
  sauc.true <- set$sauc
  gamma.true <- set$gam

  sel.mech <- match.arg(sel.mech)
  tau.emtd <- match.arg(tau.emtd)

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

  # ## 1. bivariate NN random-effects model on pdata

  # ml.p <- rep(NA, 6)
  # names(ml.p) <- c("theta1", "theta2", "tau1", "tau2", "rho", "conv") ## 1 is converged in original function
  ml.s <- rep(NA, 6)
  names(ml.s) <- c("theta1", "theta2", "tau1", "tau2", "rho", "conv")

  # fit.p <- try(
  #   mixmeta::mixmeta(
  #     cbind(y1, y2),
  #     S = cbind(v1, rep(0, nrow(pdata)), v2),
  #     data = pdata,
  #     method = tau.emtd
  #   ),
  #   silent = TRUE
  # )

  # if ((!inherits(fit.p, "try-error"))) {
  #   if (fit.p$converged) {
  #     v <- fit.p$Psi
  #     ml.p[1:6] <- c(
  #       fit.p$coefficients,
  #       sqrt(v[c(1, 4)]),
  #       v[3] / prod(sqrt(v[c(1, 4)])),
  #       fit.p$converged - 1
  #     )
  #   }
  # }

  ## 2. bivariate NN random-effects model on sdata

  fit.s <- try(
    mixmeta::mixmeta(
      cbind(y1, y2),
      S = cbind(v1, rep(0, nrow(sdata)), v2),
      data = sdata,
      method = tau.emtd
    ),
    silent = TRUE
  )

  if (!inherits(fit.s, "try-error")) {
    if (fit.s$converged) {
      v <- fit.s$Psi
      ml.s[1:6] <- c(
        fit.s$coefficients,
        sqrt(v[c(1, 4)]),
        v[3] / prod(sqrt(v[c(1, 4)])),
        fit.s$converged - 1
      )
    }
  }

  ##
  ## 3. worst-case analysis on sdata
  ##

  dta.ci <- wc_sauc_analysis(
    dat = sdata,
    method = tau.emtd,
    theta1 = NULL, ## use default, mf$theta[1]
    theta2 = NULL, ## use default, mf$theta[2]
    tau11 = if (dta.ci.true.tau) set$tau11 else NULL,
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

  ## COMBINE RES ------------------------------------------------
  ml.tau <- c(ml.s[1:2], sqrt(set$tau11), sqrt(set$tau22), set$rho, ml.s[6]) ## theta are estimated from sdata, and tau are ture values
  x <- cbind(ml.s, ml.tau)
  sauc <- SAUC(x[1:5, ])
  gamma <- gam.f(x[1:5, ])

  res <- c(
    ## par
    dta.ci$theta1,
    dta.ci$theta2,
    dta.ci$tau11,
    dta.ci$tau22,
    dta.ci$tau12,
    ## gamma
    gamma.true,
    gamma,
    dta.ci$bias_L,
    dta.ci$bias_U,
    dta.ci$ci_L,
    dta.ci$ci_U,
    ## sauc
    sauc.true,
    sauc,
    dta.ci$SAUC_biasL,
    dta.ci$SAUC_biasU,
    dta.ci$SAUC_ciL,
    dta.ci$SAUC_ciU,
    dta.ci$Tmin,
    dta.ci$P,
    ##
    dta.ci$status.min,
    dta.ci$status.max,
    m.selection.p
  )
  names(res) <- c(
    ## par used in WCB
    "wc.theta1",
    "wc.theta2",
    "wc.tau11",
    "wc.tau22",
    "wc.tau12",
    ## gamma
    "true.gm", ## true value of gamma
    # "p.gm", ## gamma estimated from population data
    "s.gm", ## gamma estimated from selected data
    "tau.gm", ## gamma estimated with true tau values
    "wcb.L.gm",
    "wcb.U.gm",
    "ciL.gm",
    "ciU.gm",
    "true.sauc", ## true value of sauc
    # "p.sauc", ## sauc estimated from population data
    "s.sauc", ## sauc estimated from selected data
    "tau.sauc", ## sauc estimated with true tau values
    "wcb.L.sauc",
    "wcb.U.sauc",
    "ciL.sauc",
    "ciU.sauc",
    "Tmin",
    "pvalue",
    "stat.min", ## staus of lower ci, 0 is good
    "stat.max", ## staus of upper ci
    "marg.selp"
  )

  return(res)
}
