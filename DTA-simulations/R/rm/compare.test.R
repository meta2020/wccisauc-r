##******************************************************************************
##
## Simulation experiments: only for calculate PB
##
##******************************************************************************

comp.test <- function(
  set,
  row.n,
  S = c("S1", "S2"),
  s.mech = c("heckman", "step"),
  heckman.alpha
) {
  # load("scenarios/set.RData")
  # load("scenarios/heckman1.alpha.RData")
  # row.n <- 1
  # S <- "S1"
  # s.mech <- "heckman"

  set <- set[row.n, ]
  sauc.true <- set$sauc
  gamma.true <- set$gam
  S <- match.arg(S)

  ##
  ## generate population and selection data
  ##

  if (s.mech == "heckman") {
    ##
    ## A. margenal selection probability by heckman-type selection function
    ##

    heckman.alpha <- heckman.alpha[row.n, ]

    pdata <- sim.pdata(
      set = set,
      S,
      alpha0 = heckman.alpha$alpha0,
      alpha1 = heckman.alpha$alpha1,
      alpha2 = heckman.alpha$alpha2,
      rho1 = heckman.alpha$rho1,
      rho2 = heckman.alpha$rho2
    )

    sdata <- pdata[pdata$z > 0, ]
    m.selection.p <- nrow(sdata) / nrow(pdata)
  } else {
    ##
    ## B. margenal selection probability by step function on the p-value of the lnDOR
    ##

    lndor <- with(pdata, (y1 + y2) / (sqrt(v1 + v2)))
    study.pvalue <- 2 *
      pnorm(
        abs(lndor),
        lower.tail = FALSE
      )

    study.select <- (study.pvalue < 0.05)

    sdata <- pdata[study.select, ]

    m.selection.p <- nrow(sdata) / nrow(pdata)
  }

  ## 1. bivariate NN random-effects model on pdata

  ml.p <- rep(NA, 6)
  names(ml.p) <- c("theta1", "theta2", "tau1", "tau2", "rho", "conv") ## 1 is converged in original function
  ml.s <- rep(NA, 6)
  names(ml.s) <- c("theta1", "theta2", "tau1", "tau2", "rho", "conv")

  fit.p <- try(
    mixmeta::mixmeta(
      cbind(y1, y2),
      S = cbind(v1, rep(0, nrow(pdata)), v2),
      data = pdata,
      method = "reml"
    ),
    silent = TRUE
  )

  if ((!inherits(fit.p, "try-error"))) {
    if (fit.p$converged) {
      v <- fit.p$Psi
      ml.p[1:6] <- c(
        fit.p$coefficients,
        sqrt(v[c(1, 4)]),
        v[3] / prod(sqrt(v[c(1, 4)])),
        fit.p$converged - 1
      )
    }
  }

  ## 2. bivariate NN random-effects model on sdata

  fit.s <- try(
    mixmeta::mixmeta(
      cbind(y1, y2),
      S = cbind(v1, rep(0, nrow(sdata)), v2),
      data = sdata,
      method = "reml"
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

  ## 3. worst-case analysis on sdata

  # dta.ci <- wc_sauc_analysis(
  #   dat = sdata,
  #   theta1 = ml.s["theta1"],
  #   theta2 = ml.s["theta2"],
  #   tau11 = set$tau11,
  #   tau22 = set$tau22,
  #   tau12 = set$tau12,
  #   p_grid = m.selection.p,
  #   K = 2000,
  #   assumptions = 3,
  #   points = "sobol",
  #   seed = NULL,
  #   variance = "conditional",
  #   lambda = set$tau12 / set$tau22,
  #   alpha = 0.05,
  #   pvalue = TRUE,
  #   verbose = TRUE,
  #   lambda_var = "none"
  # )

  ## COMBINE RES ------------------------------------------------
  ml.tau <- c(ml.s[1:2], sqrt(set$tau11), sqrt(set$tau22), set$rho, ml.s[6])
  x <- cbind(ml.p, ml.s, ml.tau)
  sauc <- SAUC(x[1:5, ])
  gamma <- gam.f(x[1:5, ])

  # coverage.ci.true <- (sauc.true >= dta.ci$SAUC_ciL) &
  #   (sauc.true <= dta.ci$SAUC_ciU)
  # coverage.ci.psauc <- (sauc[1] >= dta.ci$SAUC_ciL) &
  #   (sauc[1] <= dta.ci$SAUC_ciU)
  # coverage.pb.true <- (sauc.true >= dta.ci$SAUC_biasL) &
  #   (sauc.true <= dta.ci$SAUC_biasU)
  # coverage.pb.psauc <- (sauc[1] >= dta.ci$SAUC_biasL) &
  #   (sauc[1] <= dta.ci$SAUC_biasU)
  # reject <- (dta.ci$P < 0.05)

  res <- c(
    sauc.true,
    sauc,
    gamma.true,
    gamma,
    m.selection.p
    # dta.ci$SAUC_biasL,
    # dta.ci$SAUC_biasU,
    # coverage.pb.psauc,
    # coverage.pb.true,
    # dta.ci$SAUC_ciL,
    # dta.ci$SAUC_ciU,
    # coverage.ci.psauc,
    # coverage.ci.true,
    # reject
  )
  names(res) <- c(
    "true.sauc",
    "p.sauc",
    "s.sauc",
    "tau.sauc",
    "true.gam",
    "p.gam",
    "s.gam",
    "tau.gam",
    "prop.mp"
    # "wcb.L",
    # "wcb.U",
    # "cp.b.psauc",
    # "cp.b.true",
    # "wc.ciL",
    # "wc.ciU",
    # "cp.ci.psauc",
    # "cp.ci.true",
    # "reject"
  )

  return(res)
}
