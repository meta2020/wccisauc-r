##******************************************************************************
##
## SIMULATION EXPERIMENT
##
##******************************************************************************

simu <- function(
  set,
  row.n,
  s.mech = c("heckman", "step"),
  heckman.gamma
) {
  # row.n <- 1
  # set <- set50
  # s.mech <- "heckman"

  conf <- set[row.n, ]
  sauc.true <- conf$sauc

  ##
  ## generate population data
  ##

  pdata <- sim.pdata(
    S = conf$S,
    theta1 = conf$theta1,
    theta2 = conf$theta2,
    tau11 = conf$tau11,
    tau22 = conf$tau22,
    tau12 = conf$tau12,
    mean.v = conf$mean.v
  )

  S <- conf$S

  if (s.mech == "heckman") {
    ##
    ## A. Heckman-type selection function (R/heckman.select.R):
    ##

    gamma <- heckman.gamma[row.n, ]

    study.p <- heckman.p(pdata, gamma$gamma0, gamma$gamma1, type = gamma$type)

    ##
    ## generate selected data
    ##
    study.select <- heckman.select(pdata, gamma$gamma0, gamma$gamma1,
      rho = gamma$rho, type = gamma$type
    )
    sdata <- pdata[study.select, ]

    e.selection.p <- mean(study.p, na.rm = TRUE)
    m.selection.p <- nrow(sdata) / nrow(pdata)
  } else {
    ##
    ##
    ## B. marginal selection probability by step function on the p-value of the lnDOR
    ##

    lndor <- with(pdata, (y1 + y2) / (sqrt(v1 + v2)))
    study.pvalue <- 2 *
      pnorm(
        abs(lndor),
        lower.tail = FALSE
      )

    study.select <- (study.pvalue < 0.05)

    sdata <- pdata[study.select, ]

    e.selection.p <- NA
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
      S = cbind(v1, rep(0, S), v2),
      data = pdata,
      method = "ml"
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

  if (TRUE %in% study.select) {
    fit.s <- try(
      mixmeta::mixmeta(
        cbind(y1, y2),
        S = cbind(v1, rep(0, nrow(sdata)), v2),
        data = sdata,
        method = "ml"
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
  }

  ##
  ## 3. worst-case analysis on sdata
  ##

  dta.ci <- wc_sauc_analysis(
    dat = sdata,
    theta1 = ml.s["theta1"],
    theta2 = ml.s["theta2"],
    tau11 = conf$tau11,
    tau22 = conf$tau22,
    tau12 = conf$tau12,
    p_grid = 0.7,
    K = 2000,
    assumptions = 3,
    points = "sobol",
    seed = NULL,
    variance = "conditional",
    lambda = conf$tau12 / conf$tau22,
    alpha = 0.05,
    pvalue = TRUE,
    verbose = TRUE,
    lambda_var = "none"
  )

  ## COMBINE RES ------------------------------------------------

  x <- cbind(ml.p, ml.s)
  sauc <- SAUC(x[1:5, ])
  names(sauc) <- c("p.sauc", "s.sauc")

  coverage.ci.true <- (sauc.true >= dta.ci$SAUC_ciL) &
    (sauc.true <= dta.ci$SAUC_ciU)
  coverage.ci.psauc <- (sauc[1] >= dta.ci$SAUC_ciL) &
    (sauc[1] <= dta.ci$SAUC_ciU)
  coverage.pb.true <- (sauc.true >= dta.ci$SAUC_biasL) &
    (sauc.true <= dta.ci$SAUC_biasU)
  coverage.pb.psauc <- (sauc[1] >= dta.ci$SAUC_biasL) &
    (sauc[1] <= dta.ci$SAUC_biasU)
  reject <- (dta.ci$P < 0.05)

  res <- c(
    conf$sauc,
    sauc,
    e.selection.p,
    m.selection.p,
    dta.ci$SAUC_biasL,
    dta.ci$SAUC_biasU,
    coverage.pb.psauc,
    coverage.pb.true,
    dta.ci$SAUC_ciL,
    dta.ci$SAUC_ciU,
    coverage.ci.psauc,
    coverage.ci.true,
    reject
  )
  names(res) <- c(
    "true",
    "p.sauc",
    "s.sauc",
    "mean.mp",
    "prop.mp",
    "wcb.L",
    "wcb.U",
    "cp.b.psauc",
    "cp.b.true",
    "wc.ciL",
    "wc.ciU",
    "cp.ci.psauc",
    "cp.ci.true",
    "reject"
  )

  return(res)
}

# ## test function
# rm(list = ls())
# source("R/sauc.R")
# source("R/sim.pdata.R")
# load("scenarios/heckman.gamma.RData")
# load("scenarios/set15.RData")
# source("R/worst_case_bound_ci.R")

# for (row.n in 1:12) {
#   print(simu(
#     set = set15,
#     row.n = row.n,
#     s.mech = "heckman",
#     heckman.gamma = heckman.gamma
#   ))
# }

# for (row.n in 1:12) {
#   print(simu(
#     set = set15,
#     row.n = row.n,
#     s.mech = "step"
#   ))
# }
