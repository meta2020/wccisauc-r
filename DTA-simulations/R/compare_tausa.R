##******************************************************************************
##
## Sensitivity analysis on lambda
## Simulation experiments: WCCI as the union over a confidence set for lambda
##
## For each replicate:
##   1. estimate Omega by REML (or ML) from the published studies;
##   2. build a 100(1 - alpha_lam)% Wald CI for lambda = tau12 / tau22,
##      with Var(lambda_hat) from var_lambda();
##   3. compute the 100(1 - alpha_ci)% WCCI with lambda held FIXED
##      (lambda_var = "none") at each point of a grid over that CI;
##   4. report the union: min of the lower limits, max of the upper limits.
## By the Bonferroni inequality, the union covers the true SAUC with
## probability at least 1 - alpha_lam - alpha_ci (default 0.01 + 0.04 = 0.05).
##
## Requires the same functions as compare.R: sim.pdata(), sim.pdata.hedge(),
## dta_prepare(), meta_fit_dta(), var_lambda(), wc_sauc_analysis().
##
##******************************************************************************

## generate the population data and keep the published studies
## (the same data-generating code as comp() in compare.R)
gen_sdata <- function(
  set.i,
  row.n,
  S,
  sel.mech,
  true.alpha,
  heckman.alpha,
  beta1,
  beta2
) {
  if (sel.mech == "SProc1") {
    a <- true.alpha[row.n, ]
    pdata <- sim.pdata(
      set.i = set.i,
      S = S,
      true.select = "true",
      alpha0 = a$alpha0,
      alpha1 = a$alpha1,
      rho1 = a$rho1,
      rho2 = a$rho2,
      beta1 = a$beta1,
      beta2 = a$beta2
    )
  } else if (sel.mech == "SProc2") {
    a <- heckman.alpha[row.n, ]
    pdata <- sim.pdata(
      set.i = set.i,
      S = S,
      true.select = "heckman",
      alpha0 = a$alpha0,
      alpha1 = a$alpha1,
      alpha2 = a$alpha2,
      rho1 = a$rho1,
      rho2 = a$rho2
    )
  } else {
    pdata <- sim.pdata.hedge(
      set.i = set.i,
      S = S,
      beta1 = beta1,
      beta2 = beta2,
      cutoff = c(0.05, 0.1),
      wi = c(0.9, 0.7, 0.4)
    )
  }
  sdata <- pdata[pdata$z > 0, ]
  list(sdata = sdata, msp = nrow(sdata) / nrow(pdata))
}

comp_union <- function(
  set,
  row.n = 1,
  S = 20,
  sel.mech = c("SProc1", "SProc2", "SProc3"),
  true.alpha = NULL, ## needed for SProc1
  heckman.alpha = NULL, ## needed for SProc2
  beta1 = 1, ## used in SProc3 only
  beta2 = 1, ## used in SProc3 only
  wc.assum = 1,
  wc.constraint = c("A3#", "A3"),
  wc.K = 500,
  dta.ci.var = "conditional",
  tau.emtd = c("reml", "ml"),
  alpha_lam = 0.01, ## level of the CI for lambda
  alpha_ci = 0.04, ## level of each WCCI; alpha_lam + alpha_ci = overall level
  n_grid = 3, ## grid points over the lambda CI, ends included (3 = ends + midpoint)
  seed = 2026 ## fixed Sobol point set: the same points at every lambda
) {
  sel.mech <- match.arg(sel.mech)
  wc.constraint <- match.arg(wc.constraint)
  tau.emtd <- match.arg(tau.emtd)
  set.i <- set[row.n, ]

  g <- gen_sdata(
    set.i,
    row.n,
    S,
    sel.mech,
    true.alpha,
    heckman.alpha,
    beta1,
    beta2
  )

  ## lambda-hat and its CI from the published studies
  d <- dta_prepare(g$sdata) ## prepared data (y1, y2, s1sq, s2sq) for var_lambda()
  fit <- meta_fit_dta(g$sdata, method = tau.emtd) ## takes the raw data (v1, v2)
  lam_hat <- fit$Omega[1, 2] / fit$Omega[2, 2]
  v_lam <- var_lambda(
    d,
    fit,
    if (tau.emtd == "reml") "fisher_reml" else "fisher_ml"
  )
  if (!is.finite(v_lam) || v_lam < 0) {
    stop("invalid variance of lambda_hat")
  }
  if (n_grid < 2) {
    stop("n_grid must be at least 2: the union needs both ends of the CI")
  }
  half <- qnorm(1 - alpha_lam / 2) * sqrt(v_lam)
  lam_grid <- seq(lam_hat - half, lam_hat + half, length.out = n_grid)

  ## WCCI at each fixed lambda
  res <- do.call(
    rbind,
    lapply(lam_grid, function(l) {
      wc_sauc_analysis(
        dat = g$sdata,
        method = tau.emtd,
        p_grid = g$msp,
        K = wc.K,
        assumptions = wc.assum,
        points = "sobol",
        seed = seed,
        variance = dta.ci.var,
        lambda = l, ## one lambda from the grid per call
        lambda_var = "none", ## lambda uncertainty is handled by the union
        alpha = alpha_ci,
        alternative = "two.sided",
        pvalue = FALSE,
        verbose = FALSE,
        constraint = wc.constraint
      )
    })
  )

  ciL <- min(res$SAUC_ciL)
  ciU <- max(res$SAUC_ciU)
  wcbL <- min(res$SAUC_biasL)
  wcbU <- max(res$SAUC_biasU)
  data.frame(
    row.n = row.n,
    sel.mech = sel.mech,
    S = S,
    K = wc.K,
    msp = g$msp,
    sauc.true = set.i$sauc,
    lam_hat = lam_hat,
    lam_L = min(lam_grid),
    lam_U = max(lam_grid),
    lam_covered = (set.i$lambda >= min(lam_grid)) &
      (set.i$lambda <= max(lam_grid)),
    SAUC_ciL = ciL,
    SAUC_ciU = ciU,
    SAUC_biasL = wcbL,
    SAUC_biasU = wcbU,
    width_ci = ciU - ciL,
    width_wcb = wcbU - wcbL,
    cover_ci = (set.i$sauc >= ciL) & (set.i$sauc <= ciU),
    cover_wcb = (set.i$sauc >= wcbL) & (set.i$sauc <= wcbU),
    reject = (ciL > 0.5) | (ciU < 0.5), ## union test of H0: SAUC = 0.5
    ## TRUE if both union limits were attained at an end of the lambda grid;
    ## FALSE means the limits are not monotone in lambda and interior points matter
    ends_attained = (which.min(res$SAUC_ciL) %in% c(1, n_grid)) &
      (which.max(res$SAUC_ciU) %in% c(1, n_grid))
  )
}

## summary over replicates, in the columns of the paper's tables
summ_union <- function(out) {
  out <- out[is.finite(out$SAUC_ciL) & is.finite(out$SAUC_ciU), ]
  R <- nrow(out)
  cp <- mean(out$cover_ci)
  data.frame(
    SAUC = out$sauc.true[1],
    WCB_width = mean(out$width_wcb),
    WCB_CP = mean(out$cover_wcb),
    WCCI_width = mean(out$width_ci),
    WCCI_CP = cp,
    Reject = mean(out$reject),
    Valid = R,
    MCSE = sqrt(cp * (1 - cp) / R),
    MSP = mean(out$msp),
    lambda_CI_cover = mean(out$lam_covered), ## should be >= 1 - alpha_lam
    ends_attained = mean(out$ends_attained) ## near 1: the two ends suffice
  )
}

## ---------------------------------------------------------------------------
## Example: S1, scenario 3, S = 20 (the case with the worst coverage)
##
## source("R/compare_union.R")
## library(foreach); library(doRNG)
## cl <- parallel::makeCluster(parallel::detectCores() - 2); doSNOW::registerDoSNOW(cl)
## set.seed(2026)
## out <- foreach(r = 1:1000, .combine = rbind, .errorhandling = "remove",
##                .packages = c("mixmeta", "ECOSolveR", "qrng")) %dorng% {
##   comp_union(set, row.n = 3, S = 20, sel.mech = "SProc1",
##              true.alpha = true.alpha, heckman.alpha = heckman.alpha)
## }
## parallel::stopCluster(cl)
## summ_union(out)
## ---------------------------------------------------------------------------
