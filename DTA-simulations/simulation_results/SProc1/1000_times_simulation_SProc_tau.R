## ---------------------------------------------------------------------------
## Example: S1, scenario 3, S = 20 (the case with the worst coverage)
## Sensitivity analysis on the tau
## ---------------------------------------------------------------------------
## ==========================================================================
##
## Simulation studies when data-generating process is true model (SProc1)
##
## ==========================================================================

rm(list = ls())

## Load packages
library(mixmeta)
library(foreach)
library(parallel)
library(doSNOW)
library(doRNG)
library(ECOSolveR)
library(Matrix)
library(dplyr)


## Load functions
source("R/sauc.R")
source("R/sim.pdata.R")
source("R/wc_gen.R")
source("R/wcb_ci_dta.R")
source("R/compare_tausa.R")

##*************************************************
##
## Simulation studies start
##
## - true1: alpha2 = 0.3  beta1 = 1  beta2 = 1
## - true2: alpha2 = 0.3  beta1 = 1  beta2 = 0
## - true3: alpha2 = 0.3  beta1 = 0  beta2 = 1
##
##**************************************************

## other settings
betaset <- "1_1"

## sample size
SS <- 20
## random samples
K <- 500

## repeat times
re <- 1000


##Load scenario data
load("scenarios/set.RData")
## load alpha set and set path
load(paste0("scenarios/true_alpha_", betaset, ".RData"))

## scenarios grid
grid <- expand.grid(
  row.n = 1:nrow(set),
  use.true.tau = c(FALSE),
  as = 1,
  stringsAsFactors = FALSE
)
grid$i <- seq_len(nrow(grid))


cl <- parallel::makeCluster(parallel::detectCores() - 2)
doSNOW::registerDoSNOW(cl)
set.seed(2026)

# ## functions the workers need (sourced files define them in the global environment)
# fun_export <- c(
#   "comp_union", "gen_sdata", "sim.pdata", "sim.pdata.hedge",
#   "dta_prepare", "meta_fit_dta", "var_lambda", "wc_sauc_analysis"
# )
# fun_export <- intersect(fun_export, ls(globalenv())) ## only those that exist

t0 <- Sys.time()

for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]

  DATA <- foreach(
    r = 1:re,
    .combine = "rbind",
    # .export = fun_export,
    .packages = c("mixmeta", "ECOSolveR", "qrng", "Matrix", "dplyr", "mvtnorm")
  ) %dorng%
    {
      tryCatch(
        comp_union(
          set = set,
          row.n = g$row.n,
          S = SS,
          sel.mech = "SProc1",
          true.alpha = true.alpha,
          heckman.alpha = NULL, ## not used in SProc1
          wc.assum = g$as,
          wc.constraint = "A3#",
          wc.K = K,
          dta.ci.var = "conditional",
          tau.emtd = "reml",
          alpha_lam = 0.01, ## level of the CI for lambda
          alpha_ci = 0.04, ## level of each WCCI; alpha_lam + alpha_ci = overall level
          n_grid = 3, ## grid points over the lambda CI, ends included (3 = ends + midpoint)
          seed = 2026 ## same Sobol points at every lambda, so the union reflects lambda only
        ),
        error = function(e) NULL
      )
    }

  ## save the results of this grid row (inside the loop)
  folder1 <- paste0("simulation_results/SProc1/K", K, "/", betaset, "/")
  tt <- ifelse(g$use.true.tau, "_ttau_", "_etau_")
  dir.create(folder1, recursive = TRUE, showWarnings = FALSE)
  save(
    DATA,
    file = paste0(
      folder1,
      "AS",
      g$as,
      "_r",
      g$row.n,
      tt,
      "union_S",
      SS,
      ".RData"
    )
  )
  print(sprintf(
    "Finish: S = %s, grid %d of %d, valid %d, time: %.4f h",
    SS,
    i,
    nrow(grid),
    if (is.null(DATA)) 0L else nrow(DATA),
    as.numeric(difftime(Sys.time(), t0, units = "hours"))
  ))
}
parallel::stopCluster(cl)
