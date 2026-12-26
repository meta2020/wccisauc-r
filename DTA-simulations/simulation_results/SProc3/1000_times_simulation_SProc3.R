## ==========================================================================
##
## Simulation studies when data-generating process is Hedge's model (SProc3)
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
source("R/compare.R")
source("R/sim.pdata.R")
source("R/wc_gen.R")
source("R/wcb_ci_dta.R")


##*************************************************
##
## Simulation studies start
##
## - beta1 = 1  beta2 = 1
## - beta1 = 1  beta2 = 0
## - beta1 = 0  beta2 = 1
##
##**************************************************

## other settings
betaset <- c(1, 0)

## sample size
SS <- 100
## random samples
K <- 500

## repeat times
re <- 1000

##Load scenario data
load("scenarios/set.RData")


## scenarios grid
grid <- expand.grid(
  row.n = 1:nrow(set),
  wc.var = c("conditional"),
  use.true.tau = c(TRUE, FALSE),
  as = 1,
  stringsAsFactors = FALSE
)
grid$i <- seq_len(nrow(grid))

## ------------------------------------------------------------------------------
##
## large parallel computing
##
##
ncores <- detectCores()
cl <- makeCluster(ncores - 2, "SOCK")
doSNOW::registerDoSNOW(cl)

t0 <- Sys.time()

set.seed(2026)
for (i in 1) {
  g <- grid[i, ]
  DATA <- foreach(
    r = 1:re,
    .combine = "rbind",
    .packages = c("ECOSolveR")
  ) %dorng%
    {
      tryCatch(
        comp(
          set = set,
          row.n = g$row.n,
          S = SS,
          sel.mech = "SProc3",
          beta1 = betaset[1],
          beta2 = betaset[2],
          wc.assum = g$as,
          wc.constraint = "A3#",
          wc.K = K,
          dta.ci.var = "conditional",
          dta.ci.true.tau = g$use.true.tau,
          tau.emtd = "reml"
        ),
        error = function(e) NULL
      )
    }

  folder1 <- paste0(
    "simulation_results/SProc3/K",
    K,
    "/",
    paste0(betaset, collapse = "_"),
    "/"
  )
  tt <- ifelse(g$use.true.tau, "_ttau_", "_etau_")
  ## create folder
  dir.create(folder1, recursive = TRUE, showWarnings = FALSE)
  save(
    DATA,
    file = paste0(folder1, "AS", g$as, "_r", g$row.n, tt, "S", SS, ".RData")
  )
  print(sprintf(
    "Finish: %s, grid %d, time: %.4f",
    SS,
    i,
    as.numeric(difftime(Sys.time(), t0, units = "hours"))
  ))
}
parallel::stopCluster(cl)
## ------------------------------------------------------------------------------------
