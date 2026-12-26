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
source("R/compare.R")
source("R/sim.pdata.R")
source("R/wc_gen.R")
source("R/wcb_ci_dta.R")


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
betaset <- "0.3_0" ##

## sample size
SS <- 100
## random samples
K <- 500

## repeat times
re <- 1000

##Load scenario data
load("scenarios/set.RData")

## load alpha set and set path
load(paste0("scenarios/heckman_alpha_", betaset, ".RData"))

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
for (i in seq_len(nrow(grid))) {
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
          sel.mech = "SProc2",
          heckman.alpha = heckman.alpha,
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
  # subfd1 <- ifelse(g$wc.var == "conditional", "con_var", "uncon_var")
  # folder1 <- paste0("simulation_results/SProc2/", betaset, "/")
  folder1 <- paste0("simulation_results/SProc2/K", K, "/", betaset, "/")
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
