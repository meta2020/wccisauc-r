## ==========================================================================
##
## Simulation studies when data-generating process is true model (SProc1)
##
## ==========================================================================
log.name <- paste0("sproc1", as.numeric(Sys.time()), ".txt")
sink(log.name)

msg_file <- file(log.name, open = "at")
sink(msg_file, type = "message")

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
betaset <- "1_0"

## sample size
SS <- 100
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
  use.true.tau = c(TRUE, FALSE),
  as = 1,
  stringsAsFactors = FALSE
)
grid$i <- seq_len(nrow(grid))

## the above is needed for both simulation and summary

## ------------------------------------------------------------------------------
##
## large parallel computing
##
##
ncores <- detectCores()
cl <- makeCluster(min(76, ncores), "SOCK")
doSNOW::registerDoSNOW(cl)

t0 <- Sys.time()

set.seed(2026)
for (i in 2:(nrow(grid))) {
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
          true.alpha = true.alpha,
          S = SS,
          sel.mech = "SProc1",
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
  ## creat folder path
  # subfd1 <- ifelse(g$wc.var == "conditional", "con_var", "uncon_var")
  folder1 <- paste0("simulation_results/SProc1/K", K, "/", betaset, "/")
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

message(paste0("Finish", Sys.time()))

sink(type = "message")
# close(msg_file)
sink()
