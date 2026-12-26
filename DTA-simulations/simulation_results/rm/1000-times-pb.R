##******************************************************************************
##
## 1000 TIMES SIMULATION EXPERIMENT
##
## SAVE DATA INTO DIFFERENT FOLDERS IN results-RData-Rmd/t12 or results-RData-Rmd/t0.7
##
##
##******************************************************************************
rm(list = ls())

## 1. LOAD PKGS

library("mixmeta")
library("foreach")
library("parallel")
library("doSNOW")
library("doRNG")
library("ECOSolveR")
library("Matrix")
load("scenarios/heckman2.alpha.RData")
load("scenarios/set.RData")

## 2. LOAD SIMULATION FUNCTIONS

# .files.sources <- list.files("R/")
# sapply(paste0("R/", .files.sources), source)

source("R/sauc.R")
source("R/compare.test.R")
source("R/sim.pdata.R")
# source("R/worst_case_bound_ci.R")

## 3. CHOOSE ONE OF THE scenariosS

# tset <- "t12"  ## SMALL TAU
# tset <- "t0.7"   ## LARGE TAU

## 4. 1000 TIMES REPEAT FOR 3 SETTING OF C=(c11, c22)

re <- 500


##******************************************************************************
##
## 5 MODELS COMPARISON: PROPOSED.c, PROPOSED (c1=c2), PROPOSED (c1=1), Reitsma.O, Reistma.P
## TRUE c: c11=c22=0.5
##
## RESULTS DATA SAVE INTO /c11/
## FOLDER 1 ----
##
##******************************************************************************

ncores <- detectCores()
cl <- makeCluster(ncores - 2, "SOCK")
doSNOW::registerDoSNOW(cl)


t <- proc.time()


# load(paste0("scenarios/scenarios-", tset, "/set-", tset, "-c11.RData"))

folder1 <- paste0("simulation-results/result1/")

set.seed(2026)
for (row.n in 1:nrow(set)) {
  ## j row  # scenarios

  DATA <- foreach(
    r = 1:re,
    .combine = "rbind",
    .packages = c("ECOSolveR")
  ) %dorng%
    {
      comp.test(
        set = set,
        row.n,
        S = "S2",
        s.mech = "heckman",
        heckman.alpha = heckman.alpha
      )
    }
  save(DATA, file = paste0(folder1, "sim_r", row.n, ".RData"))
}


parallel::stopCluster(cl)
proc.time() - t


vapply(
  1:nrow(set),
  function(row.n) {
    load(paste0(folder1, "sim_r", row.n, ".RData"))
    means <- colMeans(DATA, na.rm = TRUE)
    c(100 * (means[2:4] - means[1]), means[6:8] - means[5])
  },
  c(p.sauc = 0, s.sauc = 0, tau.sauc = 0, p.gam = 0, s.gam = 0, tau.gam = 0)
)

vapply(
  1:nrow(set),
  function(row.n) {
    load(paste0(folder1, "sim_r", row.n, ".RData"))
    colMeans(DATA, na.rm = TRUE)
  },
  c(
    tr.sauc = 0,
    p.sauc = 0,
    s.sauc = 0,
    tau.sauc = 0,
    tr.gam = 0,
    p.gam = 0,
    s.gam = 0,
    tau.gam = 0,
    mp = 0
  )
)
