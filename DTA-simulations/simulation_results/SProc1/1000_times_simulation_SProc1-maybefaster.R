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
betaset <- "1_1" ##
SS <- "S1" ## sample size
ss <- ifelse(SS == "S1", "_S1_", "_S2_")

##Load scenario data
load("scenarios/set.RData")

## load alpha set and set path
load(paste0("scenarios/true_alpha_", betaset, ".RData"))


## ------------------------------------------------------------------------------
## settings for this PC: 16 physical cores / 32 threads
## ------------------------------------------------------------------------------

n.workers <- 30 # dedicated run (overnight). Use 15 if you want to keep working on the PC.
re <- 1000 # replicates per cell
chunk <- 10 # replicates per task -> 14,400 tasks, ~480 per worker

## ------------------------------------------------------------------------------
## scenario grid
## ------------------------------------------------------------------------------
grid <- expand.grid(
  row.n = 1:nrow(set),
  wc.var = c("conditional", "unconditional"),
  use.true.tau = c(TRUE, FALSE),
  as = 1:3,
  stringsAsFactors = FALSE
)
grid$i <- seq_len(nrow(grid))

## task list: (cell i, chunk c); slow "conditional" cells first
tasks <- expand.grid(c = seq_len(ceiling(re / chunk)), i = grid$i)
tasks <- tasks[order(grid$wc.var[tasks$i] != "conditional", tasks$i, tasks$c), ]

## temporary chunk files -> restartable: finished chunks are skipped
tmpdir <- "simulation_results/SProc1/tmp"
dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
tmpfile <- function(i, c) {
  file.path(tmpdir, sprintf("cell%03d_chunk%03d.rds", i, c))
}
todo <- tasks[!file.exists(tmpfile(tasks$i, tasks$c)), ]
cat(nrow(todo), "of", nrow(tasks), "tasks to run on", n.workers, "workers\n")

## ------------------------------------------------------------------------------
## parallel computing
## ------------------------------------------------------------------------------
cl <- makeCluster(n.workers, "SOCK")
registerDoSNOW(cl)

## one thread per worker: avoid oversubscribing the 32 threads
clusterEvalQ(cl, {
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1"
  )
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1)
  }
  NULL
})

pb <- txtProgressBar(max = nrow(todo), style = 3)
opts <- list(progress = function(n) setTxtProgressBar(pb, n))

t0 <- Sys.time()
set.seed(2026)

foreach(
  j = seq_len(nrow(todo)),
  .packages = c("ECOSolveR", "Matrix", "mixmeta"),
  .options.snow = opts,
  .errorhandling = "pass"
) %dorng%
  {
    i <- todo$i[j]
    c <- todo$c[j]
    g <- grid[i, ]
    reps <- ((c - 1) * chunk + 1):min(c * chunk, re)

    out <- lapply(reps, function(r) {
      res <- tryCatch(
        comp(
          set = set,
          row.n = g$row.n,
          S = SS,
          sel.mech = "SProc1",
          wc.assum = g$as,
          wc.constraint = "A3#",
          wc.K = 2000,
          dta.ci.var = g$wc.var,
          dta.ci.true.tau = g$use.true.tau
        ),
        error = function(e) NULL
      )
      if (is.null(res)) NULL else cbind.data.frame(i = i, r = r, t(res))
    })
    saveRDS(do.call(rbind, out), tmpfile(i, c))
    NULL
  }

close(pb)
stopCluster(cl)
cat(sprintf(
  "Elapsed: %.2f hours\n",
  as.numeric(difftime(Sys.time(), t0, units = "hours"))
))

## ------------------------------------------------------------------------------
## combine chunks -> one file per cell
## ------------------------------------------------------------------------------
for (i in grid$i) {
  g <- grid[i, ]
  files <- list.files(tmpdir, sprintf("^cell%03d_chunk", i), full.names = TRUE)
  DATA <- do.call(rbind, lapply(files, readRDS))

  subfd1 <- ifelse(g$wc.var == "conditional", "con_var", "uncon_var")
  tt <- ifelse(g$use.true.tau, "ttau", "etau")
  folder1 <- file.path("simulation_results/SProc1", subfd1)
  dir.create(folder1, recursive = TRUE, showWarnings = FALSE)

  save(
    DATA,
    file = file.path(
      folder1,
      sprintf("as%d%sr%d_%s.RData", g$as, ss, g$row.n, tt)
    )
  )
  cat(sprintf("cell %3d: %d / %d replicates\n", i, nrow(DATA), re))
}
## ------------------------------------------------------------------------------------

## ------------
## summarize
## ------------

res0 <- NULL
for (i in 1:nrow(set)) {
  load(paste0(folder1, "sim_r", i, ".RData"))
  res <- DATA |>
    as.data.frame() |>
    mutate(
      ci_cover = ciL.gm <= true.gm & true.gm <= ciU.gm,
      width = ciU.gm - ciL.gm,
      bias_cover = wcb.L.gm <= true.gm & true.gm <= wcb.U.gm # bias interval contains the truth
    ) |>
    summarise(
      n_valid = sum(!is.na(ci_cover)),
      # n_valid = mean(stat),
      coverage = mean(ci_cover, na.rm = TRUE),
      mc_se = sqrt(coverage * (1 - coverage) / n_valid), # Monte Carlo SE
      mean_width = mean(width, na.rm = TRUE),
      bias_coverage = mean(bias_cover, na.rm = TRUE),
      reject = mean(pvalue < 0.05),
      sauc = mean(true.sauc, na.rm = TRUE),
      s.sauc = mean(s.sauc, na.rm = TRUE),
      sel.p = mean(marg.selp, na.rm = TRUE)
    )

  res0 <- rbind(res0, res)
}
res0
