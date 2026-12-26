## -------------------
## summarize in mean
## --------------------
## Run from the DTA-simulations/ folder (paths below are relative to it).

## Load packages
library(dplyr)
library(knitr)
library(kableExtra)

## sample size
SS <- 20
K <- 500
prt.ttau.result <- FALSE
lndor <- FALSE
ttt <- ifelse(prt.ttau.result, "ttau", "etau")

## Load scenario data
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

## rows of grid to summarise (no hard-coded 1:8 / 9:16)
tau.i <- which(grid$use.true.tau == prt.ttau.result)

## load one .RData file and return the object DATA it contains
## (fails loudly instead of silently reusing the previous DATA)
load_DATA <- function(file) {
  e <- new.env()
  load(file, envir = e)
  if (!exists("DATA", envir = e, inherits = FALSE)) {
    stop("No object 'DATA' in ", file)
  }
  e$DATA
}

# procs <- c("SProc1", "SProc2", "SProc3")
procs <- c("SProc1")
allres <- vector("list", length(procs))
names(allres) <- procs

for (proc in procs) {
  res <- vector("list", length(tau.i))
  for (j in seq_along(tau.i)) {
    g <- grid[tau.i[j], ]
    true.tau12 <- set[g$row.n, "tau12"]
    true.tau22 <- set[g$row.n, "tau22"]
    true.sauc <- set[g$row.n, "sauc"]

    subfolder <- ifelse(
      lndor,
      ifelse(proc == "SProc2", "0.3_0.3", "1_1"),
      ifelse(proc == "SProc2", "0.3_0", "1_0")
    )
    folder1 <- paste0("simulation_results/", proc, "/K", K, "/", subfolder, "/")
    tt <- ifelse(g$use.true.tau, "_ttau_", "_etau_")
    DATA <- load_DATA(paste0(
      folder1,
      "AS",
      g$as,
      "_r",
      g$row.n,
      tt,
      "S",
      SS,
      ".RData"
    ))

    res[[j]] <- DATA |>
      as.data.frame() |>
      filter(status.min %in% c(0, 10), status.max %in% c(0, 10)) |>
      mutate(
        ci_cover = SAUC_ciL <= true.sauc & true.sauc <= SAUC_ciU,
        width.ci = SAUC_ciU - SAUC_ciL,
        bias_cover = SAUC_biasL <= true.sauc & true.sauc <= SAUC_biasU,
        width.bias = SAUC_biasU - SAUC_biasL
      ) |>
      summarise(
        # n_valid2 = sum(!is.na(ci_cover)),
        # n_valid = sum(status.min %in% c(0, 10)),
        n_valid = n(),
        p_valid = mean(!is.na(ci_cover)), # proportion, as in the footnote
        coverage = mean(ci_cover, na.rm = TRUE),
        mc_se = sqrt(coverage * (1 - coverage) / n_valid),
        mean_width_ci = mean(width.ci, na.rm = TRUE),
        mean_width_bias = mean(width.bias, na.rm = TRUE),
        bias_coverage = mean(bias_cover, na.rm = TRUE),
        reject = mean(P < 0.05, na.rm = TRUE),
        pb.sauc = mean(SAUC - true.sauc, na.rm = TRUE),
        pb.tau12 = mean(tau12 - true.tau12, na.rm = TRUE),
        pb.tau22 = mean(tau22 - true.tau22, na.rm = TRUE),
        sel.p = mean(p, na.rm = TRUE)
      ) |>
      mutate(
        true.sauc = true.sauc,
        proc = proc,
        row.n = g$row.n,
        as = g$as,
        use.true.tau = g$use.true.tau
      )
  }
  allres[[proc]] <- do.call(rbind, res)
}

all <- do.call(rbind, allres)
all

## ------------------------------
## kable
## ------------------------------

proc_lab <- c(SProc1 = "(S1)", SProc2 = "(S2)", SProc3 = "(S3)")

summ <- all |>
  mutate(` ` = ifelse(!duplicated(proc), proc_lab[proc], "")) |>
  transmute(
    ` `,
    `No.` = row.n,
    SAUC = true.sauc,
    PB = pb.sauc,
    `Width (WCB)` = mean_width_bias,
    `CP (WCB)` = bias_coverage,
    `Width (WCCI)` = mean_width_ci,
    `CP (WCCI)` = coverage,
    Reject = reject,
    Valid = n_valid,
    MCSE = mc_se,
    MSP = sel.p
  ) |>
  mutate(across(where(is.numeric) & !`No.`, ~ round(.x, 3)))

n_per_proc <- length(tau.i)
driver <- ifelse(
  lndor,
  "the precision of the lnDOR",
  "the precision of logit(Se)"
)

tab <- kbl(
  summ,
  format = "latex",
  booktabs = TRUE,
  digits = 3,
  row.names = FALSE,
  col.names = c(
    " ",
    "No.",
    "SAUC",
    "PB",
    "Width",
    "CP", # WCB
    "Width",
    "CP", # WCCI
    "Reject",
    "Valid",
    "MCSE",
    "MSP"
  ),
  escape = FALSE,
  linesep = c(rep("", n_per_proc - 1), "\\addlinespace"),
  caption = sprintf(
    "Simulation results under selection process (S1)--(S3) when PB is driven by %s;
  the worst-case methods were derived using the %s $\\Omega$ and constraint (D4.1).
  The size of population studies is $S = %d$, and the size of random samples is $K = %d$.",
    driver,
    ifelse(prt.ttau.result, "true", "REML of"),
    SS,
    K
  )
) |>
  add_header_above(c(" " = 4, "WCB" = 2, "WCCI" = 2, " " = 4)) |>
  footnote(
    "CP: 95\\\\% empirical coverage probability of the true SAUC;
    MCSE: Monte Carlo SE of the WCCI coverage;
    Reject: rejection rate of the worst-case test of $H_0$: SAUC = 0.5 at the 5\\\\% level (size in No. 1 and 5);
    Valid: proportion of non-NA estimations.",
    escape = FALSE,
    threeparttable = TRUE
  )

out_file <- sprintf(
  "simulation_results/tab_K%d_S%d_%s_%s.tex",
  K,
  SS,
  ttt,
  ifelse(lndor, "lndor", "se")
)
writeLines(as.character(tab), out_file)
