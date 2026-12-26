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
K <- 2000
prt.ttau.result <- TRUE
lndor <- TRUE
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

procs <- c("SProc1", "SProc2", "SProc3")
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
        # n_valid = sum(!is.na(ci_cover)),
        # p_valid = mean(!is.na(ci_cover)), # proportion, as in the footnote
        n_valid = n(),
        coverage = mean(ci_cover),
        mc_se = sqrt(coverage * (1 - coverage) / n_valid),
        mean_width_ci = mean(width.ci),
        mean_width_bias = mean(width.bias),
        bias_coverage = mean(bias_cover),
        reject = mean(P < 0.05),
        pb.sauc = mean(SAUC - true.sauc),
        pb.tau12 = mean(tau12 - true.tau12),
        pb.tau22 = mean(tau22 - true.tau22),
        sel.p = mean(p)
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

##
## SROC of the scenarios
##
## true SROC curve of each scenario: logit Se = gamma - lambda * logit(1 - Sp)
library(ggplot2)
source("R/sauc.R") # sroc_curve(x, gamma, lambda)

fpr_grid <- seq(0.001, 0.999, length.out = 400)
sc_lab <- sprintf("No. %d (SAUC = %.3f)", seq_len(nrow(set)), set$sauc)

sroc_df <- do.call(
  rbind,
  lapply(seq_len(nrow(set)), function(k) {
    data.frame(
      scen = sc_lab[k],
      fpr = fpr_grid,
      se = sroc_curve(fpr_grid, set$gam[k], set$tau12[k] / set$tau22[k])
    )
  })
)
sroc_df$scen <- factor(sroc_df$scen, levels = sc_lab)

## summary operating point (1 - Sp, Se); columns 1-2 of set are Se, Sp
pt_df <- data.frame(
  scen = factor(sc_lab, levels = sc_lab),
  fpr = 1 - set[, 2],
  se = set[, 1]
)

g_sroc <- ggplot(sroc_df, aes(fpr, se)) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dotted",
    colour = "grey50"
  ) +
  geom_line(linewidth = 0.7) +
  geom_point(data = pt_df, shape = 21, fill = "white", size = 2) +
  facet_wrap(~scen, nrow = 2, ncol = 4) +
  scale_x_continuous(
    "1 \u2212 Specificity",
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    "Sensitivity",
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    expand = c(0, 0)
  ) +
  coord_equal() +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    panel.spacing = unit(0.8, "lines")
  )

g_sroc
ggsave(
  "simulation_results/sroc_scenarios.eps",
  g_sroc,
  width = 10,
  height = 5.5,
  device = cairo_ps
)
