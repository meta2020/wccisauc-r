## ================================================================================
##
## Example 2
## Variable required: y1 y2 v1 v2
##
## ================================================================================
rm(list = ls())

## load packages and functions
library(kableExtra)
library(ggplot2)
library(gridExtra)
library(dplyr)
library(tidyr)
library(foreach)
library(doRNG)

source("R/wc_gen.R")
source("R/wcb_ci_dta.R")
source("R/data.pre.R")
source("R/sauc.R")

egname <- c("trop", "ivd")
name <- egname[1]

etimation.mtd <- c("reml", "ml")[1]

## data import choose data
example2 <- read.csv(paste0("DTA_meta_example_R/eg2-", name, ".csv"))
pdata <- logit.data(correction(example2))


## random-effect meta-analysis (REML)
dma1 <- mixmeta::mixmeta(
  cbind(y1, y2),
  S = cbind(v1, rep(0, nrow(pdata)), v2),
  data = pdata,
  method = etimation.mtd,
  control = list(hessian = TRUE)
)
sauc_mixmeta(dma1)


## ML
## random-effect meta-analysis (ML)
# dma11 <- mixmeta::mixmeta(
#   cbind(y1, y2),
#   S = cbind(v1, rep(0, nrow(pdata)), v2),
#   data = pdata,
#   method = "ml",
#   control = list(hessian = TRUE)
# )
# sauc_mixmeta(dma11)

# dma2 <- reitsma_fit(pdata) ## this in MLE
# dma2$sauc.ci
# ## print sauc estimate without considetring PB
# sauc.org <- dma2$sauc.ci
# sprintf(
#   "SAUC (95.CI) = %.3f (%.3f to %.3f)",
#   sauc.org[1],
#   sauc.org[2],
#   sauc.org[3]
# )

## ------------------
## WCB and WCCI
## ------------------

##
## New constraint
##
cl <- parallel::makeCluster(30, "SOCK")
doSNOW::registerDoSNOW(cl)

resultA3new.dta <- vector("list", 3)
set.seed(2026)

for (as in 1:3) {
  resultA3new.dta[[as]] <- foreach(
    p = seq(1, 0.1, by = -0.1),
    .combine = "rbind",
    .packages = c("ECOSolveR"),
    .errorhandling = "pass"
  ) %dorng%
    {
      wc_sauc_analysis(
        dat = pdata,
        method = etimation.mtd,
        theta1 = NULL,
        theta2 = NULL,
        tau11 = NULL,
        tau22 = NULL,
        tau12 = NULL,
        p_grid = 1,
        K = 2000,
        assumptions = 1,
        points = "sobol",
        seed = NULL,
        variance = "conditional",
        lambda = NULL,
        alpha = 0.05,
        alternative = "two.sided",
        pvalue = TRUE,
        verbose = FALSE,
        lambda_var = if (etimation.mtd == "reml") "fisher_reml" else "hessian",
        constraint = "A3#" ## new constraint D3# in the manuscript
      )
    }
}

parallel::stopCluster(cl)
dir.create(
  paste0("DTA_meta_example_R/", name),
  recursive = TRUE,
  showWarnings = FALSE
)
save(
  resultA3new.dta,
  file = paste0("DTA_meta_example_R/", name, "/resultA3new.dta.RData")
)

##
## Longer time Zhou 2024
##
cl <- parallel::makeCluster(30, "SOCK")
doSNOW::registerDoSNOW(cl)

resultA3.dta <- vector("list", 3)
set.seed(2026)

for (as in 1:3) {
  resultA3.dta[[as]] <- foreach(
    p = seq(1, 0.1, by = -0.1),
    .combine = "rbind",
    .packages = c("ECOSolveR"),
    .errorhandling = c("remove")
  ) %dorng%
    {
      wc_sauc_analysis(
        dat = pdata,
        method = etimation.mtd,
        theta1 = dma2$mu1.ci[1],
        theta2 = dma2$mu2.ci[1],
        tau11 = dma2$tau11,
        tau22 = dma2$tau22,
        tau12 = dma2$tau12,
        p_grid = 1,
        K = 2000,
        assumptions = 1,
        points = "sobol",
        seed = NULL,
        variance = "conditional",
        lambda = NULL,
        alpha = 0.05,
        alternative = "two.sided",
        pvalue = TRUE,
        verbose = FALSE,
        lambda_var = if (etimation.mtd == "reml") "fisher_reml" else "hessian",
        constraint = "A3" ## constraint D3 used by Zhou 2024
      )
    }
}
parallel::stopCluster(cl)
save(
  resultA3.dta,
  file = paste0("DTA_meta_example_R/", name, "/resultA3.dta.RData")
)


## ------------------------------------------------------------
##
## load data (when needed)
##
## ------------------------------------------------------------
load(paste0("DTA_meta_example_R/", name, "/resultA3new.dta.RData"))
load(paste0("DTA_meta_example_R/", name, "/resultA3.dta.RData"))

p <- vector("list", 3)

for (as in 1:3) {
  res11 <- resultA3new.dta[[as]] |>
    as.data.frame() |>
    subset(select = c(p, SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU, Tmin, P))
  res12 <- resultA3.dta[[as]] |>
    as.data.frame() |>
    subset(select = c(p, SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU, Tmin, P))

  ##
  ## comparsion plot
  ##

  lgd2 <- c(
    "Simulation-based (D3#)",
    "Simulation-based (D3)"
  )

  res.df <- rbind.data.frame(res11, res12) |>
    mutate(grp = factor(rep(1:2, each = 10), labels = lgd2))

  plot.df <- res.df |>
    pivot_longer(
      c(SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU),
      names_to = c("type", "side"),
      names_pattern = "SAUC_(bias|ci)(L|U)",
      values_to = "value"
    ) |>
    mutate(
      type = factor(
        type,
        levels = c("bias", "ci"),
        labels = c("Worst-case bound", "95% worst-case CI")
      )
    )

  p[[as]] <- ggplot(
    plot.df,
    aes(
      x = p,
      y = value,
      colour = grp,
      linetype = type,
      linewidth = grp,
      group = interaction(grp, type, side)
    )
  ) +
    geom_line() +
    geom_point(size = 1.2) +
    geom_hline(yintercept = 0.5, colour = "grey50", linewidth = 0.3) +
    scale_x_reverse(breaks = seq(0.1, 1, 0.1)) +
    ylim(0.35, 1) +
    scale_colour_manual(
      values = c(
        "Simulation-based (D3)" = "#e41a1c",
        "Simulation-based (D3#)" = "#377eb8"
      )
    ) +
    scale_linewidth_manual(
      values = c(
        "Simulation-based (D3)" = 1,
        "Simulation-based (D3#)" = 1
      )
    ) +
    guides(
      colour = guide_legend(nrow = 2, byrow = TRUE),
      linetype = guide_legend(nrow = 2, byrow = TRUE),
      linewidth = guide_legend(nrow = 2, byrow = TRUE)
    ) +
    labs(
      x = "Marginal selection probability p",
      y = "SAUC",
      colour = NULL,
      linetype = NULL,
      linewidth = NULL,
      title = paste0("Assumption ", as, " (D4.", as, ")")
    ) +
    theme_bw() +
    theme(legend.position = "bottom", legend.text = element_text(size = 10))
}


p.all <- grid.arrange(p[[1]], p[[2]], p[[3]], ncol = 3)

ggsave(
  filename = paste0("DTA_meta_example_R/eg2-", name, ".eps"),
  plot = p.all,
  device = cairo_ps,
  width = 15,
  height = 6
)

##
## results in table
##
sink(paste0("DTA_meta_example_R/", name, ".txt"))
for (as in 1:3) {
  res11 <- resultA3new.dta[[as]] |>
    as.data.frame() |>
    subset(select = c(p, SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU, Tmin, P))
  res12 <- resultA3.dta[[as]] |>
    as.data.frame() |>
    subset(select = c(p, SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU, Tmin, P))

  lgd2 <- c(
    "Simulation-based (D3#)",
    "Simulation-based (D3)"
  )

  res.df <- rbind.data.frame(res11, res12) |>
    mutate(grp = factor(rep(1:2, each = 10), labels = lgd2))

  tb <- res.df |>
    mutate(
      WCB = sprintf("[%.3f, %.3f]", SAUC_biasL, SAUC_biasU),
      WCCI = sprintf("[%.3f, %.3f]", SAUC_ciL, SAUC_ciU),
      Tp = sprintf("%.3f (%.2E)", Tmin, P)
    ) |>
    select(c(grp, p, WCB, WCCI, Tp))
  colnames(tb) <- c("Method", "$p$", "WCB", "WCCI", "WCT (P value)")
  rownames(tb) <- NULL

  ## save into txt

  tab <- kbl(
    tb,
    format = "latex",
    longtable = F,
    booktabs = T,
    linesep = c(rep("", 9), "\\addlinespace"),
    align = "r",
    escape = FALSE,
    caption = paste0(
      "Example 2: worst-case bound and CI by different methods under assumption ",
      ifelse(as == 1, "(D4.1)", ifelse(as == 2, "(D4.2)", "(D4.3)"))
    ),
    label = paste0("tab", as),
    row.names = FALSE
  ) %>%
    footnote(
      general = "
           WCB indicates worst-case bound; 
           WCCI indicates worst-case confidence interval; 
           WCT indicates worst-case T statistic.",
      escape = FALSE,
      threeparttable = TRUE,
      general_title = ""
    )

  cat(
    as.character(tab),
    "\n\n"
  )
}
sink()
