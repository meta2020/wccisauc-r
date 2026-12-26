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
library(patchwork)

source("R/wc_gen.R")
source("R/wcb_ci_dta.R")
source("R/data.pre.R")
source("R/sauc.R")

## choose data and set folder to save results
name <- c("trop", "ivd")[1]
path <- paste0("DTA_meta_example_R/", name, "/")
K <- 500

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
sauch <- sauc_mixmeta(dma1)
sprintf(
  "SAUC (95.CI) = %.3f (%.3f to %.3f) by %s",
  sauch[1],
  sauch[2],
  sauch[3],
  etimation.mtd
)

Psi <- dma1$Psi
tau11 <- Psi[1, 1] # var of logit Se  (tau1^2)
tau22 <- Psi[2, 2] # var of logit Sp  (tau2^2)
tau12 <- Psi[1, 2] # cov(logit Se, logit Sp)

sprintf(
  "(tau11, tau12, tau22) = (%.3f, %.3f,  %.3f) by %s",
  tau11,
  tau12,
  tau22,
  etimation.mtd
)
## ------------------
## WCB and WCCI
## ------------------

## scenarios grid
grid <- expand.grid(
  p = seq(1, 0.1, by = -0.1),
  con = c("A3#", "A3"),
  as = 1:3,
  K = 500,
  stringsAsFactors = FALSE
)
grid$i <- seq_len(nrow(grid))

##
## Optimization
##
cl <- parallel::makeCluster(parallel::detectCores() - 2, "SOCK")
doSNOW::registerDoSNOW(cl)

# resultA3new.dta <- vector("list", 3)
set.seed(2026)
result <- foreach(
  i = grid$i,
  .combine = "rbind",
  .packages = c("ECOSolveR"),
  .errorhandling = "remove" ## failed tasks are dropped; see the check below
) %dorng%
  {
    g <- grid[i, ]
    wc_sauc_analysis(
      dat = pdata,
      method = etimation.mtd,
      theta1 = NULL,
      theta2 = NULL,
      tau11 = NULL,
      tau22 = NULL,
      tau12 = NULL,
      p_grid = g$p,
      K = g$K,
      assumptions = g$as,
      points = "iid",
      seed = 2026, ## fixed Sobol point set: reproducible, and the same points for every p
      variance = "conditional",
      lambda = NULL,
      alpha = 0.05,
      alternative = "two.sided",
      pvalue = TRUE,
      verbose = FALSE,
      lambda_var = if (etimation.mtd == "reml") "fisher_reml" else "hessian",
      constraint = g$con ## new constraint D3# in the manuscript
    )
  }

parallel::stopCluster(cl)

# if (nrow(result) != nrow(grid)) {
#   warning(sprintf(
#     "%d of %d tasks failed and were dropped",
#     nrow(grid) - nrow(result),
#     nrow(grid)
#   ))
# }

# path <- paste0("DTA_meta_example_R/", name)
dir.create(
  path,
  recursive = TRUE,
  showWarnings = FALSE
)
save(
  result,
  file = paste0(path, "result_K", grid$K[1], "-iid.RData")
)


## ------------------------------------------------------------
##
## Table and figures (load data when needed)
##
## ------------------------------------------------------------

## ----------------------

## results in table
## ---------------------
load(paste0(path, "result_K", K, ".RData"))

resultA3new.dta <- vector("list", 3)
resultA3.dta <- vector("list", 3)

for (i in 1:3) {
  resultA3new.dta[[i]] <- result |>
    subset(assumption == i & constraint == "A3#")
  resultA3.dta[[i]] <- result |>
    subset(assumption == i & constraint == "A3")
}

##
## save latex in txt
##
sink(paste0(path, name, "_K", K, ".tex"))
for (as in 1:3) {
  res11 <- resultA3new.dta[[as]] |>
    as.data.frame() |>
    subset(select = c(p, SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU, Tmin, P))
  res12 <- resultA3.dta[[as]] |>
    as.data.frame() |>
    subset(select = c(p, SAUC_biasL, SAUC_biasU, SAUC_ciL, SAUC_ciU, Tmin, P))

  lgd2 <- c(
    "Simulation-based (D3\\#)",
    "Simulation-based (D3)"
  )

  res.df <- rbind.data.frame(res11, res12) |>
    mutate(grp = factor(rep(1:2, c(nrow(res11), nrow(res12))), labels = lgd2))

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


## -------------------------
## Results in plots (SAUC)
## -------------------------

load(paste0(path, "result_K", K, ".RData"))

resultA3new.dta <- vector("list", 3)
resultA3.dta <- vector("list", 3)

for (i in 1:3) {
  resultA3new.dta[[i]] <- result |>
    subset(assumption == i & constraint == "A3#")
}
for (i in 1:3) {
  resultA3.dta[[i]] <- result |>
    subset(assumption == i & constraint == "A3")
}


## comparsion plot (SAUC)

p <- vector("list", 3)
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
    mutate(
      grp = factor(
        rep(lgd2, c(nrow(res11), nrow(res12))),
        levels = c(
          "Simulation-based (D3)", # drawn first (bottom)
          "Simulation-based (D3#)"
        )
      )
    )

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
      group = interaction(grp, type, side)
    )
  ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.2) +
    geom_hline(yintercept = 0.5, colour = "grey50", linewidth = 0.3) +
    scale_colour_manual(
      values = c(
        "Simulation-based (D3)" = "#e41a1c",
        "Simulation-based (D3#)" = "#377eb8"
      ),
      breaks = lgd2 ## legend order; outside values
    ) +
    guides(
      colour = guide_legend(nrow = 1, byrow = TRUE),
      linetype = guide_legend(nrow = 1, byrow = TRUE)
    ) +
    labs(
      x = "Marginal selection probability p",
      y = "SAUC",
      colour = NULL,
      linetype = NULL,
      title = paste0("Assumption ", as, " (D4.", as, ")")
    ) +
    scale_y_continuous(limits = c(0.2, 1)) +
    scale_x_reverse(breaks = seq(0.2, 1, 0.2)) + # fewer labels; 0.1 steps overlap
    theme_bw() +
    theme(
      aspect.ratio = 1,
      legend.position = "bottom",
      legend.text = element_text(size = 10)
    )
}


## SROC plot

## SROC(x) = expit(gamma - lambda * logit(x)), gamma = theta1 - lambda * theta2
## (gamma already contains -lambda * theta2, so theta2 must not be added again)
sroc_fun <- function(x, gamma, tau12, tau22) {
  plogis(gamma - (tau12 / tau22) * qlogis(x))
}

sum_sroc <- function(
  result = resultA3new.dta,
  p_show = c(1, 0.6, 0.2), ## which p to show
  p_cols = c("black", "#377eb8", "#4daf4a"), ## which color to use
  as = "D3#"
) {
  g <- vector("list", 3)

  for (k in 1:3) {
    res11 <- result[[k]] |>
      as.data.frame() |>
      subset(
        select = c(
          p,
          theta2,
          tau22,
          tau12,
          gamma_hat,
          bias_L,
          bias_U,
          ci_L,
          ci_U
        )
      )

    ## nuisance parameters passed as values, so each plot keeps its own
    par_k <- list(
      tau12 = res11[1, "tau12"],
      tau22 = res11[1, "tau22"]
    )

    d <- res11[round(res11$p, 8) %in% round(p_show, 8), ]
    d <- d[order(-d$p), ]
    ncols <- setNames(p_cols[seq_len(nrow(d))], sprintf("p = %.1f", d$p))

    gk <- ggplot() +
      ## SROC at the linear estimate
      geom_function(
        fun = sroc_fun,
        args = c(list(gamma = d$gamma_hat[1]), par_k),
        aes(linetype = "Estimate"),
        colour = "black",
        linewidth = 0.8,
        n = 501
      )

    for (j in seq_len(nrow(d))) {
      lab <- names(ncols)[j]
      gk <- gk +
        geom_function(
          fun = sroc_fun,
          args = c(list(gamma = d$bias_L[j]), par_k),
          aes(colour = !!lab, linetype = "WCB"),
          n = 501
        ) +
        geom_function(
          fun = sroc_fun,
          args = c(list(gamma = d$ci_L[j]), par_k),
          aes(colour = !!lab, linetype = "WCCI"),
          n = 501
        ) +
        labs(title = paste0("Assumption ", k, " (D4.", k, ", ", as, ")"))
    }

    g[[k]] <- gk +
      scale_colour_manual(values = ncols, breaks = names(ncols), name = NULL) +
      scale_linetype_manual(
        values = c(Estimate = "solid", WCB = "solid", WCCI = "dashed"),
        labels = c(
          Estimate = "Meta-analysis estimate",
          WCB = "Worst-case bound",
          WCCI = "Worst-case CI"
        ),
        name = NULL
      ) +
      scale_x_continuous(
        "1 \u2212 Specificity",
        limits = c(0, 1),
        expand = c(0, 0)
      ) +
      scale_y_continuous("Sensitivity", limits = c(0, 1), expand = c(0, 0)) +
      coord_equal() +
      theme_bw() +
      theme(legend.position = "bottom", panel.grid.minor = element_blank())
  }

  return(g)
}

g1 <- sum_sroc(
  result = resultA3new.dta,
  p_show = c(1, 0.6, 0.2),
  p_cols = c("black", "#377eb8", "#4daf4a"),
  as = "D3#"
)
g2 <- sum_sroc(
  result = resultA3.dta,
  p_show = c(1, 0.6, 0.2),
  p_cols = c("black", "#e41a1c", "#4daf4a"),
  as = "D3"
)
## optional: three panels side by side with one shared legend
# library(patchwork)
row_theme <- theme(
  legend.position = "bottom",
  legend.text = element_text(size = 12)
)

r1 <- wrap_plots(g1, nrow = 1) + plot_layout(guides = "collect") & row_theme
r2 <- wrap_plots(g2, nrow = 1) + plot_layout(guides = "collect") & row_theme
r3 <- wrap_plots(p, nrow = 1) + plot_layout(guides = "collect") & row_theme

fig <- r2 / r1 / r3 # same as wrap_plots(r1, r2, r3, ncol = 1)
fig

# ggsave("sroc_3rows.pdf", fig, width = 12, height = 13)

ggsave(
  filename = paste0(path, name, "_K", K, ".eps"),
  plot = fig,
  device = cairo_ps,
  width = 12,
  height = 13
)
