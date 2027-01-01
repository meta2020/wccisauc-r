## ================================================================================
##
## Example 1
## Variable required: y v
##
## ================================================================================
library(kableExtra)
library(ggplot2)
library(gridExtra)
library(dplyr)
library(tidyr)
library(foreach)
library(doRNG)

source("R/wc_gen.R")
source("R/wcb_ci_uni.R")
source("R/wc_cjh.R")

path <- paste0("Uni_meta_example_R/")

## data import
example1 <- read.csv(paste0(path, "eg1-data.csv")) |>
  mutate(v = (1 / precision)^2)

## random-effect meta-analysis
ma1 <- metafor::rma.uni(yi = y, vi = v, data = example1, method = "ML")

## print results without considetring PB
sprintf(
  "mu (SE; 95.CI) = %.3f (%.3f; %.3f to %.3f); tau2 (SE) = %.3f (%.3f)",
  ma1$b,
  ma1$se,
  ma1$ci.lb,
  ma1$ci.ub,
  ma1$tau2,
  ma1$se.tau2
)

##
## Copas-Jackson bound with Henmi-Copas CI
##
p.seq <- seq(1, 0.1, -0.1)

resultCJH <- sapply(p.seq, function(p) cjh.pb(dat = example1, p)) |> t()
save(resultCJH, file = "Uni_meta_example_R/resultCJH.RData")

## ------------------
## WCB and WCCI
## ------------------

## scenarios grid
grid <- expand.grid(
  p = seq(1, 0.1, by = -0.1),
  con = c("A3#", "A3"),
  K = 2000,
  stringsAsFactors = FALSE
)
grid$i <- seq_len(nrow(grid))

cl <- parallel::makeCluster(parallel::detectCores() - 2, "SOCK")
doSNOW::registerDoSNOW(cl)

set.seed(2026)
result <- foreach(
  i = grid$i,
  .combine = "rbind",
  .packages = c("ECOSolveR"),
  .errorhandling = "pass"
) %dorng%
  {
    g <- grid[i, ]
    wc_uni_analysis(
      dat = example1,
      method = "ML",
      tau2 = NULL,
      theta = NULL,
      p_grid = g$p, ## sensitivy parameters
      K = g$K,
      points = "sobol",
      seed = NULL,
      variance = "unconditional", ## B2 - B1^2, as in Henmi, Copas & Eguchi (2007)
      alpha = 0.05,
      alternative = "two.sided",
      theta0 = 0,
      pvalue = TRUE,
      verbose = FALSE,
      constraint = g$con ## new constraint C3# in the manuscript
    )
  }
parallel::stopCluster(cl)

dir.create(
  path,
  recursive = TRUE,
  showWarnings = FALSE
)
save(
  result,
  file = paste0(path, "result_K", grid$K[1], ".RData")
)


## ------------------------------------------------------------
##
## load data (when needed)
##
## ------------------------------------------------------------
load(paste0(path, "/result_K", grid$K[1], ".RData"))
load(paste0(path, "/resultCJH.RData"))

resultA3new <- result |> subset(constraint == "A3#")
resultA3 <- result |> subset(constraint == "A3")


res11 <- resultCJH |>
  as.data.frame() |>
  subset(select = c(p, bias_L, bias_U, ci_L, ci_U, Tmin, P))
res12 <- resultCJH |>
  as.data.frame() |>
  subset(select = c(p, bias_L, bias_U, ci_cL, ci_cU, Tmin, P)) ## CI calculated by se(mu)
colnames(res12) <- c("p", "bias_L", "bias_U", "ci_L", "ci_U", "Tmin", "P")

res2 <- resultA3 |>
  as.data.frame() |>
  subset(select = c(p, bias_L, bias_U, ci_L, ci_U, Tmin, P))
res3 <- resultA3new |>
  as.data.frame() |>
  subset(select = c(p, bias_L, bias_U, ci_L, ci_U, Tmin, P))

lgd2 <- c(
  "Copas-Jackson-Henmi",
  "Copas-Jackson (naive)",
  "Simulation-based (C3)",
  "Simulation-based (C3#)"
)

res.df <- rbind.data.frame(res11, res12, res2, res3) |>
  mutate(grp = factor(rep(1:4, each = 10), labels = lgd2))

##
## comparsion plot
##

plot.df <- res.df |>
  pivot_longer(
    c(bias_L, bias_U, ci_L, ci_U),
    names_to = c("type", "side"),
    names_sep = "_",
    values_to = "value"
  ) |>
  mutate(
    type = factor(
      type,
      levels = c("bias", "ci"),
      labels = c("WCB", "95% WCCI")
    )
  )

p1 <- ggplot(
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
  geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
  scale_x_reverse(breaks = seq(0.1, 1, 0.1)) +
  scale_colour_manual(
    values = c(
      "Copas-Jackson-Henmi" = "#e41a1c",
      "Copas-Jackson (naive)" = "#984ea3",
      "Simulation-based (C3)" = "#4daf4a",
      "Simulation-based (C3#)" = "#377eb8"
    )
  ) +
  scale_linewidth_manual(
    values = c(
      "Copas-Jackson-Henmi" = 2,
      "Copas-Jackson (naive)" = 1,
      "Simulation-based (C3)" = 1,
      "Simulation-based (C3#)" = 1
    )
  ) +
  guides(
    colour = guide_legend(nrow = 2, byrow = TRUE),
    linetype = guide_legend(nrow = 2, byrow = TRUE),
    linewidth = guide_legend(nrow = 2, byrow = TRUE)
  ) +
  labs(
    x = "Marginal selection probability p",
    y = "logOR",
    colour = NULL,
    linetype = NULL,
    linewidth = NULL
  ) +
  theme_bw() +
  theme(legend.position = "bottom", legend.text = element_text(size = 10))


ggsave(
  filename = paste0(path, "eg1_K", grid$K[1], ".eps"),
  plot = p1,
  device = cairo_ps,
  width = 8.5,
  height = 8.5
)


##
## results in table
##

tb <- res.df |>
  mutate(
    WCB = sprintf("[%.3f, %.3f]", bias_L, bias_U),
    WCCI = sprintf("[%.3f, %.3f]", ci_L, ci_U),
    Tp = sprintf("%.3f (%.2E)", Tmin, P)
  ) |>
  select(c(grp, p, WCB, WCCI, Tp))
colnames(tb) <- c("Method", "$p$", "WCB", "WCCI", "T (P value)")
tb[tb$"Method" == "Copas-Jackson", c("WCB", "T (P value)")] <- ""

kbl(
  tb,
  format = "latex",
  longtable = F,
  booktabs = T,
  linesep = c(rep("", 9), "\\addlinespace"),
  align = "r",
  escape = FALSE,
  caption = "Example 1: comparison of theoretical and simulation based WCB and WCCI.",
  label = "tab1",
  row.names = NA
) %>%
  footnote(
    general = "
           WCB indicates worst-case bound; 
           WCCI indicates the 95\\% worst-case confidence intervals.",
    escape = FALSE,
    threeparttable = TRUE,
    general_title = ""
  )
