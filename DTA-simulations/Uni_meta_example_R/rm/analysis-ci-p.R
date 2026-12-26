##
## REPRODUCE HENMI ET AL. 2007
##

library(kableExtra)
library(ggplot2)
library(gridExtra)
library(tidyr)
library(metafor)
source("uni-comp/Copas-Jackson-Henmi.R")
source("uni-comp/worst_case_bound_ci.R")
source("uni-comp/worst_case_bound_ci_uni.R")
## NEED TO SET LOCAL PATH-------------------------------------------------------
# setwd()

## DATA PREPROCESS
example1 <- read.csv("uni-comp/eg1-data.csv")
example1$si2 <- (1 / example1$precision)^2

## RANDOM-EFFECTS META-ANALYSIS WITHOUT CONSIDERING PUBLICATION BIAS (PB)
ma1 <- rma.uni(yi = y, vi = si2, data = example1, method = "ML")

## PRINT RESULTS WITHOUT PB
sprintf(
        "mu (SE; 95.CI) = %.3f (%.3f; %.3f to %.3f); tau2 (SE) = %.3f (%.3f)",
        ma1$b,
        ma1$se,
        ma1$ci.lb,
        ma1$ci.ub,
        ma1$tau2,
        ma1$se.tau2
)
theta.hat <- as.vector(ma1$b)
## THEORETICAL BOUNDS

bound <- sapply(seq(1, 0.1, -0.1), function(p) cjh.pb(example1, p)) |> round(6)

example1$v <- example1$si2

wc_uni_analysis(
        dat = example1,
        tau2 = 0,
        theta = ma1$b,
        p_grid = seq(1, 0.1, by = -0.1),
        K = 2000,
        points = "sobol",
        seed = 2026,
        variance = "conditional",
        alpha = 0.05,
        theta0 = 0,
        pvalue = TRUE,
        verbose = FALSE
)


matplot(
        x = rev(bound[1, ]),
        y = t(bound[-c(1, 6, 7), ]),
        type = "b",
        lty = c(1, 1, 2, 2),
        pch = c(1, 1, 1, 1),
        col = c(1, 1, 1, 1),
        ylab = "lnOR",
        xlab = "p"
)

abline(h = ma1$b, col = "grey")
# abline(h=0.05)

data.mct <- read.csv("SAS/ci-K200-R1B1B2.csv") ## 2hours


## NUMERICAL BOUNDS

# data.mc = read.csv("SAS/result1-K2000-R1B1B2.csv")
b.maxn <- data.mct$maxb + theta.hat
b.minn <- data.mct$minb + theta.hat
ci.ubn <- data.mct$maxci + theta.hat
ci.lbn <- data.mct$minci + theta.hat
pvn <- round(pnorm(-abs(data.mct$mint)) * 2, 4)
boundn <- rbind(p = data.mct$p, b.minn, b.maxn, ci.lbn, ci.ubn, pvn)
bounds <- rbind(bound[-6, ], boundn[-1, ])

matplot(
        x = rev(bounds[1, ]),
        y = t(bounds[-c(1, 6, 11), ]),
        type = "b",
        lty = rep(c(1, 1, 2, 2), 2),
        pch = rep(c(1, 1, 2, 2), 2),
        col = rep(c(1, 2), each = 4),
        ylab = "治療の効果（logOR）",
        xlab = "全体選択確率"
)
abline(h = ma1$b, col = "grey")
legend(
        "bottomleft",
        legend = c(
                "理論的最悪ケース境界",
                "最適化推定された最悪ケース境界",
                "理論的境界のCI",
                "最適化推定された境界のCI"
        ),
        col = c(1, 2, 1, 2),
        lty = rep(c(1, 1, 2, 2), 2),
        pch = rep(c(1, 1, 2, 2), 2)
)

# kk = c(500,1000,2000)
# diff = sapply(kk, function(K){
#
#   data.mc = read.csv(paste0("SAS/result1-K",K,"-R1B1B2.csv"))
#   b.maxn = data.mc$maxb+theta.hat
#   b.minn = data.mc$minb+theta.hat
#   ci.ubn = data.mc$maxci+theta.hat
#   ci.lbn = data.mc$minci+theta.hat
#   boundn = rbind(b.minn, b.maxn, ci.lbn, ci.ubn)
#
#   # c(max(abs(abs(bound[-1,])-abs(boundn))),max(abs(abs(data.mc$maxb)-abs(data.mc$minb))),max(abs(abs(data.mc$maxci)-abs(data.mc$minci))))
# })
# matplot(x=kk,y=t(diff))
