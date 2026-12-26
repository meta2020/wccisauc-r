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

M <- seq(0, 14, 2)
bound <- sapply(M, function(m) cjh.pb.M(example1, m))
pv <- sapply(M, function(m) cjh.t.M(example1, m))

#
## CALCULATE ANALYTICAL COPAS-JACKSON BOUND (tau=0)
N <- nrow(example1)
p <- N / (N + M)
u <- qnorm(p)
b.CJ.max <- with(example1, {
        1 / p * dnorm(u) * sum(precision) / sum(precision^2)
})
b.CJ.min <- with(
        example1,
        -{
                1 / p * dnorm(u) * sum(precision) / sum(precision^2)
        }
)
names(b.CJ.max) <- sprintf("p=%.2f", p)
names(b.CJ.min) <- sprintf("p=%.2f", p)

## COPAS-JACKSONG BOUNG OF PB
## MAX BIAS FOR THE UPPER BOUND
b.CJ.max
## MIN BIAS FOR THE LOWER BOUND
b.CJ.min

## ANALYTICAL COPAS-JACKSON BOUND (tau=0) 95%CI BASED ON SE WITHOUT PB
b.CJ.ub <- b.CJ.max + qnorm(0.975) * as.vector(ma1$se)
b.CJ.lb <- b.CJ.min - qnorm(0.975) * as.vector(ma1$se)
CJ.ub <- as.vector(ma1$b) + b.CJ.max
CJ.lb <- as.vector(ma1$b) + b.CJ.min
CJ.cub <- as.vector(ma1$b) + b.CJ.ub
CJ.clb <- as.vector(ma1$b) + b.CJ.lb


LB <- bound["ci.lb", ]
UB <- bound["ci.ub", ]
pval <- pv["pv", ]


M <- seq(0, 14, 2)
plot(M, LB, type = "l", ylim = c(-1, 0.2), ylab = "logOR")
lines(M, UB)
# lines(M, CJ.cub, lty=2)
# lines(M, CJ.clb, lty=2)
lines(M, as.vector(ma1$b) + b.CJ.max, lty = 2)
lines(M, as.vector(ma1$b) + b.CJ.min, lty = 2)
# lines(M,pval, lty=4, col=2)
# abline(h=0, lty=3)
# abline(h=0.05, lty=3, col=2)
# abline(v=13, lty=3)
# legend("bottomleft", legend = c("H-CI","CJ-CI","CJ-b"), lty = 1:3)
legend("bottomleft", legend = c("H-CI", "CJ-b"), lty = 1:2)
# abline(v=12, lty=3)
