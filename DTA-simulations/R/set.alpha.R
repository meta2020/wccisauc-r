## ======================================
##
## Create population and selection data
##
## ======================================

##
## 0. set true parameter scenarios
##

source("R/sauc.R")
library(dplyr)

tau.set <- expand.grid(
  tau11 = 0.5,
  tau22 = 0.5,
  rho = c(-0.3, -0.6)
) |>
  mutate(
    tau12 = sqrt(tau11 * tau22) * rho,
    mean.v = c(0.7, 1.5)
  )

theta.set <- data.frame(
  se = c(0.5, 0.8, 0.7, 0.8),
  sp = c(0.5, 0.8, 0.8, 0.4)
) |>
  mutate(theta1 = qlogis(se), theta2 = qlogis(sp))


set <- merge(theta.set, tau.set) |>
  mutate(
    lambda = tau12 / tau22,
    gam = gam.f(rbind(theta1, theta2, sqrt(tau11), sqrt(tau22), rho)),
    sauc = SAUC(rbind(theta1, theta2, sqrt(tau11), sqrt(tau22), rho))
  )

# set <- cbind.data.frame(S1 = 20, S2 = 50, set) ## S1, S2 the size of population studies

save(set, file = "scenarios/set.RData")


## ---------------------------------------------------------
##
## A. Calculate the alphas in the true selection function
##
## ---------------------------------------------------------
##

##
## 1. calculate alpha0
##
load("scenarios/set.RData")
source("R/sim.pdata.R")

library("foreach")
library("parallel")
library("doRNG")
ncores <- detectCores()
cl <- makeCluster(ncores - 2, "SOCK")
doSNOW::registerDoSNOW(cl)

re <- 1000
set.seed(2026)


##
## A. True scenarios
## 1: beta1 = 1  beta2 = 1
## 2: beta1 = 1  beta2 = 0
## 3: beta1 = 0  beta2 = 1
##

alpha1 <- 0.3
rho1 <- 0.7
rho2 <- 0.7 ##  rho1^2+rho2^2<=1

for (beta in list(c(1, 1), c(1, 0), c(0, 1))) {
  a0 <- vector("list", nrow(set))
  for (i in 1:nrow(set)) {
    a0[[i]] <- foreach(
      r = 1:re,
      .combine = "c",
      .errorhandling = "remove"
    ) %dorng%
      {
        calc.alpha0 <- function(alpha0) {
          pdata <- sim.pdata(
            set.i = set[i, ],
            S = 50,
            true.select = "true",
            alpha0,
            alpha1 = alpha1,
            rho1 = rho1,
            rho2 = rho2,
            beta1 = beta[1],
            beta2 = beta[2]
          )
          z.prop <- mean(pdata$z > 0)
          return(z.prop - 0.6)
        }
        uniroot(calc.alpha0, c(-3, 3), extendInt = "yes")$root
      }
  }

  true.alpha <- data.frame(
    alpha0 = sapply(a0, mean, na.rm = TRUE),
    alpha1 = alpha1,
    rho1 = rho1,
    rho2 = rho2,
    beta1 = beta[1],
    beta2 = beta[2]
  )
  save(
    true.alpha,
    file = sprintf(
      "scenarios/true_alpha_%s.RData",
      paste0(beta, collapse = "_")
    )
  )
}
parallel::stopCluster(cl)


## -------------------------------------------------------
##
## B. Calculate the alphas in heckman selection function
##
## -------------------------------------------------------

##
## 1. calculate alpha0
##
load("scenarios/set.RData")
source("R/sim.pdata.R")

library("foreach")
library("parallel")
library("doRNG")
ncores <- detectCores()
cl <- makeCluster(ncores - 2, "SOCK")
doSNOW::registerDoSNOW(cl)

re <- 1000
set.seed(2026)

##
## B. Heckman scenarios
## 1: alpha1 = 0.3  alpha2 = 0.3
## 2: alpha1 = 0.3  alpha2 = 0
## 3: alpha1 = 0    alpha2 = 0.3
##

alpha <- 0.3
rho1 <- 0.7
rho2 <- 0.7 ##  rho1^2+rho2^2<=1

for (alpha12 in list(c(alpha, alpha), c(alpha, 0), c(0, alpha))) {
  a0 <- vector("list", nrow(set))
  for (i in 1:nrow(set)) {
    a0[[i]] <- foreach(
      r = 1:re,
      .combine = "c",
      .errorhandling = "remove"
    ) %dorng%
      {
        calc.alpha0 <- function(alpha0) {
          pdata <- sim.pdata(
            set.i = set[i, ],
            S = 50,
            true.select = "heckman",
            alpha0,
            alpha1 = alpha12[1],
            alpha2 = alpha12[2],
            rho1 = rho1,
            rho2 = rho2
          )
          z.prop <- mean(pdata$z > 0)
          return(z.prop - 0.6)
        }
        uniroot(calc.alpha0, c(-3, 3), extendInt = "yes")$root
      }
  }

  heckman.alpha <- data.frame(
    alpha0 = sapply(a0, mean, na.rm = TRUE),
    alpha1 = alpha12[1],
    alpha2 = alpha12[2],
    rho1 = rho1,
    rho2 = rho2
  )

  save(
    heckman.alpha,
    file = sprintf(
      "scenarios/heckman_alpha_%s.RData",
      paste0(alpha12, collapse = "_")
    )
  )
}
parallel::stopCluster(cl)
