##******************************************************************************
##
## Functions to generate population data
##
##******************************************************************************

##
##  A. Selection using Hedge step function
##

sim.pdata.hedge <- function(
  set.i = set[set.row.n, ],
  S = 20,
  beta1 = NA,
  beta2 = NA,
  cutoff = c(0.05, 0.1),
  wi = c(0.9, 0.7, 0.4)
) {
  theta1 <- set.i$theta1
  theta2 <- set.i$theta2
  tau11 <- set.i$tau11
  tau22 <- set.i$tau22
  tau12 <- set.i$tau12
  mean.v <- set.i$mean.v

  v1 <- rnorm(S, mean.v, 0.5)^2
  v2 <- rnorm(S, mean.v, 0.5)^2
  s1 <- sqrt(v1)
  s2 <- sqrt(v2)

  ## generate equation (3) in Piao et al (2019)
  y <- vapply(
    1:S,
    function(i) {
      sigmai <- matrix(
        c(
          tau11 + v1[i],
          tau12,
          ##
          tau12,
          tau22 + v2[i]
        ),
        2,
        2
      )
      c(mvtnorm::rmvnorm(1, mean = c(theta1, theta2), sigmai))
    },
    c(y1 = 0, y2 = 0)
  )
  data <- cbind.data.frame(t(y), v1, v2) |>
    dplyr::mutate(
      t = (beta1 * y1 + beta2 * y2) / sqrt(beta1^2 * v1 + beta2^2 * v2),
      pvalue = 2 * pnorm(abs(t), lower.tail = FALSE),
      wi = ifelse(
        pvalue < cutoff[1],
        wi[1],
        ifelse(
          pvalue < cutoff[2],
          wi[2],
          wi[3]
        )
      ),
      z = rbinom(S, 1, wi)
    )

  return(data)
}


##
## B. Selection using selection function
##

sim.pdata <- function(
  set.i = set[set.row.n, ],
  S = 20,
  true.select = c("true", "heckman"), ## select the true selection process for data generation
  alpha0,
  alpha1,
  alpha2 = NA, ## required in "heckman"
  rho1,
  rho2,
  beta1 = NA, ## required in "true"
  beta2 = NA ## required in "true"
) {
  true.select <- match.arg(true.select)

  theta1 <- set.i$theta1
  theta2 <- set.i$theta2
  tau11 <- set.i$tau11
  tau22 <- set.i$tau22
  tau12 <- set.i$tau12
  mean.v <- set.i$mean.v

  v1 <- rnorm(S, mean.v, 0.5)^2
  v2 <- rnorm(S, mean.v, 0.5)^2
  s1 <- sqrt(v1)
  s2 <- sqrt(v2)

  ## distribution of residuals

  ## generate equation (3) in Piao et al (2019)
  y <- vapply(
    1:S,
    function(i) {
      sigmai <- matrix(
        c(
          1,
          rho1 * s1[i],
          rho2 * s2[i],
          ##
          rho1 * s1[i],
          tau11 + v1[i],
          tau12,
          ##
          rho2 * s2[i],
          tau12,
          tau22 + v2[i]
        ),
        3,
        3
      )
      m <- c(mvtnorm::rmvnorm(1, mean = rep(0, 3), sigmai))
      if (true.select == "true") {
        z <- alpha0 + alpha1 / (beta1 * v1[i] + beta2 * v2[i]) + m[1]
      } else {
        z <- alpha0 + alpha1 / s1[i] + alpha2 / s2[i] + m[1]
      }
      c(
        z = z,
        y1 = theta1 + m[2],
        y2 = theta2 + m[3]
      )
    },
    c(z = 0, y1 = 0, y2 = 0)
  )

  data <- cbind.data.frame(t(y), v1 = v1, v2 = v2)
  return(data)
}
