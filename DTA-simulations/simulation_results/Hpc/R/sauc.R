##------------------------------------------------------------------------------
##
## SAUC with CI
##
##------------------------------------------------------------------------------

##
## DID for SROC
## par <- c(u1, u2, t1, t2, r) is a vector
##

.DID.sroc <- function(par, var.matrix) {
	u1 <- par[1]
	u2 <- par[2]
	t1 <- par[3]
	t2 <- par[4]
	r <- par[5]
	Q1 <- function(x) {
		g <- plogis(u1 - (t1 * t2 * r / (t2^2)) * (qlogis(x) + u2))
		g * (1 - g)
	}

	Q2 <- function(x) {
		g <- plogis(u1 - (t1 * t2 * r / (t2^2)) * (qlogis(x) + u2))
		p.u2 <- (-r * t1 / t2) * g * (1 - g)
	}

	Q3 <- function(x) {
		g <- plogis(u1 - (t1 * t2 * r / (t2^2)) * (qlogis(x) + u2))
		p.t1 <- (-r / t2 * (qlogis(x) + u2)) * g * (1 - g)
	}

	Q4 <- function(x) {
		g <- plogis(u1 - (t1 * t2 * r / (t2^2)) * (qlogis(x) + u2))
		p.t2 <- r * t1 / t2^2 * (qlogis(x) + u2) * g * (1 - g)
	}

	Q5 <- function(x) {
		g <- plogis(u1 - (t1 * t2 * r / (t2^2)) * (qlogis(x) + u2))
		p.r <- (-t1) / t2 * (qlogis(x) + u2) * g * (1 - g)
	}

	fd <- c(
		integrate(Q1, 0, 1)$value,
		integrate(Q2, 0, 1)$value,
		integrate(Q3, 0, 1)$value,
		integrate(Q4, 0, 1)$value,
		integrate(Q5, 0, 1)$value
	)

	(fd %*% var.matrix %*% fd)
}

##
## SAUC and CI
## par <- c(u1, u2, t1, t2, r)
##

SAUC.ci <- function(par, var.matrix, ci.level = 0.95) {
	sauc <- SAUC(par)
	se.logit <- suppressWarnings(
		sqrt(drop(.DID.sroc(par, var.matrix))) / (sauc * (1 - sauc))
	)
	z <- qnorm((1 - ci.level) / 2, lower.tail = FALSE)
	sauc.ci <- c(
		sauc,
		plogis(qlogis(sauc) - z * se.logit),
		plogis(qlogis(sauc) + z * se.logit)
	)
	names(sauc.ci) <- c("sauc", "sauc.lb", "sauc.ub")
	return(sauc.ci)
}


## -------------------------------------------------------------------------
## SROC and SAUC as functions of gamma (Lemma 1)
##
## Parameterisation used below: par = (u1, u2, t1, t2, r)
##   u1, u2 : logit sensitivity / logit specificity
##   t1, t2 : between-study SDs; r : correlation
##   lambda = r t1 / t2 = tau12 / tau2^2,   gamma = u1 - lambda u2
##
## SROC curve and SAUC as functions of gamma = u1 - lambda * u2  (Lemma 1)
##   SROC(x) = expit(gamma - lambda * logit(x))
##   SAUC    = A_lambda(gamma) = int_0^1 SROC(x) dx
##           = int_R expit(gamma - lambda t) dlogis(t) dt     (t = logit x)
## The second form has a smooth integrand on the real line, so no special
## handling is needed for large |gamma| or |lambda|.

sroc_curve <- function(x, gamma, lambda) {
	plogis(gamma - lambda * qlogis(x))
}

A_lambda <- function(gamma, lambda, rel.tol = 1e-10) {
	n <- max(length(gamma), length(lambda))
	gamma <- rep_len(gamma, n)
	lambda <- rep_len(lambda, n)
	vapply(
		seq_len(n),
		function(i) {
			g <- gamma[i]
			l <- lambda[i]
			if (is.na(g) || is.na(l) || !is.finite(l)) {
				return(NA_real_)
			}
			if (!is.finite(g)) {
				return(as.numeric(g > 0))
			}
			if (l == 0) {
				return(plogis(g))
			}
			res <- try(
				integrate(
					function(t) plogis(g - l * t) * dlogis(t),
					-Inf,
					Inf,
					rel.tol = rel.tol,
					subdivisions = 1000L,
					stop.on.error = FALSE
				)$value,
				silent = TRUE
			)
			if (inherits(res, "try-error")) NA_real_ else min(max(res, 0), 1)
		},
		numeric(1)
	)
}

#' lambda and gamma from par = (u1, u2, t1, t2, r); par is a vector or a 5 x n matrix
.lambda_gamma <- function(par) {
	par <- as.matrix(par)
	lambda <- par[5, ] * par[3, ] / par[4, ]
	list(lambda = lambda, gamma = par[1, ] - lambda * par[2, ])
}


##------------------------------------------------------------------------------
##
## SIMPLE CALCULATION (WITHOUT CONFIDENCE INTERVAL)
## USED IN THE SIMULATION
##
##------------------------------------------------------------------------------

#' SAUC for each column of par = (u1, u2, t1, t2, r); NA if any element is NA
SAUC <- function(par) {
	lg <- .lambda_gamma(par)
	A_lambda(lg$gamma, lg$lambda)
}

# ## 1. gamma function

gam.f <- function(par) {
	.lambda_gamma(par)$gamma
}


## --------------------------------------------------------
##
## Derive the CI of the SAUC from the mixmeta funtion
##
## --------------------------------------------------------

## dma: mixmeta(..., method = "reml", control = list(hessian = TRUE))
## needs A_lambda() from R/sauc.R

sauc_mixmeta <- function(dma) {
	theta <- drop(coef(dma)) # (theta1, theta2)
	Psi <- dma$Psi
	L <- t(chol(Psi))
	par <- c(theta, L[1, 1], L[2, 1], L[2, 2]) # (theta1, theta2, L11, L21, L22)

	## covariance of par: fixed effects and Psi parameters are asymptotically independent
	H <- dma$hessian
	stopifnot(all(eigen(H)$values < 0)) # Hessian of the log-likelihood
	V <- matrix(0, 5, 5)
	V[1:2, 1:2] <- vcov(dma)
	V[3:5, 3:5] <- solve(-H)

	## SAUC as a function of par
	sauc_fun <- function(q) {
		L <- matrix(c(q[3], q[4], 0, q[5]), 2)
		P <- L %*% t(L)
		lambda <- P[1, 2] / P[2, 2]
		A_lambda(q[1] - lambda * q[2], lambda)
	}

	S <- sauc_fun(par)
	gr <- numDeriv::grad(function(q) qlogis(sauc_fun(q)), par) # gradient of logit(SAUC)
	se <- sqrt(drop(t(gr) %*% V %*% gr))
	z <- qnorm(0.975)
	return(c(
		SAUC = S,
		lower = plogis(qlogis(S) - z * se),
		upper = plogis(qlogis(S) + z * se)
	))
}
