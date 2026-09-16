#
# fitting.R
#
# Mixture-model fitting for differential variation/expression
#################################################################

#' Fit a three-component (null/up/down) mixture model via EM.
#'
#' Fits a mixture of a central normal "null" component and two one-sided
#' "non-null" components (normal for \code{mixturemodel="N3"}, log-normal for
#' \code{"L2N"}) to a vector of statistics (e.g. differential variance or
#' differential expression scores per gene).
#' @param x Numeric vector of statistics to fit (one value per gene).
#' @param max.it Maximum number of EM iterations (default 1000).
#' @param tol Convergence tolerance on the squared change in mixture density
#'   (default 1e-12).
#' @param mixturemodel Either \code{"N3"} (normal non-null components) or
#'   \code{"L2N"} (log-normal non-null components).
#' @param fixedNullVar If \code{TRUE}, the null component variance is fixed at
#'   1 instead of estimated (used when fitting the mean/expression model).
#' @return A list with the fitted mixture parameters (\code{theta}, \code{tau},
#'   \code{mu1}, \code{s1}, \code{mu2}, \code{s2}), posterior component
#'   probabilities (\code{b0}, \code{b1}, \code{b2}), the centered data
#'   (\code{x}), \code{adjustMean}, p-values (\code{p.val}), BH-adjusted
#'   p-values (\code{bh}), q-values (\code{q.val}), and convergence info
#'   (\code{err}, \code{its}).
#' @importFrom qvalue qvalue
#' @export
EM <- function(x, max.it=1000, tol=1e-12, mixturemodel= "N3",
               fixedNullVar=FALSE) {
  N   <- length(x)
  err <- 1
  # initialize the parameter values
  adjustMean <- mean(x) # centering the data around the mean
  x <- x - adjustMean
  # The parameters of the null ditribution, N(theta,tau) :
  theta <- mean(x)
  tau   <- 1
  # The location and scale parameters of the nonnull components:
  mu    <- abs(quantile(x,c(0.05,.95)))
  names(mu) <- c()
  sig   <- c(1, 1)
  # The initial probabilities of the three components:
  p0 <- 0.98
  p1 <- 0.01
  p2 <- 0.01
  # Set the initial component indicator variables:
  b1 <- rep(0,N)
  b2 <- rep(0,N)
  m1 <- 0
  m2 <- 0
  ct <- 0
  # Run the EM algorithm until the mixture fits the empirical
  # density well (total squared errors < tol)
  while (err > tol) {
    adjustMean <- adjustMean + theta
    x   <- x - theta # iteratively center the data, so that the mean of the
    # null component ends up being 0
    pos <- which(x > 0) # Fit the nonnull components according to the
    neg <- which(x < 0) #      sign of x

    d0 <- dnorm(x, theta, tau) # null component is normal
    if (mixturemodel == "N3") {
      d1 <- dnorm(x, mu[1], sig[1])
      d2 <- dnorm(-x, mu[2], sig[2])
    } else {   # L2N
      d1 <- dlnorm(x, mu[1], sig[1])
      d2 <- dlnorm(-x, mu[2], sig[2])
    }
    wtsm <- p0*d0 + p1*d1 + p2*d2    # The density of the mixture
    b1[-pos] <- 0
    b2[-neg] <- 0
    # wtsm can underflow to exactly 0 for extreme values (real data can have
    # outliers that continuous random test data never produces); treat those
    # points as having no evidence for the non-null components rather than
    # computing 0/0 = NaN, which would otherwise propagate through b0, theta,
    # tau and crash the while() condition below ("missing value where
    # TRUE/FALSE needed").
    posOK <- pos[wtsm[pos] > 0]
    negOK <- neg[wtsm[neg] > 0]
    b1[posOK] <- pmin(1,p1*d1[posOK]/wtsm[posOK])  # Posterior probabilities of the positive nonnull
    b2[negOK] <- pmin(1,p2*d2[negOK]/wtsm[negOK])  # Posterior probabilities of the negative nonnull
    b0      <- 1 - (b1+b2)           # The posterior null probabilities
    # Update the component weights:
    p0 <- mean(b0)
    p1 <- mean(b1)
    p2 <- mean(b2)
    # Update the null component parameters. If every point is (temporarily)
    # assigned away from the null component, sum(b0) is 0 and there is no
    # information to update theta/tau from this iteration; keep the previous
    # values rather than computing 0/0 = NaN.
    if (sum(b0) > 0) {
      theta <- sum(b0*x)/sum(b0)
      if (fixedNullVar)
        tau <- 1
      else
        tau <- sqrt(sum(b0*(x-theta)^2)/sum(b0))
    }
    d0    <- dnorm(x, theta, tau)
    # Update the nonnull (nonnull) components parameters:
    if (sum(b1[pos]) < 1e-2) {
      mu[1]  <- 0
      sig[1] <- 0
      d1     <- rep(0, N)
    } else {
      if (mixturemodel == "N3") {
        mu[1] <- sum(b1*x)/sum(b1)
        sig[1] <- sqrt(sum(b1*(x-mu[1])^2)/sum(b1))
        d1 <- dnorm(x, mu[1], sig[1])
      } else {
        mu[1]  <- sum(b1[pos]*(log(x[pos])))/sum(b1[pos])
        sig[1] <- sqrt(sum(b1[pos]*(log(x[pos])-mu[1])^2)/sum(b1[pos]))
        d1     <- dlnorm(x, mu[1], sig[1])
      }
    }

    if (sum(b2[neg]) < 1e-2) {
      mu[2]  <- 0
      sig[2] <- 0
      d2     <- rep(0, N)
    } else {
      if (mixturemodel == "N3") {
        mu[2] <- sum(b2*(-x))/sum(b2)
        sig[2] <- sqrt(sum(b2*(-x-mu[2])^2)/sum(b2))
        d2 <- dnorm(-x, mu[2], sig[2])
      } else {
        mu[2]  <- sum(b2[neg]*(log(-x[neg])))/sum(b2[neg])
        sig[2] <- sqrt(sum(b2[neg]*(log(-x[neg])-mu[2])^2)/sum(b2[neg]))
        d2     <- dlnorm(-x, mu[2], sig[2])
      }
    }


    # Check convergence
    err <- sum((p0*d0 + p1*d1 + p2*d2 - wtsm)^2)
    ct <- ct + 1
    if(ct > max.it)
      break
  }
  b1[-pos] <- 0
  b2[-neg] <- 0
  posOK <- pos[wtsm[pos] > 0]
  negOK <- neg[wtsm[neg] > 0]
  b1[posOK] <- pmin(1,p1*d1[posOK]/wtsm[posOK])  # Posterior probabilities of the positive nonnull
  b2[negOK] <- pmin(1,p2*d2[negOK]/wtsm[negOK])  # Posterior probabilities of the negative nonnull
  b0      <- 1 - (b1+b2)           # The posterior null probabilities
  pvals <- 2*(1-pnorm(abs(x), mean=0, sd=tau))
  bh <- p.adjust(pvals, method="BH")
  ## qvalue()'s default pi0-estimation method (a smooth.spline() fit across
  ## a range of lambda thresholds) can itself fail -- "missing or infinite
  ## values in inputs are not allowed" -- when many p-values are exactly 0,
  ## which happens whenever tau is small relative to the spread of x (a
  ## strong true signal, not unusual in real data). Fall back to the
  ## BH-adjusted p-values already computed above as an approximate q-value
  ## in that case, rather than letting the whole model fit crash.
  qvals <- tryCatch(
    qvalue(pvals)$qvalues,
    error = function(e) {
      warning(sprintf(
        "qvalue() failed (%s); using BH-adjusted p-values as an approximate q-value instead.",
        conditionMessage(e)), call. = FALSE)
      bh
    })
  list(x=x, adjustMean=adjustMean,
       theta=theta, tau=tau,
       mu1=mu[1], s1=sig[1],
       mu2=mu[2], s2=sig[2],
       b0=b0, b1=b1, b2=b2,
       p.val=pvals, bh=bh, q.val=qvals,
       err=err, its=ct)
}

# Return the estimated density function of the mixture
mixtureDensityL2N <- function(fit.em, x) {
  mean(fit.em$b0)*dnorm(x, fit.em$theta, fit.em$tau) +
    mean(fit.em$b1)*dlnorm(x, fit.em$mu1, fit.em$s1) +
    mean(fit.em$b2)*dlnorm(-x, fit.em$mu2, fit.em$s2)
}

mixtureProbabityL2N <- function(fit.em, x) {
  mean(fit.em$b0)*pnorm(x, fit.em$theta, fit.em$tau) +
    mean(fit.em$b1)*plnorm(x, fit.em$mu1, fit.em$s1) +
    mean(fit.em$b2)*plnorm(-x, fit.em$mu2, fit.em$s2)
}

mixtureDensityN3 <- function(fit.em, x) {
  mean(fit.em$b0)*dnorm(x, fit.em$theta, fit.em$tau) +
    mean(fit.em$b1)*dnorm(x, fit.em$mu1, fit.em$s1) +
    mean(fit.em$b2)*dnorm(-x, fit.em$mu2, fit.em$s2)
}

mixtureProbabityN3 <- function(fit.em, x) {
  mean(fit.em$b0)*pnorm(x, fit.em$theta, fit.em$tau) +
    mean(fit.em$b1)*pnorm(x, fit.em$mu1, fit.em$s1) +
    mean(fit.em$b2)*pnorm(-x, fit.em$mu2, fit.em$s2)
}

mixtureProbabityLimma <- function(p0, sd0, sd1, x) {
  p0*pnorm(x,0,sd0) + (1-p0)*pnorm(x,0,sd1)
}

#' Fit both the differential-variation and differential-expression mixture models.
#'
#' Fits the variance-ratio (differential variation) mixture first, then uses
#' its fitted null component to standardize the mean-difference statistic
#' before fitting the differential-expression mixture.
#' @param lmdata A list as returned by \code{dataForAnalysis()}: \code{design}
#'   and \code{y} (the expression matrix for the two compared groups).
#' @param mixturemodel Either \code{"N3"} or \code{"L2N"} (see \code{EM()}).
#' @return A list with \code{fittedVar} and \code{fittedMean} (each an object
#'   as returned by \code{EM()}), and \code{exc}: the indices (into the
#'   original, full gene set passed to \code{VarMeanStatistics()}) of genes
#'   excluded for having zero variance within a compared group. Callers that
#'   line \code{fittedVar$x}/\code{fittedMean$x} back up against feature names
#'   or annotation must drop these same indices first, or the vectors will be
#'   misaligned by however many genes were excluded.
#' @export
runModel <- function(lmdata, mixturemodel = "N3") {
  vms <- VarMeanStatistics(lmdata)
  fit.em.var <- EM(vms$vx,tol=1e-6, mixturemodel=mixturemodel)
  theta_0 <- mean(vms$ux)
  theta_f <- fit.em.var$adjustMean
  vnull <- (trigamma(vms$d0/2) + trigamma(vms$d1/2))
  v_0 <- fit.em.var$tau^2
  v_1 <- fit.em.var$s1^2
  v_2 <- fit.em.var$s2^2
  theta_rg <- (vms$vx-theta_f > 0)*(fit.em.var$b1*fit.em.var$mu1/
                                      (v_0-vnull+fit.em.var$b1*v_1) +
                                      (vms$vx-theta_f)/vnull) /
    (1/(v_0-vnull+fit.em.var$b1*v_1) + 1/vnull) -
    (vms$vx-theta_f <= 0)*(fit.em.var$b2*fit.em.var$mu2/
                             (v_0-vnull+fit.em.var$b2*v_2) +
                             (vms$vx-theta_f)/vnull) /
    (1/(v_0-vnull+fit.em.var$b2*v_2) + 1/vnull)

  var_theta_rg <- 1/(1/(v_0-vnull+fit.em.var$b1*v_1) + 1/vnull)
  sigSq0 <-  exp((theta_0 - theta_f - theta_rg)/2)
  sigSq1 <-  exp((theta_0 + theta_f + theta_rg)/2)
  x <- vms$mx/sqrt(sigSq0/(vms$d0+1) + sigSq1/(vms$d1+1))
  fit.em.mean <- EM(x,tol=1e-6, mixturemodel=mixturemodel, fixedNullVar=TRUE)

  list(fittedVar = fit.em.var, fittedMean = fit.em.mean, exc = vms$exc)
}


#' Goodness-of-fit statistic for a fitted mixture model.
#'
#' Calculates a root-mean-square-error-style statistic comparing the fitted
#' mixture density to a kernel density estimate of the data.
#' @param fit.em An object returned by \code{EM()}.
#' @param mixturemodel Either \code{"N3"} or \code{"L2N"}.
#' @return A single numeric goodness-of-fit statistic (lower is better).
#' @export
GoodnessOfFit <- function(fit.em, mixturemodel="N3") {
  x <- sort(fit.em$x)
  if(length(x) > 10000)
    x <- x[seq(1,length(x), length=10000)]
  diffs <- x[-1] - x[-length(x)]
  dnsfn <- approxfun(density(x,bw="SJ"))
  if (mixturemodel == "L2N") {
    return(sqrt(sum((diffs* (dnsfn(x[-1])-mixtureDensityL2N(fit.em,x[-1])) ^2))))
  } else {
    return(sqrt(sum((diffs* (dnsfn(x[-1])-mixtureDensityN3(fit.em,x[-1])) ^2))))
  }
}

#' Goodness-of-fit statistic for the two-component limma mixture.
#' @param x Numeric vector of statistics (e.g. moderated t-statistics).
#' @param sd0 Standard deviation of the null component.
#' @param sd1 Standard deviation of the non-null component.
#' @param p0 Estimated proportion of null features.
#' @return A single numeric goodness-of-fit statistic (lower is better).
#' @export
GoodnessOfFitLimma <- function(x, sd0, sd1, p0) {
  x <- sort(x)
  if(length(x) > 10000)
    x <- x[seq(1,length(x), length=10000)]
  diffs <- x[-1] - x[-length(x)]
  dnsfn <- approxfun(density(x,bw="SJ"))
  return(sqrt(sum((diffs* (dnsfn(x[-1])-
                        (p0*dnorm(x[-1],0,sd0) + (1-p0)*dnorm(x[-1],0,sd1)))^2))))
}
