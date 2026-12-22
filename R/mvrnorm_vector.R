#' mvrnorm_vector
#'
#' @description Samples vectors of values from a vector of means and a varcov matrix.
#' With the same seed, the samples are the same on every machine and in every
#' version of R, up to rounding, as long as the random number generator is the same.
#' @param mu Vector of means
#' @param sigma Covariance matrix
#' @param fixed_mu Indicate that some parameters are fixed, i.e. guarantee that the exact
#' mu_value is returned for fixed parameters, especially important for zero parameters
#' which might otherwise return samples in the magnitude of <1E-16 instead of exactly 0
#' @param dSeed The seed number
#' @param iSampleIndex Number of samples to draw
#' @importFrom stats rnorm
#' @return A vector if iSampleIndex==1 otherwise a matrix with iSampleIndex rows
#'
#' @keywords internal
#'
#' @examples
#' ## Final parameter estimates from the SimVal run7 .ext file
#' extFile <- getExt(system.file("extdata", "SimVal/run7.ext", package = "PMXForest"))
#' finPar <- subset(extFile, ITERATION == "-1000000000")
#' mu <- as.numeric(finPar[, -(c(1, ncol(finPar)))])
#'
#' ## Covariance matrix from the run7 .cov file
#' dfcov <- read.table(system.file("extdata", "SimVal/run7.cov", package = "PMXForest"),
#'   fill = TRUE, header = TRUE, sep = "", skip = 1,
#'   stringsAsFactors = FALSE
#' )
#' sigma <- data.matrix(dfcov[, 2:ncol(dfcov)])
#'
#' samples <- PMXForest:::mvrnorm_vector(mu = mu, sigma = sigma, iSampleIndex = 10)
#' dim(samples)
mvrnorm_vector <- function(mu, sigma, fixed_mu = NULL, dSeed = NULL, iSampleIndex = 1) {
  if (iSampleIndex == 0) {
    return(mu)
  }

  if (is.null(fixed_mu)) fixed_mu <- rep(0, length(mu))

  free <- which(fixed_mu == 0) # The non-fixed mu
  sigma <- as.matrix(sigma)
  if (!all(dim(sigma) == length(mu))) {
    stop("mu has ", length(mu), " parameters, but sigma has ", nrow(sigma), " rows and ", ncol(sigma), " columns.")
  }

  if (!is.null(dSeed)) set.seed(dSeed)

  ## Not MASS::mvrnorm(): it multiplies the random numbers by eigenvectors, whose
  ## signs differ between machines, and so do the samples.
  z <- matrix(rnorm(iSampleIndex * length(free)), nrow = iSampleIndex)
  samples <- z %*% symmetricRoot(sigma[free, free, drop = FALSE]) + rep(mu[free], each = iSampleIndex)

  if (iSampleIndex == 1) {
    mu[free] <- samples[1, ]
  } else {
    mum <- matrix(0, ncol = length(mu), nrow = iSampleIndex) # Create a matrix for the samples
    for (i in 1:iSampleIndex) {
      mum[i, ] <- mu
      mum[i, free] <- samples[i, ]
    }
    return(mum)
  }
  return(mu)
}

#' The symmetric square root of a covariance matrix
#'
#' The symmetric square root of the correlation matrix, with each column
#' multiplied by the standard error of the parameter, so that crossprod(root) is
#' sigma. There is one such root, whatever the signs or the order of the
#' eigenvectors from which it is computed. A Cholesky factor is unique as well,
#' but chol() stops for a singular matrix, such as the covariance matrix of a
#' FREM model or of a bootstrap with fewer samples than parameters.
#'
#' The scaling keeps the rounding errors small relative to the standard error of
#' each parameter, also when the standard errors differ by orders of magnitude.
#'
#' @param sigma A covariance matrix, singular or not.
#' @return A matrix `root` of the same size, without names.
#' @noRd
symmetricRoot <- function(sigma) {
  sigma <- unname(sigma)
  ## The same limit as in MASS::mvrnorm(): the matrix in a .cov file is rounded,
  ## so that a zero eigenvalue can come out slightly negative
  values <- eigen(sigma, symmetric = TRUE, only.values = TRUE)$values
  if (!all(values >= -1e-6 * abs(values[1]))) {
    stop("The covariance matrix is not positive semi-definite.", call. = FALSE)
  }

  sds <- sqrt(pmax(diag(sigma), 0))
  scales <- ifelse(sds == 0, 1, sds)
  e <- eigen(sigma / tcrossprod(scales), symmetric = TRUE)
  ## Eigenvalues that are zero apart from rounding: their square roots would
  ## otherwise add noise that differs between machines
  values <- ifelse(e$values < 1e-12 * e$values[1], 0, e$values)
  root <- e$vectors %*% (sqrt(values) * t(e$vectors))
  return(root * rep(scales, each = nrow(root)))
}
