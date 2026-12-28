#' Make every sampled OMEGA and SIGMA a valid covariance matrix
#'
#' A normal draw of the elements of a covariance matrix can be a matrix that is
#' not positive definite, or close to singular. The deviation of each draw from
#' the estimate is therefore taken as a step on the scale of the logarithm of
#' the matrix (see `drawValidMatrix()`). For a single variance the result is a
#' log-normal draw. The other parameters are returned as drawn.
#'
#' @param samples A matrix or data frame with one normal draw per row and one
#'   parameter per column.
#' @param mu The mean of the draws, one value per column of `samples`.
#' @param sigma The covariance matrix of the draws.
#' @param parameters The names of the parameters, in the form of an .ext file:
#'   `OMEGA.2.1.` or `OMEGA(2,1)`. Columns with other names are not changed.
#' @return `samples` with the columns of OMEGA and SIGMA replaced.
#' @noRd
makeOmegaValid <- function(samples, mu, sigma, parameters = names(samples)) {
  ## An extra column of zeros stands for the elements that are not among the
  ## parameters
  p <- length(mu)
  draws <- cbind(as.matrix(samples), 0)
  mu <- c(as.numeric(mu), 0)
  sigma <- rbind(cbind(as.matrix(sigma), 0), 0)

  tooUncertain <- notOnLogScale <- character()
  for (matrixName in c("OMEGA", "SIGMA")) {
    pos <- matrixPositions(parameters, matrixName, missing = p + 1)
    for (eta in matrixBlocks(pos, mu, diag(sigma))) {
      id <- pos[eta, eta, drop = FALSE]
      estimate <- matrix(mu[id], nrow = length(eta))
      if (any(diag(estimate) <= 0)) {
        notOnLogScale <- c(notOnLogScale, blockLabel(matrixName, eta[diag(estimate) <= 0]))
        next
      }

      root <- matrixRoot(estimate)
      rse <- blockRSE(root, sigma, id)
      linear <- rse > maxBlockRSE
      if (linear) {
        tooUncertain <- c(tooUncertain, sprintf("%s (%s%%)", blockLabel(matrixName, eta), signif(100 * rse, 3)))
      }

      ## Elements without variance, such as the zeros of a band matrix
      fixed <- matrix(diag(sigma)[id] == 0, nrow = length(eta))
      free <- lower.tri(id, diag = TRUE) & !fixed
      for (i in seq_len(nrow(draws))) {
        drawn <- matrix(draws[i, id], nrow = length(eta))
        draws[i, id[free]] <- drawValidMatrix(drawn, estimate, root, fixed, linear)[free]
      }
    }
  }

  if (length(tooUncertain) > 0) {
    warning("The covariance matrix gives these parameters a relative standard error of more than ",
      100 * maxBlockRSE, "%, for a block expressed as that of one variance: ",
      paste(tooUncertain, collapse = ", "), ". The samples of these parameters are valid covariance matrices, ",
      "but describe the uncertainty only roughly. Check the covariance step, or use a bootstrap or SIR.",
      call. = FALSE
    )
  }
  if (length(notOnLogScale) > 0) {
    warning("The estimate of a variance is not positive, although it has a standard error: ",
      paste(notOnLogScale, collapse = ", "), ". The samples of the block it belongs to are normal draws, ",
      "and may be invalid covariance matrices.",
      call. = FALSE
    )
  }

  samples[] <- draws[, seq_len(p)]
  return(samples)
}

## The limit for blockRSE() above which the logarithmic scale is not used: a few
## standard errors would then be a factor of 100 or more.
maxBlockRSE <- 1

#' The columns of the elements of OMEGA or SIGMA
#'
#' @param parameters The names of the parameters.
#' @param matrixName `"OMEGA"` or `"SIGMA"`.
#' @param missing The value for an element that is not among the parameters.
#' @return A symmetric matrix with the position in `parameters` of every element.
#' @noRd
matrixPositions <- function(parameters, matrixName, missing) {
  pattern <- paste0("^", matrixName, "[.(]([0-9]+)[.,]([0-9]+)[.)]$")
  at <- grep(pattern, parameters)
  i <- as.integer(sub(pattern, "\\1", parameters[at]))
  j <- as.integer(sub(pattern, "\\2", parameters[at]))
  size <- max(0, i, j)
  pos <- matrix(missing, size, size)
  pos[cbind(i, j)] <- at
  pos[cbind(j, i)] <- at
  return(pos)
}

#' The blocks of a covariance matrix that have uncertainty
#'
#' Two rows are in the same block when the covariance between them has an
#' estimate or a variance that is not zero, directly or through other rows.
#'
#' @param pos The positions from `matrixPositions()`.
#' @param mu,variance The estimate and variance by position, 0 for a missing one.
#' @return A list with the row numbers of each block. Rows without a variance
#'   among the parameters, and blocks where nothing varies, are left out.
#' @noRd
matrixBlocks <- function(pos, mu, variance) {
  rows <- which(diag(pos) < length(mu))
  linked <- matrix(mu[pos] != 0 | variance[pos] > 0, nrow = nrow(pos))
  blocks <- list()
  while (length(rows) > 0) {
    block <- rows[1]
    repeat {
      reached <- rows[rows %in% block | colSums(linked[block, rows, drop = FALSE]) > 0]
      if (length(reached) == length(block)) break
      block <- reached
    }
    if (any(variance[pos[block, block]] > 0)) blocks <- c(blocks, list(block))
    rows <- setdiff(rows, block)
  }
  return(blocks)
}

#' "OMEGA(3,3)" for one row, "OMEGA(3,3) to OMEGA(17,17)" for a block
#' @noRd
blockLabel <- function(matrixName, eta) {
  ends <- unique(range(eta))
  return(paste(sprintf("%s(%d,%d)", matrixName, ends, ends), collapse = " to "))
}

#' A square root of a covariance matrix, and the inverse of the root
#'
#' The root is C in `C %*% t(C)`. Which root is used makes no difference for
#' the samples. The eigenvalues of the correlation matrix are kept at 1e-8 or
#' more, because a matrix that is singular has no logarithm.
#'
#' @param estimate A symmetric matrix with a positive diagonal.
#' @return A list with the root and the inverse.
#' @noRd
matrixRoot <- function(estimate) {
  s <- sqrt(diag(estimate))
  e <- eigen(estimate / tcrossprod(s), symmetric = TRUE)
  values <- sqrt(pmax(e$values, 1e-8))
  return(list(
    root = s * e$vectors %*% diag(values, nrow = length(s)),
    inverse = diag(1 / values, nrow = length(s)) %*% t(e$vectors / s)
  ))
}

#' The uncertainty of a block as the relative standard error of one variance
#'
#' With D the deviation of a draw from the estimate C C', the mean of the square
#' of C^-1 D C'^-1 has the largest eigenvalue r^2. For a block of k rows estimated
#' from n subjects with normal data r^2 is (k + 1) / n, and the squared RSE of
#' a single variance is 2 / n. The scaling makes the two comparable.
#'
#' @param root From `matrixRoot()`.
#' @param sigma The covariance matrix of the parameters.
#' @param id The positions in `sigma` of the elements of the block.
#' @return The relative standard error, 1 for 100%.
#' @noRd
blockRSE <- function(root, sigma, id) {
  k <- nrow(id)
  weight <- crossprod(root$inverse)
  square <- matrix(0, k, k)
  for (i in seq_len(k)) {
    for (j in seq_len(k)) {
      square[i, j] <- sum(weight * sigma[id[i, ], id[, j]])
    }
  }
  square <- root$inverse %*% square %*% t(root$inverse)
  largest <- max(eigen((square + t(square)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  return(sqrt(max(largest, 0) * 2 / (k + 1)))
}

#' A valid covariance matrix from a normal draw
#'
#' With the estimate C C' and the deviation D of the draw, the result is
#' C exp(C^-1 D C'^-1) C', where exp is the matrix exponential. The result is
#' always positive definite, is close to the draw for a small deviation, and
#' does not depend on the order of the rows.
#'
#' @param drawn The matrix as drawn.
#' @param estimate The mean of the draws.
#' @param root The root of `estimate` from `matrixRoot()`.
#' @param fixed A logical matrix, TRUE for the elements that keep their value.
#' @param linear Use `linearMatrix()` instead, for a block that is too
#'   uncertain for the exponential.
#' @return A matrix.
#' @noRd
drawValidMatrix <- function(drawn, estimate, root, fixed, linear) {
  deviation <- drawn - estimate
  if (linear) {
    valid <- linearMatrix(deviation, estimate)
  } else {
    valid <- spectralStep(deviation, root, exp)
  }
  if (!any(fixed)) {
    return(valid)
  }

  ## The matrix is seldom invalid with the fixed elements put back. When it
  ## is, a point on the way to the estimate is used.
  step <- valid - estimate
  step[fixed] <- 0
  for (halvings in 0:30) {
    valid <- estimate + step / 2^halvings
    if (min(eigen(valid, symmetric = TRUE, only.values = TRUE)$values) > 0) break
  }
  return(valid)
}

#' Apply a function to a deviation on the scale of the estimate
#'
#' @param deviation A symmetric matrix D.
#' @param root The root C from `matrixRoot()`.
#' @param f The function for the eigenvalues of C^-1 D C'^-1.
#' @return C f(C^-1 D C'^-1) C'.
#' @noRd
spectralStep <- function(deviation, root, f) {
  relative <- root$inverse %*% deviation %*% t(root$inverse)
  e <- eigen((relative + t(relative)) / 2, symmetric = TRUE)
  return(tcrossprod(root$root %*% e$vectors %*% diag(sqrt(f(e$values)), nrow = length(e$values))))
}

## 1 + x for x > 0 and 1 / (1 - x) below: always positive, and the same as the
## exponential for a small x, but without the exponential growth
linearFactor <- function(x) ifelse(x > 0, 1 + x, 1 / (1 + abs(x)))

#' A valid covariance matrix from a draw that is far from the estimate
#'
#' The variances are set after the correlations, so that a variance above the
#' estimate is the one that was drawn, whatever the covariances are.
#'
#' @param deviation The draw minus the estimate.
#' @param estimate The estimate.
#' @return A matrix.
#' @noRd
linearMatrix <- function(deviation, estimate) {
  scale <- tcrossprod(sqrt(diag(estimate)))
  valid <- spectralStep(deviation / scale, matrixRoot(estimate / scale), linearFactor)

  variance <- diag(estimate) * linearFactor(diag(deviation) / diag(estimate))
  return(valid * tcrossprod(sqrt(variance / diag(valid))))
}
