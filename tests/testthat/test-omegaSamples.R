## The OMEGA samples that getSamples() draws from a covariance matrix.

simVal <- function(...) system.file("extdata", "SimVal", ..., package = "PMXForest")

## A data frame whose column means and covariance matrix are exactly mu and
## sigma, so that getSamples(rows, n = ) draws from them.
rowsWith <- function(mu, sigma) {
  p <- length(mu)
  set.seed(1)
  z <- scale(matrix(rnorm((p + 5) * p), ncol = p), scale = FALSE)
  z <- z %*% solve(chol(cov(z)))
  e <- eigen(sigma, symmetric = TRUE)
  rows <- z %*% (sqrt(pmax(e$values, 0)) * t(e$vectors)) + rep(mu, each = p + 5)
  rows[, diag(sigma) == 0] <- rep(mu[diag(sigma) == 0], each = p + 5)
  rows <- as.data.frame(rows)
  names(rows) <- names(mu)
  return(rows)
}

## The lower triangle of a matrix as a named vector, and back
lower <- function(m, matrix = "OMEGA") {
  ij <- which(lower.tri(m, diag = TRUE), arr.ind = TRUE)
  ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
  return(stats::setNames(m[ij], sprintf("%s.%d.%d.", matrix, ij[, 1], ij[, 2])))
}

fullMatrix <- function(row, matrix = "OMEGA") {
  row <- unlist(row)
  row <- row[grepl(paste0("^", matrix, "\\."), names(row))]
  ij <- do.call(rbind, lapply(strsplit(names(row), ".", fixed = TRUE), function(x) as.integer(x[2:3])))
  m <- matrix(0, max(ij), max(ij))
  m[ij] <- row
  m[ij[, 2:1, drop = FALSE]] <- row
  return(m)
}

## The covariance matrix of the elements of a covariance matrix estimated from
## n subjects
sigmaOf <- function(m, n) {
  ij <- which(lower.tri(m, diag = TRUE), arr.ind = TRUE)
  ij <- ij[order(ij[, 1], ij[, 2]), , drop = FALSE]
  i <- ij[, 1]
  j <- ij[, 2]
  s <- (m[i, i] * m[j, j] + m[i, j] * m[j, i]) / n
  zero <- m[ij] == 0
  s[zero, ] <- 0
  s[, zero] <- 0
  return(s)
}

## The smallest eigenvalue of every sampled matrix, without the parameters
## that have a variance of 0
smallestEigenvalue <- function(samples, matrix = "OMEGA") {
  return(vapply(seq_len(nrow(samples)), function(i) {
    m <- fullMatrix(samples[i, ], matrix)
    m <- m[diag(m) != 0, diag(m) != 0, drop = FALSE]
    min(eigen(m, symmetric = TRUE, only.values = TRUE)$values)
  }, 1))
}

## The normal draws behind the samples of getSamples() with the same seed
normalDraws <- function(rows, n, seed) {
  sigma <- cov(rows)
  set.seed(seed)
  draws <- mvrnorm_vector(
    mu = colMeans(rows), sigma = sigma, iSampleIndex = n,
    fixed_mu = apply(sigma, 2, function(x) all(x == 0))
  )
  colnames(draws) <- names(rows)
  return(draws)
}

drawFrom <- function(rows, n, seed = 1) {
  force(rows) # rowsWith() sets a seed as well
  set.seed(seed)
  samples <- getSamples(rows, n = n)
  return(as.matrix(samples[names(samples) != "OBJ"]))
}

## The messages of the warnings
warningsOf <- function(expr) {
  messages <- character()
  withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  return(messages)
}

block <- matrix(c(0.1, 0.05, 0.02, 0.05, 0.2, 0.08, 0.02, 0.08, 0.15), 3)

## OMEGA(3,3) to OMEGA(23,23) of run31, the FREM example of PMXFrem: 3
## parameters and 18 covariates from 760 subjects, with the covariance matrix
run31Omega <- function() {
  x <- readRDS(test_path("fixtures", "run31-omega.rds"))
  p <- length(x$se)
  r <- diag(p)
  r[lower.tri(r)] <- x$cor
  r[upper.tri(r)] <- t(r)[upper.tri(r)]
  names(x$estimate) <- names(lower(diag(21)))
  return(list(mu = x$estimate, sigma = r * tcrossprod(x$se)))
}

test_that("every OMEGA sampled from a .cov file is positive definite", {
  ## run22-3 with the covariance matrix divided by 100. The block then has a
  ## relative standard error of 78%, below the limit.
  covFile <- tempfile(fileext = ".cov")
  sigma <- read.table(simVal("run22-3.cov"), header = TRUE, skip = 1, check.names = FALSE)
  sigma[-1] <- sigma[-1] / 100
  writeLines("TABLE NO.     1", covFile)
  suppressWarnings(write.table(sigma, covFile, append = TRUE, row.names = FALSE, quote = FALSE))

  set.seed(1)
  samples <- suppressWarnings(getSamples(covFile, extFile = simVal("run22-3.ext"), n = 50))
  expect_equal(nrow(samples), 51)
  expect_gt(min(smallestEigenvalue(samples)), 0)

  ## Normal draws from the same matrix are not all positive definite
  sigma <- data.matrix(sigma[-1])
  mu <- unlist(samples[1, names(samples) != "OBJ"])
  set.seed(1)
  draws <- mvrnorm_vector(mu, sigma, iSampleIndex = 50, fixed_mu = apply(sigma, 2, function(x) all(x == 0)))
  colnames(draws) <- names(mu)
  expect_lt(min(smallestEigenvalue(draws)), 0)
})

test_that("every OMEGA sampled from a bootstrap file is positive definite", {
  ## The bootstrap of run22-3 with the deviations from the mean times 4, as from
  ## a study with 1/16 of the subjects
  bsDir <- simVal("bs22-3.dir")
  dir <- tempfile("bs")
  dir.create(dir)
  file.copy(file.path(bsDir, "raw_results_structure"), dir)
  raw <- read.csv(file.path(bsDir, "raw_results_run22-3bs.csv"), check.names = FALSE)
  pos <- getParamPositions(file.path(bsDir, "raw_results_structure"))
  om <- seq(pos$OMEGA[1], length.out = pos$OMEGA[2]) + 1
  raw[om] <- lapply(raw[om], function(x) mean(x) + 4 * (x - mean(x)))
  write.csv(raw, file.path(dir, "raw_results.csv"), row.names = FALSE)

  set.seed(1)
  samples <- suppressWarnings(getSamples(file.path(dir, "raw_results.csv"), extFile = simVal("run22-3.ext"), n = 50))
  expect_equal(nrow(samples), 51)
  expect_gt(min(smallestEigenvalue(samples)), 0)
  ext <- getExt(simVal("run22-3.ext"))
  expect_equal(names(samples), names(ext)[-1])
  expect_equal(unlist(samples[1, ]), unlist(ext[ext$ITERATION == -1000000000, -1]))
})

test_that("every OMEGA sampled from a data frame is positive definite", {
  run31 <- run31Omega()
  samples <- drawFrom(rowsWith(run31$mu, run31$sigma * 760 / 200), n = 50)
  expect_equal(nrow(samples), 50)
  expect_gt(min(smallestEigenvalue(samples)), 0)
})

test_that("the SD of FREM coefficients agrees with the delta method in a small study", {
  ## run31 with the covariance matrix scaled from 760 to 200 subjects
  run31 <- run31Omega()
  sigma <- run31$sigma * 760 / 200
  par <- 1:3
  cov14 <- c(4, 8:12, 14:21) # without HT, LBWT, BSA and BMI
  coefficients <- function(omega) {
    m <- fullMatrix(omega)
    return(as.vector(solve(m[cov14, cov14], m[cov14, par])))
  }
  jacobian <- vapply(seq_along(run31$mu), function(k) {
    h <- 1e-4 * sqrt(sigma[k, k])
    up <- down <- run31$mu
    up[k] <- up[k] + h
    down[k] <- down[k] - h
    (coefficients(up) - coefficients(down)) / (2 * h)
  }, numeric(length(par) * length(cov14)))
  delta <- sqrt(rowSums((jacobian %*% sigma) * jacobian))

  samples <- drawFrom(rowsWith(run31$mu, sigma), n = 500)
  ratio <- apply(apply(samples, 1, coefficients), 1, sd) / delta
  expect_gt(median(ratio), 0.9)
  expect_lt(median(ratio), 1.1)
  expect_lt(max(ratio), 1.35)
})

test_that("a sampled variance without covariances is a log-normal draw", {
  mu <- c(THETA1 = 5, OMEGA.1.1. = 0.1, OMEGA.2.1. = 0, OMEGA.2.2. = 0.3)
  rows <- rowsWith(mu, diag(c(1, 0.04, 0, 0.1)^2))
  samples <- drawFrom(rows, n = 200)
  draws <- normalDraws(rows, n = 200, seed = 1)
  for (om in c("OMEGA.1.1.", "OMEGA.2.2.")) {
    expect_equal(samples[, om], mu[[om]] * exp(draws[, om] / mu[[om]] - 1))
  }
  expect_true(all(samples[, "OMEGA.2.1."] == 0))
})

test_that("the samples of THETA and of a fixed OMEGA are the normal draws", {
  set.seed(5)
  samples <- suppressWarnings(getSamples(simVal("run22-3.cov"), extFile = simVal("run22-3.ext"), n = 25))
  sigma <- data.matrix(read.table(simVal("run22-3.cov"), header = TRUE, skip = 1)[, -1])
  mu <- unlist(samples[1, names(samples) != "OBJ"])
  set.seed(5)
  draws <- mvrnorm_vector(mu, sigma, iSampleIndex = 25, fixed_mu = apply(sigma, 2, function(x) all(x == 0)))
  theta <- grep("THETA", names(mu))
  expect_gt(length(theta), 0)
  expect_equal(unname(as.matrix(samples[-1, theta])), unname(draws[, theta]))
  fixed <- which(names(mu) == "OMEGA.2.2.")
  expect_true(all(sigma[fixed, ] == 0))
  expect_true(all(samples[, fixed] == mu[fixed]))
})

test_that("samples close to the estimate are the normal draws", {
  mu <- lower(block)
  rows <- rowsWith(mu, sigmaOf(block, 1e8))
  se <- sqrt(diag(cov(rows)))
  difference <- sweep(drawFrom(rows, n = 100) - normalDraws(rows, n = 100, seed = 1), 2, se, "/")
  expect_lt(max(abs(difference)), 2e-3)
})

test_that("the samples do not depend on the order of the parameters in a block", {
  rows <- rowsWith(lower(block), sigmaOf(block, 25))
  samples <- drawFrom(rows, n = 50)

  ## ETA 1, 2, 3 renamed to 3, 1, 2, with the columns in the same order
  new <- c(3, 1, 2)
  ij <- do.call(rbind, lapply(strsplit(names(rows), ".", fixed = TRUE), function(x) new[as.integer(x[2:3])]))
  renamed <- rows
  names(renamed) <- sprintf("OMEGA.%d.%d.", pmax(ij[, 1], ij[, 2]), pmin(ij[, 1], ij[, 2]))
  expect_false(identical(names(renamed), names(rows)))
  expect_equal(unname(drawFrom(renamed, n = 50)), unname(samples))
})

test_that("a block is not affected by the other blocks", {
  two <- rbind(cbind(block, matrix(0, 3, 2)), cbind(matrix(0, 2, 3), 2 * block[1:2, 1:2]))
  samples <- drawFrom(rowsWith(lower(two), sigmaOf(two, 25)), n = 50)
  between <- c("OMEGA.4.1.", "OMEGA.5.1.", "OMEGA.4.3.", "OMEGA.5.3.")
  expect_true(all(samples[, between] == 0))

  ## The second block in place of the first gives the same samples of both
  rows <- rowsWith(lower(two), sigmaOf(two, 25))
  new <- c(3, 4, 5, 1, 2)
  ij <- do.call(rbind, lapply(strsplit(names(rows), ".", fixed = TRUE), function(x) new[as.integer(x[2:3])]))
  names(rows) <- sprintf("OMEGA.%d.%d.", pmax(ij[, 1], ij[, 2]), pmin(ij[, 1], ij[, 2]))
  expect_equal(unname(drawFrom(rows, n = 50)), unname(samples))
  expect_gt(min(smallestEigenvalue(samples)), 0)
})

test_that("two blocks with equal estimates and constructed, equal covariances stay equal", {
  ## As IOV over two occasions with SAME. That NONMEM writes the covariances of
  ## repeated blocks to the .cov file in this form has not been checked.
  one <- block[1:2, 1:2]
  mu <- lower(kronecker(diag(2), one))
  same <- rbind(diag(3), diag(3))
  at <- match(c("1.1.", "2.1.", "2.2.", "3.3.", "4.3.", "4.4."), sub("OMEGA.", "", names(mu), fixed = TRUE))
  sigma <- matrix(0, length(mu), length(mu))
  sigma[at, at] <- same %*% sigmaOf(one, 12) %*% t(same)
  samples <- drawFrom(rowsWith(mu, sigma), n = 100)
  expect_equal(samples[, "OMEGA.3.3."], samples[, "OMEGA.1.1."])
  expect_equal(samples[, "OMEGA.4.3."], samples[, "OMEGA.2.1."])
  expect_equal(samples[, "OMEGA.4.4."], samples[, "OMEGA.2.2."])
  expect_gt(min(smallestEigenvalue(samples)), 0)
})

test_that("the zeros of a band matrix stay zero", {
  band <- block
  band[3, 1] <- band[1, 3] <- 0
  samples <- drawFrom(rowsWith(lower(band), sigmaOf(band, 10)), n = 300)
  expect_true(all(samples[, "OMEGA.3.1."] == 0))
  expect_gt(min(smallestEigenvalue(samples)), 0)
})

test_that("a covariance that is constant, or 0 on average, belongs to the block", {
  variances <- diag(c(0.03, 0, 0.06)^2)
  rows <- rowsWith(c(OMEGA.1.1. = 0.1, OMEGA.2.1. = 0.1, OMEGA.2.2. = 0.2), variances)
  samples <- suppressWarnings(drawFrom(rows, n = 300)) # an RSE above 50%
  expect_equal(samples[, "OMEGA.2.1."], rep(0.1, 300))
  expect_gt(min(smallestEigenvalue(samples)), 0)

  rows <- expand.grid(OMEGA.1.1. = c(0.05, 0.15), OMEGA.2.1. = c(-0.08, 0.08), OMEGA.2.2. = c(0.15, 0.25))
  expect_identical(mean(rows$OMEGA.2.1.), 0)
  samples <- suppressWarnings(drawFrom(rows, n = 300)) # an RSE above 50%
  expect_gt(sd(samples[, "OMEGA.2.1."]), 0.02)
  expect_gt(min(smallestEigenvalue(samples)), 0)
})

test_that("OMEGA and SIGMA fixed to 0 stay 0 without a warning", {
  tte <- function(x) system.file("extdata", "tte", x, package = "PMXForest")
  expect_warning(samples <- getSamples(tte("tte_weibull.cov"), extFile = tte("tte_weibull.ext"), n = 5), NA)
  expect_true(all(samples[grepl("OMEGA|SIGMA", names(samples))] == 0))
})

test_that("SIGMA is treated as OMEGA", {
  mu <- lower(block[1:2, 1:2], "SIGMA")
  rows <- rowsWith(mu, sigmaOf(block[1:2, 1:2], 5))
  expect_warning(samples <- drawFrom(rows, n = 200), "SIGMA(1,1) to SIGMA(2,2)", fixed = TRUE)
  expect_gt(min(smallestEigenvalue(samples, "SIGMA")), 0)
})

test_that("an estimate that is singular through rounding is too uncertain for the log scale", {
  singular <- matrix(c(0.1, 0.1, 0.1, 0.0999999999), 2)
  expect_lt(min(eigen(singular)$values), 0)
  rows <- rowsWith(lower(singular), sigmaOf(block[1:2, 1:2], 100))
  expect_warning(samples <- drawFrom(rows, n = 50), "OMEGA(1,1) to OMEGA(2,2)", fixed = TRUE)
  expect_equal(samples, normalDraws(rows, n = 50, seed = 1))
})

test_that("a block with too much uncertainty is left as drawn, with a warning that names it", {
  set.seed(1)
  expect_warning(
    samples <- getSamples(simVal("run22-3.cov"), extFile = simVal("run22-3.ext"), n = 50),
    "OMEGA(3,3) to OMEGA(17,17)",
    fixed = TRUE
  )
  ## The normal draws are the samples of PMXForest 1.5.0 with the same seed
  sigma <- data.matrix(read.table(simVal("run22-3.cov"), header = TRUE, skip = 1)[, -1])
  mu <- unlist(samples[1, names(samples) != "OBJ"])
  set.seed(1)
  draws <- mvrnorm_vector(mu, sigma, iSampleIndex = 50, fixed_mu = apply(sigma, 2, function(x) all(x == 0)))
  inBlock <- grep("^OMEGA\\.([3-9]|1[0-9])\\.([3-9]|1[0-9])\\.$", names(mu))
  expect_length(inBlock, 15 * 16 / 2)
  expect_equal(unname(as.matrix(samples[-1, inBlock])), unname(draws[, inBlock]))

  ## A single variance with an RSE of 90% is below the limit, of 110% above it
  one <- function(rse) rowsWith(c(THETA1 = 1, OMEGA.1.1. = 0.1), diag(c(0.1, 0.1 * rse)^2))
  expect_warning(drawFrom(one(0.9), n = 5), NA)
  expect_warning(drawFrom(one(1.1), n = 5), "OMEGA(1,1) (110%)", fixed = TRUE)
  expect_warning(drawFrom(one(1.1), n = 5), "bootstrap or SIR as they are (n = NULL)", fixed = TRUE)
  run31 <- run31Omega()
  expect_warning(drawFrom(rowsWith(run31$mu, run31$sigma), n = 5), NA)
  expect_warning(getSamples(simVal("run7.cov"), extFile = simVal("run7.ext"), n = 5), NA)
  bsFile <- simVal("bs22-3.dir", "raw_results_run22-3bs.csv")
  expect_warning(getSamples(bsFile, extFile = simVal("run22-3.ext"), n = 5), NA)
})

test_that("a block with a relative standard error of 50% to 100% gives a warning that names it", {
  run31 <- run31Omega()
  scaled <- function(n) rowsWith(run31$mu, run31$sigma * 760 / n)
  expect_length(warningsOf(drawFrom(scaled(760), n = 5)), 0)
  expect_length(warningsOf(drawFrom(scaled(200), n = 5)), 0)

  high <- warningsOf(samples <- drawFrom(scaled(56), n = 20))
  expect_length(high, 1)
  expect_match(high, "OMEGA(1,1) to OMEGA(21,21) (60", fixed = TRUE)
  expect_match(high, "variances are likely to be too high", fixed = TRUE)
  expect_match(high, "bootstrap or SIR as they are (n = NULL)", fixed = TRUE)

  ## The samples are drawn on the scale of the logarithm, as without a warning
  draws <- normalDraws(scaled(56), n = 20, seed = 1)
  estimate <- fullMatrix(colMeans(scaled(56)))
  root <- t(chol(estimate))
  onLogScale <- apply(draws, 1, function(draw) {
    e <- eigen(solve(root, t(solve(root, fullMatrix(draw) - estimate))), symmetric = TRUE)
    lower(root %*% e$vectors %*% diag(exp(e$values)) %*% t(root %*% e$vectors))
  })
  expect_equal(unname(samples), unname(t(onLogScale)))

  ## Not for a single variance, whose samples have the estimate as median
  one <- rowsWith(c(THETA1 = 1, OMEGA.1.1. = 0.1), diag(c(0.1, 0.06)^2))
  expect_length(warningsOf(drawFrom(one, n = 5)), 0)

  ## A block above 100% gets the warning about normal draws only
  tooHigh <- warningsOf(getSamples(simVal("run22-3.cov"), extFile = simVal("run22-3.ext"), n = 5))
  expect_length(tooHigh, 1)
  expect_match(tooHigh, "normal draws")
})

test_that("a block with too much uncertainty does not affect the other blocks", {
  mu <- c(OMEGA.1.1. = 0.1, OMEGA.2.1. = 0, OMEGA.2.2. = 0.3)
  rows <- rowsWith(mu, diag(c(0.2, 0, 0.1)^2))
  expect_warning(samples <- drawFrom(rows, n = 100), "OMEGA(1,1) (200%).", fixed = TRUE)
  draws <- normalDraws(rows, n = 100, seed = 1)
  expect_lt(min(draws[, "OMEGA.1.1."]), 0)
  expect_equal(samples[, "OMEGA.1.1."], draws[, "OMEGA.1.1."])
  expect_equal(samples[, "OMEGA.2.2."], 0.3 * exp(draws[, "OMEGA.2.2."] / 0.3 - 1))
})

test_that("a variance estimated as 0 leaves the block as drawn, with a warning", {
  rows <- expand.grid(OMEGA.1.1. = c(-0.01, 0.01), OMEGA.2.1. = 0, OMEGA.2.2. = c(0.18, 0.22))
  expect_identical(mean(rows$OMEGA.1.1.), 0)
  expect_warning(samples <- drawFrom(rows, n = 20), "OMEGA(1,1)", fixed = TRUE)
  draws <- normalDraws(rows, n = 20, seed = 1)
  expect_equal(samples[, "OMEGA.1.1."], draws[, "OMEGA.1.1."])
  expect_equal(samples[, "OMEGA.2.2."], 0.2 * exp(draws[, "OMEGA.2.2."] / 0.2 - 1))
})

test_that("a data frame with a part of the OMEGA elements, or other names, is handled", {
  sigma <- diag(c(0.05, 0.03, 0.01)^2)
  ## No NONMEM names: the normal draws
  rows <- rowsWith(c(CL = 1, `IIV on CL` = 0.1, `IIV on V` = 0.1), sigma)
  expect_equal(drawFrom(rows, n = 20), normalDraws(rows, n = 20, seed = 1))

  ## A covariance without the variances: the normal draws
  rows <- rowsWith(c(THETA1 = 1, OMEGA.1.1. = 0.1, OMEGA.3.2. = 0.1), sigma)
  expect_warning(samples <- drawFrom(rows, n = 20), NA)
  draws <- normalDraws(rows, n = 20, seed = 1)
  expect_equal(samples[, "OMEGA.3.2."], draws[, "OMEGA.3.2."])
  expect_equal(samples[, "OMEGA.1.1."], 0.1 * exp(draws[, "OMEGA.1.1."] / 0.1 - 1))

  ## The names with parentheses of the .ext file
  names(rows) <- c("THETA1", "OMEGA(1,1)", "OMEGA(2,2)")
  samples <- drawFrom(rows, n = 20)
  expect_equal(unname(samples[, 3]), 0.1 * exp(unname(draws[, 3]) / 0.1 - 1))
})
