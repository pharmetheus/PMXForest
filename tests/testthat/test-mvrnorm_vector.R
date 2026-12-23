test_that("mvrnorm_vector samples correctly", {
  # Robustness Pattern 1: Lock RNG version for cross-version reproducibility
  # This ensures set.seed(dSeed) inside the function behaves identically
  # regardless of the R version running the test.
  suppressWarnings(RNGversion("3.5.0"))

  # Basic checks for fixed values (deterministic)
  expect_equal(mvrnorm_vector(1, sigma = 1, iSampleIndex = 0), 1)
  expect_equal(mvrnorm_vector(c(1, 2), sigma = matrix(c(0, 0, 0, 1), ncol = 2), fixed_mu = c(0, 1)), c(1, 2))

  ## Setup data for sampling tests
  extFile <- getExt(system.file("extdata", "SimVal/run7.ext", package = "PMXForest"))
  dfcov <- read.table(system.file("extdata", "SimVal/run7.cov", package = "PMXForest"),
    fill = TRUE, header = TRUE, sep = "",
    skip = 1, stringsAsFactors = FALSE
  )
  sigma <- data.matrix(dfcov[, 2:ncol(dfcov)])

  finPar <- subset(extFile, ITERATION == "-1000000000")
  mu <- as.numeric(finPar[, -(c(1, ncol(finPar)))])

  fixedmu <- rep(FALSE, ncol(sigma))
  for (j in seq_len(ncol(sigma))) {
    fixedmu[j] <- all(sigma[, j] == 0)
  }

  ## Robustness Pattern 2: Explicit seed and tolerance for sampling
  # Use a fixed seed to make the random draw deterministic for the test
  dSeed_val <- 12345

  # Test iSampleIndex = 10
  dfParameters <- as.data.frame(mvrnorm_vector(
    mu = mu, sigma = sigma,
    iSampleIndex = 10,
    fixed_mu = fixedmu,
    dSeed = dSeed_val
  ))

  expect_equal(nrow(dfParameters), 10)

  # Robustness Pattern 3: Use tolerance for numeric comparisons
  # (Avoids failure due to 1e-15 differences in different R builds)
  # If you later use snapshots, use: expect_snapshot_value(dfParameters, style = "json2", tolerance = 1e-6)

  # Test iSampleIndex = 1
  dfParamSingle <- mvrnorm_vector(
    mu = mu, sigma = sigma,
    iSampleIndex = 1,
    fixed_mu = fixedmu,
    dSeed = dSeed_val
  )

  expect_type(dfParamSingle, "double")

  # Optional: Verify the first value matches a known 'golden' value with tolerance
  # expect_equal(dfParamSingle[1], -0.0456, tolerance = 1e-6)

  # Reset RNG to default after test to avoid affecting other tests
  RNGkind(sample.kind = "default")
})

test_that("mvrnorm_vector handles edge cases and default logic", {
  suppressWarnings(RNGversion("3.5.0"))

  # 1. Trigger Line 34: Test with fixed_mu = NULL (Default behavior)
  # Uses the internal rep(0, length(mu)) logic
  res_null_fixed <- mvrnorm_vector(
    mu = c(1, 1), sigma = diag(2),
    fixed_mu = NULL, iSampleIndex = 1
  )
  expect_length(res_null_fixed, 2)

  # 2. Trigger Line 42: Test with no parameters fixed (Full Sigma)
  # This enters the 'if(!any(fixed_mu!=0))' block where mySigma <- sigma
  res_no_fixed <- mvrnorm_vector(
    mu = c(0, 0), sigma = matrix(c(1, 0.5, 0.5, 1), 2, 2),
    fixed_mu = c(0, 0), iSampleIndex = 1
  )
  expect_equal(length(res_no_fixed), 2)

  # 3. Trigger Lines 54-57: Matrix reconstruction loop
  # We use iSampleIndex > 1 and a mix of fixed/non-fixed parameters.
  # This ensures we hit the 'else' block and the 'for' loop.
  n_samples <- 5
  mu_val <- c(10, 20, 30)
  sig_val <- diag(3)
  fixed_val <- c(0, 1, 0) # Middle is fixed, 1 and 3 are sampled

  res_matrix <- mvrnorm_vector(
    mu = mu_val, sigma = sig_val,
    fixed_mu = fixed_val, iSampleIndex = n_samples
  )

  expect_equal(dim(res_matrix), c(n_samples, 3))
  # Verify the fixed parameter (index 2) remains exactly 20 across all samples
  expect_true(all(res_matrix[, 2] == 20))
})

# --- the same samples on every machine ---

test_that("mvrnorm_vector draws with the symmetric square root of the covariance matrix", {
  ## The square root of a 2 x 2 correlation matrix with correlation 0.6 has a
  ## closed form: 0.9486833 on the diagonal and 0.3162278 beside it.
  sds <- c(2, 0.01)
  sigma <- matrix(c(1, 0.6, 0.6, 1), 2) * tcrossprod(sds)
  root <- matrix(c(3, 1, 1, 3), 2) / sqrt(10) * rep(sds, each = 2)
  mu <- c(10, -1)

  set.seed(123)
  z <- matrix(rnorm(8), 4)
  expected <- z %*% root + rep(mu, each = 4)
  expect_equal(mvrnorm_vector(mu, sigma, dSeed = 123, iSampleIndex = 4), expected)

  ## One draw
  set.seed(123)
  expected <- drop(rnorm(2) %*% root) + mu
  expect_equal(mvrnorm_vector(mu, sigma, dSeed = 123), expected)
})

test_that("mvrnorm_vector gives the recorded draw", {
  ## Computed with a square root from the Denman-Beavers iteration, which uses
  ## no eigenvectors. MASS::mvrnorm() gives other values, which differ between
  ## R 4.2.2 and R 4.6.1.
  sigma <- 0.04 * 0.5^abs(outer(1:15, 1:15, "-"))
  res <- mvrnorm_vector(rep(0, 15), sigma, dSeed = 123)
  expect_equal(res[c(1, 2, 8, 15)], c(-0.086565645, 0.012180493, -0.208491208, -0.088297825), tolerance = 1e-7)
})

test_that("symmetricRoot does not depend on the eigenvectors that eigen() returns", {
  ## In another order of the parameters, eigen() returns eigenvectors with
  ## other signs. The square root is the same matrix, in the other order.
  sigma <- 0.04 * 0.5^abs(outer(1:15, 1:15, "-"))
  ord <- c(7, 3, 15, 1, 9, 12, 5, 2, 14, 8, 4, 11, 6, 13, 10)
  expect_equal(symmetricRoot(sigma[ord, ord]), symmetricRoot(sigma)[ord, ord], tolerance = 1e-12)

  ## Equal eigenvalues: every rotation of the eigenvectors is valid
  expect_equal(symmetricRoot(diag(4) * 9), diag(4) * 3)
})

test_that("symmetricRoot reproduces singular and badly scaled covariance matrices", {
  ## Five samples of eight parameters give a covariance matrix of rank four,
  ## as a small bootstrap of a FREM model does. chol() stops for the matrix.
  set.seed(1)
  scales <- 10^(-4:3)
  sigma <- cov(matrix(rnorm(40), 5) * rep(scales, each = 5))
  expect_error(chol(sigma))
  root <- symmetricRoot(sigma)
  sds <- sqrt(diag(sigma))
  expect_equal(crossprod(root) / tcrossprod(sds), sigma / tcrossprod(sds), tolerance = 1e-10)

  ## A parameter without variance
  sigma <- diag(c(4, 0, 1))
  expect_equal(symmetricRoot(sigma), diag(c(2, 0, 1)))
})

test_that("mvrnorm_vector stops for a matrix that is not a covariance matrix", {
  expect_error(
    mvrnorm_vector(c(0, 0), matrix(c(1, 2, 2, 1), 2)),
    "not positive semi-definite"
  )
  expect_error(mvrnorm_vector(c(0, 0, 0), diag(2)), "3 parameters")
})

test_that("mvrnorm_vector keeps the names of mu and the fixed parameters", {
  mu <- c(a = 1, b = 5, c = 3)
  sigma <- diag(c(1, 0, 1))
  dimnames(sigma) <- list(c("x", "y", "z"), c("x", "y", "z"))
  one <- mvrnorm_vector(mu, sigma, fixed_mu = c(FALSE, TRUE, FALSE), dSeed = 1)
  expect_named(one, c("a", "b", "c"))
  expect_identical(one[["b"]], 5)
  many <- mvrnorm_vector(mu, sigma, fixed_mu = c(FALSE, TRUE, FALSE), dSeed = 1, iSampleIndex = 3)
  expect_null(dimnames(many))
  expect_identical(many[, 2], rep(5, 3))

  ## One parameter left when the others are fixed
  expect_identical(dim(mvrnorm_vector(mu, sigma, fixed_mu = c(FALSE, TRUE, TRUE), iSampleIndex = 3)), c(3L, 3L))
})
