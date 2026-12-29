#' getSamples
#'
#' @description Function that gets samples, either from a regular bootstrap (PsN
#'   output), a SIR (PsN output), or a covariance matrix (NONMEM output).
#'   It includes protective coding to ensure the parameter estimates in the
#'   .ext data align with the dimensions of the .cov matrix.
#'
#' @importFrom dplyr filter
#' @param input The input file name (character string). If the file name
#'   extension is `.cov` it is assumed that the file is a NONMEM .cov file.
#'   If the extension is `.csv`, it is assumed to be a PsN raw results file
#'   from a bootstrap or SIR. Can also be a numeric data.frame containing
#'   only parameter estimates; in this case, the user is responsible for
#'   column naming and subsetting.
#' @param extFile The name of the NONMEM .ext file (character string) OR a
#'   data.frame containing the parameter iterations. Providing a data.frame
#'   allows for manual alignment or "padding" of parameters if NONMEM has
#'   omitted columns in the .cov file.
#' @param n The number of samples to generate when sampling from a
#'   variance-covariance matrix. This is required if `input` is a `.cov` file.
#'   NULL is permissible if the input is a SIR or bootstrap raw_results file.
#' @param indexvec A vector used to subset columns in the raw results file
#'   so parameters appear in the order: THETA, SIGMA, OMEGA. Not required
#'   if a PsN `raw_results_structure` file is in the same directory.
#' @param zerosindex A vector of indices indicating which parameters are
#'   fixed to zero.
#' @param quiet If `FALSE` (default), an informational message is printed when a
#'   SIR raw_results file is detected (and when `n` is ignored for such a file).
#'   Set to `TRUE` to silence these messages.
#'
#' @return A data frame with $n + 1$ rows (if $n$ is specified for file inputs)
#'   or the full set of resamples. The first row contains the final parameter
#'   estimates (ITERATION -1000000000), followed by the samples. For a SIR
#'   raw_results file the samples are the importance-resampled parameter vectors
#'   (`resamples == 1`), again with the final estimates prepended as the first
#'   row.
#'   **Note:** If `input` is a data.frame, the function returns exactly $n$
#'   samples (if $n$ is specified) or the exact input data.frame (if $n$ is NULL),
#'   without appending a row of base estimates.
#'
#' @details
#'   **Protective Coding:** When sampling from a `.cov` file, the function
#'   verifies that the number of parameters in the `extFile` matches the
#'   dimensions of the covariance matrix. If a mismatch is detected (a known
#'   NONMEM edge case), the function will `stop()` and prompt the user to
#'   provide a manually aligned data.frame to `extFile`.
#'
#'   **Same samples on every machine:** With the same seed, the samples drawn
#'   from a covariance matrix are the same, up to rounding, on every machine and
#'   in every version of R with the same random number generator. Before
#'   PMXForest 1.5.0 the samples could differ between machines. Samples drawn
#'   with an earlier version are not reproduced by later versions, also with the
#'   same seed.
#'
#'   **Sampled OMEGA and SIGMA:** A `.cov` file contains the covariance matrix
#'   of the estimates, which is sampled from. For a bootstrap file, or a data
#'   frame with one parameter vector per row, the matrix is computed from the
#'   rows when `n` is given. Without `n`, the rows are returned as they are.
#'   Each OMEGA and SIGMA drawn from the matrix is a valid covariance matrix,
#'   with three exceptions. In all three, samples are normal draws, as before
#'   PMXForest 1.6.0, and can be invalid:
#'
#'   * columns of a data frame without NONMEM names (`OMEGA.2.1.` or
#'     `OMEGA(2,1)`)
#'   * a block with a variance estimated as 0 that has a standard error (with
#'     a warning)
#'   * a block with an RSE above 100% (with a warning)
#'
#'   Otherwise, deviations from the estimate are applied on the matrix
#'   logarithm scale, so an OMEGA without covariances (a 1 x 1 block) has a
#'   log-normal distribution. Zeros and fixed values are never changed.
#'
#'   **Blocks with a large uncertainty:** The uncertainty of a block,
#'   covariances included, is summarised as one number, the RSE of the block.
#'   For a 1 x 1 block, the number is the RSE of the variance. A warning is
#'   given in two cases, with the block and the RSE named:
#'
#'   * **RSE above 100%:** Only that block is drawn from a normal
#'     distribution. The usual reason is a problem in the covariance step.
#'     Check that step first.
#'   * **RSE above 50% and up to 100%, block with covariances:** The samples
#'     are valid covariance matrices, but the variances are likely to be too
#'     high compared with the estimates. The effect is larger for larger
#'     blocks. FREM coefficients calculated from the samples are much less
#'     affected.
#'
#'   In both cases, the recommended alternative is the parameter vectors of a
#'   bootstrap or SIR as they are, without `n`.
#'
#'   **Failed bootstrap runs:** Rows of a bootstrap raw_results file with an
#'   OFV of 0 or missing are failed runs and are not used. When more than half
#'   of the rows are dropped this way, a warning gives the count, and when no
#'   row is left, the function stops.
#'
#'   **Missing values:** When `n` is given for a bootstrap raw_results file or a
#'   data frame, the covariance matrix is built from the rows. A row with a
#'   missing or non-finite parameter value is then dropped, with a warning that
#'   names the rows (the PsN model numbers for a raw_results file) and the
#'   columns. Fewer than two complete rows is an error. Without `n`, the rows
#'   are returned as they are. A `.cov` file with a missing or non-finite value
#'   stops with an error that names the parameters.
#'
#' @seealso
#'   `vignette("Part2-walkthrough", package = "PMXForest")` for how this fits the whole workflow.
#'
#' @export
#'
#' @examples
#' covFile <- system.file("extdata", "SimVal/run7.cov", package = "PMXForest")
#' extFile <- system.file("extdata", "SimVal/run7.ext", package = "PMXForest")
#' bootFile <- system.file("extdata", "SimVal/bs7.dir/raw_results_run7bs.csv",
#'   package = "PMXForest"
#' )
#' sirFile <- system.file("extdata", "SimVal/sir7.dir/raw_results_run7.csv",
#'   package = "PMXForest"
#' )
#'
#' # Covariance matrix: n draws from the implied multivariate normal
#' mySamplesCov <- getSamples(covFile, extFile, n = 50)
#'
#' # Non-parametric bootstrap: the resamples themselves
#' mySamplesBS <- getSamples(bootFile, extFile)
#'
#' # "Small bootstrap": build a covariance matrix from the resamples, draw n from it
#' mySamplesSmallBS <- getSamples(bootFile, extFile, n = 50)
#'
#' # SIR
#' mySamplesSir <- getSamples(sirFile, extFile)
#'
#' # A plain numeric data frame of parameter vectors is also a valid input
#' dfParameters <- getSamples(bootFile, extFile)
#' getSamples(dfParameters) # use the rows as-is
#' getSamples(dfParameters, n = 50) # or resample from their covariance
getSamples <- function(input,
                       extFile = NULL,
                       n = NULL,
                       indexvec = NULL,
                       zerosindex = NULL,
                       quiet = FALSE) {
  ## Check the input argument.
  if (!is.character(input) && !is.data.frame(input)) stop("input needs to be a character string or a data frame")
  if (is.character(input)) {
    if (tools::file_ext(input) == "") stop("The input file name needs to have an extension")
    if (tools::file_ext(input) != "cov" &
      tools::file_ext(input) != "csv") {
      stop("The input file name needs to have either a .cov or .csv extension")
    }
    if (!file.exists(input)) stop(paste("Can not find", input))
  }

  ## Check the extFile argument (Updated to allow data.frame)
  if (!is.null(extFile) && !is.data.frame(extFile)) {
    if (tools::file_ext(extFile) != "ext") stop(paste(extFile, "does not have a .ext extension"))
    if (!file.exists(extFile)) stop(paste("Can not find", extFile))
  }

  if (is.character(input) && is.null(extFile)) {
    stop("Need to provide an .ext file when input is a .", tools::file_ext(input), " file.")
  }

  # Load the ext data
  # This section ensures dfExt is available for all subsequent blocks
  if (!is.null(extFile)) {
    if (is.data.frame(extFile)) {
      dfExt <- extFile
    } else {
      dfExt <- getExt(extFile = extFile)
    }
  }

  # A data frame was provided
  # A data frame was provided
  if (is.data.frame(input)) {
    dfParameters <- input

    # Safety check: cov() will fail cryptically if non-numeric columns exist
    if (!all(sapply(dfParameters, is.numeric))) {
      stop("When providing a data.frame, all columns must be numeric parameter estimates.")
    }

    # Subset if indexvec is provided
    if (!is.null(indexvec)) {
      dfParameters <- dfParameters[, indexvec, drop = FALSE]
    }

    # If n is not provided, simply return the input data frame
    if (is.null(n)) {
      return(dfParameters)
    }

    ## OBJ, as in the result of getSamples(), is not a parameter
    dfParameters <- dfParameters[, names(dfParameters) != "OBJ", drop = FALSE]

    # If n is provided, generate n samples using the covariance matrix
    dfParameters <- completeSamples(dfParameters, what = "rows", ids = seq_len(nrow(dfParameters)))
    sigma <- cov(dfParameters)
    mu <- colMeans(dfParameters)

    # Get the parameters which are fixed based on the covariance
    fixedmu <- fixedParameters(sigma)
    tmpnames <- names(dfParameters)

    dfSamples <- drawVectors(mu, sigma, n, fixedmu)
    names(dfSamples) <- tmpnames
    dfSamples <- makeOmegaValid(dfSamples, mu, sigma)
    dfSamples <- cbind(dfSamples, OBJ = 0)

    return(dfSamples)
  }

  ## Sample from the varcov matrix if a .cov was provided
  if (tools::file_ext(input) == "cov") {
    ## Check that n is provided
    if (is.null(n)) stop("n - number of samples - needs to be provided")

    dfExtSub <- subset(dfExt, ITERATION == "-1000000000") # Get the final parameter estimates
    dfcov <- read.table(input, fill = TRUE, header = TRUE, sep = "", skip = 1, stringsAsFactors = FALSE)
    sigma <- data.matrix(dfcov[, 2:ncol(dfcov)])

    # Identify parameter columns in ext (excluding ITERATION and OBJ)
    strNames <- names(dfExtSub[, -(c(1, ncol(dfExtSub)))])
    mu <- as.numeric(dfExtSub[, -(c(1, ncol(dfExtSub)))]) # The mean is the final estimates

    ## Dimensionality Check: Protective Coding
    n_ext <- length(strNames)
    n_cov <- nrow(sigma)

    if (n_ext != n_cov) {
      stop(paste0(
        "Critical Mismatch: The .ext data contains ", n_ext, " parameters, ",
        "but the .cov matrix has ", n_cov, " parameters.\n",
        "NONMEM may have omitted parameters from the .cov file. To fix this, ",
        "provide a modified data.frame to 'extFile' that matches the .cov dimensions."
      ))
    }

    # Get the parameters which are fixed based on the covariance
    fixedmu <- fixedParameters(sigma)
    # Draw n samples from cov matrix
    dfParameters <- drawVectors(mu, sigma, n, fixedmu)
    names(dfParameters) <- strNames
    dfParameters <- makeOmegaValid(dfParameters, mu, sigma)
    dfParameters <- cbind(dfParameters, OBJ = 0) # Add a dummy column with the OBJ to make it look more like a ext file
    dfParameters <- rbind(dfExtSub[, -1], dfParameters) # Add final parameters in the top row.
    return(dfParameters)
  }

  ## Sample from a PsN raw results file if a .csv was provided
  if (tools::file_ext(input) == "csv") { # Submitted a bootstrap file, SSE or a SIR file

    ## Read the csv data
    dfParameters <- read.csv(file = input, header = TRUE, stringsAsFactors = FALSE)
    dfExtSub <- subset(dfExt, ITERATION == "-1000000000")

    ## Figure out the parameter positions in the input file
    if (!is.null(indexvec)) {
      indexvec <- as.numeric(indexvec)
    } else {
      rr_struct <- file.path(dirname(input), "raw_results_structure")

      ## Check that the raw_results structure file exists
      if (!file.exists(rr_struct)) stop(paste(rr_struct, "does not exist and indexvec is not provided"))

      res <- getParamPositions(rr_struct)
      if (!is.null(res)) {
        s1 <- s2 <- s3 <- NULL
        if (length(res$THETA) > 0 && res$THETA[2] > 0) s1 <- seq(res$THETA[1], res$THETA[1] + res$THETA[2] - 1)
        if (length(res$SIGMA) > 0 && res$SIGMA[2] > 0) s2 <- seq(res$SIGMA[1], res$SIGMA[1] + res$SIGMA[2] - 1)
        if (length(res$OMEGA) > 0 && res$OMEGA[2] > 0) s3 <- seq(res$OMEGA[1], res$OMEGA[1] + res$OMEGA[2] - 1)
        indexvec <- c(s1, s2, s3) + 1
      }

      ## Add SIGMA and OMEGA last in dfParameters if they are completely missing
      if (is.null(s2) || is.null(s3)) {
        if (is.null(s2)) {
          dfParameters["SIGMA.1.1."] <- 0
          s2 <- ncol(dfParameters) - 1
        }
        if (is.null(s3)) {
          dfParameters["OMEGA.1.1."] <- 0
          s3 <- ncol(dfParameters) - 1
        }
        indexvec <- c(s1, s2, s3) + 1
      }
    }

    ## If it's a SIR raw_results file, keep the importance-resampled vectors.
    ## PsN names the resample-order column `sample_order` (singular); require it
    ## together with `resamples` so a bootstrap file never enters this branch.
    if ("resamples" %in% names(dfParameters) && "sample_order" %in% names(dfParameters)) {
      nResampled <- sum(dfParameters$resamples == 1, na.rm = TRUE)
      if (!quiet) {
        message(
          "SIR raw_results detected: using the ", nResampled,
          " importance-resampled parameter vectors (resamples == 1)."
        )
        if (!is.null(n)) message("`n` is ignored for SIR raw_results.")
      }
      dfParameters <- subset(dfParameters, resamples == 1)[, indexvec]
      dfParameters <- addMissingColumns(dfParameters, dfExtSub, zerosindex)
      dfParameters <- cbind(dfParameters, OBJ = 0)
      ## Prepend the final estimates so row 1 is the reference, as elsewhere.
      dfParameters <- rbind(dfExtSub[, -1], dfParameters)
      return(dfParameters)
    }

    ## Regular raw_results from a bootstrap. Rows with an OFV of 0 or missing
    ## are failed runs and are not used.
    nFile <- nrow(dfParameters)
    dfParameters <- dfParameters %>% filter(ofv != 0)
    nKept <- nrow(dfParameters)

    if (!is.null(n)) { # Also provided n, i.e. construct a cov matrix
      ## Column labels as written in the file, for the warning of completeSamples()
      labels <- names(dfParameters)
      fileLabels <- names(read.csv(file = input, nrows = 1, check.names = FALSE))
      labels[seq_along(fileLabels)] <- fileLabels
      models <- dfParameters$model

      dfParameters <- completeSamples(dfParameters[, indexvec],
        labels = labels[indexvec], what = "bootstrap samples", idLabel = "models", ids = models,
        note = ofvDropped(nFile, nKept)
      )
      warnOfvDropped(nFile, nKept)

      # Now construct sigma and mu
      sigma <- cov(dfParameters)
      mu <- colMeans(dfParameters)

      # Get the parameters which are fixed based on the covariance
      fixedmu <- fixedParameters(sigma)

      ## The bootstrap samples with the columns, and names, of the .ext file
      dfBootstrap <- addMissingColumns(dfParameters, dfExtSub, zerosindex)

      dfParameters <- drawVectors(mu, sigma, n, fixedmu)
      dfParameters <- addMissingColumns(dfParameters, dfExtSub, zerosindex)
      dfParameters <- makeOmegaValid(dfParameters, colMeans(dfBootstrap), cov(dfBootstrap))
      dfParameters <- cbind(dfParameters, OBJ = 0)

      dfParameters <- rbind(dfExtSub[, -1], dfParameters)

      return(dfParameters)
    } else {
      if (nKept == 0) {
        stop("No bootstrap samples are left. ", ofvDropped(nFile, nKept), " ", checkBootstrapFile, call. = FALSE)
      }
      warnOfvDropped(nFile, nKept)
      dfParameters <- dfParameters[, indexvec]
      dfParameters <- addMissingColumns(dfParameters, dfExtSub, zerosindex)
      dfParameters <- cbind(dfParameters, OBJ = 0)
      return(dfParameters)
    }
  }
}

#' Drop the rows with a missing or non-finite parameter value
#'
#' One such value makes `cov()` return NA for the whole row and column of that
#' parameter, and `mvrnorm_vector()` then stops with "missing value where
#' TRUE/FALSE needed". The rows are dropped with a warning that names them and
#' the columns; fewer than two complete rows is an error.
#'
#' @param dfParameters A data frame with one parameter per column.
#' @param labels The column names to use in the warning.
#' @param what The name of the rows, plural, for the warning.
#' @param idLabel The name of `ids` in the warning.
#' @param ids An identifier per row, such as the PsN model number, or NULL.
#' @param note A sentence on rows dropped before, for the error, or "".
#' @return `dfParameters` without the incomplete rows.
#' @noRd
completeSamples <- function(dfParameters, labels = names(dfParameters), what = "rows",
                            idLabel = what, ids = NULL, note = "") {
  nRows <- nrow(dfParameters)
  bad <- matrix(!vapply(dfParameters, is.finite, logical(nRows)), nrow = nRows)
  incomplete <- rowSums(bad) > 0
  columns <- paste(labels[colSums(bad) > 0], collapse = ", ")

  ## cov() of fewer than two rows is NA, with or without missing values
  nComplete <- sum(!incomplete)
  if (nComplete < 2) {
    stop("A covariance matrix needs at least two ", what, " with a finite value for every parameter. ",
      if (note != "") paste0(note, " "),
      "Complete ", what, ": ", nComplete, " of ", nRows, ".",
      if (columns != "") paste0(" Columns with missing or non-finite values: ", columns, "."),
      call. = FALSE
    )
  }
  if (!any(incomplete)) {
    return(dfParameters)
  }

  dropped <- ""
  if (!is.null(ids)) {
    ids <- ids[incomplete]
    if (length(ids) > 10) ids <- c(ids[1:10], "...")
    ## "row 3" for one, "rows 3, 4" for more
    if (length(ids) == 1) idLabel <- sub("s$", "", idLabel)
    dropped <- paste0(" (", idLabel, " ", paste(ids, collapse = ", "), ")")
  }
  warning("Dropped ", sum(incomplete), " of ", nRows, " ", what, dropped,
    " with missing or non-finite parameter values before building the covariance matrix. ",
    "Columns with such values: ", columns, ".",
    call. = FALSE
  )
  return(dfParameters[!incomplete, , drop = FALSE])
}

#' The sentence on the bootstrap rows dropped for an OFV of 0 or missing
#'
#' @param nFile The number of rows in the raw_results file.
#' @param nKept The number of rows with an OFV.
#' @return The sentence, or "" when no row was dropped.
#' @noRd
ofvDropped <- function(nFile, nKept) {
  if (nKept == nFile) {
    return("")
  }
  return(paste0(
    nFile - nKept, " of ", nFile, " rows in the file were dropped because the OFV is 0 or missing, ",
    "which leaves ", nKept, "."
  ))
}

checkBootstrapFile <- "Check that the file is the raw_results file of a PsN bootstrap."

#' Warn when more than half of the bootstrap rows have an OFV of 0 or missing
#'
#' A few failed runs are dropped without a word, as they always were. More than
#' half suggests failed runs on a large scale, or a file that is not a
#' bootstrap raw_results file, and the samples then rest on a few rows.
#'
#' @inheritParams ofvDropped
#' @noRd
warnOfvDropped <- function(nFile, nKept) {
  if (nFile - nKept > nFile / 2) {
    warning(ofvDropped(nFile, nKept), " ", checkBootstrapFile, call. = FALSE)
  }
}

#' Draw parameter vectors, one per row
#'
#' `mvrnorm_vector()` returns a plain vector for one draw, which
#' `as.data.frame()` would turn into one column.
#'
#' @param mu The mean of the parameters.
#' @param sigma The covariance matrix of the parameters.
#' @param n The number of vectors.
#' @param fixed A logical vector, TRUE for a parameter to keep at its mean.
#' @return A data frame with `n` rows and one column per parameter.
#' @noRd
drawVectors <- function(mu, sigma, n, fixed) {
  draws <- mvrnorm_vector(mu = mu, sigma = sigma, iSampleIndex = n, fixed_mu = fixed)
  return(as.data.frame(matrix(draws, nrow = n)))
}

#' The parameters with zero variance in a covariance matrix
#'
#' `mvrnorm_vector()` keeps these parameters at their mean. A missing or
#' non-finite value in the matrix would make the result NA, so the function
#' stops with the names of the parameters instead.
#'
#' @param sigma A covariance matrix with column names.
#' @return A logical vector, TRUE for a parameter with zero variance.
#' @noRd
fixedParameters <- function(sigma) {
  bad <- colSums(!is.finite(sigma)) > 0
  if (any(bad)) {
    stop("The covariance matrix has missing or non-finite values for ",
      paste(colnames(sigma)[bad], collapse = ", "), ".",
      call. = FALSE
    )
  }
  return(apply(sigma, 2, function(x) all(x == 0)))
}
