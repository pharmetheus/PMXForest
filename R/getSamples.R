#' Parameter vectors for the uncertainty in a Forest plot
#'
#' @description `getSamples()` returns parameter vectors that represent the
#'   uncertainty of the estimates of a NONMEM model. The output is given as the
#'   argument `dfParameters` to [getForestDFSCM()] and [getForestDFemp()], and
#'   to `getForestDFFREM()` in the package PMXFrem. These functions evaluate the
#'   model for each vector, and the spread of the results is the confidence
#'   interval.
#'
#'   The packages PhRame and PMXFrem also call `getSamples()` themselves, for
#'   example for the uncertainty in parameter tables.
#'
#' @param input The path of a `.cov` file, the path of the `raw_results` `.csv`
#'   file of a PsN bootstrap or SIR, or a data frame with one parameter vector
#'   per row and only numeric columns. In a data frame, OMEGA and SIGMA columns
#'   need the names used by NONMEM (`OMEGA.2.1.` or `OMEGA(2,1)`) to be sampled
#'   as covariance matrices.
#' @param extFile The path of the `.ext` file of the same model, or a data frame
#'   read with [getExt()]. Needed for every file input, and not used when
#'   `input` is a data frame.
#' @param n The number of parameter vectors to draw. The vignettes use 200.
#'   Required for a `.cov` file, optional for a bootstrap and a data frame, and
#'   ignored with a message for a SIR. Without `n`, the data frame in `input` is
#'   returned unchanged.
#' @param indexvec Rarely needed. The positions of the parameter columns in the
#'   `raw_results` file, in the order THETA, SIGMA, OMEGA. Needed only when the
#'   `raw_results_structure` file is missing. For a data frame, the columns to
#'   use.
#' @param zerosindex Rarely needed, and only for a bootstrap or SIR. The
#'   positions of the parameters that are fixed to 0 and missing from the
#'   `raw_results` file, counted among the columns of the `.ext` file with
#'   ITERATION as number 1. The default is the covariances that are 0 in the
#'   `.ext` file. The argument replaces the default, so give those covariances
#'   together with any other parameters.
#' @param quiet `TRUE` turns off the messages given for a SIR file. The default
#'   is `FALSE`.
#'
#' @return A data frame with one parameter vector per row. The columns are in
#'   the order of the `.ext` file (THETA, SIGMA, OMEGA), followed by `OBJ`,
#'   which can be ignored.
#'
#'   When `input` is a file, the first row of the result contains the final
#'   estimates of the model. For a bootstrap without `n`, this is the original
#'   model, which PsN writes first in the file.
#'
#'   When `input` is a data frame, no row of final estimates is added to the
#'   result.
#'
#'   Note that [forestPlot()] with the argument `referenceParameters = "final"`
#'   will use the first parameter vector as the reference value. If you really
#'   want the reference to be the final estimates when you have provided a data
#'   frame as `input` to `getSamples()`, you will have to add the final
#'   parameter vector as the first row of the output data frame, as shown in the
#'   last example.
#'
#' @section Choice of input:
#'   With `n`, new vectors are drawn from a covariance matrix, except for a SIR,
#'   where `n` is ignored. Without `n`, the vectors in a bootstrap file, SIR
#'   file or data frame are used as they are.
#'
#'   | Input | Call | Result |
#'   |---|---|---|
#'   | Covariance step | `getSamples(covFile, extFile, n = 200)` | Final estimates, 200 drawn vectors |
#'   | Bootstrap, without `n` | `getSamples(bootFile, extFile)` | Final estimates, bootstrap estimates |
#'   | Bootstrap, with `n` | `getSamples(bootFile, extFile, n = 200)` | Final estimates, 200 drawn vectors |
#'   | SIR | `getSamples(sirFile, extFile)` | Final estimates, resampled vectors |
#'   | Data frame | `getSamples(myVectors, n = 200)` | 200 drawn vectors |
#'
#'   At least 175 successful bootstrap runs are needed for a 90% confidence
#'   interval (Jonsson and Nyberg, 2022), which is the default in the Forest
#'   plot.
#'
#'   For a bootstrap with `n`, the vectors are drawn around the mean of the
#'   bootstrap estimates, while the first row is still the final estimates.
#'
#'   Bootstrap runs without an OFV are left out. Bootstrap runs with an OFV are
#'   kept, even after an unsuccessful minimization.
#'
#' @section Sampling with n:
#'   Sampling means that the output data frame is generated from the input by
#'   drawing `n` new parameter vectors. For a `.cov` file, the vectors are drawn
#'   around the final estimates, with the covariance matrix in that file. For a
#'   bootstrap file or data frame, the mean and covariance matrix of the rows
#'   are calculated first, and the vectors are drawn from these. The rows
#'   themselves are not drawn again. A SIR file is not resampled, and `n` is
#'   ignored.
#'
#'   Call `set.seed()` before `getSamples()` to make the result reproducible on
#'   any computer. Note that the sampling was changed in version 1.5.0 (all
#'   parameters) and in version 1.6.0 (OMEGA and SIGMA only). With the same
#'   seed, you will therefore get other results than in earlier versions.
#'
#'   The resampling depends on the type of parameter and on the input:
#'
#'   * THETAs are drawn from a multivariate normal distribution.
#'   * OMEGA and SIGMA are drawn so that each one is a possible covariance
#'     matrix (no negative variances). A variance without covariances is drawn
#'     from a log-normal distribution.
#'   * A normal distribution is used for an OMEGA or SIGMA with an RSE above
#'     100%, or with a variance estimated as 0 that has a standard error. This
#'     means that negative variances can then be drawn, so a warning is given.
#'   * When `input` is a data frame, OMEGA and SIGMA columns without the names
#'     used by NONMEM are drawn from a normal distribution, like the THETAs,
#'     without a warning.
#'
#'   The sampling of OMEGA and SIGMA introduced in version 1.6.0 is not
#'   applicable when the RSE is above 100%, so the sampling of version 1.5.0 is
#'   used there as a fallback. The limit of 100% is a practical choice. The
#'   newer sampling gets worse gradually as the RSE increases, and there is no
#'   exact value where it stops working.
#'
#'   For details, see "Parameter uncertainty" in
#'   `vignette("Part3-deep-dive-forest-plot-inputs", package = "PMXForest")`.
#'
#' @section Warnings and errors:
#'   * Warning "The covariance matrix is too uncertain for these parameters
#'     ...": The OMEGA or SIGMA named in the warning has an RSE above 100%, and
#'     negative variances can be drawn. The usual reason is a problem in the
#'     covariance step. FREM results calculated from the sampled parameters
#'     should not be used. The remedy is a better covariance step, a bootstrap
#'     or a SIR. THETAs are sampled in the same way above and below the limit,
#'     so Forest plots of FFEM and scm models, which use only the THETAs, are
#'     not affected.
#'   * Warning "The sampled variances are likely to be too high for these
#'     parameters ...": An OMEGA or SIGMA with covariances has an RSE above 50%.
#'     FREM coefficients are much less affected. If the variances matter, use a
#'     bootstrap or SIR without `n`.
#'   * Warning "The estimate of a variance is not positive, although it has a
#'     standard error ...": Negative variances can be drawn for the OMEGA or
#'     SIGMA named in the warning. Check the model output.
#'   * Warning "Dropped k of N bootstrap samples ... with missing or non-finite
#'     parameter values ...": Do nothing when a few runs are dropped. When many
#'     are dropped, find out why the runs lack values. Without `n`, the runs are
#'     kept.
#'   * Warning "k of N rows in the file were dropped because the OFV is 0 or
#'     missing ...": Check that the file is the `raw_results` file of a
#'     bootstrap, and find out why the runs failed.
#'   * Error "Critical Mismatch ...": NONMEM left out parameters from the `.cov`
#'     file. Read the `.ext` file with [getExt()], remove the columns of the
#'     parameters that are not in the `.cov` file, and give the data frame as
#'     `extFile`.
#'   * Error "... raw_results_structure does not exist and indexvec is not
#'     provided": PsN writes this file next to the `raw_results` file. Copy both
#'     files together, or give `indexvec`.
#'
#' @references Jonsson EN, Nyberg J. A quantitative approach to the choice of
#'   number of samples for percentile estimation in bootstrap and visual
#'   predictive check analyses. CPT Pharmacometrics Syst Pharmacol.
#'   2022;11(6):673-686. \doi{10.1002/psp4.12790}
#'
#' @seealso
#'   `vignette("Part2-walkthrough", package = "PMXForest")` for how this fits the whole workflow.
#'
#' @importFrom dplyr filter
#' @export
#'
#' @examples
#' extFile <- system.file("extdata", "SimVal/run7.ext", package = "PMXForest")
#' covFile <- system.file("extdata", "SimVal/run7.cov", package = "PMXForest")
#' bootFile <- system.file("extdata", "SimVal/bs7.dir/raw_results_run7bs.csv",
#'   package = "PMXForest"
#' )
#' smallBootFile <- system.file("extdata", "SimVal/bs7n30.dir/raw_results_run7bs.csv",
#'   package = "PMXForest"
#' )
#' sirFile <- system.file("extdata", "SimVal/sir7.dir/raw_results_run7.csv",
#'   package = "PMXForest"
#' )
#'
#' # Covariance step: draw 200 vectors around the final estimates.
#' # The result has 201 rows, with the final estimates in the first row.
#' set.seed(123)
#' samplesCov <- getSamples(covFile, extFile, n = 200)
#' dim(samplesCov)
#'
#' # Bootstrap with enough runs for percentiles: use the estimates as they are.
#' samplesBoot <- getSamples(bootFile, extFile)
#'
#' # Small bootstrap: draw 200 vectors from the covariance matrix of the
#' # bootstrap estimates.
#' samplesSmallBoot <- getSamples(smallBootFile, extFile, n = 200)
#'
#' # SIR: use the resampled vectors as they are, without n.
#' samplesSir <- getSamples(sirFile, extFile)
#'
#' # Data frame as input: draw 200 vectors, and put the final estimates first in
#' # the result.
#' samplesDf <- getSamples(samplesBoot, n = 200)
#' samplesDf <- rbind(samplesCov[1, ], samplesDf)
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
