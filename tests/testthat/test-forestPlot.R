# --- Shared Setup for all Forest Plot Tests ---
# This "Super Mock" contains all naming permutations to prevent selection errors.
df_mock <- data.frame(
  PARAMETER = c("CL", "V"),
  GROUPNAME = c("Sex", "Weight"),
  COVNAME = c("Male", "70kg"),
  COVNUM = 1:2,
  COVEFF = TRUE,
  REFROW = "NO",
  REFFUNC = 10,
  REFFINAL = 11,
  # Base columns (plotRelative=FALSE, noVar=FALSE)
  POINT = 12, Q1 = 11, Q2 = 13,
  # NoVar columns (plotRelative=FALSE, noVar=TRUE)
  POINT_NOVAR = 12, Q1_NOVAR = 11, Q2_NOVAR = 13,
  # Relative Func columns (plotRelative=TRUE, noVar=FALSE, reference="func")
  POINT_REL_REFFUNC = 1.2, Q1_REL_REFFUNC = 1.1, Q2_REL_REFFUNC = 1.3,
  # Relative Func NoVar columns (plotRelative=TRUE, noVar=TRUE, reference="func")
  POINT_NOVAR_REL_REFFUNC = 1.2, Q1_NOVAR_REL_REFFUNC = 1.1, Q2_NOVAR_REL_REFFUNC = 1.3,
  # Relative Final columns (plotRelative=TRUE, noVar=FALSE, reference="final")
  POINT_REL_REFFINAL = 1.2, Q1_REL_REFFINAL = 1.1, Q2_REL_REFFINAL = 1.3,
  stringsAsFactors = FALSE
)


# # ==============================================================================
# # BLOCK 1: Core Assembly Logic
# # ==============================================================================
test_that("ForestPlot assembly handles stacked and table-less layouts", {
  # 1. Stacked plots without table (Lines 613-614)
  # Uses REFFUNC, POINT, Q1, Q2
  fp_stacked <- forestPlot(df_mock,
    plotRelative = FALSE,
    noVar = TRUE,
    referenceParameters = "func",
    stackedPlots = TRUE,
    table = FALSE,
    return = "plotList"
  )

  expect_length(fp_stacked, 2)
  expect_s3_class(fp_stacked[[1]], "ggplot")

  # 2. Reference Info auto-text (Lines 632-645)
  # Case: REFROW="NO" and reference="final"
  fp_ref <- forestPlot(df_mock,
    plotRelative = FALSE,
    noVar = TRUE,
    referenceParameters = "final",
    referenceInfo = "auto"
  )
  expect_s3_class(fp_ref, "gg")

  # 3. Common X-axis label (Line 626)
  fp_common <- forestPlot(df_mock,
    plotRelative = FALSE,
    noVar = TRUE,
    commonXlab = TRUE
  )
  expect_s3_class(fp_common, "gg")
})

# ==============================================================================
# BLOCK 2: SCM Applications (Robust Structural Testing)
# ==============================================================================

# Helper to snapshot the data blueprint of each panel in a forestPlot
snapshot_forest_panels <- function(fp) {
  plots <- fp$plots
  for (i in seq_along(plots)) {
    # 1. Extract raw calculated data
    raw_data <- ggplot2::ggplot_build(plots[[i]])$data

    # 2. Standardize aesthetics
    std_data <- standardize_plot_data(raw_data)

    # 3. Stabilize numbers/text
    final_data <- stabilize(std_data[[1]])

    # 4. Filter for version-independent columns
    core_cols <- intersect(
      names(final_data),
      c("x", "y", "xmin", "xmax", "label", "colour", "PANEL")
    )

    expect_snapshot_value(final_data[, core_cols], style = "serialize")
  }
}

test_that("Forest plots for SCM works properly", {
  # --- Setup Data ---
  dfCovs <- createInputForestData(
    list(
      "NCIL" = c(0, 1), "FORM" = c(0, 1), "FOOD" = c(0, 1),
      "GENO" = list("GENO1" = c(1, 0, 0, 0), "GENO3" = c(0, 0, 1, 0), "GENO4" = c(0, 0, 0, 1)),
      "RACEL" = c(1, 2, 3), "WT" = c(65, 115), "AGE" = c(27, 62), "CRCL" = c(83, 150), "SEX" = c(1, 2)
    ),
    iMiss = -99
  )

  # Robust check: Just ensure it is a data frame with rows
  expect_s3_class(dfCovs, "data.frame")
  expect_gt(nrow(dfCovs), 0)

  paramFunction <- function(thetas, df, ...) {
    # ... (Keep existing paramFunction logic) ...
    CLFOOD <- 1
    if (any(names(df) == "FOOD") && df$FOOD != -99 && df$FOOD == 0) CLFOOD <- (1 + thetas[11])
    CLCOV <- CLFOOD
    FRELGENO4 <- 1
    if (any(names(df) == "GENO4") && df$GENO4 != -99 && df$GENO4 == 1) FRELGENO4 <- (1 + thetas[13])
    FRELFORM <- 1
    if (any(names(df) == "FORM") && df$FORM != -99 && df$FORM == 0) FRELFORM <- (1 + thetas[12])
    FRELSEX <- 1
    if (any(names(df) == "SEX") && df$SEX != -99 && df$SEX == 2) FRELSEX <- (1 + thetas[14])
    FRELCOV <- FRELSEX * FRELFORM * FRELGENO4
    TVFREL <- thetas[1]
    TVFREL <- FRELCOV * TVFREL
    if (any(names(df) == "WT") && df$WT != -99) {
      TVCL <- thetas[4] * (df$WT / 75)**thetas[2]
    } else {
      TVCL <- thetas[4]
    }
    if (any(names(df) == "GENO1") && df$GENO1 != -99 && df$GENO1 == 1) TVCL <- TVCL * (1 + thetas[8])
    if (any(names(df) == "GENO3") && df$GENO3 != -99 && df$GENO3 == 1) TVCL <- TVCL * (1 + thetas[9])
    if (any(names(df) == "GENO4") && df$GENO4 != -99 && df$GENO4 == 1) TVCL <- TVCL * (1 + thetas[10])
    TVCL <- CLCOV * TVCL
    if (any(names(df) == "WT") && df$WT != -99) {
      TVV <- thetas[5] * (df$WT / 75)**thetas[3]
    } else {
      TVV <- thetas[5]
    }
    TVMAT <- thetas[6]
    TVD1 <- thetas[7]
    FREL <- TVFREL
    CL <- TVCL
    V <- TVV
    MAT <- TVMAT
    D1 <- MAT * (1 - TVD1)
    KA <- 1 / (MAT - D1)
    AUC <- 80 / (CL / FREL)
    return(list(CL, FREL, AUC))
  }

  set.seed(123)
  runno <- 7
  extFile <- system.file("extdata", paste0("SimVal/run", runno, ".ext"), package = "PMXForest")
  covFile <- system.file("extdata", paste0("SimVal/run", runno, ".cov"), package = "PMXForest")
  dfSamplesCOV <- getSamples(covFile, extFile = extFile, n = 25)

  dfresSCM <- getForestDFSCM(
    dfCovs = dfCovs, functionList = list(paramFunction),
    functionListName = c("CL", "Frel", "AUC"), noBaseThetas = 14,
    dfParameters = dfSamplesCOV, dfRefRow = NULL, cstrPackage = "dplyr"
  )

  # --- Structural Testing ---
  expect_s3_class(dfresSCM, "data.frame")
  expect_true(all(c("CL", "Frel", "AUC") %in% unique(as.character(dfresSCM$PARAMETER))))

  # --- Blueprint Snapshotting (Replaces vdiffr) ---
  fp_default <- forestPlot(dfresSCM)
  snapshot_forest_panels(fp_default)

  # Significance Overrides (Hits red lines in setupForestPlotData)
  lsTrue <- list(c("CL", "FOOD"), c("Frel", "FORM"))
  fp_sig <- forestPlot(dfresSCM, onlySignificantErrorBars = TRUE, setSignEff = lsTrue)
  snapshot_forest_panels(fp_sig)

  # Custom Labels (Hits red lines in setupForestPlotData)
  unique_groups <- unique(dfresSCM$GROUPNAME)
  custom_labels <- paste0("Group_", seq_along(unique_groups))

  fp_custom <- forestPlot(dfresSCM,
    parameterLabelsPrefix = "Metric: ",
    groupNameLabels = custom_labels
  )
  snapshot_forest_panels(fp_custom)
})

# ==============================================================================
# BLOCK 3: EMP Applications (Robust Structural Testing)
# ==============================================================================
test_that("Forest plots for EMP works properly", {
  lsExpr <- rev(
    list(
      "SEX" = expression(SEX == 2), "SEX" = expression(SEX == 1),
      "CRCL" = expression(CRCL >= 146), "CRCL" = expression(CRCL < 94),
      "AGE" = expression(AGE >= 57), "AGE" = expression(AGE < 35),
      "WT" = expression(WT > 104), "WT" = expression(WT < 70),
      "RACE" = expression(RACEL == 3), "RACE" = expression(RACEL == 2), "RACE" = expression(RACEL == 1),
      "GENO" = expression(GENO == 4), "GENO" = expression(GENO == 3),
      "GENO" = expression(GENO == 2), "GENO" = expression(GENO == 1),
      "FOOD" = expression(FOOD == 1), "FOOD" = expression(FOOD == 0),
      "FORM" = expression(FORM == 1), "FORM" = expression(FORM == 0),
      "NCI" = expression(NCIL == 1), "NCI" = expression(NCIL == 0)
    )
  )

  paramFunction <- function(thetas, df, ...) {
    # ... (Keep existing paramFunction logic same as Block 2) ...
    CLFOOD <- 1
    if (any(names(df) == "FOOD") && df$FOOD != -99 && df$FOOD == 0) CLFOOD <- (1 + thetas[11])
    CLCOV <- CLFOOD
    FRELGENO4 <- 1
    if (any(names(df) == "GENO4") && df$GENO4 != -99 && df$GENO4 == 1) FRELGENO4 <- (1 + thetas[13])
    FRELFORM <- 1
    if (any(names(df) == "FORM") && df$FORM != -99 && df$FORM == 0) FRELFORM <- (1 + thetas[12])
    FRELSEX <- 1
    if (any(names(df) == "SEX") && df$SEX != -99 && df$SEX == 2) FRELSEX <- (1 + thetas[14])
    FRELCOV <- FRELSEX * FRELFORM * FRELGENO4
    TVFREL <- thetas[1]
    TVFREL <- FRELCOV * TVFREL
    if (any(names(df) == "WT") && df$WT != -99) {
      TVCL <- thetas[4] * (df$WT / 75)**thetas[2]
    } else {
      TVCL <- thetas[4]
    }
    if (any(names(df) == "GENO1") && df$GENO1 != -99 && df$GENO1 == 1) TVCL <- TVCL * (1 + thetas[8])
    if (any(names(df) == "GENO3") && df$GENO3 != -99 && df$GENO3 == 1) TVCL <- TVCL * (1 + thetas[9])
    if (any(names(df) == "GENO4") && df$GENO4 != -99 && df$GENO4 == 1) TVCL <- TVCL * (1 + thetas[10])
    TVCL <- CLCOV * TVCL
    if (any(names(df) == "WT") && df$WT != -99) {
      TVV <- thetas[5] * (df$WT / 75)**thetas[3]
    } else {
      TVV <- thetas[5]
    }
    TVMAT <- thetas[6]
    TVD1 <- thetas[7]
    FREL <- TVFREL
    CL <- TVCL
    V <- TVV
    MAT <- TVMAT
    D1 <- MAT * (1 - TVD1)
    KA <- 1 / (MAT - D1)
    AUC <- 80 / (CL / FREL)
    return(list(CL, FREL, AUC))
  }

  set.seed(123)
  runno <- 7
  extFile <- system.file("extdata", paste0("SimVal/run", runno, ".ext"), package = "PMXForest")
  covFile <- system.file("extdata", paste0("SimVal/run", runno, ".cov"), package = "PMXForest")
  dfSamplesCOV <- getSamples(covFile, extFile = extFile, n = 25)

  dataFile <- system.file("extdata", "SimVal/DAT-1-MI-PMX-2.csv", package = "PMXForest")
  dfData <- read.csv(dataFile, stringsAsFactors = FALSE) %>%
    dplyr::distinct(ID, .keep_all = TRUE) %>%
    dplyr::slice(1:20, 500:600)

  dfresEMP <- getForestDFemp(
    dfData = dfData, covExpressionsList = lsExpr, cdfCovsNames = NULL,
    functionList = list(paramFunction), functionListName = c("CL", "Frel", "AUC"),
    metricFunction = median, noBaseThetas = 14, dfParameters = dfSamplesCOV,
    dfRefRow = NULL, ncores = 1, cstrPackages = "dplyr"
  )

  # --- Structural Validation ---
  expect_s3_class(dfresEMP, "data.frame")
  expect_gt(nrow(dfresEMP), 0)

  # --- Blueprint Snapshotting (Replacing 12 vdiffr calls) ---
  fp_emp <- forestPlot(dfresEMP)
  snapshot_forest_panels(fp_emp)

  # Test different return modes to hit final assembly lines
  res_data <- forestPlot(dfresEMP, return = "data")
  expect_true("STATISTIC" %in% names(res_data))

  res_list <- forestPlot(dfresEMP, return = "plotList")
  expect_type(res_list, "list")

  # Test table=FALSE branch
  fp_no_tab <- forestPlot(dfresEMP, table = FALSE)
  expect_s3_class(fp_no_tab, "gg")
})

# ==============================================================================
# BLOCK 4: Final Coverage Gaps (Reference Strings & Overrides)
# ==============================================================================
test_that("Final coverage gaps for Reference Info and COVEFF overrides", {
  # 1. Test all 4 Reference Info "auto" strings (Lines 632-645)
  # Toggle REFROW and referenceParameters to exercise all footer variations.

  # Case A: REFROW=NO, referenceParameters=final (Requires noVar=FALSE)
  df_no <- df_mock
  df_no$REFROW <- "NO"
  fp1 <- forestPlot(df_no, noVar = FALSE, referenceParameters = "final", referenceInfo = "auto")
  expect_s3_class(fp1, "gg")

  # Case B: REFROW=NO, referenceParameters=func (Default noVar=TRUE)
  fp2 <- forestPlot(df_no, referenceParameters = "func", referenceInfo = "auto")
  expect_s3_class(fp2, "gg")

  # Case C: REFROW=YES, referenceParameters=final
  df_yes <- df_mock
  df_yes$REFROW <- "YES"
  fp3 <- forestPlot(df_yes, noVar = FALSE, referenceParameters = "final", referenceInfo = "auto")
  expect_s3_class(fp3, "gg")

  # Case D: REFROW=YES, referenceParameters=func
  fp4 <- forestPlot(df_yes, referenceParameters = "func", referenceInfo = "auto")
  expect_s3_class(fp4, "gg")

  # 5. The auto caption is wrapped so the device cannot clip it
  #    Unwrapped, the longest of these is 153 characters and needs ~12.3 in at
  #    the default text size - wider than R's 7 in default device, so it was
  #    cut off at both ends in every vignette figure.
  for (rr in c("NO", "YES")) {
    for (rp in c("final", "func")) {
      txt <- PMXForest:::refInfoText(rr, rp)
      expect_true(all(nchar(strsplit(txt, "\n", fixed = TRUE)[[1]]) <= 80))
    }
  }
  # wrapping must not change a single word
  expect_equal(
    gsub("\n", " ", PMXForest:::refInfoText("NO", "func"), fixed = TRUE),
    paste0(
      "The reference line is based on the average parameter estimates over the ",
      "posterior parameter distribution and the reference covariate values in the model."
    )
  )
  expect_equal(
    gsub("\n", " ", PMXForest:::refInfoText("YES", "final"), fixed = TRUE),
    "The reference line is based on the final parameter estimates and selected covariate values."
  )
  # a caller's own referenceInfo is passed through untouched, line breaks and all
  expect_s3_class(forestPlot(df_mock, referenceInfo = "Line one\nline two"), "gg")

  # 2. Test manual setSignEff override (Hits setCOVEFF internal logic)
  # We use plotRelative=TRUE to match the Super Mock columns
  lsOverride <- list(c("V", "Weight"))
  plotData_override <- setupForestPlotData(df_mock,
    plotRelative = TRUE,
    noVar = FALSE,
    setSignEff = lsOverride
  )
  expect_true(plotData_override[plotData_override$PARAMETER == "V" &
    plotData_override$GROUPNAME == "Weight", ]$COVEFF)

  # 3. Test row-length parameter labels (Hits Lines 77-78)
  # Providing labels matching row count instead of unique parameter count.
  long_labels <- rep("CustomParam", nrow(df_mock))
  plotData_long <- setupForestPlotData(df_mock, parameterLabels = long_labels)
  expect_equal(as.character(plotData_long$PARAMETERLABEL[1]), "CustomParam")

  # 4. Final Return Logic (Lines 651-654)
  expect_s3_class(forestPlot(df_mock, return = "data"), "data.frame")
  expect_type(forestPlot(df_mock, return = "plotList"), "list")
})

# ==============================================================================
# BLOCK 5: Display-mode branches (layout / strip / reference-info)
# ==============================================================================
test_that("forestPlot covers the remaining layout and reference-info branches", {
  # plotData supplied directly -> "ignore dfres" message branch
  pd <- forestPlot(df_mock, return = "data")
  expect_message(
    forestPlot(df_mock, plotData = pd),
    "ignore dfres"
  )

  # table = FALSE with the (default) right strip kept
  expect_s3_class(forestPlot(df_mock, table = FALSE), "gg")

  # right strip switched off, with the table
  expect_s3_class(forestPlot(df_mock, rightStrip = FALSE), "gg")

  # keep the right strip on every table panel (multi-parameter)
  expect_s3_class(
    forestPlot(df_mock,
      parameters = c("CL", "V"),
      keepRightStrip = TRUE, rightStrip = TRUE
    ),
    "gg"
  )

  # stacked layout *with* the table (the /2, ncol = 2 ggarrange branch)
  fp_stacked_tab <- forestPlot(df_mock,
    parameters = c("CL", "V"),
    stackedPlots = TRUE
  )
  expect_s3_class(fp_stacked_tab, "gg")

  # referenceInfo = NULL (no annotation) and a custom reference string
  expect_s3_class(forestPlot(df_mock, referenceInfo = NULL), "gg")
  expect_s3_class(forestPlot(df_mock, referenceInfo = "Reference: adult male"), "gg")
})

# ==============================================================================
# BLOCK 6: statistics-table number format (sigdigits / decimals)
# ==============================================================================
test_that("forestPlot statistics table uses decimals on the relative scale by default", {
  # df_mock$POINT_NOVAR_REL_REFFUNC = 1.2 -> at 2 decimals this stays "1.20"
  d_default <- forestPlot(df_mock, return = "data") # relative + noVar (defaults)
  expect_match(d_default$STATISTIC[1], "^1\\.20 \\[")

  # explicit decimals
  d_dec3 <- forestPlot(df_mock, decimals = 3, return = "data")
  expect_match(d_dec3$STATISTIC[1], "^1\\.200 \\[")

  # explicit sigdigits still works
  d_sig <- forestPlot(df_mock, sigdigits = 2, return = "data")
  expect_match(d_sig$STATISTIC[1], "^1\\.2 \\[")

  # absolute scale keeps significant digits
  d_abs <- forestPlot(df_mock, plotRelative = FALSE, noVar = TRUE, return = "data")
  expect_match(d_abs$STATISTIC[1], "^12 \\[") # POINT = 12 -> 2 sig figs
})

test_that("forestPlot gives the reference line and CI their width under the installed ggplot2's name", {
  # ggplot2 3.4.0 renamed the line width from `size` to `linewidth`. The old
  # name still draws on a newer ggplot2 but is deprecated (a lifecycle warning,
  # too unreliable to assert on), and the new one is ignored by an older
  # ggplot2. So assert on the parameter name each layer is given.
  widthName <- if (utils::packageVersion("ggplot2") >= "3.4.0") "linewidth" else "size"
  otherName <- setdiff(c("linewidth", "size"), widthName)

  plots <- forestPlot(df_mock, ref_line_size = 1.7, ci_line_size = 0.9, return = "plotList")
  built <- lapply(plots, ggplot2::ggplot_build)

  layersOf <- function(geomClass) {
    unlist(lapply(seq_along(plots), function(i) {
      isGeom <- vapply(plots[[i]]$layers, function(l) inherits(l$geom, geomClass), logical(1))
      Map(
        function(l, d) list(params = names(l$aes_params), width = unique(d[[widthName]])),
        plots[[i]]$layers[isGeom], built[[i]]$data[isGeom]
      )
    }), recursive = FALSE)
  }

  for (spec in list(list(geom = "GeomVline", width = 1.7), list(geom = "GeomErrorbarh", width = 0.9))) {
    layers <- layersOf(spec$geom)
    expect_gt(length(layers), 0)
    for (l in layers) {
      expect_true(widthName %in% l$params, label = paste(spec$geom, "is given", widthName))
      expect_false(otherName %in% l$params, label = paste(spec$geom, "is given", otherName))
      expect_equal(l$width, spec$width)
    }
  }
})

test_that("forestPlot() passes setupForestPlotData() its arguments by their full names", {
  ## A name that is only a prefix of a formal still works through partial
  ## matching, until a second formal with the same prefix is added.
  calls <- list()
  find <- function(e) {
    if (is.call(e)) {
      if (identical(e[[1]], as.name("setupForestPlotData"))) calls[[length(calls) + 1]] <<- e
      for (a in as.list(e)[-1]) if (!missing(a)) find(a)
    }
  }
  find(body(forestPlot))
  expect_gt(length(calls), 0)
  for (cl in calls) {
    nms <- setdiff(names(as.list(cl))[-1], "")
    expect_equal(setdiff(nms, names(formals(setupForestPlotData))), character(0))
  }
})

# ==============================================================================
# BLOCK 7: order of the rows within each covariate group
# ==============================================================================

## A dfres of one parameter and two covariate groups, the rows of each group in
## the order of dfCovs: weight 50, 70 and 90 kg, then male and female. Each row
## has its own point estimate, so a drawn point or table entry tells which row
## it is.
dfRowOrder <- function() {
  d <- df_mock[rep(1, 5), ]
  d$PARAMETER <- "CL"
  d$GROUPNAME <- c("Weight", "Weight", "Weight", "Sex", "Sex")
  labs <- c("50 kg", "70 kg", "90 kg", "Male", "Female")
  d$COVNAME <- factor(labs, levels = labs)
  d$COVNUM <- 1:5
  d$POINT_NOVAR_REL_REFFUNC <- c(0.8, 1.0, 1.2, 1.4, 1.6)
  d$Q1_NOVAR_REL_REFFUNC <- d$POINT_NOVAR_REL_REFFUNC - 0.05
  d$Q2_NOVAR_REL_REFFUNC <- d$POINT_NOVAR_REL_REFFUNC + 0.05
  rownames(d) <- NULL
  d
}

## The point estimates of each covariate group from the top of the panel
## down, read from the error-bar plot and from the statistics table.
drawnTopDown <- function(plots) {
  fromLayer <- function(p, geom, value) {
    b <- ggplot2::ggplot_build(p)
    isGeom <- vapply(p$layers, function(l) inherits(l$geom, geom), logical(1))
    d <- b$data[[which(isGeom)]]
    groups <- as.character(b$layout$layout$GROUPNAMELABEL[match(d$PANEL, b$layout$layout$PANEL)])
    lapply(split(d, factor(groups, levels = unique(groups))), function(g) {
      value(g)[order(-g$y)]
    })
  }
  list(
    plot = fromLayer(plots[[1]], "GeomPoint", function(g) g$x),
    table = fromLayer(plots[[2]], "GeomText", function(g) as.numeric(sub(" .*", "", g$label)))
  )
}

test_that("forestPlot draws the first row of each covariate group at the bottom by default", {
  drawn <- drawnTopDown(forestPlot(dfRowOrder(), return = "plotList"))
  for (part in c("plot", "table")) {
    expect_equal(drawn[[part]]$Weight, c(1.2, 1.0, 0.8), label = part)
    expect_equal(drawn[[part]]$Sex, c(1.6, 1.4), label = part)
  }
  expect_equal(
    drawnTopDown(forestPlot(dfRowOrder(), rowOrder = "bottomUp", return = "plotList")),
    drawn
  )
})

test_that("forestPlot rowOrder = 'topDown' draws the first row of each group on top", {
  default <- drawnTopDown(forestPlot(dfRowOrder(), return = "plotList"))
  drawn <- drawnTopDown(forestPlot(dfRowOrder(), rowOrder = "topDown", return = "plotList"))
  for (part in c("plot", "table")) {
    expect_equal(drawn[[part]]$Weight, c(0.8, 1.0, 1.2), label = part)
    expect_equal(drawn[[part]]$Sex, c(1.4, 1.6), label = part)
    ## the groups keep their order
    expect_equal(names(drawn[[part]]), names(default[[part]]), label = part)
  }
})

test_that("rowOrder works with plotData and with labels from generateCovNames()", {
  ## the order is a matter of drawing: the data are the same either way, so
  ## plotData from return = "data" is reversed once, not twice
  pd <- forestPlot(dfRowOrder(), return = "data")
  expect_identical(forestPlot(dfRowOrder(), rowOrder = "topDown", return = "data"), pd)
  drawn <- drawnTopDown(forestPlot(plotData = pd, rowOrder = "topDown", return = "plotList"))
  expect_equal(drawn$plot$Weight, c(0.8, 1.0, 1.2))
  expect_equal(drawn$table$Sex, c(1.4, 1.6))

  covs <- data.frame(
    COVARIATEGROUPS = c("WT", "WT", "WT", "SEX", "SEX"),
    WT = c(50, 70, 90, -99, -99),
    SEX = c(-99, -99, -99, 1, 2)
  )
  ## generateCovNames() also names the groups after the covariates
  named <- generateCovNames(covs, dfres = dfRowOrder())
  expect_equal(levels(named$COVNAME), c("WT=50", "WT=70", "WT=90", "SEX=1", "SEX=2"))
  drawn <- drawnTopDown(forestPlot(named, rowOrder = "topDown", return = "plotList"))
  expect_equal(drawn$plot$WT, c(0.8, 1.0, 1.2))
  expect_equal(drawn$table$SEX, c(1.4, 1.6))
})

test_that("forestPlot refuses an unknown rowOrder", {
  expect_error(forestPlot(dfRowOrder(), rowOrder = "sideways"), "should be one of")
})

# ==============================================================================
# BLOCK 8: plotData without dfres
# ==============================================================================

## Every text drawn in a finished Forest plot, the caption below it included.
drawnTexts <- function(p) {
  out <- character(0)
  walk <- function(g, depth = 0) {
    if (depth > 30) {
      return(invisible())
    }
    if (inherits(g, "text") || inherits(g, "titleGrob")) out <<- c(out, paste(g$label, collapse = " "))
    for (x in g$grobs) walk(x, depth + 1)
    for (x in g$children) walk(x, depth + 1)
  }
  for (l in p$layers) walk(l$geom_params$grob)
  out
}

test_that("setupForestPlotData keeps the REFROW column of dfres", {
  expect_equal(unique(setupForestPlotData(df_mock)$REFROW), "NO")
})

test_that("forestPlot draws from plotData alone, without dfres", {
  pd <- forestPlot(dfRowOrder(), return = "data")
  expect_equal(
    drawnTopDown(forestPlot(plotData = pd, return = "plotList")),
    drawnTopDown(forestPlot(dfRowOrder(), return = "plotList"))
  )
  ## no message that dfres is ignored when there is no dfres
  expect_silent(forestPlot(plotData = pd, return = "plotList"))
  ## the parameters come from plotData: two error-bar plots and two tables
  expect_length(forestPlot(plotData = forestPlot(df_mock, return = "data"), return = "plotList"), 4)
  ## the caption is the one dfres would give
  for (refrow in c("NO", "YES")) {
    d <- dfRowOrder()
    d$REFROW <- refrow
    pd <- forestPlot(d, return = "data")
    expect_true(refInfoText(refrow, "func") %in% drawnTexts(forestPlot(plotData = pd)), label = refrow)
  }
})

test_that("plotData without REFROW and without dfres gives a plot without the automatic caption", {
  pd <- forestPlot(dfRowOrder(), return = "data")
  pd$REFROW <- NULL
  expect_no_warning(expect_message(p <- forestPlot(plotData = pd), "REFROW"))
  expect_false(any(grepl("^The reference line", drawnTexts(p))))
  ## a caption of the caller's own is drawn as before
  expect_true("Adult male" %in% drawnTexts(forestPlot(plotData = pd, referenceInfo = "Adult male")))
})

test_that("forestPlot without dfres and without plotData stops with a clear message", {
  expect_error(forestPlot(), "needs dfres or plotData")
})
