test_that("generateCovNames handles core continuous and categorical logic", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT", "SEX", "RACEL", "RACEL", "RACEL"),
    WT = c(70, -99, -99, -99, -99),
    SEX = c(-99, 1, -99, -99, -99),
    RACEL_2 = c(-99, -99, 0, 1, 0),
    RACEL_3 = c(-99, -99, 0, 0, 1)
  )

  # 1. Base Logic and Polychotomous Reference Detection
  res <- generateCovNames(df)
  expect_equal(res, c("WT=70", "SEX=1", "RACEL=1", "RACEL=2", "RACEL=3"))

  # 2. Map Overrides (Units)
  res_units <- generateCovNames(df, unit_map = c(WT = "kg"))
  expect_equal(res_units[1], "WT=70 kg")

  # 3. Map Overrides (Labels)
  res_labels <- generateCovNames(df, label_map = c("SEX=1" = "Male", "RACEL=1" = "White"))
  expect_equal(res_labels[2], "Male")
  expect_equal(res_labels[3], "White")

  # 4. Blank overrides are ignored
  res_blank <- generateCovNames(df, label_map = c("SEX=1" = ""))
  expect_equal(res_blank[2], "SEX=1")
})

test_that("generateCovNames throws appropriate errors", {
  df_bad <- data.frame(WT = c(70, 80))
  expect_error(generateCovNames(df_bad), "must contain a 'COVARIATEGROUPS' column")
})

test_that("generateCovNames handles missing or unknown dummy columns gracefully", {
  df_unknown <- data.frame(
    COVARIATEGROUPS = c("MISSINGCOV"),
    WT = 70
  )
  # Should warn and return UNKNOWN
  expect_warning(res <- generateCovNames(df_unknown), "No matching columns found")
  expect_equal(res, "MISSINGCOV=UNKNOWN")
})

test_that("generateCovNames maps labels relationally to dfres", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT", "WT", "SEX"),
    WT = c(70, 90, -99),
    SEX = c(-99, -99, 1)
  )

  # Mock dfres mimicking getForestDFSCM() output (2 parameters per COVNUM scenario)
  dfres_mock <- data.frame(
    COVNUM = c(1, 1, 2, 2, 3, 3),
    PARAMETER = c("CL", "V", "CL", "V", "CL", "V")
  )

  # 1. Successful relational mapping
  mapped_df <- generateCovNames(
    df,
    dfres = dfres_mock,
    unit_map = c(WT = "kg"),
    label_map = c("SEX=1" = "Male")
  )

  expect_s3_class(mapped_df, "data.frame")
  expect_true("COVNAME" %in% names(mapped_df))
  expect_s3_class(mapped_df$COVNAME, "factor")

  # The levels must be unique and strictly preserve the top-to-bottom order of dfCovs
  expected_levels <- c("WT=70 kg", "WT=90 kg", "Male")
  expect_equal(levels(mapped_df$COVNAME), expected_levels)

  # Ensure the labels mapped correctly to their respective COVNUMs
  expect_equal(as.character(mapped_df$COVNAME[mapped_df$COVNUM == 1]), c("WT=70 kg", "WT=70 kg"))
  expect_equal(as.character(mapped_df$COVNAME[mapped_df$COVNUM == 3]), c("Male", "Male"))
})

test_that("generateCovNames print_template = TRUE prints name_map, unit_map and level_map", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT", "WT", "SEX", "SEX", "RACE", "RACE", "RACE"),
    WT = c(70, 90, -99, -99, -99, -99, -99),
    SEX = c(-99, -99, 1, 2, -99, -99, -99),
    RACE_2 = c(-99, -99, -99, -99, 0, 1, 0),
    RACE_3 = c(-99, -99, -99, -99, 0, 0, 1)
  )
  out <- utils::capture.output(res <- generateCovNames(df, print_template = TRUE))
  expect_null(res)
  expect_equal(out, c(
    "# Copy and paste this mapping template into your script:", "",
    "name_map <- c(", "  WT = \"\",", "  SEX = \"\",", "  RACE = \"\"", ")", "",
    "unit_map <- c(", "  WT = \"\"", ")", "",
    "level_map <- list(",
    "  SEX = c(\"1\" = \"\", \"2\" = \"\"),",
    "  RACE = c(\"1\" = \"\", \"2\" = \"\", \"3\" = \"\")",
    ")", ""
  ))

  # The blank template can be passed back as it is
  name_map <- c(WT = "", SEX = "", RACE = "")
  level_map <- list(SEX = c("1" = "", "2" = ""), RACE = c("1" = "", "2" = "", "3" = ""))
  expect_silent(res <- generateCovNames(df, name_map = name_map, unit_map = c(WT = ""), level_map = level_map))
  expect_equal(res[c(1, 3, 5)], c("WT = 70", "SEX = 1", "RACE = 1"))
})

test_that("generateCovNames applies group_map to GROUPNAME in relational mode", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT", "WT", "SEX"),
    WT = c(70, 90, -99),
    SEX = c(-99, -99, 1)
  )
  dfres_mock <- data.frame(
    COVNUM    = c(1, 1, 2, 2, 3, 3),
    PARAMETER = c("CL", "V", "CL", "V", "CL", "V")
  )

  mapped <- generateCovNames(
    df,
    dfres     = dfres_mock,
    group_map = c(WT = "Body Weight", SEX = "") # "" is ignored -> stays "SEX"
  )

  expect_s3_class(mapped$GROUPNAME, "factor")
  expect_equal(levels(mapped$GROUPNAME), c("Body Weight", "SEX"))
  expect_equal(
    as.character(mapped$GROUPNAME[mapped$COVNUM == 1]),
    c("Body Weight", "Body Weight")
  )
  expect_equal(as.character(mapped$GROUPNAME[mapped$COVNUM == 3]), c("SEX", "SEX"))
})

test_that("generateCovNames strictly enforces COVNUM requirement when dfres is passed", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT"),
    WT = c(70)
  )

  # Missing COVNUM
  dfres_bad <- data.frame(PARAMETER = c("CL", "V"))

  expect_error(
    generateCovNames(df, dfres = dfres_bad),
    "must contain a 'COVNUM' column to securely map"
  )
})

test_that("generateCovNames name_map uses the display name in every row label", {
  df <- data.frame(
    COVARIATEGROUPS = c("WTKGBL", "WTKGBL", "SEXN", "SEXN", "AGE"),
    WTKGBL = c(58.3, 126, -99, -99, -99),
    SEXN = c(-99, -99, 1, 2, -99),
    AGE = c(-99, -99, -99, -99, 65)
  )

  res <- generateCovNames(df,
    name_map = c(WTKGBL = "Weight", SEXN = "Sex"),
    unit_map = c(WTKGBL = "kg", AGE = "years")
  )
  # Continuous rows need no label_map; a covariate missing from name_map keeps
  # its column name, and a row without a unit gets no trailing space
  expect_equal(res, c("Weight = 58.3 kg", "Weight = 126 kg", "Sex = 1", "Sex = 2", "AGE = 65 years"))

  # label_map still takes precedence, and a blank name_map entry is ignored
  res_lab <- generateCovNames(df,
    name_map = c(WTKGBL = "", SEXN = "Sex"),
    label_map = c("SEXN=1" = "Male")
  )
  expect_equal(res_lab, c("WTKGBL = 58.3", "WTKGBL = 126", "Male", "Sex = 2", "AGE = 65"))
})

test_that("generateCovNames label_format controls the name_map labels", {
  df <- data.frame(
    COVARIATEGROUPS = c("WTKGBL", "SEXN"),
    WTKGBL = c(58.3, -99),
    SEXN = c(-99, 1)
  )
  res <- generateCovNames(df,
    name_map = c(WTKGBL = "Weight", SEXN = "Sex"),
    unit_map = c(WTKGBL = "kg"),
    label_format = "{name}: {value} {unit} (P10)"
  )
  expect_equal(res, c("Weight: 58.3 kg (P10)", "Sex: 1 (P10)"))
})

test_that("generateCovNames applies a label_format given without name_map", {
  df <- data.frame(
    COVARIATEGROUPS = c("AGE", "AGE", "SEXN"),
    AGE = c(25, 50, -99),
    SEXN = c(-99, -99, 1)
  )
  # No name_map is needed when the format has no {name}
  expect_equal(
    generateCovNames(df, label_format = "{value} y.o.", level_map = list(SEXN = c("1" = "Male"))),
    c("25 y.o.", "50 y.o.", "Male")
  )
  # {name} is the column name, {unit} the unit_map entry
  expect_equal(
    generateCovNames(df, label_format = "{name}: {value} {unit}", unit_map = c(AGE = "years")),
    c("AGE: 25 years", "AGE: 50 years", "SEXN: 1")
  )
  # Without label_format and name_map, the labels keep the COV=value form
  expect_equal(generateCovNames(df, unit_map = c(AGE = "years")), c("AGE=25 years", "AGE=50 years", "SEXN=1"))
})

test_that("generateCovNames names the groups from name_map unless group_map says otherwise", {
  df <- data.frame(
    COVARIATEGROUPS = c("WTKGBL", "WTKGBL", "SEXN", "AGE"),
    WTKGBL = c(58.3, 126, -99, -99),
    SEXN = c(-99, -99, 1, -99),
    AGE = c(-99, -99, -99, 65)
  )
  dfres_mock <- data.frame(COVNUM = 1:4, PARAMETER = "CL")

  mapped <- generateCovNames(df,
    dfres = dfres_mock,
    name_map = c(WTKGBL = "Weight", SEXN = "Sex"),
    group_map = c(SEXN = "Sex at birth"),
    unit_map = c(WTKGBL = "kg")
  )
  expect_equal(as.character(mapped$GROUPNAME), c("Weight", "Weight", "Sex at birth", "AGE"))
  expect_equal(levels(mapped$COVNAME), c("Weight = 58.3 kg", "Weight = 126 kg", "Sex = 1", "AGE = 65"))
})

test_that("generateCovNames level_map labels levels per covariate", {
  df <- data.frame(
    COVARIATEGROUPS = c("SEXN", "SEXN", "FOODDN", "FOODDN", "RACE", "RACE", "RACE"),
    SEXN = c(1, 2, -99, -99, -99, -99, -99),
    FOODDN = c(-99, -99, 0, 1, -99, -99, -99),
    RACE_2 = c(-99, -99, -99, -99, 0, 1, 0),
    RACE_3 = c(-99, -99, -99, -99, 0, 0, 1)
  )

  res <- generateCovNames(df,
    name_map = c(SEXN = "Sex", FOODDN = "Food status"),
    level_map = list(
      SEXN = c("1" = "Male", "2" = "Female"),
      FOODDN = c("0" = "Fasted", "1" = ""),
      RACE = c("1" = "White", "3" = "Asian")
    )
  )
  # A blank or missing level falls through to name_map, then to the column name
  expect_equal(res, c("Male", "Female", "Fasted", "Food status = 1", "White", "RACE = 2", "Asian"))

  # Without name_map, an unmapped level keeps the old format
  res_old <- generateCovNames(df, level_map = list(SEXN = c("1" = "Male")))
  expect_equal(res_old[1:3], c("Male", "SEXN=2", "FOODDN=0"))

  # label_map takes precedence over level_map
  res_lab <- generateCovNames(df,
    label_map = c("SEXN=1" = "Men"),
    level_map = list(SEXN = c("1" = "Male", "2" = "Female"))
  )
  expect_equal(res_lab[1:2], c("Men", "Female"))
})

test_that("generateCovNames drops rows whose level_map or label_map entry is NA", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT", "WT", "RACEL1N", "RACEL1N", "RACEL2N", "RACEL2N"),
    WT = c(58, 126, -99, -99, -99, -99),
    RACEL1N = c(-99, -99, 0, 1, -99, -99),
    RACEL2N = c(-99, -99, -99, -99, 0, 1)
  )
  dfres_mock <- data.frame(COVNUM = rep(1:6, each = 2), PARAMETER = c("CL", "V"))

  # The character vector keeps one entry per dfCovs row, NA for a dropped one
  res <- generateCovNames(df, level_map = list(RACEL1N = c("0" = NA, "1" = "White")))
  expect_equal(res, c("WT=58", "WT=126", NA, "White", "RACEL2N=0", "RACEL2N=1"))

  mapped <- generateCovNames(df,
    dfres = dfres_mock,
    name_map = c(WT = "Weight", RACEL1N = "Race", RACEL2N = "Race"),
    level_map = list(
      RACEL1N = c("0" = NA, "1" = "White"),
      RACEL2N = c("0" = NA, "1" = "Black")
    ),
    label_map = c("WT=126" = NA)
  )
  expect_equal(unique(mapped$COVNUM), c(1, 4, 6))
  expect_equal(levels(mapped$COVNAME), c("Weight = 58", "White", "Black"))
  expect_equal(levels(mapped$GROUPNAME), c("Weight", "Race"))
  expect_false(anyNA(mapped$COVNAME))

  # A group with every row dropped leaves no empty factor level behind
  gone <- generateCovNames(df,
    dfres = dfres_mock,
    level_map = list(RACEL2N = c("0" = NA, "1" = NA))
  )
  expect_equal(levels(gone$GROUPNAME), c("WT", "RACEL1N"))
})

test_that("generateCovNames rejects a level_map that is not a named list of named vectors", {
  df <- data.frame(COVARIATEGROUPS = "SEXN", SEXN = 1)
  expect_error(generateCovNames(df, level_map = c("SEXN=1" = "Male")), "level_map must be a named list")
  expect_error(generateCovNames(df, level_map = list(c("1" = "Male"))), "level_map must be a named list")
  expect_error(generateCovNames(df, level_map = list(SEXN = c("Male", "Female"))), "level_map must be a named list")
})

test_that("generateCovNames dummy_groups merges 0/1 dummies into one group with one reference row", {
  df <- data.frame(
    COVARIATEGROUPS = c("WT", rep(c("GENO1N", "GENO3N", "GENO4N"), each = 2), "RACEL1N", "RACEL1N"),
    WT = c(70, rep(-99, 8)),
    GENO1N = c(-99, 0, 1, -99, -99, -99, -99, -99, -99),
    GENO3N = c(-99, -99, -99, 0, 1, -99, -99, -99, -99),
    GENO4N = c(-99, -99, -99, -99, -99, 0, 1, -99, -99),
    RACEL1N = c(rep(-99, 7), 0, 1)
  )
  geno <- list("2D6 genotype" = list(
    ref = "2D6 EM",
    levels = c(GENO1N = "2D6 UM", GENO3N = "2D6 IM", GENO4N = "2D6 PM")
  ))

  # Vector mode: the first 0 row carries the reference, the other 0 rows are NA
  res <- generateCovNames(df, dummy_groups = geno)
  expect_equal(res, c("WT=70", "2D6 EM", "2D6 UM", NA, "2D6 IM", NA, "2D6 PM", "RACEL1N=0", "RACEL1N=1"))

  dfres_mock <- data.frame(
    COVNUM = rep(1:9, each = 2), PARAMETER = c("CL", "V"),
    COVEFF = rep(c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE), each = 2)
  )
  mapped <- generateCovNames(df,
    dfres = dfres_mock,
    name_map = c(WT = "Weight", GENO1N = "ignored"),
    group_map = c(GENO3N = "ignored too"),
    dummy_groups = c(geno, list(Race = list(levels = c(RACEL1N = "White"))))
  )
  expect_equal(levels(mapped$GROUPNAME), c("Weight", "2D6 genotype", "Race"))
  expect_equal(levels(mapped$COVNAME), c("Weight = 70", "2D6 EM", "2D6 UM", "2D6 IM", "2D6 PM", "White"))
  # No ref: the reference row is dropped as well
  expect_equal(as.character(mapped$COVNAME[mapped$GROUPNAME == "Race"]), c("White", "White"))
  expect_equal(unique(mapped$COVNUM), c(1, 2, 3, 5, 7, 9))

  # label_map still takes precedence for a single row
  res_lab <- generateCovNames(df, dummy_groups = geno, label_map = c("GENO4N=1" = "Poor"))
  expect_equal(res_lab[7], "Poor")
})

test_that("forestPlot onlySignificant keeps or drops a dummy group as a whole", {
  df <- data.frame(
    COVARIATEGROUPS = c("GENO1N", "GENO1N", "GENO3N", "GENO3N"),
    GENO1N = c(0, 1, -99, -99),
    GENO3N = c(-99, -99, 0, 1)
  )
  # Only GENO1N=1 has an effect, but the merged group is kept whole
  dfres_mock <- data.frame(
    COVNUM = 1:4, PARAMETER = factor("CL"), GROUPNAME = factor(c("GENO1N", "GENO1N", "GENO3N", "GENO3N")),
    COVEFF = c(FALSE, TRUE, FALSE, FALSE), POINT = 1, Q1 = 0.9, Q2 = 1.1,
    POINT_REL_REFFUNC = c(1, 2, 1, 1), Q1_REL_REFFUNC = 0.9, Q2_REL_REFFUNC = 1.1, REFFUNC = 1
  )
  mapped <- generateCovNames(df,
    dfres = dfres_mock,
    dummy_groups = list(G = list(ref = "EM", levels = c(GENO1N = "UM", GENO3N = "IM")))
  )
  plotData <- setupForestPlotData(mapped, onlySignificant = TRUE)
  expect_equal(as.character(unique(plotData$COVNAME)), c("EM", "UM", "IM"))
})

test_that("generateCovNames checks dummy_groups", {
  df <- data.frame(COVARIATEGROUPS = c("GENO1N", "GENO1N"), GENO1N = c(0, 1))
  expect_error(generateCovNames(df, dummy_groups = list(G = c(GENO1N = "UM"))), "dummy_groups must be")
  expect_error(generateCovNames(df, dummy_groups = list(list(levels = c(GENO1N = "UM")))), "dummy_groups must be")
  expect_error(
    generateCovNames(df, dummy_groups = list(G = list(ref = c("a", "b"), levels = c(GENO1N = "UM")))),
    "dummy_groups must be"
  )
  expect_error(
    generateCovNames(df, dummy_groups = list(
      A = list(levels = c(GENO1N = "UM")),
      B = list(levels = c(GENO1N = "UM"))
    )),
    "only one of dummy_groups: GENO1N"
  )
  expect_warning(
    generateCovNames(df, dummy_groups = list(G = list(ref = "EM", levels = c(GENO1N = "UM", GENO9N = "XX")))),
    "not in dfCovs: GENO9N"
  )
})

test_that("generateCovNames reads sep from setupDfCovs() and matches one-hot columns strictly", {
  df <- data.frame(
    COVARIATEGROUPS = c("GENO", "GENO", "GENO1N", "GENO1N"),
    GENO2 = c(0, 1, -99, -99),
    GENO1N = c(-99, -99, 0, 1)
  )
  # With sep = "", GENO1N is not taken for a GENO level
  expect_equal(generateCovNames(df, sep = ""), c("GENO=1", "GENO=2", "GENO1N=0", "GENO1N=1"))

  # Without sep, the one setupDfCovs() recorded is used
  attr(df, "pmxCovSetup") <- list(sep = "")
  expect_equal(generateCovNames(df)[1:2], c("GENO=1", "GENO=2"))
  # An explicit sep wins over the recorded one
  w <- testthat::capture_warnings(generateCovNames(df, sep = "_"))
  expect_match(w, "No matching columns found for covariate group: GENO", all = TRUE)
})

test_that("generateCovNames labels setupDfCovs() output with sep = \"\"", {
  dfData <- read.csv(system.file("extdata", "SimVal/DAT-1-MI-PMX-2.csv", package = "PMXForest"))
  dfCovs <- setupDfCovs(dfData, covariates = c("WT", "GENO"), idVar = "ID", sep = "")
  expect_silent(res <- generateCovNames(dfCovs, name_map = c(WT = "Weight", GENO = "Genotype")))
  expect_false(any(grepl("UNKNOWN", res)))
  expect_true(all(grepl("^(Weight|Genotype) = ", res)))
})

test_that("generateCovNames rejects duplicated map keys", {
  df <- data.frame(COVARIATEGROUPS = c("WT", "SEX"), WT = c(70, -99), SEX = c(-99, 1))
  expect_error(
    generateCovNames(df, name_map = c(WT = "Weight", WT = "Body weight")),
    "name_map has duplicated keys: WT"
  )
  expect_error(
    generateCovNames(df, group_map = c(SEX = "a", WT = "b", SEX = "c")),
    "group_map has duplicated keys: SEX"
  )
  expect_error(generateCovNames(df, unit_map = c(WT = "kg", WT = "lb")), "unit_map has duplicated keys")
  expect_error(generateCovNames(df, label_map = c("SEX=1" = "M", "SEX=1" = "F")), "label_map has duplicated keys")
  expect_error(
    generateCovNames(df, level_map = list(SEX = c("1" = "M"), SEX = c("2" = "F"))),
    "level_map has duplicated keys: SEX"
  )
  expect_error(
    generateCovNames(df, level_map = list(SEX = c("1" = "M", "1" = "F"))),
    "level_map\\$SEX has duplicated levels: 1"
  )
})

test_that("generateCovNames warns about map keys that match nothing", {
  df <- data.frame(COVARIATEGROUPS = c("WT", "SEX"), WT = c(70, -99), SEX = c(-99, 1))
  expect_warning(
    generateCovNames(df,
      name_map = c(WT = "Weight", WTKG = "Weight"),
      unit_map = c(WT = "kg"),
      label_map = c("WT=71" = "x"),
      level_map = list(SEX = c("1" = "Male", "2" = "Female"), AGE = c("1" = "Old"))
    ),
    "name_map: WTKG\n  level_map: AGE\n  label_map: WT=71\n  level_map\\$SEX: 2"
  )
  expect_silent(
    generateCovNames(df, name_map = c(WT = "Weight", WTKG = "Weight"), warn_unused = FALSE)
  )
  # Duplicates are an error even with warn_unused = FALSE
  expect_error(generateCovNames(df, name_map = c(WT = "a", WT = "b"), warn_unused = FALSE), "duplicated")
})

test_that("generateCovNames finds the level of a one-hot group's reference row", {
  dfData <- read.csv(system.file("extdata", "SimVal/DAT-1-MI-PMX-2.csv", package = "PMXForest"))

  # The catRef setupDfCovs() recorded
  dfCovs <- setupDfCovs(dfData, covariates = "GENO", catRef = list(GENO = 2), sep = "", idVar = "ID")
  expect_equal(generateCovNames(dfCovs), c("GENO=1", "GENO=2", "GENO=3", "GENO=4"))

  # Without the attribute, from the row's position: first, in between, last
  pos <- function(ref) {
    d <- setupDfCovs(dfData, covariates = "GENO", catRef = list(GENO = ref), sep = "", idVar = "ID")
    attr(d, "pmxCovSetup") <- NULL
    return(generateCovNames(d, sep = ""))
  }
  for (ref in 1:4) expect_equal(pos(ref), c("GENO=1", "GENO=2", "GENO=3", "GENO=4"))
})

## The bundled data with GENO levels 1, 3, 5 and 7, so that a reference level
## guessed from the position of its row is wrong.
genoOddData <- function() {
  d <- read.csv(system.file("extdata", "SimVal/DAT-1-MI-PMX-2.csv", package = "PMXForest"))
  d$GENO <- c(1, 3, 5, 7)[d$GENO]
  return(d)
}

test_that("generateCovNames labels the reference row for every form of catRef", {
  dfOdd <- genoOddData()
  genoLabels <- function(catRef, model = NULL) {
    dfCovs <- setupDfCovs(dfOdd, covariates = c("WT", "GENO"), catRef = catRef, model = model, idVar = "ID")
    return(generateCovNames(dfCovs)[dfCovs$COVARIATEGROUPS == "GENO"])
  }
  odd <- paste0("GENO=", c(1, 3, 5, 7))
  expect_equal(genoLabels(NULL), odd)
  expect_equal(genoLabels("mode"), odd)
  expect_equal(genoLabels("lowest"), odd)
  expect_equal(genoLabels(5), odd)
  expect_equal(genoLabels(list(default = 5)), odd)
  expect_equal(genoLabels(list(GENO = "mode")), odd)
  modelRef <- list(covRef = list(GENO = list(value = 5, source = "model", confident = TRUE)))
  expect_equal(genoLabels("model", modelRef), odd)

  # The reported case: a bare catRef on the bundled data
  dfCovs <- setupDfCovs(read.csv(system.file("extdata", "SimVal/DAT-1-MI-PMX-2.csv", package = "PMXForest")),
    covariates = c("WT", "GENO"), catRef = "mode", idVar = "ID"
  )
  expect_equal(generateCovNames(dfCovs)[dfCovs$COVARIATEGROUPS == "GENO"], paste0("GENO=", 1:4))
})

test_that("generateCovNames reads catRef from a setup recorded without the dropped levels", {
  # A dfCovs from PMXForest 1.4.1 or earlier records catRef but not the levels
  dfCovs <- setupDfCovs(genoOddData(), covariates = "GENO", catRef = 5, idVar = "ID")
  setup <- attr(dfCovs, "pmxCovSetup")
  setup$oneHotRef <- NULL
  odd <- paste0("GENO=", c(1, 3, 5, 7))
  for (ref in list(5, list(default = 5), list(GENO = 5))) {
    setup$catRef <- ref
    attr(dfCovs, "pmxCovSetup") <- setup
    expect_equal(generateCovNames(dfCovs), odd)
  }
})

test_that("generateCovNames warns about a reference level guessed among levels that are not consecutive", {
  # Levels 1, 6 and 8 in a dfCovs built by hand, without the record of setupDfCovs()
  hand <- data.frame(COVARIATEGROUPS = rep("COV", 3), COV_6 = c(0, 1, 0), COV_8 = c(0, 0, 1))
  expect_warning(
    res <- generateCovNames(hand, name_map = c(COV = "COV")),
    "reference level of COV is guessed as 5 .* 5, 6, 8 .*setupDfCovs\\(\\).*level_map"
  )
  expect_equal(res, c("COV = 5", "COV = 6", "COV = 8"))
  # Labelling the guessed level, as the warning suggests, silences it
  expect_warning(
    res <- generateCovNames(hand, level_map = list(COV = c("5" = "COV = 1"))),
    regexp = NA
  )
  expect_equal(res, c("COV = 1", "COV=6", "COV=8"))
  expect_warning(generateCovNames(hand, label_map = c("COV=5" = "COV = 1")), regexp = NA)

  # Consecutive levels, with the reference first or in between: no warning
  first <- data.frame(COVARIATEGROUPS = rep("COV", 3), COV_2 = c(0, 1, 0), COV_3 = c(0, 0, 1))
  expect_warning(expect_equal(generateCovNames(first), c("COV=1", "COV=2", "COV=3")), regexp = NA)
  between <- data.frame(COVARIATEGROUPS = rep("COV", 3), COV_1 = c(1, 0, 0), COV_3 = c(0, 0, 1))
  expect_warning(expect_equal(generateCovNames(between), c("COV=1", "COV=2", "COV=3")), regexp = NA)

  # The level recorded by setupDfCovs() is not a guess
  d <- data.frame(ID = 1:60, COV = rep(c(1, 6, 8), c(30, 18, 12)))
  dfCovs <- setupDfCovs(d, covariates = "COV", idVar = "ID")
  expect_warning(expect_equal(generateCovNames(dfCovs), c("COV=1", "COV=6", "COV=8")), regexp = NA)
})
