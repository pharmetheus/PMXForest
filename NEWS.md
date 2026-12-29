# PMXForest 1.6.0 (development version)

## Changes to existing behaviour

* **OMEGA and SIGMA samples drawn by `getSamples()` with a given seed change
  once.** The samples are now valid covariance matrices, unless the uncertainty
  is very large. Until now, a sampled variance could be negative, and in small
  studies the RSEs of FREM covariate coefficients could be several times too
  large. Samples from a `.cov` file are always affected. Samples from a
  bootstrap file or a data frame are affected only when `n`, the number of
  samples, is given. The THETA samples are the same as in PMXForest 1.5.0. An
  OMEGA or SIGMA block with an RSE of more than 100% is still drawn from a
  normal distribution, and a warning is then given. A warning is given for a
  block with covariances and an RSE of 50% to 100%, because the sampled
  variances are likely too high.

## Bug fixes

* **`getSamples()` stops with the message that an `.ext` file is needed when
  only a `.cov` file is given.** The error was "object 'dfExt' not found".
* **`getSamples()` leaves an `OBJ` column in a data frame out of the sampling.**
  With `n`, the number of vectors to draw, `OBJ` was sampled as a parameter, and
  the result had two `OBJ` columns instead of one. With a given seed, the drawn
  parameters change once when the `OBJ` values differ between rows, as in a
  `getSamples()` result for a `.cov` file or a SIR. The distribution is as
  before. Without `OBJ`, nothing changes.
* **`getSamples()` draws a single parameter vector with `n = 1`.** Until now, an
  error was given. For a file, the vector comes after the final estimates.

# PMXForest 1.5.0

## Changes to existing behaviour

* **Samples drawn by `getSamples()` with a given seed change once.** Until now,
  samples drawn with the same seed could differ between machines and versions
  of R. The samples are now the same, up to rounding, wherever the random
  number generator is the same. A Forest plot made again with a seed used in
  PMXForest 1.4.4 or earlier will differ slightly, but the distribution of the
  samples is the same as before. The change applies only to a `.cov` file, and
  to a bootstrap file or a data frame when `n` is given.

# PMXForest 1.4.4

## Other notable additions

* **`generateCovNames()` warns when a guessed reference level is likely wrong.**
  In a `dfCovs` built without `setupDfCovs()`, a reference level without a 0/1
  column is guessed from the row position. A warning with the guess is now given
  for non-consecutive levels: the guess is 5 with levels 1 (reference), 6 and 8.
  To correct the label and end the warning, use `setupDfCovs()` or label the
  guessed level: `level_map = list(COV = c("5" = "COV = 1"))`.

## Bug fixes

* **`getSamples()` drops bootstrap samples with missing estimates.** With `n`,
  one missing or non-finite estimate in a PsN bootstrap raw_results file or a
  data frame stopped the function with the error "missing value where TRUE/FALSE
  needed". The sample is now dropped, with the sample and parameters named in a
  warning. With `n` and fewer than two samples left, an error is given with the
  number left and the number dropped for an OFV of 0 or missing. With or without
  `n`, a warning is now given when more than half of the samples in the file
  have an OFV of 0 or missing. Errors for missing or non-finite values in a
  `.cov` file now contain the parameter names. Results from files without
  missing values are unchanged.

## Changes to existing behaviour

* **`generateCovNames()` uses `label_format` without `name_map`.**
  `label_format` was ignored unless `name_map` was given. With
  `label_format = "{value} y.o."` alone, the rows are now labelled `25 y.o.` and
  `50 y.o.`. For a covariate not in `name_map`, `{name}` is the column name.
  With neither argument, the labels are as before.

# PMXForest 1.4.3

## Order of the rows in a covariate group

`forestPlot()` draws the first row of each covariate group, in the order of
`dfCovs`, at the bottom of the group. With the new argument
`rowOrder = "topDown"`, the first row is drawn on top. With the default,
`rowOrder = "bottomUp"`, the plots are drawn as in PMXForest 1.4.2.

## Bug fixes

* **Parameter functions for models with named ETAs and THETAs.**
  `createParamFunction()` and `nmParsePK()` stopped with an error when an ETA
  or a THETA was named in an `$ABBR REPLACE` record and referred to by that
  name in `$PK`, as in `ETA(CL)` or `ETACL`. The names are now replaced by
  the ETA and THETA numbers before `$PK` is read.
* **Parameter functions for models that set an initial condition.**
  `createParamFunction()` and `nmParsePK()` stopped with an error on an
  assignment in `$PK` to an indexed NONMEM variable, such as the initial
  condition `A_0(2) = BASE` of an indirect response model. Such assignments,
  `MTIME(1)` and `COM(1)` among them, are now skipped: they set values for
  NONMEM, not parameters of the function.
* **Forest plots from `plotData` alone.** `forestPlot()` stopped with an
  error when it was given `plotData` without `dfres`, although `dfres` is not
  needed then, according to the help page. The parameters are now taken from
  `plotData`. The reference text below the plot is taken from the `REFROW`
  column, which `setupForestPlotData()` now keeps in `plotData`.

# PMXForest 1.4.2

## Checking covariate names

`getForestDFSCM()` warns when a column name in `dfCovs` looks misspelled: when
`dfCovs` has a column that the parameter function does not read and lacks a
covariate that the function reads. Before 1.4.2, with `GENO_1` for `GENO1`,
the GENO rows of the Forest plot showed no effect and no message was given.
Only parameter functions from `createParamFunction()` are checked.

`getForestDFSCM()` also warns when `dfRefRow` has a column that `dfCovs`
lacks. Before 1.4.2, a column such as `wt` for `WT` was not read, and the rows
of the Forest plot were shifted without a message.

Both warnings have the class `pmxCovariateMismatch`, so they can be silenced
alone.

## Bug fixes

* **Parallel runs on Windows load the PMXForest of the session.** On Windows,
  a run with `ncores > 1` starts a new R session for each core. When the
  library of PMXFrem held an older PMXForest than the one loaded in the main
  session, the new sessions loaded the older copy, and the run stopped with a
  version error. The new sessions now load the packages of the run, and the
  packages those import, from the folders the main session loaded them from.
* **Covariate labels work with a single `catRef` value.** `generateCovNames()`
  stopped with "subscript out of bounds" when `setupDfCovs()` was given one
  `catRef` for all covariates, such as `"mode"` or `2`, and a covariate had
  more than two levels. With levels that are not consecutive, such as 1, 3
  and 5, the reference row could also get the wrong label. The reference row
  is now labelled with the level that `setupDfCovs()` left out.

# PMXForest 1.4.1

## Checking parameters with additive between-subject variability

`verifyParamFunction()` now checks a parameter written `P = <expr> + ETA(n)`,
such as `V = TVV + ETA(2)`. It subtracts the eta from the tabled value to get
the typical value, as it divides by `exp(ETA(n))` for a parameter written
`P = <expr> * EXP(ETA(n))`. Until now such a parameter was reported as not
checkable, with a warning, so earlier results are incomplete rather than wrong.

`createParamFunction()` records the form in a new element of its result,
`etaScale`: `"add"` or `"exp"` for each parameter with an eta.

## Documentation

* The walkthrough says how to choose between the covariance matrix, a
  bootstrap and SIR as the source of parameter uncertainty, and when a
  parametric or an empirical Forest plot answers the question.
* `getForestDFSCM()` and the walkthrough say what a row of a parametric Forest
  plot shows: the reference subject, with only the covariate of that row
  changed.
* `filterByModel()` says how to use it on data that were prepared, and records
  excluded, by another tool: as a check that the subjects it keeps are the ones
  the model used.

## Bug fixes

* **The walkthrough was wrong about `noVar` in `forestPlot()`.** `noVar = TRUE`,
  the default, still draws an interval: it shows the uncertainty in the
  covariate effect alone, and `noVar = FALSE` adds the uncertainty in the
  reference value.
* **The walkthrough said `catRef` and `sep` had to be repeated in
  `setupDfRefRow()`.** They do not: it takes them from the `setupDfCovs()`
  result.
* **`setCOVEFF()` stopped with "could not find function" when `lsTrue` was not
  a list.** It now says that `lsTrue` must be a list.
* `forestPlot()` passed its `statisticsLabel` argument on under an abbreviated
  name. The labels were right, but a later change could have broken them.

# PMXForest 1.4.0

## Forest plot labels from one set of names

`generateCovNames()` has moved here from PMXFrem, which re-exports it, so SCM
and empirical Forest plots no longer need PMXFrem for their row labels.

`name_map` names each covariate once, and `unit_map` adds the unit:
`name_map = c(WT = "Weight")` and `unit_map = c(WT = "kg")` label the rows
`Weight = <value> kg`, whatever percentiles the data give. `level_map` labels
the levels of the categorical covariates, so `label_map` no longer needs a
string per percentile or level. `print_template = TRUE` prints `name_map`,
`unit_map` and `level_map` to fill in.

`dummy_groups` merges a categorical covariate already coded as separate 0/1
columns (`GENO1N`, `GENO3N`, `GENO4N`) into one group with a single reference
row.

## Other notable additions

* `filterByModel()` takes `dropNoObs = TRUE` to also remove subjects without
  observation records.
* `generateCovNames()` warns about map entries that match nothing;
  `warn_unused = FALSE` silences it.
* `startParallelWorkers()` is exported for packages that build on PMXForest,
  such as PMXFrem, so they need not keep their own copy.

## Changes to existing behaviour

* **A key given twice in a `generateCovNames()` map is an error.** A named
  vector silently used the first.
* `verifyFilterByModel()` counts observations under the `$INPUT` names, with
  the same rule as `dropNoObs`, and reads an empty `MDV` as 0, as NM-TRAN does.

## Bug fixes

* **`generateCovNames()` mislabelled one-hot covariates in two cases:** it
  ignored the `sep` that `setupDfCovs()` was called with, and it labelled the
  reference row from the lowest level rather than from `catRef`.
* **Parallel runs on Windows could use another installed PMXForest.** With
  `ncores > 1`, `getForestDFSCM()` and `getForestDFemp()` loaded the first
  PMXForest on `.libPaths()` rather than the one the session uses. They now load
  the session's copy, and stop with both versions named when they cannot. macOS
  and Linux were not affected.
* **`forestPlot()` no longer warns about `size` on ggplot2 3.4.0 or later,** and
  still draws the width asked for on older versions.

## Vignettes

The walkthrough now defines the reference subject next to the covariate setup.

# PMXForest 1.3.0

Every bug and issue reported against PMXForest has been addressed in this
release. Beyond that, 1.3.0 is about removing the hand-written steps from the
Forest plot workflow:

- the parameter function can now be generated from the control stream
- the covariate table and the reference row can be built from the data

The other big user facing change is that the whole package is documented with
runnable examples and a three-tier set of vignettes.

Two fixes change numbers in plots you have already made - SIR-based uncertainty
and the statistics table. Both are described under **Changes to existing
behaviour**; read that section before regenerating a figure you have shipped.

## Full documentation

The package now has a completely reworked set of vignettes:

* **A three-tier vignette set.**

  - [Quick start](https://rpkgs-docs.pmx.one/PMXForest/articles/Part1-quick-start.html)
    gets a plot out of a NONMEM model in five steps
  - [Walkthrough](https://rpkgs-docs.pmx.one/PMXForest/articles/Part2-walkthrough.html)
    builds a publication figure end to end
  - Deep Dives go into more details
    - [Preparing Forest plot inputs](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-forest-plot-inputs.html)
    - [How the NONMEM model is parsed](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-nonmem-parsing.html)
    - [Secondary parameters](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-secondary-parameters.html)
    - [R-coded models](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-r-coded-models.html)
    - [Time-to-event models](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-tte-models.html)

* **Runnable examples everywhere.** Every user-facing exported function has an
  `@examples` section that runs against the bundled `SimVal` output, so the help
  page is something you can execute rather than only read.

* **Cross-references and links work.** Help pages render their code references
  as working links to the functions they name, instead of showing the markup.

## Convenience functions

Four of the five inputs `getForestDFSCM()` needs used to be assembled by hand.
Each was a place to make a silent mistake: a covariate table that did not match
the parameter function, a reference row taken from the data while the function
fell back to the model, algebra retyped out of `$PK`. There are now convenience
functions that build those inputs from the model and the data instead.

The convenience functions are starting points, not straitjackets. If the output
from these functions does not match what a particular plot needs, the intended
workflow is to take what the function returns and modify it programmatically -
shown in
[Preparing Forest plot inputs](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-forest-plot-inputs.html).

### `setupDfCovs()`

`setupDfCovs()` is a wrapper for `getCovStats()` and `createInputForestData()`
and outputs one row of `dfCovs` per Forest plot row. The output is also used as
input to `setupDfRefRow()`.

### `setupDfRefRow()`

`setupDfRefRow()` builds the reference row `getForestDF*()` expects, mapping
computed baseline values onto the `dfCovs` geometry. `singleRef = TRUE` gives
one row; `singleRef = FALSE` gives a full overlay preserving background
missingness.

### `createParamFunction()`

Writing a `paramFunction` by hand means retyping the model's algebra - the
easiest place in the whole workflow to introduce an error no test would catch.
`createParamFunction()` reads the control stream and writes a `paramFunction`
for you, as **source text you read, check and evaluate yourself**.

`createParamFunction()` takes an argument `secondary` that indicates how
secondary parameters should be derived from the primary. Each entry is a line of
R code (`secondary = list(AUC = "500 / CL")`) or the path to an `.R` file of
arbitrary code, including a `deSolve` or `mrgsolve` simulation, whose text is
**inlined** so the result stays self-contained.

**`verifyParamFunction()`** can be used to verify the correctness of the
generated `paramFunction`, by evaluating it over a NONMEM `$TABLE` and comparing
the result with the values NONMEM wrote.

[How the NONMEM model is parsed](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-nonmem-parsing.html) is the
full account of how `createParamFunction()` parses NONMEM models. The
[Secondary parameters](https://rpkgs-docs.pmx.one/PMXForest/articles/Part3-deep-dive-secondary-parameters.html) vignette
walks through the secondary-parameter workflow end to end.

### `setupCovExpressionsList()`

`setupCovExpressionsList()` is the empirical counterpart of `setupDfCovs()`,
producing the `covExpressionsList` and matching `cdfCovsNames` that
`getForestDFemp()` consumes.

### `getSamples()`

`getSamples()` is the uncertainty source. Not new, but substantially fixed and
now documented.

## Other notable additions

### Faster result assembly

`getForestDFSCM()` and `getForestDFemp()` built their per-parameter-vector
result with a per-cell `data.frame()` and a growing `bind_rows()` loop. They now
fill typed column vectors and construct the data frame once. Output is
unchanged; the assembly step alone is roughly 50-80x faster on a representative
shape - 10.7 s down to about 0.15 s. Effect on total runtime depends on how
expensive `functionList` is.

### `filterByModel()`

`filterByModel()` applies the `IGNORE` and `ACCEPT` statements in a control
stream's `$DATA` record, returning the analysis data - the rows the model
actually used.

#### `verifyFilterByModel()`

`verifyFilterByModel()` checks a filtered data set against NONMEM's own
account of the run. Every `.lst` prints how many records, subjects and
observations were read once `$DATA` had been applied; those three numbers
come from NONMEM rather than from a reading of the control stream, so they
catch a filter that is wrong.

### `oneHotEncode()`

`oneHotEncode()` adds `<covariate><sep><level>` dummy columns following the
convention shared
with NONMEM FREM data sets and `PMXFrem::createFREMModel()`. It is idempotent on
data that already carries them.

* `getForestDFSCM()` and `getForestDFemp()` gain `oneHot` / `oneHotSep`, so raw
  multi-level columns are encoded before the parameter function runs and one
  function written against the dummies serves both the parametric and the
  empirical workflow.
* `oneHot` defaults to `NULL`; output is unchanged without it.

## Changes to existing behaviour

* **Forest plots built from SIR files will change.** `getSamples()`'s
  SIR-detection check looked for a `samples_order` column that PsN does not
  produce (the column is `sample_order`), so SIR files were routed through the
  bootstrap path. That path filters on `ofv != 0`, and therefore returned the
  full SIR *proposal* distribution rather than the importance-resampled
  parameter vectors (`resamples == 1`). It now returns the resampled vectors,
  with the final estimates prepended as the first row, as for every other input
  type. For a well-converged SIR run the confidence intervals shift by a few
  percent, not systematically in one direction; for a poorly initialised run the
  change can be larger.

* **The statistics table shows more digits on the relative scale.** With neither
  `sigdigits` nor `decimals` set - the default - the table now uses 2 decimal
  places on the relative scale, and 2 significant digits on the absolute scale
  as before.

* **`refLevels` is deprecated in favour of `catRef`.** `getCovStats()`,
  `setupDfCovs()`, `setupDfRefRow()` and `setupCovExpressionsList()` all take
  `catRef`, symmetric with `contRef`. `refLevels` still works and forwards to
  `catRef` with a deprecation warning; supplying both is an error.

* **`getCovStats()` sorts binary covariate levels.** They were returned in order
  of appearance in the data, so row order in a Forest plot depended on which
  subject came first. Now always `c(0, 1)`.

* **`getCovStats()` refuses a covariate with no non-missing value** instead of
  returning an empty result.

* **The statistics panel label gains its separating space.** `forestPlot()`'s
  `statisticsLabel` defaulted to `"Statistics:"` and is prepended verbatim, so
  every panel was titled `Statistics:CL (L/h)`. The default is now
  `"Statistics: "`.

## Bug fixes

* **Reversed relative confidence intervals.** The `Q*_REL_REFFUNC` and
  `Q*_REL_REFFINAL` columns had their limits swapped when the parameter function
  returned a negative reference value. The relative quantiles are now computed
  from the ratio directly rather than by dividing the absolute quantiles by a
  possibly negative reference.

* **`getCovStats()` leaked `NA` into level counting and quantiles.**
  `x != missVal` is `NA` where `x` is `NA`, and indexing rows by a logical `NA`
  keeps an all-`NA` row rather than dropping it. A binary covariate with a
  genuine `NA` therefore silently changed shape - the `NA` counted as a third
  level, returning a nested one-hot list where the documentation promises a
  sorted vector - and a continuous one reached `quantile()`, whose `na.rm` is
  `FALSE`, and failed with an error naming neither the covariate nor the cause.
  `setupDfCovs()` inherited both.

* **`getForestDFSCM()` with a single covariate** failed, because `dfCovs[i, ]`
  dropped to a vector. The remaining accesses now use `drop = FALSE`. (Original
  ticket dates to 1.0.5/1.0.6.)

* **`tibble` inputs** to `getForestDFSCM()` / `getForestDFemp()` failed with an
  unclear `vctrs` error, because the internal code relies on base-R `[` dropping
  a single-column selection to a vector. `dfCovs`, `dfRefRow` and `dfData` are
  now coerced with `as.data.frame()` on entry.

* **Windows / PSOCK parallelisation** in `getForestDFSCM()` / `getForestDFemp()`:
  with `ncores > 1` on a PSOCK platform the `foreach` loop could fail with
  "object not found", because its static global detection does not reliably
  follow the internal closure's free variables. The local environment is now
  exported explicitly, mirroring the fix in `PMXFrem::getExplainedVar()`. The
  cluster is also torn down through `on.exit()`, so it is released if the
  function errors mid-run. Fork-based parallelism and single-core runs are
  unaffected; results are identical.

* **`1:length(x)` in loop bounds.** `1:0` is `c(1, 0)`, so a loop over an empty
  vector ran twice with out-of-range indices instead of not running. Replaced
  with `seq_along()` / `seq_len()` throughout.

* **Programmatic evaluation.** `getCovStats()`'s `idVar` is now evaluated with
  `rlang::sym()` rather than `rlang::ensym()`, so the function can be wrapped
  and called programmatically without scoping errors.

* **`setupDfCovs()` and `setupDfRefRow()` were not reachable.** Both were added
  without `NAMESPACE` entries or help pages, so `PMXForest::setupDfCovs()`
  failed. Both are now exported and documented.

* **A per-covariate length error was reported unhelpfully.**
  `contRef = c(70, 80)` was rejected clearly, but the same mistake written
  `contRef = list(WT = c(70, 80))` passed the check and failed much later with
  "replacement has 2 rows, data has 1". The length check now covers the named
  entry and `default` too.

* **Rounded quantiles could collapse onto one another.**
  `setupCovExpressionsList()` rounds its cut points with `signif()`, and when
  two distinct quantiles round to the same value the documented contrast
  inverts: the two rows then cover every subject instead of leaving those
  between them in neither. `minSubjects` cannot catch it, because both rows are
  non-empty. It now warns.

# PMXForest 1.2.15

* Fixed the "small bootstrap" logic (.csv with n provided) to correctly prepend the base estimates from the .ext file, ensuring the output is always n+1 rows.
  * Refactored the data.frame input logic to act as a pure, generic MVRNORM sampler.
  * Added an is.numeric safety check to protect cov() when a data.frame is provided.
  * Updated documentation and unit tests to explicitly define the data.frame input as an exception to the n+1 rule (returning exactly n rows).

# PMXForest 1.2.14

* Added protective coding for the case when there is a missmatch between .ext and .cov.

# PMXForest 1.2.13
 
* Updated unit tests to improve coverage.
 
# PMXForest 1.2.12

* Update the DESCRIPTION fiel to add Pharmetheus as the copyright holder.

# PMXForest 1.2.11

* Fixed a bug in the handling of missing covariates in getCovStats().
* Updated the documentation for `noBaseThetas` in getForestDFSCM.
* Added unit tests for createInputForestData()

# PMXForest 1.2.10

* Making sure that IDs with missing data are only filtered out for the missing covariate concerned instead of across all covariates

# PMXForest 1.2.9

* Repeating the 1.2.8 release since something went wrong in the packaging.

# PMXForest 1.2.8

* Clarified documentations in some functions.
* Added an `xlim` argument to `forestPlot`.
* Changed the rounding function in `getCovStats`from `round` to `signif`.
* Clarified the documentation for `getCovStats()` so it is clear it requires a data.frame and not a file.
* Moved getForestDFFREM to PMXFrem
* Added argument parameterLabelsPrefix that will prepend parameterLabelsPrefix to the facet labels for the parameter panels.

# PMXForest 1.2.7

* Added a `NEWS.md` file to track changes to the package.

# PMXForest 1.2.6

* Fixed a bug related to the order of facet panels and facet labels when the user
  provides `parameters` to `forestPlot` that has a different order than `functionListName`.
* `statisticsLabels`should now be a string instead of a vector (see blow).

There is a potentially serious bug in PMXForest in versions prior to and including 1.2.4. It occurs when the user requests certain parameters using the parameters argument to the forestPlot function and when the order of the requested parameters is different from the order the parameters have in the return statement from the paramFunction. In this case there will be a missmatch between the order of the panels in the forest plot and the facet labels.:

    paramFunction <- function(thetas, df,…} {
    …
    return(c(CL,Frel,AUC))
    }
    
    functionListName <- c("CL","Frel","AUC")
    
    forestPlot(dfres,parameters=c(“Frel”,”CL”))

In this hypothetical example, the facet order will be Frel and CL but the face labels will have the same order as in `functionListName`, i.e. CL, Frel.

This has been fixed in PMXForest 1.2.6. Note that this fix necessitated a change to the `statisticsLabels` argument to the `forestPlot` function. Previously `statisticsLabels` expected a vector of facet labels for the statistics facets, e.g. `paste(“Statistics:”,parameters)`. In PMXForest 1.2.6, `statisticsLabels`  should be a string that will be prepended to the `parameterLabels` (default is "Statistics:").  `parameterLabels` is by default is the same as `parameters`. Here are a few examples:

    forestPlot(dfres) 
Facet order: CL, Frel, AUC
Facet labels for the plot panels: CL, Frel, AUC
Facet labels for the statistics panels:  Statistics: CL, Statistics: Frel, Statistics: AUC 

    forestPlots(dfres,statisticsLabels=“Stat:”)
Facet order: CL, Frel, AUC
Facet labels for the plot panels: CL, Frel, AUC
Facet labels for the statistics panels:  Stat: CL, Stat: Frel, Stat: AUC 

    forestPlots(dfres,statisticsLabels=“Stat:”,parameters=c(“Frel”,”CL”),parameterLabels=c(“F”,”Clearance”))
(The order of parameterLabels must match the order of parameters.)
Facet order: Frel, CL
Facet labels for the plot panels: F, Clearance
Facet labels for the statistics panels:  Stat: F, Stat: Clearance

