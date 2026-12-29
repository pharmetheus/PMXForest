# PMXForest — design backlog

Items parked for future consideration. Not a substitute for GitHub issues; move an
item there when it becomes active work.

## Release plan: 1.6.0

Release through #99, from `epic/1.6.0`, after the development build 1.5.0.9000. In scope:

1. `getSamples()` draws OMEGA and SIGMA as valid covariance matrices. Samples of
   OMEGA and SIGMA drawn with a given seed change once. #98.
2. Three faults in `getSamples()`: a `.cov` file without an `.ext` file, an `OBJ`
   column in a data frame, and `n = 1`. #100.
3. The help page of `getSamples()` is rewritten, and the sampling of OMEGA and
   SIGMA is described in the deep dive on Forest plot inputs. #101.

Open: four stored values in the PhRame tests (`test-NM.Parameter.table.R`) depend
on the old OMEGA samples and are to be updated in PhRame.

## Release plan: 1.5.0

Release 2026-12-23 through #97, from `epic/1.5.0`. In scope:

1. `getSamples()` draws the same samples on every machine for a given seed.
   Samples drawn with a given seed change once. #96.

Open: `fremParameterTable()` in PMXFrem 2.5.0 gives missing RSEs when a drawn
parameter vector has a negative variance, which is the case for the example
model with the default seed and the new samples. The fix is planned for
PMXFrem 2.5.1.

## Release plan: 1.4.4

Release 2026-12-22 through #93, from `epic/1.4.4`. In scope:

1. `generateCovNames()` uses a `label_format` given without `name_map`, and
   warns about a one-hot reference level it had to guess. #92.
2. `getSamples()` drops bootstrap samples with a missing or non-finite
   parameter value, with a warning, and stops with a clear error when fewer
   than two samples are left. #94.

Open: the row of PsN model 0, the fit to the original data, is kept among the
bootstrap samples. Whether to drop the row is not decided.

## Release plan: 1.4.3

Release 2026-12-01 through #87, from `epic/1.4.3`. In scope, all merged:

1. `nmParsePK()`, and with it `createParamFunction()`, reads names declared
   in `$ABBR REPLACE` records and skips assignments to indexed NONMEM
   variables such as `A_0(n)`. Issues #85 and #86, fixed in #88.
2. `forestPlot()` has `rowOrder` for the order of the rows within each
   covariate group, and draws from `plotData` without `dfres`. #89.

Open: how the model behind #85 declares its bare ETA names. Only
`$ABBR REPLACE` records are read, so a name declared another way still asks
for a reference value.

## Release plan: 1.4.2

Released 2026-11-23. Development on `epic/1.5.0` (named before the version
was set to 1.4.2 on 2026-11-18), released through #77. In scope, all merged:

1. `createParamFunction()` functions carry the covariates they read, and
   `getForestDFSCM()` warns when `dfCovs` and those names differ. #76, #78.
2. Fresh workers load `pkgs` and their imports from the folders the session
   loaded them from, so an older PMXForest next to PMXFrem is not loaded.
   #79, test fix #81. Development build 1.4.1.9000 (2026-11-18) is out for
   testing by the user who reported the problem.
3. `getForestDFSCM()` warns when `dfRefRow` has a column that `dfCovs`
   lacks. #80.

Open: possible additions from colleagues, and the result of the test of
item 2. PMXFrem 2.5.0 follows the release and can then pin `v1.4.2` in its
CI.

## Release plan: 1.4.1

Agreed 2026-11-09. Development on `epic/1.4.1`, released through #71. In
scope:

1. `forestPlot()` passes `statisticsLabels` by its full name; `Title` without
   the full stop that `R CMD check` notes. Done in #72.
2. The walkthrough content from the 2026-10-26 cold read (below). Done in #74.
3. Reference conditioning of SCM Forest plots, and `filterByModel()` as a
   check on exclusions made elsewhere (friction item 3). Done in #74.
4. Additive etas in `nmEtaMap()`, so `createParamFunction()` maps
   `P = TVP + ETA(n)` and `verifyParamFunction()` checks it (PMXFrem T28).
   Done in #73. PMXFrem can now test the scale gate in
   `verifyFREMParamFunction()` once it requires 1.4.1.

Cold read of the walkthrough (2026-10-26), to be done in item 2: guidance
on choosing the uncertainty source (covariance, bootstrap, small bootstrap,
SIR) and parametric vs empirical plots; show `print_template`'s output and
what a mismatched reference row looks like rather than describing them; the
`catRef`/`sep` warning is given twice (Sections 1 and 2) without showing the
failure; and the subject and percentile numbers in Section 0 are asserted, not
printed. Done in item 2, which also corrected what `noVar` does.

## Walkthrough: second cold read (2026-11-09), left for later

Not addressed in 1.4.1:

- Where `"model"` references come from (the `WT/75` constant, the
  `; Most common` comments) is left implicit, and the displacement a
  data-median reference causes is asserted, not shown.
- `covRef` for `GENO1`/`GENO3`: "no `IF()` tests directly" does not match the
  `IF(GENO1.EQ.1)` lines in `$PK`; the warning it refers to is not shown.
- `POINT`: which parameter vector gives it is not said; `noBaseThetas` reads as
  "base thetas" but is all of them.
- Section 6: one record per subject drops time-varying covariates such as
  FOOD; the empirical cut points differ from the parametric ones without
  comment; `probs` and `cstrPackages` are not introduced.
- `thetas` in the `verifyParamFunction()` example is never defined.
- Style: em-dashes and possessives on things throughout the older text;
  "Section n" cross-references; NCI, FDC and the 2D6 levels undefined.

## Old branches on the public mirror

`Test3.5.3` and `miscMinorFixes` held nothing that `main` lacks and were
deleted on 2026-11-09. `noVarIssue` (1 commit, 2025-12-19) and `master`
(203 commits, 2023-06-25) are kept until someone reviews their commits.

## Friction log for 1.3.x - user feedback, October 2026

From the internal friction log. Items 1, 2 and 6 were answered in 1.4.0;
item 5 was praise.

3. **Why `filterByModel()` when pmxdata already excludes records?** The report
   already imports data and excludes records through pmxdata and record types;
   a second route risks two answers. Positioning `filterByModel()` as a check
   on the pmxdata result (where they differ, the modeller fixes it) may answer
   it. Answered in 1.4.1 (#74): the walkthrough and the help say so.
4. **Why `createParamFunction()` when the report already has an mrgsolve
   translation?** A second translation doubles the checking, and the
   `secondary-parameters.R` hook is hard to understand and to debug. Asks for a
   vignette: building the parameter function from an existing mrgsolve model,
   fed `thetas` and `dfCovs`; the reporter offered code. Waits for that code.
7. **Figure captions should be quicker to edit**, e.g. built with `paste0()`
   from the covariate and parameter names. Concerns the report template, not
   the package; pass it on.
