## Test environments

* Mac aarch64-apple-darwin23, macOS Golden Gate 27.2.1, R 4.6.1

## R CMD check results

0 errors ✔ | 0 warnings ✔ | 0 notes ✔

## Downstream dependencies

We checked all 5 reverse dependencies on CRAN (`BayesBrainMap`, `BayesfMRI`,
  `fMRIscrub`, `hrf`, and `templateICAr`) with this version and with the
  current CRAN version (0.9.2). All 5 pass `R CMD check` with both, with no
  new errors, warnings or notes.

This release changes the results of some functions (listed in `NEWS.md`).
  None of these changes affect the reverse dependencies, which all have the
  same maintainer as `fMRItools`.

## Tests

Passes all the tests in `tests/testthat`, which run during `R CMD check`.

`tests/run_fMRItools_tests.R` (not included in the built package) is for
  running them interactively with the Connectome Workbench.
