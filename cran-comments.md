## Test environments

* Mac aarch64-apple-darwin23, macOS Golden Gate 27.2.2, R 4.6.1

## R CMD check results

0 errors ✔ | 0 warnings ✔ | 0 notes ✔

## Downstream dependencies

`BayesfMRI`, `fMRIscrub`, `templateICAr`, and `BayesBrainMap` do not suffer 
  additional warnings or errors with this new version of `fMRItools`.

## Tests

Passes all the tests in `tests/testthat`, which run during `R CMD check`.

`tests/run_fMRItools_tests.R` (not included in the built package) is for
  running them interactively with the Connectome Workbench.
