## Submission

This is an update of flexsdm from 1.4.2 (on CRAN) to 1.4.3. It is mainly a bug
fix release (see NEWS.md):

* `sdm_predict()`, `map_env_dist()` and `extra_eval()` no longer truncate
  fractional values when the first raster layer is integer.
* Fixed two errors in the thresholds applied by `sdm_predict()` to ensemble
  models.
* Fixed `sdm_predict()` with two or more categorical predictors.
* `sdm_predict()` has a new argument, `n_cores` (default 1).
* The deprecated `terra::convHull()` was replaced with `terra::hull()`.

## Test environments

* local macOS (Apple silicon), R 4.6.1, `R CMD check --as-cran`

## R CMD check results

0 errors | 0 warnings | 1 note

* The note is local to the check machine: HTML validation was skipped because
  'tidy' is not recent enough, and math rendering because 'V8' is unavailable.

## Downstream dependencies

There is one reverse dependency, glossa, which lists flexsdm in Suggests. It only
calls `flexsdm::sample_pseudoabs()`, which has not changed since 1.4.2.
