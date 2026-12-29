## Release summary

This update to scpi 4.1.0 corrects simultaneous prediction intervals and
their display. Users can select the previous joint interval calculation
with `joint.legacy = TRUE` for replication.

* Compute joint bounds using complete simulations for each group and side.
  Report losses and mark unavailable bounds as missing.
* Preserve dates with missing predictors and honor user-supplied bounds.
* Support explicit point-estimation solvers and enforce custom weight
  constraints. Retain ECOS for inference.
* Correct the bibliography filename for case-sensitive installations.

## R CMD check results

I checked the source archive with `R CMD check --as-cran` on Ubuntu
26.04.1 LTS, x86_64, on 29 December 2026.

| R version | Errors | Warnings | Notes |
| --- | ---: | ---: | ---: |
| R 4.6.2 | 0 | 0 | 0 |
| R-devel (2026-12-28 r91183) | 0 | 0 | 0 |

The full test suite also passed on R 4.6.2 with the parallel test enabled
(149 expectations, no failures, warnings or skips).

## Reverse dependencies

The CRAN package index listed no reverse dependencies on 29 December 2026.
