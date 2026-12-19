# naboer 0.1.0

This candidate is intended for a first submission to CRAN. The local
checks below were run on 19 December 2026 at revision `a3cc095`.

## Test environment

* macOS Tahoe 26.7.3, arm64, R 4.6.2
* mgcv 1.9-5 with all optional package integrations installed

## R CMD check

I ran `R CMD build naboer` followed by
`R CMD check --as-cran naboer_0.1.0.tar.gz`.

**0 errors, 0 warnings, 1 NOTE.**

The incoming checks enabled by `--as-cran` reported “New submission”.
The check included examples, tests, rebuilding all six vignettes and
the HTML and PDF manuals. No checks were disabled.

## Other validation

All 981 assertions passed without warnings or skips. The full test suite
also passed with mgcv 1.9-4, the minimum supported version. The reference
site and all articles built locally. Separate benchmarks checked selected
memberships against direct calculations on million-row datasets and
compared NCV and QNCV scores with exact refits at fixed smoothing
parameters.

The updated revision has been tested locally on macOS. Remote results
from the earlier October candidate are recorded separately.
