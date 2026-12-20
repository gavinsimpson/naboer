# Validation of naboer 0.1.0

## mgcv compatibility checks on 20 December 2026

The full suite passed **1,064 assertions** on each of mgcv 1.9-4, 1.9-5
and SVN r8687, with no failures, warnings or skips. Each run used a
separate library. The development build reports version 1.9-6.
CRAN still listed 1.9-5. We also ran the workflow's 301 focused
assertions locally on each build.

The package source and tests at `bad0ecc` passed `R CMD build` and
`R CMD check --as-cran` on macOS with R 4.6.2 and mgcv 1.9-5. There
were **0 errors, 0 warnings and 1 NOTE**. The incoming checks enabled by
`--as-cran` reported “New submission” because the package is new to CRAN.
No stages were disabled. Examples, tests, all six vignette rebuilds and
both manuals passed. Coverage was 96.49% overall, 97.45% for the core
files and 100% for `R/nei.R`.

The local pkgdown build with r8687 included all six articles and the
reference pages. The Mauna Loa example gave finite prediction standard
errors and positive covariance eigenvalues. Pandoc reported deprecated
`--mathml` and `--mathjax` options during site generation.

### Checking mgcv directly

Run `Rscript --vanilla tools/check-mgcv-upstream.R` with the desired
mgcv library first on `R_LIBS`. The script prints the library path and
tests mgcv without going through naboer. Add `--strict` to return a
nonzero exit status if any example fails. The workflow reports these
results separately from the required package tests.

On r8687, four of the eleven examples passed. The Gaussian fold order,
constant offset and sampled `bam()` comparisons passed, as did the
negative binomial test that reverses each omitted pair. Five `gaulss()`
examples, the Tweedie NCV fit and the discrete `bam()` standard error
example still failed. All eleven passed on a separate local build of
r8687 with the proposed location-scale, Tweedie and covariance patches.

The direct script avoids two cases that can pass incompatible dimensions
to native code. Package tests reject raw jackknife requests for incomplete,
grouped or repeated assessments. They also check the number of folds
scored by `bam()` after sampling, before calling mgcv. A separate
`gam()` test scores more folds than rows and compares the predictions
and scores with independent Gaussian refits.

## Review follow-up on 19 December 2026

The package source checked was `a3cc095` on `gls/review-followup`.
The build used a clean copy of the tracked files. The resulting
`naboer_0.1.0.tar.gz` had MD5 `5f55c719bcbf5475394e4d442736d402`.
This record and the benchmark results in `tools/` are excluded from the build.

### Package checks

- R 4.6.2 on macOS Tahoe 26.7.3, arm64, Apple M1 Pro. The full check used
  mgcv 1.9-5, sf 1.1-4, clock 0.7.4, cubble 1.0.0, tsibble 1.2.0,
  rsample 1.3.2 and ape 5.8-1.
- `R CMD build naboer` and `R CMD check --as-cran naboer_0.1.0.tar.gz`
  completed with **0 errors, 0 warnings and 1 NOTE**. The extra incoming
  checks enabled by `--as-cran` reported **New submission** because the
  package is new to CRAN. An earlier incoming check also flagged a data
  citation. The final check accepted the Rd DOI markup. No validation was
  disabled. The checks included examples, all six vignettes and their
  rebuilds, tests and both HTML and PDF manuals.
- The full test suite passed **981 assertions** with no failures, warnings
  or skips. Running the same suite with mgcv 1.9-4 in a separate library
  gave the same result. The source index listed 1.9-5 when checked.
  At that point, the simulated version tests checked only the
  package's choice of code path.
- At `69162b0`, before the citation-only change, covr 4.1.0 measured
  **96.48% overall** and **97.42%** for folds, indices, nei and utils.
  Both thresholds in `tools/coverage-gate.R` passed.
- A separate package install passed the 13 minimal assertions without
  loading dplyr. The local machine had optional packages installed.
  Testing on a machine with just the required packages remains a CI task.
- Both README examples, the visible code in the fold diagrams and a
  corrected local copy of the untracked walkthrough ran successfully.
  pkgdown 2.2.1 built all six articles and the reference site locally.
  Internal links and anchors checked across 42 home, article and reference
  pages all resolved. Pandoc reported deprecated `--mathml` and `--mathjax`
  options during site generation. These messages came from the site tools.
- An independent calculation using integer ticks matched the training
  and assessment sets in 1,423 forecasts across 48 fractional schedules.
  Additional checks covered subsecond steps at large positive and negative
  timestamps, including modern POSIXct dates.

### Memory and timing

Run these separately from the routine tests. Prefix each command with
`/usr/bin/time -l` on macOS to measure the whole process.

```sh
Rscript --vanilla benchmarks/temporal.R 1000000
Rscript --vanilla benchmarks/spatial.R
Rscript --vanilla benchmarks/spatiotemporal.R 1000000 --export
Rscript --vanilla benchmarks/approximation.R 120 tools/approximation-grid.csv
```

The timing runs used `69162b0`. The table shows elapsed seconds and
the high-water marks reported by R for the million-row designs.

| Operation | Seconds | R heap (MiB) |
|---|---:|---:|
| Build sparse temporal folds | 0.737 | 293.4 |
| Build dense temporal folds | 0.546 | 350.6 |
| Build space-time folds at 1,000 stations | 17.111 | 841.5 |
| Export all space-time folds to mgcv | 2.081 | 846.6 |

The direct membership checks passed, including the moving locations,
polygons and dense spatial groups. The dense time series represented
1,078,979,374 memberships. The default 1 GiB limit correctly prevented an
export estimated at 4,327,917,496 bytes. The space-time export held
14,972,012 omissions and occupied 71,888,736 bytes. Peak resident memory
for the whole process was 701,530,112 bytes for the time series and
2,026,618,880 bytes for the space-time run. The export limit applies to
the estimated integer vectors. The process also holds data, intermediate
results and R itself.

In the original review at `e034923`, the same space-time benchmark took
12.51 seconds to build and 46.53 seconds to export. The new build took
longer, and the export took less time. These are individual runs on a
shared machine. Other validation tasks overlapped some runs.

### Smaller comparisons during development

These local measurements compared `050c1a4` with the change to each
operation. The outputs were checked for equality on the same inputs.
Times are seconds for one run or the median where the table lists
several runs. They illustrate the work avoided on these inputs.

| Operation | Runs | Before | After |
|---|---:|---:|---:|
| Build neighbourhoods for 1,500 projected points, 2 m radius | 1 | 6.238 | 0.198 |
| Buffer four groups of 1,000 observations by taxon | 3 | 0.096 | 0.008 |
| Read 250 ten-row training sets from 100,000 rows | 1 | 4.553 | 0.005 |
| Generate forecasts for times 0, 1 and 100,000 at unit steps | 1 | 2.209 | 0.044 |
| Allocate 100,000 rows to ten folds | 3 | 0.172 | 0.041 |
| Export 50,000 leave-one-out folds | 2 | 1.004 | 0.038 |

### Approximation study

[The grid results](approximation-grid.csv) record 144 comparisons at
`a3cc095` with mgcv 1.9-5. Each of three simulated datasets had 120
observations. For each family and each of eight window sizes, we compared
smoothing parameters 0.02, 0.2 and 2. All refits converged. The exact
refits used the same basis and penalty as the approximate fits.

| Family | NCV chose the same value as exact refits | QNCV chose the same value |
|---|---:|---:|
| Gaussian | 24 of 24 | 24 of 24 |
| Poisson | 23 of 24 | 18 of 24 |

These counts describe the minimum over three candidates. A finer search,
different observations or a different model could change the comparison.
The largest relative difference in Gaussian NCV scores was below
`1e-11`. The differences for Poisson models varied substantially with the
window. See the worked example in the introductory vignette.

### Earlier release evidence

The [October validation record](https://github.com/gavinsimpson/naboer/blob/7d193cc/tools/VALIDATION.md)
covers the 17 October 2026 candidate `617f710` with five vignettes and
651 assertions. Its CI links, coverage figures and Pages deployment apply
to that revision. The current branch has only been checked locally.
