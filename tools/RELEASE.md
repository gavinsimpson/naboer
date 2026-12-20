# Release checklist for naboer 0.1.0

## Local checks on 19 December 2026

See [the validation record](VALIDATION.md) for the versions, commands
and results for `a3cc095`. Changes after this revision to the package
source or tests require fresh checks.

- [x] Review row order, forecast cut-offs, omitted and assessed rows,
      spatial and phylogenetic boundaries and optional adapters.
- [x] Run all 981 assertions with mgcv 1.9-4 and 1.9-5.
- [x] Pass the coverage thresholds for the package and core files.
- [x] Run the README examples and build the six articles and reference
      pages locally. Check internal links.
- [x] Check the million-row benchmarks and record peak memory and timings.
- [x] Compare smoothing choices across seeds and window sizes with exact
      refits. Document the limits of the approximations.
- [x] Review NEWS entries and run the complete local `--as-cran` check,
      including both manuals and all six vignettes.
- [x] Update [CRAN comments](../cran-comments.md) with local results.

## mgcv compatibility follow-up

The [validation record](VALIDATION.md) covers the package changes through
`bad0ecc` and the separate checks of mgcv itself. The workflow tests
mgcv 1.9-4, 1.9-5, the published 1.9-6 when available and a fresh SVN
export. Development builds can share a version number while differing
in the fixes they contain.

## Still to verify

- [ ] Run the platform matrix, the job with only required dependencies,
      coverage and the website workflow against the updated revision.
- [ ] Check the actual mgcv release against the direct tests in
      [check-mgcv-upstream.R](check-mgcv-upstream.R). Confirm both
      Gaussian covariance and QNCV smoothness under reordered folds
      before changing how complete folds are exported.
- [ ] Review the residual allocation in discrete `bam()` before relaxing
      the limit on scored folds. Check the jackknife requirements separately.
- [ ] Review the final candidate and approve any release or submission
      separately.

The [October checklist](https://github.com/gavinsimpson/naboer/blob/7d193cc/tools/RELEASE.md)
records the earlier CI and deployment results for `617f710`. No release
tag or CRAN submission has been made for this follow-up.
