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

## Still to verify

- [ ] Run the platform matrix, the job with only required dependencies,
      coverage and the website workflow against the updated revision.
- [ ] Confirm the covariance comparisons on mgcv 1.9-7 when available.
      The workflow reports a notice until CRAN publishes it.
- [ ] Review the final candidate and approve any release or submission
      separately.

The [October checklist](https://github.com/gavinsimpson/naboer/blob/7d193cc/tools/RELEASE.md)
records the earlier CI and deployment results for `617f710`. No release
tag or CRAN submission has been made for this follow-up.
