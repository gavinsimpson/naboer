# Changelog

## naboer 0.1.0.1

### New features

- Forecast summaries from
  [`as_tibble()`](https://tibble.tidyverse.org/reference/as_tibble.html)
  include the actual origin and domain of each fold.
- Supply `id` to check the order of observations when reusing folds.
  [`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
  checks only the row count if the model data omit the ID column.
- Use
  [`check_reciprocity()`](https://gavinsimpson.github.io/naboer/reference/check_reciprocity.md)
  to count one-way neighbourhood pairs and see examples before
  interpreting standard errors.
- Use `view = "time"` in fold plots to see visits to the same location
  at different times.
- Added cross-validation folds with separate assessment and omission
  membership, validation, diagnostics, tibble views and plots. Designs
  export complete `nei` structures for mgcv NCV/QNCV, including optional
  neighbourhood sampling and covariance settings. Export requires at
  least two folds. Use `target = "gam"` in
  [`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
  or
  [`validate_nei()`](https://gavinsimpson.github.io/naboer/reference/validate_nei.md)
  to score more folds than observations. By default both functions check
  the number of folds that
  [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) would score after
  sampling. Sampling by count for nonsingleton omissions requires mgcv
  1.9-5 or later. Fold objects store row indices and design metadata.
  Supply the observations separately for modelling, buffering, plotting
  locations or times, and rsample export.
- Added spatial, temporal and spatiotemporal neighbourhoods and block
  designs, asymmetric elapsed/calendar/count windows, buffers and
  rolling-origin forecasts across multiple series and independent
  domains. Shared forecasting cutoffs exclude future observations across
  dependent series; calendar shifts preserve zero-width instants and use
  the index time zone. Use
  [`neighborhoods()`](https://gavinsimpson.github.io/naboer/reference/neighbourhoods.md)
  for the US English spelling of
  [`neighbourhoods()`](https://gavinsimpson.github.io/naboer/reference/neighbourhoods.md).
- Added grouped and hierarchical holdouts, environmental clustering and
  strata, phylogenetic distance neighbourhoods and clade/cluster
  holdouts, and faithful rsample import/export with preserved key/domain
  metadata and guarded analysis expansion. Imports require resamples
  indexing individual observations.
- Added optional sf, tsibble and cubble adapters, indexed spatial
  queries, compressed interval storage, allocation guards and
  reproducible R benchmarks. Explicit spatial grid anchors remain stable
  across data subsets, and radius queries consistently use stored
  coordinates. The approximation study includes large-omission stress
  tests and independent weighted Gaussian refits.

### User visible changes

- A standard installation no longer requires dplyr. Some examples and
  tests use it when installed.
- Phylogenetic memory checks include internal nodes and temporary tip
  matrices. Radius searches use only taxa observed in each domain.
- Exporting large designs to mgcv now reuses packed row numbers and
  expands time intervals in batches.
- Forecasts skip empty stretches of elapsed time and read training rows
  directly from the stored intervals.
- Spatial searches check distances in batches and look up nearby sites
  within each group directly.
- The minimum supported R version is now 4.4.0.
- A default installation now includes mgcv for NCV integration, clock
  for calendar windows, blocks and forecasts, and units for distance
  specifications.

### Bug fixes

- Reject empty segments and inconsistent sizes in compressed fold
  indices before they can change exported row numbers.
- Draw assessed observations last on maps, label spatial axes and keep
  the requested panel order.
- Keep the taxon column, cluster count, window settings and history of
  buffers in the fold design without retaining the tree or observations.
- Keep resample labels when adding buffers. Build labels from the split
  identifiers alone, even when a resample includes scores or
  predictions.
- Report a scaling error if an extreme predictor would silently
  disappear from environmental clustering.
- Reject geocentric coordinates for two-dimensional spatial
  calculations. Height and measure values are kept in the original data.
- Resolve tied phylogenetic distances in tree tip order so shuffling
  observations leaves the same taxa together.
- Allow for rounding at positive phylogenetic distance and cluster
  height cut-offs. A cut-off of zero still requires an exact match.
  Recheck the order of tree edges before calculating distances.
- Export complete focal designs in observation order to protect
  covariance estimates and QNCV fits. Preserve which folds are sampled
  and omit the sampling field when all folds are selected. Require each
  observation to have its own assessment fold when requesting raw
  jackknife covariance.
  [`validate_nei()`](https://gavinsimpson.github.io/naboer/reference/validate_nei.md)
  now also flags complete focal folds in the wrong order and explicit
  samples of all folds in lists supplied directly.
- Preserve geometry type and coordinate precision when reusing spatial
  neighbourhoods. Include neighbours exactly at the spatial radius in
  both directions, using the distance reported by sf. Fold plots use the
  active geometry column.
- Keep square grid edges fixed when sites are removed, including when
  the cell width is a fraction of a unit. For points, estimate the
  memory needed for square grid edges without counting unused polygons.
- Report an error when a column selection matches nothing. This prevents
  accidental splits within groups or pooling across series and domains.
  [`vfold_folds()`](https://gavinsimpson.github.io/naboer/reference/vfold_folds.md)
  also rejects `v = NULL`.
- Keep cubble source row identifiers aligned when temporal conversion
  sorts observations, so rsample import rejects splits indexed in a
  different order. Preserve measurements named `geometry`, the original
  site geometry, matrix columns and the declared coordinate reference
  system. Report conflicting site and observation values instead of
  dropping a column.
- Preserve time of day and fractional seconds under calendar shifts. Use
  the initial span’s daylight-saving rules for the first forecast
  origin. Retain partial days when mixing elapsed and calendar spans,
  keep valid forecasts after a month-end adjustment, and avoid resolving
  unused times past the data. Account for rounding at elapsed window,
  block and forecast boundaries, including subsecond intervals at modern
  dates. Explicit forecast cut-offs remain exact.
