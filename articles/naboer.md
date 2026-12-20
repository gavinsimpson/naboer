# Assessment, omission and prediction targets

How smooth a curve would you use to estimate the water level in the
middle of a five-year gap in the record? To mimic that prediction task,
leave out the year to be predicted and the two years on either side,
then score the prediction for the middle year.

## Fit a model with mgcv

``` r

library("naboer")
library("tibble")
library("mgcv")
library("datasets")

have_gratia <- requireNamespace("gratia", quietly = TRUE)
if (have_gratia) {
  library("gratia")
  library("ggplot2")
}
```

R includes annual measurements of Lake Huron water levels from 1875 to
1972. Use the calendar year as the model predictor and the start of each
year as the index for constructing folds. The recorded levels are in
feet. [Lake Huron data
documentation](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/LakeHuron.html).

``` r

year <- as.integer(time(LakeHuron))
lake <- tibble(
  year = year,
  date = as.Date(sprintf("%d-01-01", year)),
  level = as.numeric(LakeHuron)
)
```

Create one fold per year with a window that reaches two calendar years
before and after the target. Near the ends of the record it includes
only the neighbours that are available.

``` r

lake_folds <- neighbourhoods(lake,
  id = year, index = date,
  temporal = temporal_window(time_span(2, "years", type = "calendar"))
)
```

Check the fold for 1925. The **assessment** is the year whose prediction
is scored. The **omission** includes the assessment year and its
neighbours, 1923 to 1927. The remaining years make up the **analysis**
data used for fitting that fold.

``` r

target <- match(1925L, lake$year)
lake$year[assessment_indices(lake_folds, folds = target)[[1]]]
#> [1] 1925
lake$year[omission_indices(lake_folds, folds = target)[[1]]]
#> [1] 1923 1924 1925 1926 1927
```

We score all 98 years. At the ends of the record we have fewer years to
leave out. To score only complete five-year gaps, restrict the targets
to 1877 through 1970. That changes the prediction task by excluding the
years at either end.

Use
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
to tell mgcv which rows to leave out and which to score. Pass the result
to [`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) as `nei` and set
`method = "NCV"` to choose smoothness by neighbourhood cross-validation.
The same folds work for its quadratic variant, `method = "QNCV"`.

Keep the rows in the same order when you fit the model. We specified
`id = year`, so
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
can check the years against the modelling data. If you change the
observations, rebuild the folds.

``` r

lake_nei <- as_nei(lake_folds, data = lake)
```

``` r

lake_ncv <- gam(level ~ s(year, k = 20),
  data = lake, method = "NCV", nei = lake_nei, na.action = na.fail
)
```

Fit the same model with `nei` omitted. With `method = "NCV"`, mgcv then
leaves out only the year it scores. Both final fits use the full record,
with the smoothing parameter chosen by their respective criteria.

``` r

lake_loo <- gam(level ~ s(year, k = 20),
  data = lake, method = "NCV", na.action = na.fail
)
```

Use gratia to compare the effective degrees of freedom (EDF) of the two
smooths. The fit selected with the five-year window has lower EDF and
follows broader changes in water level.

``` r

tibble(
  criterion = c("Leave-one-out", "Five-year window"),
  effective_degrees_of_freedom = c(edf(lake_loo)$.edf, edf(lake_ncv)$.edf)
)
#> # A tibble: 2 × 2
#>   criterion        effective_degrees_of_freedom
#>   <chr>                                   <dbl>
#> 1 Leave-one-out                           16.8 
#> 2 Five-year window                         2.07
```

Use
[`add_fitted()`](https://gavinsimpson.github.io/gratia/reference/add_fitted.html)
to attach the fitted values to their years for plotting.

``` r

lake_curves <- rbind(
  transform(add_fitted(lake, lake_loo, value = "fitted_level"),
    criterion = "Leave-one-out"
  ),
  transform(add_fitted(lake, lake_ncv, value = "fitted_level"),
    criterion = "Five-year window"
  )
)
```

Overlay the two fitted curves on the observed water levels.

``` r

ggplot(lake, aes(x = year)) +
  geom_point(aes(y = level), colour = "grey50", size = 1.2) +
  geom_line(
    data = lake_curves,
    aes(y = fitted_level, colour = criterion, linetype = criterion),
    linewidth = 0.8
  ) +
  scale_colour_manual(values = c(
    "Five-year window" = "#0072B2", "Leave-one-out" = "#D55E00"
  )) +
  labs(x = "Year", y = "Water level (feet)", colour = NULL, linetype = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
```

![Observed annual water levels at Lake Huron and two fitted curves. The
curve selected with the five-year window follows broader changes than
the leave-one-out curve.](naboer_files/figure-html/lake-curves-1.png)

Use `method = "QNCV"` for mgcv’s quadratic approximation to the score.
For a Gaussian model with the identity link, as above, the loss is
already quadratic. [mgcv NCV
documentation](https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/NCV.html).

You can also use naboer to choose smoothness for [soil moisture over
time](https://gavinsimpson.github.io/naboer/articles/temporal.html#choose-smoothness-for-a-time-series),
[daily maximum temperature across weather
stations](https://gavinsimpson.github.io/naboer/articles/spatial.html#choose-smoothness-for-spatial-data)
and [carbon dioxide uptake by
plants](https://gavinsimpson.github.io/naboer/articles/ecological.html#predict-carbon-dioxide-uptake-for-a-new-plant).

## Inspect a fold

Create eight observations in time order. We will score rows 3 and 6 in
separate folds, leaving out one extra row on either side of each target.

``` r

x <- tibble(time = 1:8, y = c(1, 2, 2, 4, 3, 5, 7, 6))
```

Use
[`custom_folds()`](https://gavinsimpson.github.io/naboer/reference/custom_folds.md)
to specify the two sets of row numbers for each fold.

``` r

folds <- custom_folds(x, assessment = list(3L, 6L), omission = list(2:4, 5:7))
```

The fold table shows how many rows are in each set. The `n_buffer`
column counts the extra omissions. They appear as `buffer_size` in
[`summary()`](https://rdrr.io/r/base/summary.html) and as `omitted` in
plots.

``` r

as_tibble(folds)
#> # A tibble: 2 × 6
#>   fold  n_assessment n_omission n_analysis n_buffer omitted_fraction
#>   <chr>        <dbl>      <dbl>      <dbl>    <dbl>            <dbl>
#> 1 1                1          3          5        2            0.375
#> 2 2                1          3          5        2            0.375
```

Inspect the row numbers for the first fold. Row 3 is scored, rows 2 and
4 are also left out, and rows 1 and 5 to 8 are used for fitting.

``` r

assessment_indices(folds, folds = 1)
#> [[1]]
#> [1] 3
omission_indices(folds, folds = 1)
#> [[1]]
#> [1] 2 3 4
analysis_indices(folds, folds = 1)
#> [[1]]
#> [1] 1 5 6 7 8
```

## Choose a design for the prediction task

Start with where, when or for whom the predictions will be made. The
table shows common starting points. The [fold design
schematics](https://gavinsimpson.github.io/naboer/articles/fold-designs.md)
show which observations each design uses for fitting and scoring.

| Prediction task | Design to consider |
|----|----|
| New observations from already sampled units | Leave-one-out or random V-fold, if neighbours in training reflect how predictions will be made |
| Predictions with no nearby training observations | Leave out a neighbourhood around each target, or add a buffer around each held-out block |
| New locations in the sampled region | Hold out spatial blocks |
| New periods | Hold out temporal blocks |
| Future observations given data available at the time | Use forecast origins, a horizon and, if needed, a gap |
| New groups | Hold out entire groups or combinations of grouping levels |
| New environments | Hold out groups defined by environmental predictors |
| New taxa | Hold out clades, distance-based blocks or neighbourhoods on a phylogenetic tree |

Spatial and temporal blocks can also separate the environmental
conditions of the training and assessment data. Larger errors may then
reflect the difficulty of predicting under unfamiliar conditions. Choose
a design that represents the range of conditions you expect to predict
in. For neighbourhood designs, choose the radius using knowledge of the
system or a separate analysis of dependence. Check that the model can be
fitted and can make the required predictions in each fold, especially if
assessment rows contain factor levels absent from training.

Use a key to identify repeated units or series. Use `.by` when the data
contain independent domains and automatically generated neighbourhoods
should stay within each domain. Custom fold membership and existing
exclusions are kept as supplied. A V-fold design can allocate whole
blocks from several domains to the same fold. When forecasting,
observations from other domains, including later observations, can
remain available for fitting. Define domains according to which
information would actually be available when making the prediction.

## Use the folds with mgcv

The [fold
diagrams](https://gavinsimpson.github.io/naboer/articles/fold-designs.html#what-nei-tells-mgcv)
show how mgcv reads the row numbers in `nei`. Each time you assess a
row, its score contributes to the criterion. Rows assessed more than
once get more weight.

Without an explicit `id`, `as_nei(folds, data = x)` checks only the row
count. You need at least two folds to fit with mgcv. For a single fold,
use the row numbers to fit and score the model yourself.

### Fold order and smoothness

When each observation is assessed once in a fold of its own,
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
puts the folds in data row order and updates any sample indices. In mgcv
1.9-5, changing the order can change the standard errors. The
development version we tested (SVN r8687) fixed that problem. A separate
issue can still change the smoothness chosen by QNCV in a Gaussian
location-scale model
([`gaulss()`](https://rdrr.io/pkg/mgcv/man/gaulss.html)) when `gamma`
differs from 1.

For grouped, partial or repeated assessments,
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
keeps the supplied fold order. If you use
[`gaulss()`](https://rdrr.io/pkg/mgcv/man/gaulss.html) with one of these
designs, check that reordering whole folds leaves the score and fitted
model unchanged. We also found problems with offsets and models with one
smoothing parameter in
[`gaulss()`](https://rdrr.io/pkg/mgcv/man/gaulss.html). For a Tweedie
model using [`tw()`](https://rdrr.io/pkg/mgcv/man/Tweedie.html), NCV
failed with `gamma = 1.2`. These examples depend on the model and the
version of mgcv. Checking the fold indices alone cannot detect them.

### Sample folds in bam

[`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) supports NCV with
`discrete = TRUE`. To choose smoothness with a sample of folds, keep the
full design and pass `sample` to
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md).
The [Mauna Loa
example](https://gavinsimpson.github.io/naboer/articles/performance.html#fitting-with-sampled-neighbourhoods)
fits a trend and seasonal cycle using this approach.

Some versions of [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html)
reserve space for only one residual per observation. By default,
[`as_nei()`](https://gavinsimpson.github.io/naboer/reference/as_nei.md)
and
[`validate_nei()`](https://gavinsimpson.github.io/naboer/reference/validate_nei.md)
stop if [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) would score
more folds than there are observations. The check counts folds after
sampling. For example, five-fold cross-validation repeated ten times
gives 50 folds, even though each row is assessed ten times.

If you have more folds than rows, either select a sample for
[`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) or use
`as_nei(folds, target = "gam")` to score all folds with
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html). Keep that list for
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) only. Build folds on
the rows you will fit and use `na.action = na.fail` so missing values
cannot silently change the number or order of rows.

### Covariance and standard errors

Wood’s dependence-adjusted covariance assumes one assessment fold per
observation, reciprocal neighbourhoods, and negligible residual
correlation outside each neighbourhood. Reciprocity means that whenever
row `j` is in row `i`’s neighbourhood, row `i` is also in row `j`’s.
Asymmetric windows can still define a cross-validation score.

Even a month on each side can give one-way pairs. From 30 March a month
back reaches 29 February. From 29 February a month ahead reaches only 29
March. Check the actual rows before interpreting the standard errors.

``` r

dates <- data.frame(day = as.Date(c("2024-02-29", "2024-03-30", "2024-05-01")))
month <- time_span(1, "months", "calendar")
check_reciprocity(neighbourhoods(dates, index = day, temporal = temporal_window(month)))
#> $one_way
#> [1] 1
#> 
#> $examples
#> # A tibble: 1 × 2
#>   assessed omitted
#>      <int>   <int>
#> 1        2       1
```

To request raw jackknife covariance in
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) with
`jackknife = TRUE`, assess each observation once in a fold that scores
it alone. The fold can still omit neighbours.

In mgcv 1.9-5, the default dependence-adjusted covariance in
[`gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) can count a model
offset twice. Use `as_nei(folds, jackknife = FALSE)` if standard
Bayesian covariance is appropriate for your model. This setting has no
effect on [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html).

In discrete [`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html), even
reciprocal neighbourhoods can give a covariance matrix with negative
eigenvalues and missing prediction standard errors. The [Mauna Loa
example](https://gavinsimpson.github.io/naboer/articles/performance.html#fitting-with-sampled-neighbourhoods)
shows how to check both. In mgcv 1.9-5 a sample of one fold can also
trigger a warning about taking a maximum over an empty set.

[`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) applies NCV to a
penalised linear approximation of the model. An exact non-Gaussian refit
uses the full loss function. The implementation in
[`bam()`](https://rdrr.io/pkg/mgcv/man/bam.html) is designed for small
neighbourhoods and can be expensive when folds omit large blocks. [mgcv
NCV
documentation](https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/NCV.html),
[mgcv bam
documentation](https://stat.ethz.ch/R-manual/R-devel/library/mgcv/html/bam.html).

## Check the approximation for large omissions

For non-quadratic loss functions, NCV approximates what happens to the
fitted model when observations are left out. QNCV also uses a quadratic
approximation to the score, which keeps the criterion finite for
supported models. The two methods can differ in how closely they match
an exact refit. Wood’s accuracy result as sample size increases assumes
the neighbourhood size stays fixed. Check accuracy separately for
designs that omit large blocks or much of the future record at each
forecast origin.

The repository’s benchmark compares both criteria with exact refits. It
tries three smoothing parameters (0.02, 0.2 and 2) on each of three
simulated datasets. At each value it keeps the basis and penalty fixed
across refits. The columns `exact_best_sp`, `NCV_best_sp` and
`QNCV_best_sp` show which of the three values gives the smallest score
for each method. A finer search could choose a different value.
[Approximation
script](https://github.com/gavinsimpson/naboer/blob/main/benchmarks/approximation.R).

With 120 observations, both methods chose the same value as exact refits
in all 24 Gaussian comparisons (three datasets and eight window sizes).
For the Poisson models, NCV agreed in 23 of 24 comparisons and QNCV in
18 of 24.

For 120 observations, seed 20261017 and a smoothing parameter of 0.2,
relative differences in the Gaussian scores were below `1e-12`. In the
Poisson example, the differences varied with the radius of the temporal
window.

| Temporal radius | Maximum omitted fraction | NCV relative criterion error | QNCV relative criterion error |
|---:|---:|---:|---:|
| 7 | 12.5% | 0.23% | 0.47% |
| 15 | 25.8% | 6.04% | 15.10% |
| 30 | 50.8% | 0.37% | 25.37% |
| 48 | 80.8% | 15.36% | 68.98% |

These results describe one simulated data set. The error can rise or
fall as the window gets wider, and an accurate total score can hide
discrepancies in individual predictions. The script also checks whether
refits converge and records the largest NCV prediction difference on the
scale of the model’s linear predictor. For your own model, compare both
scores and predictions across representative folds and smoothing
parameters. If the approximation is unsuitable, pass the folds and the
original observations to
[`as_rset()`](https://gavinsimpson.github.io/naboer/reference/as_rset.md)
for explicit refitting.

## References

Roberts et al. (2017), *Cross-validation strategies for data with
temporal, spatial, hierarchical, or phylogenetic structure*, Ecography
40, 913–929.
[doi:10.1111/ecog.02881](https://doi.org/10.1111/ecog.02881).

Wood (2026), *On Neighbourhood Cross Validation*, Statistical Science
41, 827–846.
[doi:10.1214/25-STS1015](https://doi.org/10.1214/25-STS1015).
