# Export mgcv neighbourhood structures

Use the result as the `nei` argument in
[`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) or
[`mgcv::bam()`](https://rdrr.io/pkg/mgcv/man/bam.html). If you score a
row in three folds, it contributes to the score three times. Export
needs at least two folds. To refit a single fold, use
[`analysis_indices()`](https://gavinsimpson.github.io/naboer/reference/assessment_indices.md)
and
[`assessment_indices()`](https://gavinsimpson.github.io/naboer/reference/assessment_indices.md)
or
[`as_rset()`](https://gavinsimpson.github.io/naboer/reference/as_rset.md).

## Usage

``` r
as_nei(
  x,
  sample = NULL,
  jackknife = NULL,
  max_bytes = getOption("naboer.max_bytes", 1024^3),
  data = NULL
)
```

## Arguments

- x:

  A `naboer_folds` object.

- sample:

  Optional bam sampling specification: one positive count, or a vector
  of input fold numbers. A length-one value always means a count.

- jackknife:

  Optional logical gam covariance setting. `NULL` preserves mgcv's
  default by omitting the field. On versions that require focal folds in
  observation order, `TRUE` requires exactly one singleton assessment
  fold per observation.

- max_bytes:

  Maximum estimated packed output size in bytes; defaults to option
  `naboer.max_bytes`, or 1 GiB. Use `Inf` to disable the memory guard.

- data:

  Optional modelling data. If the folds specify `id` and that column is
  present, check the ordered IDs. Otherwise check only the number of
  rows. Supply the data in the observation order used to build the
  folds. For cubbles, use the unfolded observations returned by
  [`fold_data()`](https://gavinsimpson.github.io/naboer/reference/fold_data.md).

## Value

A plain list with `a`, `ma`, `d`, `md`, and optional settings.

## Details

Before mgcv 1.9-7, when each row has a fold of its own, export puts the
folds in observation order for covariance calculations. It updates the
sample numbers to match and omits `sample` if you select all folds.

With mgcv 1.9-4, supply at least two explicit fold numbers to sample
when a fold leaves out several rows. From 1.9-5 you can also give the
number of folds to sample. In both cases `bam()` needs the full list of
neighbours, even though it scores only the folds in the sample.

The adjustment for dependence assumes each observation has a fold of its
own, neighbours are reciprocal and residual correlation beyond the
neighbourhood is negligible. Use
[`check_reciprocity()`](https://gavinsimpson.github.io/naboer/reference/check_reciprocity.md)
to check pairs. One-way neighbours can still be useful for choosing
smoothness. In `gam()`, `jackknife = FALSE` selects standard Bayesian
covariance, which does not account for residual dependence. With mgcv
1.9-5 the default adjustment can count an offset twice. In discrete
`bam()`, check that prediction standard errors are finite and the
covariance matrix has no substantially negative eigenvalues. Sampling
just one fold can give a warning when mgcv takes the maximum of an empty
vector.

## Examples

``` r
x <- data.frame(time = 1:6, y = c(1, 3, 2, 4, 6, 5))
f <- neighbourhoods(x, index = time, temporal = temporal_window(time_span(1)))
assessment_indices(f, 3)
#> [[1]]
#> [1] 3
#> 
omission_indices(f, 3)
#> [[1]]
#> [1] 2 3 4
#> 
as_nei(f, data = x)
#> $a
#>  [1] 1 2 1 2 3 2 3 4 3 4 5 4 5 6 5 6
#> 
#> $ma
#> [1]  2  5  8 11 14 16
#> 
#> $d
#> [1] 1 2 3 4 5 6
#> 
#> $md
#> [1] 1 2 3 4 5 6
#> 
```
