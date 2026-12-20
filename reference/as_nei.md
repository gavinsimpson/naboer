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
  data = NULL,
  target = NULL
)
```

## Arguments

- x:

  A `naboer_folds` object.

- sample:

  For `bam()`, give a positive count or a vector of input fold numbers.
  A single number always means a count.

- jackknife:

  Covariance setting for `gam()`. Leave it at `NULL` to use mgcv's
  default. To request raw jackknife covariance with `TRUE`, each
  observation must be assessed once, in a fold that scores it alone.

- max_bytes:

  Maximum estimated packed output size in bytes. Defaults to option
  `naboer.max_bytes`, or 1 GiB. Use `Inf` to disable the memory guard.

- data:

  Optional modelling data. If the folds specify `id` and that column is
  present, check the ordered IDs. Otherwise check only the number of
  rows. Supply the data in the order used to build the folds. For
  cubbles, use the unfolded observations returned by
  [`fold_data()`](https://gavinsimpson.github.io/naboer/reference/fold_data.md).

- target:

  The default (`NULL`) and `"bam"` both limit the number of folds scored
  after sampling to the number of observations. Set `target = "gam"` to
  score more folds with `gam()`. Omit `sample` in that case. The
  returned list does not record the target.

## Value

A plain list with `a`, `ma`, `d`, `md`, and optional settings.

## Details

When each observation is assessed once in a fold of its own, export puts
the folds in observation order and updates any sample indices. On some
mgcv versions the order can affect standard errors or the smoothness
chosen by QNCV in a location-scale model. Export preserves the order of
grouped, partial and repeated assessments.

If you select every fold, export omits `sample`. This avoids asking
`bam()` to reshuffle the folds when it already has the full set.

With mgcv 1.9-4, supply at least two explicit fold numbers to sample
when a fold leaves out several rows. From 1.9-5 you can also give the
number of folds to sample. In both cases `bam()` needs the full list of
neighbours, even though it scores only the folds in the sample.

The adjustment for dependence assumes each observation has a fold of its
own, neighbours are reciprocal and residual correlation beyond the
neighbourhood is negligible. Use
[`check_reciprocity()`](https://gavinsimpson.github.io/naboer/reference/check_reciprocity.md)
to check pairs. One-way neighbours can still be useful for choosing
smoothness.

In `gam()`, `jackknife = FALSE` selects standard Bayesian covariance,
which does not account for residual dependence. With mgcv 1.9-5 the
default adjustment can count an offset twice. The jackknife setting has
no effect on `bam()`. Even with reciprocal neighbours, check that
prediction standard errors from discrete `bam()` are finite and the
covariance matrix has no substantially negative eigenvalues. With mgcv
1.9-5 sampling just one fold can also give a warning about the maximum
of an empty vector.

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

repeated <- custom_folds(x, as.list(rep(1:6, 2)))
as_nei(repeated, target = "gam")
#> $a
#>  [1] 1 2 3 4 5 6 1 2 3 4 5 6
#> 
#> $ma
#>  [1]  1  2  3  4  5  6  7  8  9 10 11 12
#> 
#> $d
#>  [1] 1 2 3 4 5 6 1 2 3 4 5 6
#> 
#> $md
#>  [1]  1  2  3  4  5  6  7  8  9 10 11 12
#> 
as_nei(repeated, target = "bam", sample = c(1L, 3L, 8L))
#> $a
#>  [1] 1 2 3 4 5 6 1 2 3 4 5 6
#> 
#> $ma
#>  [1]  1  2  3  4  5  6  7  8  9 10 11 12
#> 
#> $d
#>  [1] 1 2 3 4 5 6 1 2 3 4 5 6
#> 
#> $md
#>  [1]  1  2  3  4  5  6  7  8  9 10 11 12
#> 
#> $sample
#> [1] 1 3 8
#> 
```
