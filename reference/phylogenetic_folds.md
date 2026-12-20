# Construct phylogenetic cross-validation folds

Supply `v` or `height` to cut complete-linkage clustering of patristic
distances. Ties are resolved in tree tip order, so rearranging the rows
of `data` leaves the clusters unchanged. Alternatively, provide
explicitly selected nonoverlapping clades of a rooted tree. A clade is a
tree node number or a character vector of all descendant tip labels.
Selected clades must cover all observed taxa.

## Usage

``` r
phylogenetic_folds(
  data,
  tree,
  taxon,
  v = NULL,
  height = NULL,
  clades = NULL,
  .by = NULL,
  id = NULL
)
```

## Arguments

- data:

  An observation data frame.

- tree:

  An `ape` phylogenetic tree with finite, nonnegative branch lengths.

- taxon:

  Column containing tree tip labels, using tidy selection.

- v:

  Number of patristic-distance clusters.

- height:

  Maximum complete-linkage cluster height.

- clades:

  A list of nodes or complete sets of descendant tip labels.

- .by:

  Columns defining independent domains.

- id:

  Optional unique observation identifier column.

## Value

A `naboer_folds` object with one fold per group of observations.

## Examples

``` r
tree <- ape::read.tree(text = "((a:1,b:1):2,(c:1,d:1):2);")
x <- data.frame(species = letters[1:4])
assessment_indices(phylogenetic_folds(x, tree, species, v = 2))
#> [[1]]
#> [1] 1 2
#> 
#> [[2]]
#> [1] 3 4
#> 
```
