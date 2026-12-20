# Specify a phylogenetic neighbourhood

Distances use branch lengths between observed taxa, not distances
between replicated observation rows. Unused tree tips are allowed.
Radius searches use the taxa in each domain. Clustering uses all
observed taxa. The `naboer.max_bytes` estimate includes the pruned
tree's internal nodes and two tip matrices. Temporary copies can require
additional memory.

## Usage

``` r
phylogenetic_window(tree, taxon, radius)
```

## Arguments

- tree:

  An `ape` phylogenetic tree with finite, nonnegative branch lengths.

- taxon:

  Column containing tree tip labels, using tidy selection.

- radius:

  Inclusive patristic distance threshold.

## Value

A phylogenetic window specification for
[`neighbourhoods()`](https://gavinsimpson.github.io/naboer/reference/neighbourhoods.md).

## Examples

``` r
tree <- ape::read.tree(text = "((a:1,b:1):2,(c:1,d:1):2);")
x <- data.frame(species = letters[1:4])
w <- phylogenetic_window(tree, species, radius = 2)
omission_indices(neighbourhoods(x, phylogenetic = w), 1)
#> [[1]]
#> [1] 1 2
#> 
```
