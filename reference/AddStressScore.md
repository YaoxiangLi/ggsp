# Calculate and append one or more nutrient‐stress scores to a count matrix

Calculate and append one or more nutrient‐stress scores to a count
matrix

## Usage

``` r
AddStressScore(
  expr.mat,
  stress.genes,
  name = "StressScore",
  nbin = 25,
  ctrl = 100,
  seed = NULL
)
```

## Arguments

- expr.mat:

  Numeric matrix of expression (genes × samples).

- stress.genes:

  Either - a character vector of genes (in which case \`name\` gives its
  rowname), or - a \*\*named\*\* list of character vectors (one
  signature per element).

- name:

  If \`stress.genes\` is a vector, the row name to use (default
  "StressScore").

- nbin:

  Requested number of expression bins (default 25).

- ctrl:

  Number of control genes per stress gene (default 100).

- seed:

  Random seed for reproducibility.

## Value

The original matrix with one extra row per signature.
