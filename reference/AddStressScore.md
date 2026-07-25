# Add Gene-Signature Scores to an Expression Matrix

For each signature, genes are compared with expression-matched control
genes. The resulting score is appended as a new row.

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

  Numeric matrix with genes in rows and samples in columns.

- stress.genes:

  A character vector or a named list of character vectors.

- name:

  Row name used when \`stress.genes\` is a vector.

- nbin:

  Number of expression bins.

- ctrl:

  Number of control genes sampled for each signature gene.

- seed:

  Optional random seed.

## Value

The input matrix with one row added for each usable signature.
