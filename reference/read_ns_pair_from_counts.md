# Read Counts and Calculate a Spatial Signature Score

Read Counts and Calculate a Spatial Signature Score

## Usage

``` r
read_ns_pair_from_counts(
  count_path,
  coord_path,
  stress.genes,
  score.name = "StressScore",
  ...
)
```

## Arguments

- count_path:

  Path to a CSV matrix with genes in rows.

- coord_path:

  Path to a CSV coordinate table with locations in rows.

- stress.genes:

  Signature genes passed to \[AddStressScore()\].

- score.name:

  Name of the score row.

- ...:

  Additional arguments passed to \[AddStressScore()\].

## Value

A list with \`score\` and \`coords\` components.
