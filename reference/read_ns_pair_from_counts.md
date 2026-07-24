# Read one pair of (count‐matrix + coords), compute stress score on the fly

Read one pair of (count‐matrix + coords), compute stress score on the
fly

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

  Path to counts CSV (genes × barcodes)

- coord_path:

  Path to coords CSV (barcodes × x,y)

- stress.genes:

  Character vector of stress genes

- score.name:

  Name of the new stress‐score row

- ...:

  Passed to AddStressScore()

## Value

A list(score=1×barcodes matrix, coords=data.frame)
