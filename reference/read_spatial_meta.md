# Read All Spatial Metadata

Scan deconvolution & nutrient‐stress folders into one table

## Usage

``` r
read_spatial_meta(
  ct_dir,
  ns_score_dir,
  ns_coord_dir,
  exclude_pt = c("Pt-1B", "Pt-9C")
)
```

## Arguments

- ct_dir:

  cell‐type CSV root

- ns_score_dir:

  nutrient‐stress score CSVs

- ns_coord_dir:

  nutrient‐stress coord CSVs

- exclude_pt:

  PT_IDs to drop
