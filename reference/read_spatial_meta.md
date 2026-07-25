# Read Spatial Workflow Metadata

Scan deconvolution and nutrient-stress folders into one metadata table.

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

  Cell-type CSV root.

- ns_score_dir:

  Nutrient-stress score CSV directory.

- ns_coord_dir:

  Nutrient-stress coordinate CSV directory.

- exclude_pt:

  Patient identifiers to exclude.

## Value

A data frame containing discovered input files.
