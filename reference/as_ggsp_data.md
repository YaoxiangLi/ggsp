# Convert Input to a Spatial Data Object

Convert Input to a Spatial Data Object

## Usage

``` r
as_ggsp_data(data, x = "x", y = "y", key = NULL)
```

## Arguments

- data:

  A data frame containing coordinates, or the coordinate table when
  \`values\` is supplied.

- x, y:

  Names of the coordinate columns.

- key:

  Optional key column used to join \`data\` and \`values\`.

## Value

An object of class \`ggsp_data\`.
