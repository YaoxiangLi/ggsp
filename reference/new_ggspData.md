# Legacy Spatial Data Constructor

This compatibility wrapper joins coordinate and value tables. New code
can call \[ggsp_data()\] directly.

## Usage

``` r
new_ggspData(coords, values, key = "spot", x = "x", y = "y")
```

## Arguments

- coords:

  A data frame containing the key and coordinate columns.

- values:

  A data frame containing the key and measurement columns.

- key, x, y:

  Column names used for the join and coordinates.

## Value

An object of class \`ggsp_data\`.
