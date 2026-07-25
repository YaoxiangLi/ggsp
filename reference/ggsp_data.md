# Create a Spatial Data Object

\`ggsp_data()\` records which columns contain spatial coordinates while
keeping every other column available for colour, shape, and faceting. It
accepts a single data frame or joins a coordinate table to a separate
value table.

## Usage

``` r
ggsp_data(
  data,
  x = "x",
  y = "y",
  key = NULL,
  values = NULL,
  join = c("inner", "left")
)
```

## Arguments

- data:

  A data frame containing coordinates, or the coordinate table when
  \`values\` is supplied.

- x, y:

  Names of the coordinate columns.

- key:

  Optional key column used to join \`data\` and \`values\`.

- values:

  Optional data frame containing measurements.

- join:

  One of \`"inner"\` or \`"left"\`.

## Value

An object of class \`ggsp_data\`.
