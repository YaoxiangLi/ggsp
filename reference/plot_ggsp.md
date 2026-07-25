# Plot a Collection of Spatial Variables

Plot a Collection of Spatial Variables

## Usage

``` r
plot_ggsp(
  obj,
  vars,
  map_fn = map_continuous,
  point_params = list(size = 0.5),
  layout = list(type = "grid", ncol = 5),
  legend = "collect",
  out_file = NULL,
  width = 8,
  height = 6
)
```

## Arguments

- obj:

  A \`ggsp_data\` object.

- vars:

  Character vector of columns to plot.

- map_fn:

  A scale function or named list of scale functions.

- point_params:

  A point-argument list or a named list by variable.

- layout:

  Layout specification with \`type\`, \`ncol\`, \`nrow\`, or \`design\`.

- legend:

  Either \`"collect"\`, \`"keep"\`, or \`FALSE\`.

- out_file:

  Optional output path.

- width, height:

  Output dimensions in inches.

## Value

A patchwork object.
