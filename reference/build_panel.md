# Build One Spatial Panel

\`build_panel()\` is the backward-compatible single-variable interface.
It delegates to \[plot_spatial()\], so it also works with objects
created by \[ggsp_data()\].

## Usage

``` r
build_panel(
  obj,
  var,
  map_fn = map_continuous,
  point_params = list(size = 0.5),
  title_size = 10
)
```

## Arguments

- obj:

  A \`ggsp_data\` object.

- var:

  Name of the column to map to colour.

- map_fn:

  Optional colour-scale function. The legacy default is
  \[map_continuous()\].

- point_params:

  Named list passed to \`ggplot2::geom_point()\`.

- title_size:

  Plot-title size.

## Value

A \`ggplot\` object.
