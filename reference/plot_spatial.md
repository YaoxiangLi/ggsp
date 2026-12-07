# Plot Spatial Data with ggplot2

Create a spatial scatter plot from any data frame. Coordinates and
aesthetics are selected by column name, so the function is not tied to a
specific assay, organism, or spatial platform.

## Usage

``` r
plot_spatial(
  data,
  x = NULL,
  y = NULL,
  colour = NULL,
  color = NULL,
  shape = NULL,
  facet = NULL,
  size = 1.5,
  alpha = 0.9,
  stroke = 0.5,
  palette = "viridis",
  discrete_palette = NULL,
  na_colour = "grey90",
  add_colour_scale = TRUE,
  reverse_y = FALSE,
  fixed = TRUE,
  point_args = list(),
  title = NULL
)
```

## Arguments

- data:

  A data frame or \`ggsp_data\` object.

- x, y:

  Coordinate column names. For a \`ggsp_data\` object, its recorded
  coordinate columns are used unless these arguments are supplied.

- colour, color:

  Optional column mapped to point colour. \`color\` is an alias for
  \`colour\`.

- shape:

  Optional column mapped to point shape.

- facet:

  Optional character vector of columns used for faceting.

- size, alpha, stroke:

  Point appearance.

- palette:

  Continuous palette. Supply a viridis option name, a vector of colours,
  or a scale function.

- discrete_palette:

  Optional named vector for discrete values.

- na_colour:

  Colour used for missing values.

- add_colour_scale:

  Add an automatic colour scale. Compatibility wrappers can disable this
  before adding a custom scale.

- reverse_y:

  Reverse the vertical axis, as commonly needed for image coordinates.

- fixed:

  Use an equal aspect ratio.

- point_args:

  Additional arguments passed to \`ggplot2::geom_point()\`.

- title:

  Optional plot title.

## Value

A \`ggplot\` object.

## Examples

``` r
cells <- expand.grid(x_um = seq(0, 80, by = 10), y_um = seq(0, 60, by = 10))
cells$CD45 <- with(cells, exp(-((x_um - 30)^2 + (y_um - 30)^2) / 500))

plot_spatial(cells, x = "x_um", y = "y_um", colour = "CD45", size = 3,
  title = "Spatial proteomics")
```
