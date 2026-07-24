# Build Single Panel

One ggplot for a single variable in ggspData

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

  ggspData

- var:

  variable name (in obj\$values)

- map_fn:

  aesthetic mapping function

- point_params:

  list(size, alpha, color, etc.)

- title_size:

  size of ggtitle
