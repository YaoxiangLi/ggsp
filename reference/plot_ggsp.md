# Plot ggspData Collection

Assemble arbitrary panels into one figure (optionally save)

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

  ggspData

- vars:

  character vector of variables

- map_fn:

  single fn or named list mapping var→fn

- point_params:

  single list or named list var→list

- layout:

  list(type="grid"/"design", ncol, design, …)

- legend:

  "collect"/"keep"/FALSE

- out_file:

  optional PDF path

- width, height:

  numeric
