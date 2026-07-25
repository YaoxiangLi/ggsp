# Plot Legacy Nutrient-Stress Data

This compatibility function preserves the historical nested-list
interface. For new workflows, use \`ggsp_data()\` and \`plot_spatial()\`
directly.

## Usage

``` r
plot_nutrient_stress(
  ns_list,
  discrete_colors = NULL,
  out_dir,
  mode = c("stress", "patient", "sample"),
  dot_size = NULL,
  alpha = 0.9,
  zscore = TRUE,
  ncol = 5,
  width = 2,
  height = 1.5,
  dpi = 150,
  multi_list = FALSE,
  pdf_width = NULL,
  pdf_height = NULL,
  reverse_y = FALSE,
  palette = "viridis",
  hex_expand = 1.02,
  legend_dot_size = 0.25,
  legend_title = "Z-score",
  na_color = "grey90"
)
```

## Arguments

- ns_list:

  Named list of entries with \`score\` and \`coords\`.

- discrete_colors:

  Optional named colours for categorical scores.

- out_dir:

  Directory for PDF output.

- mode:

  Create one file per \`"stress"\` or per \`"sample"\`/\`"patient"\`.

- dot_size, alpha:

  Point appearance.

- zscore:

  Standardize values within each variable.

- ncol:

  Maximum facet columns.

- width, height:

  Base dimensions in inches.

- dpi:

  Output resolution.

- multi_list:

  Flatten one additional grouping level.

- pdf_width, pdf_height:

  Optional final dimensions.

- reverse_y:

  Reverse image coordinates.

- palette:

  Continuous palette accepted by \[plot_spatial()\].

- hex_expand:

  Retained for compatibility with earlier hex layouts.

- legend_dot_size:

  Retained for compatibility with earlier legends.

- legend_title:

  Colour legend title.

- na_color:

  Colour used for missing values.

## Value

\`NULL\`, invisibly.
