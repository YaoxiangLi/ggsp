# Plot nutrient stress maps across patients or per patient across stresses

Plot nutrient stress maps across patients or per patient across stresses

## Usage

``` r
plot_nutrient_stress(
  ns_list,
  out_dir,
  mode = c("stress", "patient", "sample"),
  dot_size = 0.2,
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
  palette = "viridis"
)
```

## Arguments

- ns_list:

  Named list of list(score=matrix, coords=data.frame), or if
  multi_list=TRUE a named list of such ns_list objects

- out_dir:

  Directory to save PDFs

- mode:

  Character: "stress" (one PDF per stress across patients), "patient" or
  "sample" (one PDF per patient across stresses)

- dot_size:

  Point size

- alpha:

  Point alpha

- zscore:

  Logical: z-transform scores per stress or per patient

- ncol:

  Number of cols in layout (ignored when multi_list=TRUE)

- width:

  Width in inches per col

- height:

  Height in inches per row

- dpi:

  Output DPI

- multi_list:

  Logical: if TRUE, treat ns_list as a list of ns_list's, plot each with
  ncol=1 and then combine side-by-side

- pdf_width:

  customize the pdf width

- pdf_height:

  customize the pdf height

- reverse_y:

  Logical: reverse y-axis for the spatial maps

- palette:

  Name of viridis palette ("viridis", "plasma", "magma", "inferno",
  "cividis") or a custom vector of colors for gradient scale.
