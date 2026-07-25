# ggsp

[![R-CMD-check](https://github.com/YaoxiangLi/ggsp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/YaoxiangLi/ggsp/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/YaoxiangLi/ggsp/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/YaoxiangLi/ggsp/actions/workflows/pkgdown.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

`ggsp` makes spatial scatter plots from ordinary data frames. The core
API is not tied to Visium, transcriptomics, or any particular coordinate
convention.

## Installation

``` r

# install.packages("pak")
pak::pak("YaoxiangLi/ggsp")
```

## Generic spatial plotting

``` r

library(ggsp)

set.seed(1)
spots <- expand.grid(column = 1:12, row = 1:8)
spots$signal <- with(spots, sin(column / 2) + cos(row / 3))
spots$region <- ifelse(spots$column <= 6, "left", "right")

plot_spatial(
  spots,
  x = "column",
  y = "row",
  colour = "signal",
  facet = "region",
  reverse_y = TRUE,
  size = 3
)
```

For reusable coordinate metadata, create an explicit spatial object:

``` r

spatial <- ggsp_data(spots, x = "column", y = "row")
plot_spatial(spatial, colour = "region", size = 3)
```

The older
[`new_ggspData()`](https://yaoxiangli.github.io/ggsp/reference/new_ggspData.md),
[`build_panel()`](https://yaoxiangli.github.io/ggsp/reference/build_panel.md),
and
[`plot_ggsp()`](https://yaoxiangli.github.io/ggsp/reference/plot_ggsp.md)
interfaces remain available for existing workflows.
