# ggsp

[![R-CMD-check](https://github.com/YaoxiangLi/ggsp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/YaoxiangLi/ggsp/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/YaoxiangLi/ggsp/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/YaoxiangLi/ggsp/actions/workflows/pkgdown.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

`ggsp` creates spatial plots in the `ggplot2` ecosystem. It maps cell or
spot coordinates to a tissue view and can colour points by protein
abundance or cell type.

## Installation

Install the package from GitHub.

``` r

# install.packages("pak")
pak::pak("YaoxiangLi/ggsp")
```

## Quick start

Plot CD45 abundance at cell coordinates in a simulated spatial
proteomics sample.

``` r

library(ggsp)

cells <- expand.grid(x_um = seq(0, 80, by = 10), y_um = seq(0, 60, by = 10))
cells$CD45 <- with(cells, exp(-((x_um - 30)^2 + (y_um - 30)^2) / 500))

plot_spatial(cells, x = "x_um", y = "y_um", colour = "CD45", size = 3,
  title = "Spatial proteomics")
```

For reusable coordinate metadata, create an explicit spatial object:

``` r

spatial <- ggsp_data(cells, x = "x_um", y = "y_um")
plot_spatial(spatial, colour = "CD45", size = 3)
```

The older
[`new_ggspData()`](https://yaoxiangli.github.io/ggsp/reference/new_ggspData.md),
[`build_panel()`](https://yaoxiangli.github.io/ggsp/reference/build_panel.md),
and
[`plot_ggsp()`](https://yaoxiangli.github.io/ggsp/reference/plot_ggsp.md)
interfaces remain available for existing workflows.
