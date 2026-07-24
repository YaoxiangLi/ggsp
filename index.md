# `{ggsp}`

## Installation

You can install the development version of
[ggsp](https://yaoxiangli.github.io/ggsp/) like so:

``` r

# FILL THIS IN! HOW CAN PEOPLE INSTALL YOUR DEV PACKAGE?
```

## Run

You can launch the application by running:

``` r

ggsp::run_app()
```

## About

You are reading the doc about version : 0.0.0.9000

This README has been compiled on the

``` r

Sys.time()
#> [1] "2025-06-27 15:35:06 EDT"
```

Here are the tests results and package coverage:

``` r

devtools::check(quiet = TRUE)
#> ℹ Loading ggsp
#> ── R CMD check results ──────────────────────────────────── ggsp 0.0.0.9000 ────
#> Duration: 15.8s
#> 
#> 0 errors ✔ | 0 warnings ✔ | 0 notes ✔
```

``` r

covr::package_coverage()
#> ggsp Coverage: 94.05%
#> R/run_app.R: 0.00%
#> R/app_config.R: 100.00%
#> R/app_ui.R: 100.00%
#> R/golem_utils_server.R: 100.00%
#> R/golem_utils_ui.R: 100.00%
```
