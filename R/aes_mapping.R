#' @title Continuous Color Mapping
#' @description Default color scale for numeric variables
#' @param var numeric vector
#' @param palette function (default viridis_c)
#' @param name legend title
#' @param ... Additional arguments passed to `palette`.
#' @export
map_continuous <- function(var,
                           palette = ggplot2::scale_color_viridis_c,
                           name = NULL, ...) {
  palette(name = name, ...)
}

#' @title Alpha Mapping
#' @description Default alpha scale for proportions [0,1]
#' @param name Legend title.
#' @param ... Additional arguments passed to the scale.
#' @return A ggplot2 scale.
#' @export
map_alpha <- function(name = "value", ...) {
  ggplot2::scale_alpha_continuous(name = name, limits = c(0,1), ...)
}
