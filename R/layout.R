#' @title Grid Layout
#' @export
grid_layout <- function(panels, ncol, nrow = NULL) {
  patchwork::wrap_plots(panels, ncol = ncol, nrow = nrow)
}

#' @title Design Layout
#' @export
design_layout <- function(panels, design) {
  patchwork::wrap_plots(panels, design = design)
}
