#' @title Grid Layout
#' @param panels List of plot objects.
#' @param ncol,nrow Number of columns and rows.
#' @return A patchwork object.
#' @export
grid_layout <- function(panels, ncol, nrow = NULL) {
  patchwork::wrap_plots(panels, ncol = ncol, nrow = nrow)
}

#' @title Design Layout
#' @param panels List of plot objects.
#' @param design Patchwork design specification.
#' @return A patchwork object.
#' @export
design_layout <- function(panels, design) {
  patchwork::wrap_plots(panels, design = design)
}
