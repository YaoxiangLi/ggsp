#' Build One Spatial Panel
#'
#' `build_panel()` is the backward-compatible single-variable interface. It
#' delegates to [plot_spatial()], so it also works with objects created by
#' [ggsp_data()].
#'
#' @param obj A `ggsp_data` object.
#' @param var Name of the column to map to colour.
#' @param map_fn Optional colour-scale function. The legacy default is
#'   [map_continuous()].
#' @param point_params Named list passed to `ggplot2::geom_point()`.
#' @param title_size Plot-title size.
#' @return A `ggplot` object.
#' @export
build_panel <- function(obj,
                        var,
                        map_fn = map_continuous,
                        point_params = list(size = 0.5),
                        title_size = 10) {
  object <- as_ggsp_data(obj)
  if (!var %in% names(object$data)) {
    stop("Column `", var, "` was not found.", call. = FALSE)
  }

  panel <- plot_spatial(
    object,
    colour = var,
    add_colour_scale = is.null(map_fn),
    point_args = point_params,
    title = var
  )

  if (!is.null(map_fn)) {
    panel <- panel + map_fn(object$data[[var]], name = var)
  }

  panel + ggplot2::theme(
    plot.title = ggplot2::element_text(size = title_size, hjust = 0.5)
  )
}
