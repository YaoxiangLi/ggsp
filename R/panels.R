#' @title Build Single Panel
#' @description One ggplot for a single variable in ggspData
#' @param obj ggspData
#' @param var variable name (in obj$values)
#' @param map_fn aesthetic mapping function
#' @param point_params list(size, alpha, color, etc.)
#' @param title_size size of ggtitle
#' @export
build_panel <- function(obj, var,
                        map_fn = map_continuous,
                        point_params = list(size=0.5),
                        title_size = 10) {
  df <- merge(obj$coords, obj$values[, c("spot", var)], by="spot")
  p <- ggplot2::ggplot(df, ggplot2::aes_string("x", "y", color = var))
  p <- p + do.call(ggplot2::geom_point, point_params)
  p <- p + map_fn(df[[var]], name = var)
  p + ggplot2::coord_fixed() +
    ggplot2::theme_void() +
    ggplot2::ggtitle(var) +
    ggplot2::theme(plot.title = ggplot2::element_text(size=title_size, hjust=0.5))
}
