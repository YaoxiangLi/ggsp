#' @title Plot ggspData Collection
#' @description Assemble arbitrary panels into one figure (optionally save)
#' @param obj ggspData
#' @param vars character vector of variables
#' @param map_fn single fn or named list mapping var→fn
#' @param point_params single list or named list var→list
#' @param layout list(type="grid"/"design", ncol, design, …)
#' @param legend "collect"/"keep"/FALSE
#' @param out_file optional PDF path
#' @param width,height numeric
#' @export
plot_ggsp <- function(obj, vars,
                      map_fn = map_continuous,
                      point_params = list(size=0.5),
                      layout = list(type="grid", ncol = 5),
                      legend = "collect",
                      out_file = NULL,
                      width = 8, height = 6) {
  panels <- lapply(vars, function(v) {
    mf <- if(is.list(map_fn)) map_fn[[v]] else map_fn
    pp <- if(is.list(point_params) && !is.null(point_params[[v]]))
      point_params[[v]] else point_params
    build_panel(obj, v, map_fn = mf, point_params = pp)
  })
  grob <- if (layout$type == "grid") {
    grid_layout(panels, ncol = layout$ncol, nrow = layout$nrow)
  } else {
    design_layout(panels, layout$design)
  }
  grob <- grob & patchwork::theme(legend.position = if (legend) "right" else "none")
  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, grob, width = width, height = height)
  }
  grob
}
