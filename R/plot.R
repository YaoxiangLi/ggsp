#' Plot Spatial Data with ggplot2
#'
#' Create a spatial scatter plot from any data frame. Coordinates and
#' aesthetics are selected by column name, so the function is not tied to a
#' specific assay, organism, or spatial platform.
#'
#' @param data A data frame or `ggsp_data` object.
#' @param x,y Coordinate column names. For a `ggsp_data` object, its recorded
#'   coordinate columns are used unless these arguments are supplied.
#' @param colour,color Optional column mapped to point colour. `color` is an
#'   alias for `colour`.
#' @param shape Optional column mapped to point shape.
#' @param facet Optional character vector of columns used for faceting.
#' @param size,alpha,stroke Point appearance.
#' @param palette Continuous palette. Supply a viridis option name, a vector of
#'   colours, or a scale function.
#' @param discrete_palette Optional named vector for discrete values.
#' @param na_colour Colour used for missing values.
#' @param add_colour_scale Add an automatic colour scale. Compatibility
#'   wrappers can disable this before adding a custom scale.
#' @param reverse_y Reverse the vertical axis, as commonly needed for image
#'   coordinates.
#' @param fixed Use an equal aspect ratio.
#' @param point_args Additional arguments passed to `ggplot2::geom_point()`.
#' @param title Optional plot title.
#' @return A `ggplot` object.
#' @examples
#' cells <- expand.grid(x_um = seq(0, 80, by = 10), y_um = seq(0, 60, by = 10))
#' cells$CD45 <- with(cells, exp(-((x_um - 30)^2 + (y_um - 30)^2) / 500))
#'
#' plot_spatial(cells, x = "x_um", y = "y_um", colour = "CD45", size = 3,
#'   title = "Spatial proteomics")
#' @export
#' @importFrom rlang .data
plot_spatial <- function(data,
                         x = NULL,
                         y = NULL,
                         colour = NULL,
                         color = NULL,
                         shape = NULL,
                         facet = NULL,
                         size = 1.5,
                         alpha = 0.9,
                         stroke = 0.5,
                         palette = "viridis",
                         discrete_palette = NULL,
                         na_colour = "grey90",
                         add_colour_scale = TRUE,
                         reverse_y = FALSE,
                         fixed = TRUE,
                         point_args = list(),
                         title = NULL) {
  if (!is.null(colour) && !is.null(color)) {
    stop("Supply only one of `colour` and `color`.", call. = FALSE)
  }
  if (is.null(colour)) {
    colour <- color
  }

  if (inherits(data, "ggsp_data")) {
    object <- data
    x <- x %||% object$x
    y <- y %||% object$y
    data <- object$data
  } else {
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    x <- x %||% "x"
    y <- y %||% "y"
  }

  requested <- unique(c(x, y, colour, shape, facet))
  missing_columns <- setdiff(requested, names(data))
  if (length(missing_columns) > 0L) {
    stop(
      "Column(s) not found: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  if (!is.numeric(data[[x]]) || !is.numeric(data[[y]])) {
    stop("Coordinate columns must be numeric.", call. = FALSE)
  }

  mapping <- ggplot2::aes(
    x = !!rlang::sym(x),
    y = !!rlang::sym(y)
  )
  if (!is.null(colour)) {
    mapping$colour <- rlang::new_quosure(rlang::sym(colour), rlang::empty_env())
  }
  if (!is.null(shape)) {
    mapping$shape <- rlang::new_quosure(rlang::sym(shape), rlang::empty_env())
  }

  geom_args <- c(
    list(mapping = mapping, size = size, alpha = alpha, stroke = stroke),
    point_args
  )
  duplicated_args <- duplicated(names(geom_args), fromLast = TRUE)
  geom_args <- geom_args[!duplicated_args]

  plot <- ggplot2::ggplot(data) +
    do.call(ggplot2::geom_point, geom_args)

  if (!is.null(colour) && isTRUE(add_colour_scale)) {
    values <- data[[colour]]
    if (is.numeric(values)) {
      plot <- plot + continuous_colour_scale(
        palette = palette,
        name = colour,
        na_colour = na_colour
      )
    } else if (!is.null(discrete_palette)) {
      plot <- plot + ggplot2::scale_colour_manual(
        values = discrete_palette,
        name = colour,
        na.value = na_colour
      )
    } else {
      plot <- plot + ggplot2::scale_colour_viridis_d(
        option = viridis_option(palette),
        name = colour,
        na.value = na_colour
      )
    }
  }

  if (!is.null(facet)) {
    plot <- plot + ggplot2::facet_wrap(
      stats::reformulate(facet),
      scales = "fixed"
    )
  }
  if (isTRUE(reverse_y)) {
    plot <- plot + ggplot2::scale_y_reverse()
  }
  if (isTRUE(fixed)) {
    plot <- plot + ggplot2::coord_fixed()
  }

  plot +
    ggplot2::theme_void() +
    ggplot2::ggtitle(title)
}

viridis_option <- function(palette) {
  if (!is.character(palette) || length(palette) != 1L) {
    return("D")
  }
  options <- c(
    viridis = "D", magma = "A", inferno = "B", plasma = "C",
    cividis = "E", rocket = "F", mako = "G", turbo = "H"
  )
  unname(options[[tolower(palette)]]) %||% palette
}

continuous_colour_scale <- function(palette, name, na_colour) {
  if (is.function(palette)) {
    return(palette(name = name, na.value = na_colour))
  }
  if (is.character(palette) && length(palette) > 1L) {
    return(ggplot2::scale_colour_gradientn(
      colours = palette,
      name = name,
      na.value = na_colour
    ))
  }
  ggplot2::scale_colour_viridis_c(
    option = viridis_option(palette),
    name = name,
    na.value = na_colour
  )
}

#' Plot a Collection of Spatial Variables
#'
#' @param obj A `ggsp_data` object.
#' @param vars Character vector of columns to plot.
#' @param map_fn A scale function or named list of scale functions.
#' @param point_params A point-argument list or a named list by variable.
#' @param layout Layout specification with `type`, `ncol`, `nrow`, or `design`.
#' @param legend Either `"collect"`, `"keep"`, or `FALSE`.
#' @param out_file Optional output path.
#' @param width,height Output dimensions in inches.
#' @return A patchwork object.
#' @export
plot_ggsp <- function(obj,
                      vars,
                      map_fn = map_continuous,
                      point_params = list(size = 0.5),
                      layout = list(type = "grid", ncol = 5),
                      legend = "collect",
                      out_file = NULL,
                      width = 8,
                      height = 6) {
  object <- as_ggsp_data(obj)
  missing_vars <- setdiff(vars, names(object$data))
  if (length(missing_vars) > 0L) {
    stop(
      "Column(s) not found: ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }

  panels <- lapply(vars, function(variable) {
    scale_fn <- if (is.list(map_fn)) map_fn[[variable]] else map_fn
    point_args <- if (
      is.list(point_params) && !is.null(point_params[[variable]])
    ) {
      point_params[[variable]]
    } else {
      point_params
    }
    build_panel(
      object,
      variable,
      map_fn = scale_fn,
      point_params = point_args
    )
  })

  if (identical(layout$type, "design")) {
    result <- design_layout(panels, layout$design)
  } else {
    result <- grid_layout(
      panels,
      ncol = layout$ncol %||% 1L,
      nrow = layout$nrow %||% NULL
    )
  }

  if (identical(legend, "collect")) {
    result <- result + patchwork::plot_layout(guides = "collect")
  }
  legend_position <- if (identical(legend, FALSE)) "none" else "right"
  result <- result & ggplot2::theme(legend.position = legend_position)

  if (!is.null(out_file)) {
    ggplot2::ggsave(out_file, result, width = width, height = height)
  }
  result
}
