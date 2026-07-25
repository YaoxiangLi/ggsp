preserve_stress_seed <- function(seed) {
  if (is.null(seed)) {
    return(invisible(NULL))
  }
  if (
    !is.numeric(seed) ||
      length(seed) != 1L ||
      is.na(seed) ||
      !is.finite(seed)
  ) {
    stop("`seed` must be NULL or one finite whole number.", call. = FALSE)
  }
  integer_seed <- suppressWarnings(as.integer(seed))
  if (is.na(integer_seed) || seed != integer_seed) {
    stop("`seed` must be NULL or one finite whole number.", call. = FALSE)
  }

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    NULL
  }
  set.seed(integer_seed)
  list(had_seed = had_seed, old_seed = old_seed)
}

restore_stress_seed <- function(state) {
  if (is.null(state)) {
    return(invisible(NULL))
  }
  if (isTRUE(state$had_seed)) {
    assign(".Random.seed", state$old_seed, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
  invisible(NULL)
}

#' Add Gene-Signature Scores to an Expression Matrix
#'
#' For each signature, genes are compared with expression-matched control
#' genes. The resulting score is appended as a new row.
#'
#' @param expr.mat Numeric matrix with genes in rows and samples in columns.
#' @param stress.genes A character vector or a named list of character vectors.
#' @param name Row name used when `stress.genes` is a vector.
#' @param nbin Number of expression bins.
#' @param ctrl Number of control genes sampled for each signature gene.
#' @param seed Optional random seed.
#' @return The input matrix with one row added for each usable signature.
#' @export
AddStressScore <- function(expr.mat,
                           stress.genes,
                           name = "StressScore",
                           nbin = 25,
                           ctrl = 100,
                           seed = NULL) {
  expr.mat <- as.matrix(expr.mat)
  if (!is.numeric(expr.mat) || is.null(rownames(expr.mat))) {
    stop("`expr.mat` must be a numeric matrix with gene row names.", call. = FALSE)
  }
  seed_state <- preserve_stress_seed(seed)
  on.exit(restore_stress_seed(seed_state), add = TRUE)

  if (is.character(stress.genes)) {
    signatures <- stats::setNames(list(stress.genes), name)
  } else if (
    is.list(stress.genes) &&
      length(stress.genes) > 0L &&
      !is.null(names(stress.genes)) &&
      all(nzchar(names(stress.genes)))
  ) {
    signatures <- stress.genes
  } else {
    stop(
      "`stress.genes` must be a character vector or a named list.",
      call. = FALSE
    )
  }

  gene_average <- rowMeans(expr.mat, na.rm = TRUE)
  gene_average <- gene_average + stats::rnorm(length(gene_average), sd = 1e-30)
  max_bins <- max(1L, nrow(expr.mat) - 1L)
  if (nbin > max_bins) {
    warning(
      "Requested nbin = ", nbin,
      " but only ", nrow(expr.mat),
      " genes are available; using nbin = ", max_bins, ".",
      call. = FALSE
    )
  }
  nbin <- min(as.integer(nbin), max_bins)
  if (nbin < 1L) {
    stop("`nbin` must be positive.", call. = FALSE)
  }
  ctrl <- as.integer(ctrl)
  if (ctrl < 1L) {
    stop("`ctrl` must be positive.", call. = FALSE)
  }

  bins <- ceiling(rank(gene_average, ties.method = "first") / length(gene_average) * nbin)
  names(bins) <- rownames(expr.mat)
  output <- expr.mat

  for (signature_name in names(signatures)) {
    present <- intersect(unique(signatures[[signature_name]]), rownames(expr.mat))
    missing <- setdiff(unique(signatures[[signature_name]]), rownames(expr.mat))
    message(
      "[", signature_name, "] requested=", length(signatures[[signature_name]]),
      ", present=", length(present), ", missing=", length(missing)
    )
    if (length(present) == 0L) {
      warning(
        "No genes from signature `", signature_name, "` were found; skipping.",
        call. = FALSE
      )
      next
    }

    controls <- unlist(lapply(present, function(gene) {
      pool <- setdiff(names(bins)[bins == bins[[gene]]], present)
      if (length(pool) == 0L) {
        pool <- setdiff(rownames(expr.mat), present)
      }
      if (length(pool) == 0L) {
        return(character())
      }
      sample(pool, size = ctrl, replace = length(pool) < ctrl)
    }), use.names = FALSE)

    signature_mean <- colMeans(expr.mat[present, , drop = FALSE], na.rm = TRUE)
    control_mean <- if (length(controls) > 0L) {
      colMeans(expr.mat[controls, , drop = FALSE], na.rm = TRUE)
    } else {
      rep(0, ncol(expr.mat))
    }
    output <- rbind(output, signature_mean - control_mean)
    rownames(output)[nrow(output)] <- signature_name
  }

  invisible(output)
}

read_ns_pair <- function(score_path, coord_path) {
  score <- as.matrix(
    utils::read.csv(score_path, row.names = 1, check.names = FALSE)
  )
  coords <- utils::read.csv(coord_path, row.names = 1, check.names = FALSE)
  list(score = score, coords = coords)
}

#' Read Counts and Calculate a Spatial Signature Score
#'
#' @param count_path Path to a CSV matrix with genes in rows.
#' @param coord_path Path to a CSV coordinate table with locations in rows.
#' @param stress.genes Signature genes passed to [AddStressScore()].
#' @param score.name Name of the score row.
#' @param ... Additional arguments passed to [AddStressScore()].
#' @return A list with `score` and `coords` components.
#' @export
read_ns_pair_from_counts <- function(count_path,
                                     coord_path,
                                     stress.genes,
                                     score.name = "StressScore",
                                     ...) {
  expression <- as.matrix(
    utils::read.csv(count_path, row.names = 1, check.names = FALSE)
  )
  scored <- AddStressScore(
    expression,
    stress.genes,
    name = score.name,
    ...
  )
  if (!score.name %in% rownames(scored)) {
    stop("The requested score could not be calculated.", call. = FALSE)
  }
  score <- matrix(
    scored[score.name, ],
    nrow = 1L,
    dimnames = list(score.name, colnames(expression))
  )
  coords <- utils::read.csv(
    coord_path,
    row.names = 1,
    check.names = FALSE
  )
  list(score = score, coords = coords)
}

ns_entry_to_data <- function(entry, sample_name) {
  if (!is.list(entry) || is.null(entry$score) || is.null(entry$coords)) {
    stop(
      "Each `ns_list` entry must contain `score` and `coords`.",
      call. = FALSE
    )
  }

  score <- as.matrix(entry$score)
  coords <- as.data.frame(entry$coords, stringsAsFactors = FALSE)
  numeric_columns <- names(coords)[vapply(coords, is.numeric, logical(1))]
  coordinate_names <- if (all(c("x", "y") %in% names(coords))) {
    c("x", "y")
  } else {
    utils::head(numeric_columns, 2L)
  }
  if (length(coordinate_names) < 2L) {
    stop("Each coordinate table needs two numeric columns.", call. = FALSE)
  }

  locations <- colnames(score)
  if (is.null(locations)) {
    locations <- rownames(coords)
  }
  if (is.null(locations) || length(locations) != ncol(score)) {
    stop(
      "Score columns must identify the same locations as coordinate rows.",
      call. = FALSE
    )
  }
  coordinate_keys <- rownames(coords)
  has_default_rows <- is.null(coordinate_keys) || identical(
    coordinate_keys,
    as.character(seq_len(nrow(coords)))
  )
  if (has_default_rows) {
    if (nrow(coords) != length(locations)) {
      stop("Coordinate and score dimensions do not match.", call. = FALSE)
    }
    coordinate_keys <- locations
  }
  match_index <- match(locations, coordinate_keys)
  if (anyNA(match_index)) {
    stop("Some score locations have no matching coordinates.", call. = FALSE)
  }

  variable_names <- rownames(score)
  if (is.null(variable_names)) {
    variable_names <- paste0("score_", seq_len(nrow(score)))
  }

  pieces <- lapply(seq_len(nrow(score)), function(index) {
    data.frame(
      location = locations,
      x = coords[[coordinate_names[[1L]]]][match_index],
      y = coords[[coordinate_names[[2L]]]][match_index],
      value = as.numeric(score[index, ]),
      sample = sample_name,
      variable = variable_names[[index]],
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, pieces)
}

flatten_ns_list <- function(ns_list, multi_list) {
  if (!is.list(ns_list) || length(ns_list) == 0L) {
    stop("`ns_list` must be a non-empty list.", call. = FALSE)
  }
  if (is.null(names(ns_list))) {
    names(ns_list) <- paste0("sample_", seq_along(ns_list))
  }
  if (!isTRUE(multi_list)) {
    return(ns_list)
  }

  flattened <- list()
  for (group_name in names(ns_list)) {
    group <- ns_list[[group_name]]
    if (is.null(names(group))) {
      names(group) <- paste0("sample_", seq_along(group))
    }
    for (sample_name in names(group)) {
      flattened[[paste(group_name, sample_name, sep = " / ")]] <- group[[sample_name]]
    }
  }
  flattened
}

legacy_ns_entry <- function(entry, sample_name) {
  if (!is.list(entry) || is.null(entry$score) || is.null(entry$coords)) {
    stop(
      "Each `ns_list` entry must contain `score` and `coords`.",
      call. = FALSE
    )
  }

  score <- as.matrix(entry$score)
  coords <- as.data.frame(entry$coords, stringsAsFactors = FALSE)
  coordinate_names <- if (all(c("imagecol", "imagerow") %in% names(coords))) {
    c("imagecol", "imagerow")
  } else if (all(c("x", "y") %in% names(coords))) {
    c("x", "y")
  } else {
    names(coords)[vapply(coords, is.numeric, logical(1))][seq_len(2L)]
  }
  if (length(coordinate_names) < 2L || anyNA(coordinate_names)) {
    stop("Each coordinate table needs two numeric columns.", call. = FALSE)
  }

  locations <- colnames(score)
  if (is.null(locations)) {
    if (ncol(score) != nrow(coords)) {
      stop("Coordinate and score dimensions do not match.", call. = FALSE)
    }
    locations <- rownames(coords)
  }
  coordinate_keys <- rownames(coords)
  has_default_rows <- is.null(coordinate_keys) || identical(
    coordinate_keys,
    as.character(seq_len(nrow(coords)))
  )
  if (has_default_rows) {
    if (nrow(coords) != length(locations)) {
      stop("Coordinate and score dimensions do not match.", call. = FALSE)
    }
    coordinate_keys <- locations
  }
  location_index <- match(locations, coordinate_keys)
  if (anyNA(location_index)) {
    stop("Some score locations have no matching coordinates.", call. = FALSE)
  }

  list(
    sample = sample_name,
    score = score,
    x = coords[[coordinate_names[[1L]]]][location_index],
    y = coords[[coordinate_names[[2L]]]][location_index]
  )
}

legacy_score <- function(value, zscore, discrete_colors) {
  numeric_value <- suppressWarnings(as.numeric(as.character(value)))
  is_numeric <- is.numeric(value) || !anyNA(numeric_value)
  if (is_numeric) {
    if (isTRUE(zscore)) {
      numeric_value <- as.numeric(scale(numeric_value))
      numeric_value[!is.finite(numeric_value)] <- 0
    }
    return(list(value = numeric_value, numeric = TRUE))
  }

  levels <- if (is.null(discrete_colors)) NULL else names(discrete_colors)
  list(value = factor(value, levels = levels), numeric = FALSE)
}

legacy_hex_radius <- function(x, y, expand) {
  if (
    length(expand) != 1L ||
      !is.numeric(expand) ||
      !is.finite(expand) ||
      expand <= 0
  ) {
    stop("`hex_expand` must be one positive number.", call. = FALSE)
  }
  if (length(x) < 2L) {
    return(0.5 * expand)
  }
  distances <- as.numeric(stats::dist(cbind(x, y)))
  distances <- distances[is.finite(distances) & distances > 0]
  if (length(distances) == 0L) {
    return(0.5 * expand)
  }
  min(distances) / 2 * expand
}

legacy_hex_data <- function(data, radius) {
  angles <- seq(pi / 6, 2 * pi + pi / 6, length.out = 7L)
  pieces <- lapply(seq_len(nrow(data)), function(index) {
    data.frame(
      x = data$x[[index]] + radius * cos(angles),
      y = data$y[[index]] + radius * sin(angles),
      value = rep(data$value[index], length(angles)),
      hexagon = index,
      stringsAsFactors = FALSE
    )
  })
  result <- do.call(rbind, pieces)
  if (!is.numeric(data$value)) {
    result$value <- factor(result$value, levels = levels(data$value))
  }
  result
}

legacy_squish <- function(x, range = c(0, 1), only.finite = TRUE) {
  if (isTRUE(only.finite)) {
    finite <- is.finite(x)
  } else {
    finite <- rep(TRUE, length(x))
  }
  x[finite] <- pmax(range[[1L]], pmin(range[[2L]], x[finite]))
  x
}

legacy_spatial_scale <- function(aesthetic,
                                 numeric_value,
                                 palette,
                                 discrete_colors,
                                 zscore,
                                 legend_title,
                                 na_color) {
  scale_name <- paste0("scale_", aesthetic, "_")
  if (!numeric_value) {
    if (!is.null(discrete_colors)) {
      return(do.call(
        get(paste0(scale_name, "manual"), asNamespace("ggplot2")),
        list(
          values = discrete_colors,
          na.value = na_color,
          name = legend_title,
          drop = FALSE
        )
      ))
    }
    return(do.call(
      get(paste0(scale_name, "viridis_d"), asNamespace("ggplot2")),
      list(option = "B", na.value = na_color, name = legend_title)
    ))
  }

  limits <- if (isTRUE(zscore)) c(-2.1, 2.1) else NULL
  if (is.character(palette) &&
      length(palette) == 1L &&
      identical(tolower(palette), "greyblue")) {
    return(do.call(
      get(paste0(scale_name, "gradientn"), asNamespace("ggplot2")),
      list(
        colours = c("lightgrey", "blue"),
        limits = c(0, 3),
        oob = legacy_squish,
        na.value = na_color,
        name = legend_title
      )
    ))
  }
  if (is.character(palette) && length(palette) > 1L) {
    return(do.call(
      get(paste0(scale_name, "gradientn"), asNamespace("ggplot2")),
      list(
        colours = palette,
        limits = limits,
        oob = legacy_squish,
        na.value = na_color,
        name = legend_title
      )
    ))
  }
  if (!is.character(palette) || length(palette) != 1L) {
    stop(
      "`palette` must be one palette name or a vector of colours.",
      call. = FALSE
    )
  }
  do.call(
    get(paste0(scale_name, "viridis_c"), asNamespace("ggplot2")),
    list(
      option = viridis_option(palette),
      limits = limits,
      oob = legacy_squish,
      na.value = na_color,
      name = legend_title
    )
  )
}

legacy_spatial_panel <- function(entry,
                                 variable,
                                 title,
                                 use_hex,
                                 dot_size,
                                 alpha,
                                 zscore,
                                 palette,
                                 discrete_colors,
                                 reverse_y,
                                 hex_expand,
                                 legend_dot_size,
                                 legend_title,
                                 na_color) {
  if (!variable %in% rownames(entry$score)) {
    stop(
      sprintf("Score variable '%s' is missing from sample '%s'.", variable, entry$sample),
      call. = FALSE
    )
  }
  score <- legacy_score(entry$score[variable, ], zscore, discrete_colors)
  data <- data.frame(
    x = entry$x,
    y = entry$y,
    value = score$value,
    stringsAsFactors = FALSE
  )

  if (isTRUE(use_hex)) {
    radius <- legacy_hex_radius(data$x, data$y, hex_expand)
    hex_data <- legacy_hex_data(data, radius)
    plot <- ggplot2::ggplot(
      hex_data,
      ggplot2::aes(
        x = .data$x,
        y = .data$y,
        group = .data$hexagon,
        fill = .data$value
      )
    ) +
      ggplot2::geom_polygon(alpha = alpha, colour = NA) +
      legacy_spatial_scale(
        "fill",
        score$numeric,
        palette,
        discrete_colors,
        zscore,
        legend_title,
        na_color
      )
  } else {
    plot <- ggplot2::ggplot(
      data,
      ggplot2::aes(x = .data$x, y = .data$y, colour = .data$value)
    ) +
      ggplot2::geom_point(size = dot_size, alpha = alpha) +
      legacy_spatial_scale(
        "colour",
        score$numeric,
        palette,
        discrete_colors,
        zscore,
        legend_title,
        na_color
      ) +
      ggplot2::guides(
        colour = ggplot2::guide_legend(
          override.aes = list(size = legend_dot_size)
        )
      )
  }

  if (isTRUE(reverse_y)) {
    plot <- plot + ggplot2::scale_y_reverse()
  }
  plot +
    ggplot2::coord_fixed() +
    ggplot2::theme_void() +
    ggplot2::ggtitle(title) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 9, hjust = 0.5),
      legend.position = "right"
    )
}

legacy_panel_layout <- function(plots, ncol) {
  columns <- as.integer(ncol)
  if (
    length(columns) == 0L ||
      anyNA(columns) ||
      any(columns < 1L)
  ) {
    stop("`ncol` must contain positive whole numbers.", call. = FALSE)
  }
  if (length(columns) == 1L) {
    return(patchwork::wrap_plots(plots, ncol = columns))
  }

  rows <- list()
  index <- 1L
  for (row_columns in columns) {
    if (index > length(plots)) {
      break
    }
    end <- min(index + row_columns - 1L, length(plots))
    rows[[length(rows) + 1L]] <- patchwork::wrap_plots(
      plots[index:end],
      ncol = row_columns
    )
    index <- end + 1L
  }
  while (index <= length(plots)) {
    end <- min(index + max(columns) - 1L, length(plots))
    rows[[length(rows) + 1L]] <- patchwork::wrap_plots(
      plots[index:end],
      ncol = max(columns)
    )
    index <- end + 1L
  }
  patchwork::wrap_plots(rows, ncol = 1L)
}

legacy_save_panels <- function(plots,
                               title,
                               file,
                               ncol,
                               width,
                               height,
                               pdf_width,
                               pdf_height,
                               dpi) {
  columns <- max(as.integer(ncol))
  assembled <- legacy_panel_layout(plots, ncol) +
    patchwork::plot_annotation(title = title) &
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 12, hjust = 0.5)
    )
  ggplot2::ggsave(
    file,
    assembled,
    width = pdf_width %||% (width * columns),
    height = pdf_height %||% (height * ceiling(length(plots) / columns)),
    units = "in",
    dpi = dpi,
    limitsize = FALSE
  )
}

#' Plot Legacy Nutrient-Stress Data
#'
#' This compatibility function preserves the historical nested-list interface.
#' For new workflows, use `ggsp_data()` and `plot_spatial()` directly.
#'
#' @param ns_list Named list of entries with `score` and `coords`.
#' @param discrete_colors Optional named colours for categorical scores.
#' @param out_dir Directory for PDF output.
#' @param mode Create one file per `"stress"` or per `"sample"`/`"patient"`.
#' @param dot_size,alpha Point appearance.
#' @param zscore Standardize values within each variable.
#' @param ncol Maximum facet columns.
#' @param width,height Base dimensions in inches.
#' @param dpi Output resolution.
#' @param multi_list Flatten one additional grouping level.
#' @param pdf_width,pdf_height Optional final dimensions.
#' @param reverse_y Reverse image coordinates.
#' @param palette Continuous palette accepted by [plot_spatial()].
#' @param hex_expand Retained for compatibility with earlier hex layouts.
#' @param legend_dot_size Retained for compatibility with earlier legends.
#' @param legend_title Colour legend title.
#' @param na_color Colour used for missing values.
#' @return `NULL`, invisibly.
#' @export
plot_nutrient_stress <- function(ns_list,
                                 discrete_colors = NULL,
                                 out_dir,
                                 mode = c("stress", "patient", "sample"),
                                 dot_size = NULL,
                                 alpha = 0.9,
                                 zscore = TRUE,
                                 ncol = 5,
                                 width = 2,
                                 height = 1.5,
                                 dpi = 150,
                                 multi_list = FALSE,
                                 pdf_width = NULL,
                                 pdf_height = NULL,
                                 reverse_y = FALSE,
                                 palette = "viridis",
                                 hex_expand = 1.02,
                                 legend_dot_size = 0.25,
                                 legend_title = "Z-score",
                                 na_color = "grey90") {
  mode <- match.arg(mode)
  if (identical(mode, "sample")) {
    mode <- "patient"
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (isTRUE(multi_list)) {
    if (!identical(mode, "patient")) {
      stop("`multi_list = TRUE` only supports patient/sample mode.", call. = FALSE)
    }
    if (is.null(names(ns_list))) {
      names(ns_list) <- paste0("group_", seq_along(ns_list))
    }
    for (group_name in names(ns_list)) {
      group <- ns_list[[group_name]]
      if (is.null(names(group))) {
        names(group) <- paste0("sample_", seq_along(group))
      }
      entries <- Map(legacy_ns_entry, group, names(group))
      variables <- rownames(entries[[1L]]$score)
      plots <- unlist(lapply(entries, function(entry) {
        lapply(variables, function(variable) {
          legacy_spatial_panel(
            entry,
            variable,
            paste(entry$sample, variable, sep = " | "),
            use_hex = TRUE,
            dot_size = dot_size,
            alpha = alpha,
            zscore = zscore,
            palette = palette,
            discrete_colors = discrete_colors,
            reverse_y = reverse_y,
            hex_expand = hex_expand,
            legend_dot_size = legend_dot_size,
            legend_title = legend_title,
            na_color = na_color
          )
        })
      }), recursive = FALSE)
      legacy_save_panels(
        plots,
        group_name,
        file.path(out_dir, sprintf("%s_across_replicates.pdf", group_name)),
        ncol,
        width,
        height,
        pdf_width,
        pdf_height,
        dpi
      )
    }
    return(invisible(NULL))
  }

  if (is.null(names(ns_list))) {
    names(ns_list) <- paste0("sample_", seq_along(ns_list))
  }
  entries <- Map(legacy_ns_entry, ns_list, names(ns_list))
  variables <- rownames(entries[[1L]]$score)
  if (is.null(variables)) {
    variables <- paste0("score_", seq_len(nrow(entries[[1L]]$score)))
    for (index in seq_along(entries)) {
      rownames(entries[[index]]$score) <- variables
    }
  }

  if (identical(mode, "stress")) {
    for (variable in variables) {
      plots <- lapply(entries, function(entry) {
        legacy_spatial_panel(
          entry,
          variable,
          entry$sample,
          use_hex = is.null(dot_size),
          dot_size = dot_size,
          alpha = alpha,
          zscore = zscore,
          palette = palette,
          discrete_colors = discrete_colors,
          reverse_y = reverse_y,
          hex_expand = hex_expand,
          legend_dot_size = legend_dot_size,
          legend_title = legend_title,
          na_color = na_color
        )
      })
      legacy_save_panels(
        plots,
        variable,
        file.path(
          out_dir,
          sprintf("nutrient_%s_across_patients.pdf", variable)
        ),
        ncol,
        width,
        height,
        pdf_width,
        pdf_height,
        dpi
      )
    }
    return(invisible(NULL))
  }

  for (entry in entries) {
    plots <- lapply(variables, function(variable) {
      legacy_spatial_panel(
        entry,
        variable,
        variable,
        use_hex = TRUE,
        dot_size = dot_size,
        alpha = alpha,
        zscore = zscore,
        palette = palette,
        discrete_colors = discrete_colors,
        reverse_y = reverse_y,
        hex_expand = hex_expand,
        legend_dot_size = legend_dot_size,
        legend_title = legend_title,
        na_color = na_color
      )
    })
    legacy_save_panels(
      plots,
      entry$sample,
      file.path(
        out_dir,
        sprintf("patient_%s_across_nutrients.pdf", entry$sample)
      ),
      ncol,
      width,
      height,
      pdf_width,
      pdf_height,
      dpi
    )
  }
  invisible(NULL)
}
