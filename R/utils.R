#' Calculate and append one or more nutrient‐stress scores to a count matrix
#'
#' @param expr.mat Numeric matrix of expression (genes × samples).
#' @param stress.genes Either
#'   - a character vector of genes (in which case `name` gives its rowname), or
#'   - a **named** list of character vectors (one signature per element).
#' @param name      If `stress.genes` is a vector, the row name to use (default "StressScore").
#' @param nbin      Requested number of expression bins (default 25).
#' @param ctrl      Number of control genes per stress gene (default 100).
#' @param seed      Random seed for reproducibility.
#' @export
#' @return The original matrix with one extra row per signature.
AddStressScore <- function(expr.mat,
                           stress.genes,
                           name = "StressScore",
                           nbin = 25,
                           ctrl = 100,
                           seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  ## 1) Normalize input into a named list of character vectors
  if (is.character(stress.genes)) {
    stress.list <- list(stress.genes)
    names(stress.list) <- name
  } else if (is.list(stress.genes) && !is.null(names(stress.genes))) {
    stress.list <- stress.genes
  } else {
    stop("`stress.genes` must be either a character vector or a *named* list of character vectors.")
  }

  ## 2) Pre‐compute gene‐average + bin assignments (shared across all signatures)
  gene.avg <- rowMeans(expr.mat)
  # add tiny noise so ties break
  gene.avg <- gene.avg + rnorm(length(gene.avg), sd = 1e-30)
  max_bins <- nrow(expr.mat) - 1L
  if (nbin > max_bins) {
    warning(
      "Requested nbin = ", nbin,
      " but only ", nrow(expr.mat), " genes available; using nbin = ", max_bins
    )
    nbin <- max_bins
  }
  rnk <- rank(gene.avg, ties.method = "first")
  bins <- ceiling(rnk / length(rnk) * nbin)
  bins[bins < 1] <- 1L
  bins[bins > nbin] <- nbin
  names(bins) <- rownames(expr.mat)

  ## 3) For each signature, sample controls, compute the score, and rbind
  out <- expr.mat
  for (sig_name in names(stress.list)) {
    sig_genes <- stress.list[[sig_name]]
    present <- intersect(sig_genes, rownames(expr.mat))
    missing <- setdiff(sig_genes, rownames(expr.mat))

    ## report
    message(sprintf(
      "[%s] requested=%d, present=%d, missing=%d",
      sig_name,
      length(sig_genes),
      length(present),
      length(missing)
    ))
    if (length(missing) > 0) {
      message(
        "   missing (up to 10): ",
        paste(head(missing, 10), collapse = ", "),
        if (length(missing) > 10) ", ..." else ""
      )
    }
    if (length(present) == 0) {
      warning("No genes found for signature ‘", sig_name, "' — skipping.")
      next
    }

    ## control‐gene sampling: for each present stress gene, sample `ctrl` from same bin
    ctrl.genes <- unlist(lapply(present, function(g) {
      pool <- setdiff(names(bins)[bins == bins[g]], present)
      if (length(pool) == 0) {
        # fallback: sample from all non‐stress genes
        pool <- setdiff(rownames(expr.mat), present)
      }
      sample(pool, size = ctrl, replace = length(pool) < ctrl)
    }), use.names = FALSE)

    ## compute means
    stress.means <- colMeans(expr.mat[present, , drop = FALSE])
    ctrl.means <- colMeans(expr.mat[ctrl.genes, , drop = FALSE])

    ## stress score = difference of means
    score <- stress.means - ctrl.means

    ## append
    out <- rbind(out, score)
    rownames(out)[nrow(out)] <- sig_name
  }

  invisible(out)
}

# Helper: read one pair (coords + score) into a list entry
read_ns_pair <- function(score_path, coord_path) {
  score_df <- read.csv(score_path, row.names = 1, check.names = FALSE) %>% as.matrix()
  coord_df <- read.csv(coord_path, row.names = 1)
  list(score = score_df, coords = coord_df)
}


#' Read one pair of (count‐matrix + coords), compute stress score on the fly
#'
#' @param count_path Path to counts CSV (genes × barcodes)
#' @param coord_path Path to coords CSV (barcodes × x,y)
#' @param stress.genes Character vector of stress genes
#' @param score.name Name of the new stress‐score row
#' @param ... Passed to AddStressScore()
#' @return A list(score=1×barcodes matrix, coords=data.frame)
#' @export
read_ns_pair_from_counts <- function(count_path,
                                     coord_path,
                                     stress.genes,
                                     score.name = "StressScore",
                                     ...) {
  expr.mat <- as.matrix(read.csv(count_path, row.names = 1, check.names = FALSE))
  scored <- AddStressScore(expr.mat, stress.genes, name = score.name, ...)
  score_mat <- matrix(scored[score.name, ],
    nrow = 1,
    dimnames = list(score.name, colnames(expr.mat))
  )
  coords_df <- read.csv(coord_path, row.names = 1)
  list(score = score_mat, coords = coords_df)
}


#' Plot nutrient stress maps across patients or per patient across stresses
#'
#' @param ns_list Named list of list(score=matrix, coords=data.frame), or if
#'                multi_list=TRUE a named list of such ns_list objects
#' @param out_dir Directory to save PDFs
#' @param mode    Character: "stress" (one PDF per stress across patients),
#'                "patient" or "sample" (one PDF per patient across stresses)
#' @param dot_size Point size
#' @param alpha    Point alpha
#' @param zscore   Logical: z-transform scores per stress or per patient
#' @param ncol     Number of cols in layout (ignored when multi_list=TRUE)
#' @param width    Width in inches per col
#' @param height   Height in inches per row
#' @param dpi      Output DPI
#' @param multi_list Logical: if TRUE, treat ns_list as a list of ns_list's,
#'                   plot each with ncol=1 and then combine side-by-side
#' @param pdf_width customize the pdf width
#' @param pdf_height customize the pdf height
#' @param reverse_y Logical: reverse y-axis for the spatial maps
#' @param palette Name of viridis palette ("viridis", "plasma", "magma", "inferno", "cividis")
#'                or a custom vector of colors for gradient scale.
#' @import tibble ggplot2 cli scales patchwork cowplot ggforce
#' @export
plot_nutrient_stress <- function(ns_list,
                                 discrete_colors = NULL,
                                 out_dir,
                                 mode = c("stress", "patient", "sample"),
                                 dot_size = 0.2,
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
                                 palette = "viridis") {
  # Helper to choose color scale
  get_color_scale <- function(lims, name = "Z-score") {
    if (is.character(palette)) {
      if (palette == "viridis") {
        scale_color_viridis_c(limits = lims, oob = squish, name = name)
      } else if (palette == "plasma") {
        scale_color_viridis_c(option = "plasma", limits = lims, oob = squish, name = name)
      } else if (palette == "magma") {
        scale_color_viridis_c(option = "magma", limits = lims, oob = squish, name = name)
      } else if (palette == "cividis") {
        scale_color_viridis_c(option = "cividis", limits = lims, oob = squish, name = name)
      } else if (palette == "inferno") {
        scale_color_viridis_c(option = "inferno", limits = lims, oob = squish, name = name)
      } else {
        cli_alert_warning("Unknown palette name, falling back to viridis.")
        scale_color_viridis_c(limits = lims, oob = squish, name = name)
      }
    } else if (is.vector(palette) && is.numeric(lims)) {
      scale_color_gradientn(colors = palette, limits = lims, oob = squish, name = name)
    } else {
      cli_abort("`palette` must be a string palette name or a vector of colors.")
    }
  }

  mode <- match.arg(mode)
  if (mode == "sample") mode <- "patient"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ─── simplified multi_list block (patient-mode only) ───────────────────────
  if (multi_list) {
    if (mode != "patient") {
      stop("multi_list = TRUE only supports mode = 'patient'")
    }
    outer_names <- names(ns_list)
    first_ns <- ns_list[[1]]
    stresses <- rownames(first_ns[[1]]$score)
    samples <- names(first_ns)

    cli_h1(sprintf(
      "Multi-list (patient mode): plotting %d patients across %d lists",
      length(samples), length(outer_names)
    ))

    for (pt in samples) {
      cli_h2(sprintf("Patient: %s", pt))

      col_grids <- lapply(outer_names, function(nm) {
        sub_ns <- ns_list[[nm]]

        # ─── compute per-stress z-lims for this sub-list ───────────────────────
        if (zscore) {
          score_z_list <- lapply(sub_ns, function(x) {
            m <- scale(as.matrix(x$score), center = TRUE, scale = TRUE)
            rownames(m) <- rownames(x$score)
            colnames(m) <- colnames(x$score)
            m
          })
          stress_zlims_sub <- setNames(
            sapply(stresses, function(st) {
              all_z <- unlist(lapply(score_z_list, function(z) z[st, ]), use.names = FALSE)
              max(abs(all_z), na.rm = TRUE)
            }),
            stresses
          )
        } else {
          stress_zlims_sub <- setNames(rep(NA_real_, length(stresses)), stresses)
        }

        # ─── build one-column of stress panels (legends hidden) ─────────────
        p_list <- lapply(stresses, function(stress) {
          dat <- sub_ns[[pt]]
          sc <- dat$score[stress, ]

          # if categorical, make it a factor (so levels are preserved)
          is_cat <- !is.numeric(sc)
          if (is_cat) {sc <- factor(sc, levels = if (!is.null(discrete_colors)) names(discrete_colors) else unique(sc))}

          if (zscore) sc <- as.numeric(scale(sc))
          df <- tibble(
            x     = dat$coords[colnames(dat$score), "imagecol"],
            y     = dat$coords[colnames(dat$score), "imagerow"],
            score = sc
          )
          # start plot
          p <- ggplot(df, aes(x, y, color = score)) +
            geom_point(size = dot_size, alpha = alpha) +
            coord_fixed() +
            theme_void() +
            ggtitle(stress) +
            theme(plot.title = element_text(size = 9, hjust = 0.5))
          if (reverse_y)
            p <- p + scale_y_reverse()
          # branch: categorical vs numeric
          if (is_cat) {
            if (!is.null(discrete_colors)) {
              p <- p + scale_color_manual(values = discrete_colors, drop = FALSE)
            } else {
              p <- p + scale_color_discrete(drop = FALSE)
            }
          } else {
            lims <- c(-stress_zlims[[stress]], stress_zlims[[stress]])
            p <- p + get_color_scale(lims, name = "Z-score")
          }

          if (reverse_y) p <- p + scale_y_reverse()

          if (zscore) {
            lims <- c(-stress_zlims_sub[[stress]], stress_zlims_sub[[stress]])
            p <- p + get_color_scale(lims, name = "Z-score")
          }
          p + theme(legend.position = "none")
        })

        # ─── extract a single legend from the first plot ───────────────────────
        legend_plot <- p_list[[1]] + theme(legend.position = "right")
        LEG <- suppressWarnings(cowplot::get_legend(legend_plot))

        # ─── assemble body + legend side by side ─────────────────────────────
        body_col <- wrap_plots(p_list, ncol = 1)
        body_with_leg <- wrap_plots(
          body_col, LEG,
          ncol = 2,
          widths = c(1, 0.2)
        )

        # ─── title strip + body_with_leg stacked (small title, big body) ────
        title_strip <- ggplot() +
          theme_void() +
          ggtitle(nm) +
          theme(plot.title = element_text(size = 12, hjust = 0.5))
        wrap_plots(
          title_strip, body_with_leg,
          ncol = 1,
          heights = c(0.1, 0.9)
        )
      })

      # ─── stitch all columns and save ──────────────────────────────────────
      full_plot <- wrap_plots(col_grids, ncol = length(col_grids))
      out_file <- file.path(out_dir, sprintf("combined_patient_%s.pdf", pt))

      save_w <- if (!is.null(pdf_width)) pdf_width else width * length(col_grids)
      save_h <- if (!is.null(pdf_height)) pdf_height else height * ceiling(length(stresses))
      ggsave(
        out_file, full_plot,
        width = save_w,
        height = save_h,
        units = "in",
        dpi = dpi,
        limitsize = FALSE
      )
      cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }

    return(invisible(NULL))
  }
  # ─── end simplified multi_list block ───────────────────────────────────────




  # ─── original single-ns_list logic ───────────────────────────────────────────

  stresses <- rownames(ns_list[[1]]$score)
  samples <- names(ns_list)

  if (mode == "stress") {
    cli_h1(sprintf("Plotting %d stresses across %d samples", length(stresses), length(samples)))

    for (stress in stresses) {
      cli_h2(sprintf("Stress: %s", stress))
      zlim_global <- NULL
      if (zscore) {
        score_z_list <- lapply(ns_list, function(x) scale(as.matrix(x$score), center = TRUE, scale = TRUE))
        all_z <- unlist(lapply(score_z_list, function(z) z[stress, ]), use.names = FALSE)
        zlim_global <- max(abs(all_z), na.rm = TRUE)
      }

      p_list <- lapply(samples, function(pt) {
        dat <- ns_list[[pt]]
        sc <- dat$score[stress, ]
        if (zscore) sc <- as.numeric(scale(sc))
        df <- tibble(
          x     = dat$coords[colnames(dat$score), "imagecol"],
          y     = dat$coords[colnames(dat$score), "imagerow"],
          score = sc
        )
        p <- ggplot(df, aes(x, y, color = score)) +
          geom_point(size = dot_size, alpha = alpha) +
          # scale_color_viridis_c(
          #   limits = c(-zlim_global, zlim_global),
          #   oob    = squish,
          #   name   = "Z-score"
          # ) +
          get_color_scale(lims = c(-zlim_global, zlim_global), name = "Z-score") +
          coord_fixed() +
          theme_void() +
          ggtitle(pt) +
          theme(
            plot.title      = element_text(size = 9, hjust = 0.5),
            legend.position = "none"
          )
        if (reverse_y) p <- p + scale_y_reverse()
        p
      })
      names(p_list) <- samples

      legend_df <- tibble(x = 1:3, y = 1:3, score = c(-zlim_global, 0, zlim_global))
      dummy <- ggplot(legend_df, aes(x, y, color = score)) +
        geom_point(size = 0.25) +
        # scale_color_viridis_c(
        #   limits = c(-zlim_global, zlim_global),
        #   oob    = squish,
        #   name   = "Nutrient-score"
        # ) +
        get_color_scale(lims = c(-zlim_global, zlim_global), name = "Z-score") +
        theme_void() +
        theme(legend.position = "right")
      LEG <- suppressWarnings(cowplot::get_legend(dummy))

      nrow <- ceiling(length(p_list) / ncol)
      grid <- wrap_plots(p_list, ncol = ncol) +
        plot_annotation(title = stress) &
        theme(plot.title = element_text(size = 12, hjust = 0.5))
      full_plot <- wrap_plots(grid, LEG, ncol = 2, widths = c(ncol, 1))

      out_file <- file.path(out_dir, sprintf("nutrient_%s_across_patients.pdf", stress))

      # allow override of final PDF dimensions
      save_w <- if (!is.null(pdf_width)) pdf_width else width * ncol
      save_h <- if (!is.null(pdf_height)) pdf_height else height * nrow
      ggsave(
        out_file,
        full_plot,
        width     = save_w,
        height    = save_h,
        units     = "in",
        dpi       = dpi,
        limitsize = FALSE
      )

      cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }
    return(invisible(NULL))
  }

  # patient/sample mode
  cli_h1(sprintf("Plotting %d patients across %d stresses", length(samples), length(stresses)))

  # compute global stress z-limits (across all samples) once
  if (zscore) {
    score_z_list <- lapply(ns_list, function(x) {
      m <- scale(as.matrix(x$score), center = TRUE, scale = TRUE)
      rownames(m) <- rownames(x$score)
      colnames(m) <- colnames(x$score)
      m
    })
    stress_zlims <- setNames(
      sapply(stresses, function(st) {
        all_z <- unlist(lapply(score_z_list, function(z) z[st, ]), use.names = FALSE)
        max(abs(all_z), na.rm = TRUE)
      }),
      stresses
    )
    # detect if z-lims are similar (25% tolerance)
    zrng <- range(stress_zlims)
    unify_legend <- (diff(zrng) / max(zrng)) < 0.25
    if (unify_legend) global_z <- max(stress_zlims)
  } else {
    stress_zlims <- setNames(rep(NA_real_, length(stresses)), stresses)
    unify_legend <- FALSE
  }

  plots_by_patient <- list()
  for (pt in samples) {
    cli_h2(sprintf("Patient: %s", pt))

    # build subplots
    p_list <- lapply(stresses, function(stress) {
      dat <- ns_list[[pt]]
      sc <- dat$score[stress, ]
      if (zscore) sc <- as.numeric(scale(sc))
      df <- tibble(
        x     = dat$coords[colnames(dat$score), "imagecol"],
        y     = dat$coords[colnames(dat$score), "imagerow"],
        score = sc
      )
      p <- ggplot(df, aes(x, y, color = score)) +
        geom_point(size = dot_size, alpha = alpha) +
        coord_fixed() +
        theme_void() +
        ggtitle(stress) +
        theme(plot.title = element_text(size = 9, hjust = 0.5))

      if (reverse_y) p <- p + scale_y_reverse()

      if (zscore) {
        lims <- if (unify_legend) c(-global_z, global_z) else c(-stress_zlims[[stress]], stress_zlims[[stress]])
        # p <- p + scale_color_viridis_c(limits = lims, oob = squish, name = "Z-score")
        p <- p + get_color_scale(lims = lims, name = "Z-score")
      }
      if (!unify_legend) p <- p + theme(legend.position = "right") else p <- p + theme(legend.position = "none")
      p
    })
    names(p_list) <- stresses

    nrow <- ceiling(length(p_list) / ncol)
    grid <- wrap_plots(p_list, ncol = ncol) +
      plot_annotation(title = pt) &
      theme(plot.title = element_text(size = 12, hjust = 0.5))

    if (zscore && unify_legend) {
      # one global legend
      legend_df <- tibble(x = 1:3, y = 1:3, score = c(-global_z, 0, global_z))
      dummy <- ggplot(legend_df, aes(x, y, color = score)) +
        geom_point(size = 0.25) +
        # scale_color_viridis_c(limits = c(-global_z, global_z), oob = squish, name = "Z-score") +
        get_color_scale(lims = c(-global_z, global_z), name = "Z-score") +
        theme_void() +
        theme(legend.position = "right")
      LEG <- suppressWarnings(cowplot::get_legend(dummy))
      full_plot <- wrap_plots(grid, LEG, ncol = 2, widths = c(ncol, 1))
    } else {
      full_plot <- grid
    }

    out_file <- file.path(out_dir, sprintf("patient_%s_across_nutrients.pdf", pt))

    # allow override of final PDF dimensions
    save_w <- if (!is.null(pdf_width)) pdf_width else width * ncol
    save_h <- if (!is.null(pdf_height)) pdf_height else height * nrow
    ggsave(
      out_file,
      full_plot,
      width     = save_w,
      height    = save_h,
      units     = "in",
      dpi       = dpi,
      limitsize = FALSE
    )

    cli_alert_success(sprintf("Saved %s", basename(out_file)))

    plots_by_patient[[pt]] <- p_list
  }

  invisible(plots_by_patient)
}


#' Plot nutrient stress maps across patients or per patient across stresses
#'
#' @param ns_list Named list of list(score=matrix, coords=data.frame), or if
#'                multi_list=TRUE a named list of such ns_list objects
#' @param discrete_colors Named vector of colors for categorical values (names = factor levels)
#' @param out_dir Directory to save PDFs
#' @param mode    Character: "stress" (one PDF per stress across patients),
#'                "patient" or "sample" (one PDF per patient across stresses)
#' @param dot_size Point size
#' @param alpha    Point alpha
#' @param zscore   Logical: z-transform scores per stress or per patient
#' @param ncol     Number of cols in layout (ignored when multi_list=TRUE)
#' @param width    Width in inches per col
#' @param height   Height in inches per row
#' @param dpi      Output DPI
#' @param multi_list Logical: if TRUE, treat ns_list as a list of ns_list's,
#'                   plot each with ncol=1 and then combine side-by-side
#' @param pdf_width customize the pdf width
#' @param pdf_height customize the pdf height
#' @param reverse_y Logical: reverse y-axis for the spatial maps
#' @param palette Name of viridis palette ("viridis", "plasma", "magma", "inferno", "cividis")
#'                or a custom vector of colors for gradient scale.
#' @import tibble ggplot2 cli scales patchwork cowplot
#' @export
plot_nutrient_stress <- function(ns_list,
                                 discrete_colors = NULL,
                                 out_dir,
                                 mode = c("stress", "patient", "sample"),
                                 dot_size = 0.2,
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
                                 palette = "viridis") {

  # Helper to choose continuous color scale
  get_color_scale <- function(lims, name = "Z-score") {
    if (is.character(palette)) {
      switch(palette,
             viridis = scale_color_viridis_c(limits = lims, oob = squish, name = name),
             plasma  = scale_color_viridis_c(option = "plasma", limits = lims, oob = squish, name = name),
             magma   = scale_color_viridis_c(option = "magma",  limits = lims, oob = squish, name = name),
             cividis = scale_color_viridis_c(option = "cividis",limits = lims, oob = squish, name = name),
             inferno = scale_color_viridis_c(option = "inferno",limits = lims, oob = squish, name = name),
             {
               cli::cli_alert_warning("Unknown palette '{palette}', falling back to viridis.")
               scale_color_viridis_c(limits = lims, oob = squish, name = name)
             }
      )
    } else if (is.vector(palette) && is.numeric(lims)) {
      scale_color_gradientn(colors = palette, limits = lims, oob = squish, name = name)
    } else {
      cli::cli_abort("`palette` must be a string palette name or a vector of colors.")
    }
  }

  mode <- match.arg(mode)
  if (mode == "sample") mode <- "patient"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ─── multi_list block ───────────────────────────────────────────────────────
  if (multi_list) {
    if (mode != "patient")
      stop("multi_list = TRUE only supports mode = 'patient'")
    outer_names <- names(ns_list)
    first_ns    <- ns_list[[1]]
    stresses    <- rownames(first_ns[[1]]$score)
    samples     <- names(first_ns)

    cli::cli_h1(sprintf(
      "Multi-list (patient mode): plotting %d patients across %d lists",
      length(samples), length(outer_names)
    ))

    for (pt in samples) {
      cli::cli_h2(sprintf("Patient: %s", pt))
      col_grids <- lapply(outer_names, function(nm) {
        sub_ns <- ns_list[[nm]]
        # compute sub-list z-lims if needed
        if (zscore) {
          score_z_list <- lapply(sub_ns, function(x) {
            m <- scale(as.matrix(x$score), center = TRUE, scale = TRUE)
            rownames(m) <- rownames(x$score)
            colnames(m) <- colnames(x$score)
            m
          })
          stress_zlims_sub <- setNames(
            sapply(stresses, function(st) {
              all_z <- unlist(lapply(score_z_list, function(z) z[st, ]))
              max(abs(all_z), na.rm = TRUE)
            }), stresses
          )
        } else {
          stress_zlims_sub <- setNames(rep(NA_real_, length(stresses)), stresses)
        }

        # build one-column of panels
        p_list <- lapply(stresses, function(stress) {
          dat   <- sub_ns[[pt]]
          raw_sc <- dat$score[stress, ]
          is_cat <- !is.numeric(raw_sc)
          # factor for discrete
          if (is_cat) {
            sc <- factor(raw_sc,
                         levels = if (!is.null(discrete_colors)) names(discrete_colors) else unique(raw_sc))
          } else {
            sc <- raw_sc
            if (zscore) sc <- as.numeric(scale(sc))
          }
          df <- tibble::tibble(
            x     = dat$coords[colnames(dat$score), "imagecol"],
            y     = dat$coords[colnames(dat$score), "imagerow"],
            score = sc
          )
          p <- ggplot2::ggplot(df, aes(x, y, color = score)) +
            ggplot2::geom_point(size = dot_size, alpha = alpha) +
            ggplot2::coord_fixed() +
            ggplot2::theme_void() +
            ggplot2::ggtitle(stress) +
            ggplot2::theme(plot.title = element_text(size = 9, hjust = 0.5))
          if (reverse_y) p <- p + ggplot2::scale_y_reverse()

          if (is_cat) {
            if (!is.null(discrete_colors)) {
              p <- p + ggplot2::scale_color_manual(values = discrete_colors, drop = FALSE)
            } else {
              p <- p + ggplot2::scale_color_discrete(drop = FALSE)
            }
          } else {
            lims <- c(-stress_zlims_sub[[stress]], stress_zlims_sub[[stress]])
            p <- p + get_color_scale(lims, name = "Z-score")
          }
          p + ggplot2::theme(legend.position = "none")
        })

        # extract and assemble legend
        LEG <- suppressWarnings(
          cowplot::get_legend(p_list[[1]] + ggplot2::theme(legend.position = "right"))
        )
        body_col     <- patchwork::wrap_plots(p_list, ncol = 1)
        body_with_leg <- patchwork::wrap_plots(body_col, LEG, ncol = 2, widths = c(1,0.2))
        title_strip  <- ggplot2::ggplot() + ggplot2::theme_void() +
          ggplot2::ggtitle(nm) + ggplot2::theme(plot.title=element_text(size=12,hjust=0.5))
        patchwork::wrap_plots(title_strip, body_with_leg, ncol=1, heights=c(0.1,0.9))
      })

      full_plot <- patchwork::wrap_plots(col_grids, ncol = length(col_grids))
      out_file  <- file.path(out_dir, sprintf("combined_patient_%s.pdf", pt))
      save_w    <- pdf_width  %||% (width * length(col_grids))
      save_h    <- pdf_height %||% (height * ceiling(length(stresses)))
      ggplot2::ggsave(out_file, full_plot,
                      width=save_w, height=save_h, units="in",
                      dpi=dpi, limitsize=FALSE)
      cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }
    return(invisible(NULL))
  }

  # ─── single-ns_list logic ───────────────────────────────────────────────────

  stresses <- rownames(ns_list[[1]]$score)
  samples  <- names(ns_list)

  # ─── stress mode ───────────────────────────────────────────────────────────
  if (mode == "stress") {
    cli::cli_h1(sprintf("Plotting %d stresses across %d samples", length(stresses), length(samples)))
    for (stress in stresses) {
      cli::cli_h2(sprintf("Stress: %s", stress))
      if (zscore) {
        score_z_list <- lapply(ns_list, function(x) scale(as.matrix(x$score), TRUE, TRUE))
        zlim_global  <- max(abs(unlist(lapply(score_z_list, `[[`, stress))), na.rm=TRUE)
      } else {
        zlim_global <- NULL
      }

      p_list <- lapply(samples, function(pt) {
        dat    <- ns_list[[pt]]
        raw_sc <- dat$score[stress, ]
        is_cat <- !is.numeric(raw_sc)
        if (is_cat) {
          sc <- factor(raw_sc,
                       levels = if (!is.null(discrete_colors)) names(discrete_colors) else unique(raw_sc))
        } else {
          sc <- raw_sc
          if (zscore) sc <- as.numeric(scale(sc))
        }
        df <- tibble::tibble(
          x     = dat$coords[colnames(dat$score),"imagecol"],
          y     = dat$coords[colnames(dat$score),"imagerow"],
          score = sc
        )
        p <- ggplot2::ggplot(df, aes(x, y, color = score)) +
          ggplot2::geom_point(size=dot_size, alpha=alpha) +
          ggplot2::coord_fixed() +
          ggplot2::theme_void() +
          ggplot2::ggtitle(pt) +
          ggplot2::theme(plot.title=element_text(size=9,hjust=0.5))
        if (reverse_y) p <- p + ggplot2::scale_y_reverse()

        if (is_cat) {
          if (!is.null(discrete_colors)) {
            p <- p + ggplot2::scale_color_manual(values=discrete_colors, drop=FALSE)
          } else {
            p <- p + ggplot2::scale_color_discrete(drop=FALSE)
          }
          p <- p + ggplot2::theme(legend.position="right")
        } else {
          lims <- if (!is.null(zlim_global)) c(-zlim_global, zlim_global) else NULL
          if (!is.null(lims))
            p <- p + get_color_scale(lims, name="Z-score")
          p <- p + ggplot2::theme(legend.position="none")
        }
        p
      })

      # assemble across patients + legend
      dummy_df <- tibble::tibble(x=1:3, y=1:3, score=c(-zlim_global,0,zlim_global))
      LEG <- suppressWarnings(
        cowplot::get_legend(
          ggplot2::ggplot(dummy_df, aes(x,y,color=score)) +
            ggplot2::geom_point(size=0.25) +
            if (!is.null(zlim_global)) get_color_scale(c(-zlim_global, zlim_global), "Z-score") else ggplot2::scale_color_identity() +
            ggplot2::theme_void() +
            ggplot2::theme(legend.position="right")
        )
      )

      nrow     <- ceiling(length(p_list)/ncol)
      grid     <- patchwork::wrap_plots(p_list, ncol=ncol) +
        patchwork::plot_annotation(title=stress) &
        ggplot2::theme(plot.title=element_text(size=12,hjust=0.5))
      full     <- patchwork::wrap_plots(grid, LEG, ncol=2, widths=c(ncol,1))
      out_file <- file.path(out_dir, sprintf("nutrient_%s_across_patients.pdf", stress))
      save_w   <- pdf_width  %||% (width * ncol)
      save_h   <- pdf_height %||% (height * nrow)
      ggplot2::ggsave(out_file, full,
                      width=save_w, height=save_h, units="in",
                      dpi=dpi, limitsize=FALSE)
      cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }
    return(invisible(NULL))
  }

  # ─── patient/sample mode ────────────────────────────────────────────────────
  cli::cli_h1(sprintf("Plotting %d patients across %d stresses", length(samples), length(stresses)))

  # pre-compute z-lims if needed
  if (zscore) {
    score_z_list <- lapply(ns_list, function(x) {
      m <- scale(as.matrix(x$score), TRUE, TRUE)
      rownames(m) <- rownames(x$score); colnames(m) <- colnames(x$score); m
    })
    stress_zlims  <- setNames(
      sapply(stresses, function(st)
        max(abs(unlist(lapply(score_z_list, `[[`, st))), na.rm=TRUE)
      ), stresses
    )
    zrng          <- range(stress_zlims)
    unify_legend  <- (diff(zrng)/max(zrng)) < 0.25
    if (unify_legend) global_z <- max(stress_zlims)
  } else {
    stress_zlims  <- setNames(rep(NA_real_, length(stresses)), stresses)
    unify_legend  <- FALSE
  }

  plots_by_patient <- list()
  for (pt in samples) {
    cli::cli_h2(sprintf("Patient: %s", pt))
    p_list <- lapply(stresses, function(stress) {
      dat    <- ns_list[[pt]]
      raw_sc <- dat$score[stress, ]
      is_cat <- !is.numeric(raw_sc)
      if (is_cat) {
        sc <- factor(raw_sc,
                     levels = if (!is.null(discrete_colors)) names(discrete_colors)
                     else unique(raw_sc))
      } else {
        sc <- raw_sc
        if (zscore) sc <- as.numeric(scale(sc))
      }
      df <- tibble::tibble(
        x     = dat$coords[colnames(dat$score),"imagecol"],
        y     = dat$coords[colnames(dat$score),"imagerow"],
        score = sc
      )
      p <- ggplot2::ggplot(df, aes(x,y,color=score)) +
        ggplot2::geom_point(size=dot_size, alpha=alpha) +
        ggplot2::coord_fixed() +
        ggplot2::theme_void() +
        ggplot2::ggtitle(stress) +
        ggplot2::theme(plot.title=element_text(size=9,hjust=0.5))
      if (reverse_y) p <- p + ggplot2::scale_y_reverse()

      if (is_cat) {
        if (!is.null(discrete_colors)) {
          p <- p + ggplot2::scale_color_manual(values=discrete_colors, drop=FALSE)
        } else {
          p <- p + ggplot2::scale_color_discrete(drop=FALSE)
        }
        p <- p + ggplot2::theme(legend.position="right")
      } else {
        lims <- if (zscore) {
          if (unify_legend) c(-global_z, global_z)
          else c(-stress_zlims[[stress]], stress_zlims[[stress]])
        } else NULL
        if (!is.null(lims))
          p <- p + get_color_scale(lims, name="Z-score")
        p <- p + ggplot2::theme(legend.position = if (unify_legend) "none" else "right")
      }

      p
    })

    nrow     <- ceiling(length(p_list)/ncol)
    grid     <- patchwork::wrap_plots(p_list, ncol=ncol) +
      patchwork::plot_annotation(title=pt) &
      ggplot2::theme(plot.title=element_text(size=12,hjust=0.5))

    if (zscore && unify_legend) {
      legend_df <- tibble::tibble(x=1:3,y=1:3,score=c(-global_z,0,global_z))
      LEG <- suppressWarnings(
        cowplot::get_legend(
          ggplot2::ggplot(legend_df,aes(x,y,color=score))+
            ggplot2::geom_point(size=0.25)+
            get_color_scale(c(-global_z,global_z),"Z-score")+
            ggplot2::theme_void()+
            ggplot2::theme(legend.position="right")
        )
      )
      full_plot <- patchwork::wrap_plots(grid, LEG, ncol=2, widths=c(ncol,1))
    } else {
      full_plot <- grid
    }

    out_file <- file.path(out_dir, sprintf("patient_%s_across_nutrients.pdf", pt))
    save_w   <- pdf_width  %||% (width * ncol)
    save_h   <- pdf_height %||% (height * nrow)
    ggplot2::ggsave(out_file, full_plot,
                    width=save_w, height=save_h, units="in",
                    dpi=dpi, limitsize=FALSE)
    cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    plots_by_patient[[pt]] <- p_list
  }

  invisible(plots_by_patient)
}

#' Plot nutrient stress maps across patients or per patient across stresses
#'
#' @param ns_list Named list of list(score=matrix, coords=data.frame), or if
#'                multi_list=TRUE a named list of such ns_list objects
#' @param discrete_colors Named vector of colors for categorical values (names = factor levels)
#' @param out_dir Directory to save PDFs
#' @param mode    Character: "stress" (one PDF per stress across patients),
#'                "patient" or "sample" (one PDF per patient across stresses)
#' @param dot_size Point size
#' @param alpha    Point alpha
#' @param zscore   Logical: z-transform scores per stress or per patient
#' @param ncol     Number of cols per row (integer) or vector of ints giving cols for successive rows
#' @param width    Width in inches per col
#' @param height   Height in inches per row
#' @param dpi      Output DPI
#' @param multi_list Logical: if TRUE, treat ns_list as a list of ns_list's,
#'                   plot each with ncol=1 and then combine side-by-side
#' @param pdf_width customize the pdf width
#' @param pdf_height customize the pdf height
#' @param reverse_y Logical: reverse y-axis for the spatial maps
#' @param palette Name of viridis palette ("viridis", "plasma", "magma", "inferno", "cividis")
#'                or a custom vector of colors for gradient scale.
#' @import tibble ggplot2 cli scales patchwork cowplot
#' @export
plot_nutrient_stress <- function(ns_list,
                                 discrete_colors = NULL,
                                 out_dir,
                                 mode = c("stress", "patient", "sample"),
                                 dot_size = 0.2,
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
                                 palette = "viridis") {

  # Helper: flexible layout by row-cols vector
  layout_panels <- function(p_list, ncol_vec) {
    total <- length(p_list)
    if (length(ncol_vec) == 1) {
      return(patchwork::wrap_plots(p_list, ncol = ncol_vec))
    }
    rows <- list()
    idx  <- 1
    max_cols <- max(ncol_vec)
    for (rc in ncol_vec) {
      if (idx > total) break
      end <- min(idx + rc - 1, total)
      rows[[length(rows) + 1]] <- patchwork::wrap_plots(p_list[idx:end], ncol = rc)
      idx <- end + 1
    }
    while (idx <= total) {
      end <- min(idx + max_cols - 1, total)
      rows[[length(rows) + 1]] <- patchwork::wrap_plots(p_list[idx:end], ncol = max_cols)
      idx <- end + 1
    }
    patchwork::wrap_plots(rows, ncol = 1)
  }

  # Helper to choose continuous color scale
  get_color_scale <- function(lims, name = "Z-score") {
    if (is.character(palette)) {
      switch(palette,
             viridis = ggplot2::scale_color_viridis_c(limits = lims, oob = scales::squish, name = name),
             plasma  = ggplot2::scale_color_viridis_c(option = "plasma", limits = lims, oob = scales::squish, name = name),
             magma   = ggplot2::scale_color_viridis_c(option = "magma",  limits = lims, oob = scales::squish, name = name),
             cividis = ggplot2::scale_color_viridis_c(option = "cividis",limits = lims, oob = scales::squish, name = name),
             inferno = ggplot2::scale_color_viridis_c(option = "inferno",limits = lims, oob = scales::squish, name = name),
             {
               cli::cli_alert_warning("Unknown palette '{palette}', falling back to viridis.")
               ggplot2::scale_color_viridis_c(limits = lims, oob = scales::squish, name = name)
             }
      )
    } else if (is.vector(palette) && is.numeric(lims)) {
      ggplot2::scale_color_gradientn(colors = palette, limits = lims, oob = scales::squish, name = name)
    } else {
      cli::cli_abort("`palette` must be a string palette name or a vector of colors.")
    }
  }

  mode <- match.arg(mode)
  if (mode == "sample") mode <- "patient"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # ─── multi_list block ───────────────────────────────────────────────────────
  if (multi_list) {
    if (mode != "patient")
      stop("multi_list = TRUE only supports mode = 'patient'")
    outer_names <- names(ns_list)
    first_ns    <- ns_list[[1]]
    stresses    <- rownames(first_ns[[1]]$score)
    samples     <- names(first_ns)

    cli::cli_h1(sprintf(
      "Multi-list (patient mode): plotting %d patients across %d lists",
      length(samples), length(outer_names)
    ))

    for (pt in samples) {
      cli::cli_h2(sprintf("Patient: %s", pt))
      col_grids <- lapply(outer_names, function(nm) {
        sub_ns <- ns_list[[nm]]
        # compute z-lims per sub-list if needed
        if (zscore) {
          szl <- lapply(sub_ns, function(x) {
            m <- scale(as.matrix(x$score), center=TRUE, scale=TRUE)
            rownames(m) <- rownames(x$score); colnames(m) <- colnames(x$score); m
          })
          stress_zlims_sub <- setNames(
            sapply(stresses, function(st)
              max(abs(unlist(lapply(szl, `[[`, st))), na.rm=TRUE)
            ), stresses
          )
        } else {
          stress_zlims_sub <- setNames(rep(NA_real_, length(stresses)), stresses)
        }

        p_list <- lapply(stresses, function(stress) {
          dat    <- sub_ns[[pt]]
          raw_sc <- dat$score[stress, ]
          is_cat <- !is.numeric(raw_sc)
          if (is_cat) {
            sc <- factor(raw_sc,
                         levels=if (!is.null(discrete_colors)) names(discrete_colors) else unique(raw_sc))
          } else {
            sc <- raw_sc
            if (zscore) sc <- as.numeric(scale(sc))
          }
          df <- tibble::tibble(
            x     = dat$coords[colnames(dat$score),"imagecol"],
            y     = dat$coords[colnames(dat$score),"imagerow"],
            score = sc
          )
          p <- ggplot2::ggplot(df, ggplot2::aes(x,y,color=score)) +
            ggplot2::geom_point(size=dot_size, alpha=alpha) +
            ggplot2::coord_fixed() +
            ggplot2::theme_void() +
            ggplot2::ggtitle(stress) +
            ggplot2::theme(plot.title=ggplot2::element_text(size=9,hjust=0.5))
          if (reverse_y) p <- p + ggplot2::scale_y_reverse()

          if (is_cat) {
            if (!is.null(discrete_colors)) {
              p <- p + ggplot2::scale_color_manual(values=discrete_colors, drop=FALSE)
            } else {
              p <- p + ggplot2::scale_color_discrete(drop=FALSE)
            }
          } else {
            lims <- c(-stress_zlims_sub[[stress]], stress_zlims_sub[[stress]])
            p <- p + get_color_scale(lims, "Z-score")
          }
          p + ggplot2::theme(legend.position="none")
        })

        LEG       <- suppressWarnings(
          cowplot::get_legend(p_list[[1]] + ggplot2::theme(legend.position="right"))
        )
        body_col  <- patchwork::wrap_plots(p_list, ncol=1)
        body_leg  <- patchwork::wrap_plots(body_col, LEG, ncol=2, widths=c(1,0.2))
        title_txt <- ggplot2::ggplot() + ggplot2::theme_void() +
          ggplot2::ggtitle(nm) + ggplot2::theme(plot.title=ggplot2::element_text(size=12,hjust=0.5))
        patchwork::wrap_plots(title_txt, body_leg, ncol=1, heights=c(0.1,0.9))
      })

      full_plot <- patchwork::wrap_plots(col_grids, ncol=length(col_grids))
      out_file  <- file.path(out_dir, sprintf("combined_patient_%s.pdf", pt))
      save_w    <- pdf_width  %||% (width  * length(col_grids))
      save_h    <- pdf_height %||% (height * length(stresses))
      ggplot2::ggsave(out_file, full_plot,
                      width=save_w, height=save_h, units="in",
                      dpi=dpi, limitsize=FALSE)
      cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }
    return(invisible(NULL))
  }

  # ─── single-ns_list logic ───────────────────────────────────────────────────
  stresses <- rownames(ns_list[[1]]$score)
  samples  <- names(ns_list)

  # stress mode
  if (mode == "stress") {
    cli::cli_h1(sprintf("Plotting %d stresses across %d samples", length(stresses), length(samples)))
    for (stress in stresses) {
      cli::cli_h2(sprintf("Stress: %s", stress))
      if (zscore) {
        sz <- lapply(ns_list, function(x) scale(as.matrix(x$score), TRUE, TRUE))
        zlim_global <- max(abs(unlist(lapply(sz, `[[`, stress))), na.rm=TRUE)
      } else {
        zlim_global <- NULL
      }

      p_list <- lapply(samples, function(pt) {
        dat    <- ns_list[[pt]]
        raw_sc <- dat$score[stress, ]
        is_cat <- !is.numeric(raw_sc)
        if (is_cat) {
          sc <- factor(raw_sc,
                       levels=if (!is.null(discrete_colors)) names(discrete_colors) else unique(raw_sc))
        } else {
          sc <- raw_sc
          if (zscore) sc <- as.numeric(scale(sc))
        }
        df <- tibble::tibble(
          x     = dat$coords[colnames(dat$score),"imagecol"],
          y     = dat$coords[colnames(dat$score),"imagerow"],
          score = sc
        )
        p <- ggplot2::ggplot(df, ggplot2::aes(x,y,color=score)) +
          ggplot2::geom_point(size=dot_size, alpha=alpha) +
          ggplot2::coord_fixed() +
          ggplot2::theme_void() +
          ggplot2::ggtitle(pt) +
          ggplot2::theme(plot.title=ggplot2::element_text(size=9,hjust=0.5))
        if (reverse_y) p <- p + ggplot2::scale_y_reverse()

        if (is_cat) {
          if (!is.null(discrete_colors))
            p <- p + ggplot2::scale_color_manual(values=discrete_colors, drop=FALSE)
          else
            p <- p + ggplot2::scale_color_discrete(drop=FALSE)
          p <- p + ggplot2::theme(legend.position="right")
        } else {
          lims <- if (!is.null(zlim_global)) c(-zlim_global, zlim_global) else NULL
          if (!is.null(lims))
            p <- p + get_color_scale(lims, "Z-score")
          p <- p + ggplot2::theme(legend.position="none")
        }
        p
      })

      # legend setup for numeric
      if (!is.null(zlim_global)) {
        legend_df <- tibble::tibble(x=1:3,y=1:3,score=c(-zlim_global,0,zlim_global))
        LEG <- suppressWarnings(
          cowplot::get_legend(
            ggplot2::ggplot(legend_df, ggplot2::aes(x,y,color=score))+
              ggplot2::geom_point(size=0.25)+
              get_color_scale(c(-zlim_global,zlim_global),"Z-score")+
              ggplot2::theme_void()+
              ggplot2::theme(legend.position="right")
          )
        )
      } else {
        LEG <- NULL
      }

      grid_body <- layout_panels(p_list, ncol)
      grid_full <- if (!is.null(LEG)) {
        grid_body + patchwork::plot_annotation(title=stress) &
          ggplot2::theme(plot.title=ggplot2::element_text(size=12,hjust=0.5)) ->
          g1
        patchwork::wrap_plots(g1, LEG, ncol=2, widths=c(1,0.2))
      } else {
        grid_body + patchwork::plot_annotation(title=stress) &
          ggplot2::theme(plot.title=ggplot2::element_text(size=12,hjust=0.5))
      }

      out_file <- file.path(out_dir, sprintf("nutrient_%s_across_patients.pdf", stress))
      save_w   <- pdf_width  %||% (width  * ifelse(length(ncol)==1, ncol, max(ncol)))
      save_h   <- pdf_height %||% (height * ceiling(length(p_list)/ifelse(length(ncol)==1, ncol, max(ncol))))
      ggplot2::ggsave(out_file, grid_full,
                      width=save_w, height=save_h, units="in",
                      dpi=dpi, limitsize=FALSE)
      cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }
    return(invisible(NULL))
  }

  # patient/sample mode
  cli::cli_h1(sprintf("Plotting %d patients across %d stresses", length(samples), length(stresses)))

  # pre-compute z-lims
  if (zscore) {
    szl <- lapply(ns_list, function(x) {
      m <- scale(as.matrix(x$score), TRUE, TRUE)
      rownames(m) <- rownames(x$score); colnames(m) <- colnames(x$score); m
    })
    stress_zlims <- setNames(
      sapply(stresses, function(st)
        max(abs(unlist(lapply(szl, `[[`, st))), na.rm=TRUE)
      ), stresses
    )
    zrng         <- range(stress_zlims)
    unify        <- (diff(zrng)/max(zrng)) < 0.25
    if (unify) global_z <- max(stress_zlims)
  } else {
    stress_zlims <- setNames(rep(NA_real_, length(stresses)), stresses)
    unify        <- FALSE
  }

  for (pt in samples) {
    cli::cli_h2(sprintf("Patient: %s", pt))
    p_list <- lapply(stresses, function(stress) {
      dat    <- ns_list[[pt]]
      raw_sc <- dat$score[stress, ]
      is_cat <- !is.numeric(raw_sc)
      if (is_cat) {
        sc <- factor(raw_sc,
                     levels=if (!is.null(discrete_colors)) names(discrete_colors) else unique(raw_sc))
      } else {
        sc <- raw_sc
        if (zscore) sc <- as.numeric(scale(sc))
      }
      df <- tibble::tibble(
        x     = dat$coords[colnames(dat$score),"imagecol"],
        y     = dat$coords[colnames(dat$score),"imagerow"],
        score = sc
      )
      p <- ggplot2::ggplot(df, ggplot2::aes(x,y,color=score)) +
        ggplot2::geom_point(size=dot_size, alpha=alpha) +
        ggplot2::coord_fixed() +
        ggplot2::theme_void() +
        ggplot2::ggtitle(stress) +
        ggplot2::theme(plot.title=ggplot2::element_text(size=9,hjust=0.5))
      if (reverse_y) p <- p + ggplot2::scale_y_reverse()

      if (is_cat) {
        if (!is.null(discrete_colors))
          p <- p + ggplot2::scale_color_manual(values=discrete_colors, drop=FALSE)
        else
          p <- p + ggplot2::scale_color_discrete(drop=FALSE)
        p <- p + ggplot2::theme(legend.position="right")
      } else {
        lims <- if (zscore) {
          if (unify) c(-global_z,global_z)
          else c(-stress_zlims[[stress]],stress_zlims[[stress]])
        } else NULL
        if (!is.null(lims))
          p <- p + get_color_scale(lims,"Z-score")
        p <- p + ggplot2::theme(legend.position = if (unify) "none" else "right")
      }
      p
    })

    grid_body <- layout_panels(p_list, ncol)
    if (zscore && unify) {
      legend_df <- tibble::tibble(x=1:3,y=1:3,score=c(-global_z,0,global_z))
      LEG <- suppressWarnings(
        cowplot::get_legend(
          ggplot2::ggplot(legend_df, ggplot2::aes(x,y,color=score))+
            ggplot2::geom_point(size=0.25)+
            get_color_scale(c(-global_z,global_z),"Z-score")+
            ggplot2::theme_void()+
            ggplot2::theme(legend.position="right")
        )
      )
      grid_full <- patchwork::wrap_plots(
        grid_body + patchwork::plot_annotation(title=pt) &
          ggplot2::theme(plot.title=ggplot2::element_text(size=12,hjust=0.5)),
        LEG,
        ncol=2, widths=c(1,0.2)
      )
    } else {
      grid_full <- grid_body +
        patchwork::plot_annotation(title=pt) &
        ggplot2::theme(plot.title=ggplot2::element_text(size=12,hjust=0.5))
    }

    out_file <- file.path(out_dir, sprintf("patient_%s_across_nutrients.pdf", pt))
    save_w   <- pdf_width  %||% (width  * ifelse(length(ncol)==1, ncol, max(ncol)))
    save_h   <- pdf_height %||% (height * ceiling(length(p_list)/ifelse(length(ncol)==1, ncol, max(ncol))))
    ggplot2::ggsave(out_file, grid_full,
                    width=save_w, height=save_h, units="in",
                    dpi=dpi, limitsize=FALSE)
    cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
  }

  invisible(NULL)
}

#' Plot nutrient stress maps across patients or per patient across stresses
#'
#' @param ns_list Named list of list(score=matrix, coords=data.frame), or if
#'                multi_list=TRUE a named list of such ns_list objects
#' @param discrete_colors Named vector of colors for categorical values (names = factor levels)
#' @param out_dir Directory to save PDFs
#' @param mode    Character: "stress" (one PDF per stress across patients),
#'                "patient" or "sample" (one PDF per patient across stresses)
#' @param dot_size Point size
#' @param alpha    Point alpha
#' @param zscore   Logical: z-transform scores per stress or per patient
#' @param ncol     Number of cols per row (integer) or vector of ints giving cols for successive rows
#' @param width    Width in inches per col
#' @param height   Height in inches per row
#' @param dpi      Output DPI
#' @param multi_list Logical: if TRUE, treat ns_list as a list of ns_list's,
#'                   plot each with ncol=1 and then combine side-by-side
#' @param pdf_width customize the pdf width
#' @param pdf_height customize the pdf height
#' @param reverse_y Logical: reverse y-axis for the spatial maps
#' @param palette Name of viridis palette ("viridis", "plasma", "magma", "inferno", "cividis"),
#'                "greyblue" for a light grey → blue scale (squished at 0 and 3),
#'                or a custom vector of colors for gradient scale.
#' @param legend_dot_size Numeric: size of points in the legend
#' @param legend_title    Character: title for the legend scale
#' @import tibble ggplot2 cli scales patchwork cowplot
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
                                 hex_expand  = 1.02,
                                 legend_dot_size = 0.25,
                                 legend_title    = "Z-score",
                                 na_color        = "grey90") {

  # Helper: flexible layout by row-cols vector
  layout_panels <- function(p_list, ncol_vec) {
    total <- length(p_list)
    if (length(ncol_vec) == 1) {
      return(patchwork::wrap_plots(p_list, ncol = ncol_vec))
    }
    rows <- list(); idx <- 1; max_cols <- max(ncol_vec)
    for (rc in ncol_vec) {
      if (idx > total) break
      end <- min(idx + rc - 1, total)
      rows[[length(rows) + 1]] <- patchwork::wrap_plots(p_list[idx:end], ncol = rc)
      idx <- end + 1
    }
    while (idx <= total) {
      end <- min(idx + max_cols - 1, total)
      rows[[length(rows) + 1]] <- patchwork::wrap_plots(p_list[idx:end], ncol = max_cols)
      idx <- end + 1
    }
    patchwork::wrap_plots(rows, ncol = 1)
  }

  # Helper to choose continuous color scale
  get_color_scale <- function(lims, name) {
    if (is.character(palette)) {
      switch(palette,
             viridis = ggplot2::scale_color_viridis_c(limits = lims, oob = scales::squish, name = name),
             plasma  = ggplot2::scale_color_viridis_c(option="plasma", limits = lims, oob = scales::squish, name = name),
             magma   = ggplot2::scale_color_viridis_c(option="magma",  limits = lims, oob = scales::squish, name = name),
             cividis = ggplot2::scale_color_viridis_c(option="cividis",limits = lims, oob = scales::squish, name = name),
             inferno = ggplot2::scale_color_viridis_c(option="inferno",limits = lims, oob = scales::squish, name = name),
             greyblue = ggplot2::scale_color_gradientn(
               colours = c("lightgrey", "blue"),
               limits  = c(0, 3),
               oob     = scales::squish,
               name    = name
             ),
             {
               cli::cli_alert_warning(sprintf("Unknown palette '%s', falling back to viridis.", palette))
               ggplot2::scale_color_viridis_c(limits = lims, oob = scales::squish, name = name)
             }
      )
    } else if (is.vector(palette) && is.numeric(lims)) {
      ggplot2::scale_color_gradientn(colors = palette, limits = lims, oob = scales::squish, name = name)
    } else {
      cli::cli_abort("`palette` must be a string palette name or a vector of colors.")
    }
  }

  mode <- match.arg(mode)
  if (mode == "sample") mode <- "patient"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


  # ─── multi_list = TRUE + mode = "patient" ────────────────────────────────────
  if (multi_list) {
    if (mode != "patient")
      stop("multi_list = TRUE only supports mode = 'patient'")

    groups   <- names(ns_list)                                  # e.g. "Pt-1","Pt-2",…
    stresses <- rownames(ns_list[[1]][[1]]$score)

    cli::cli_h1(sprintf("Multi-list patient mode: %d groups × %d stresses",
                        length(groups), length(stresses)))

    for (grp in groups) {
      sub_ns <- ns_list[[grp]]                                 # second level
      reps   <- names(sub_ns)

      cli::cli_h2(sprintf("Group: %s  (replicates: %s)",
                          grp, paste(reps, collapse = ", ")))

      # build one ggplot per (replicate × stress)
      p_list <- unlist(lapply(reps, function(pt) {
        dat0   <- sub_ns[[pt]]
        coords <- dat0$coords[colnames(dat0$score), c("imagecol","imagerow")]

        # compute hex radius
        dmat  <- as.matrix(dist(coords)); diag(dmat) <- NA_real_
        hex_r <- min(dmat, na.rm = TRUE) / 2 * hex_expand

        lapply(stresses, function(stress) {
          raw    <- dat0$score[stress, ]
          num    <- suppressWarnings(as.numeric(raw))
          is_num <- !any(is.na(num))

          if (is_num) {
            sc <- if (zscore) as.numeric(scale(num)) else num
          } else {
            sc <- raw
            if (!is.null(discrete_colors)) {
              sc <- factor(sc, levels = names(discrete_colors))
            } else {
              sc <- factor(sc)
            }
          }

          df <- tibble::tibble(
            x     = coords[,"imagecol"],
            y     = coords[,"imagerow"],
            score = sc
          )

          p <- ggplot2::ggplot(df, aes(
            x0 = x, y0 = y,
            r  = hex_r, sides = 6L, angle = pi/6,
            fill = score
          )) +
            geom_regon(alpha = alpha, colour = NA) +
            coord_fixed() +
            theme_void() +
            ggtitle(sprintf("%s | %s", pt, stress)) +
            theme(plot.title = element_text(size=9, hjust=0.5))

          if (reverse_y) p <- p + scale_y_reverse()

          if (is_num) {
            lims <- if (zscore) c(-2.1, 2.1) else NULL
            if (palette == "greyblue") {
              p <- p + scale_fill_gradientn(
                colours = c("lightgrey", "blue"),
                limits  = c(0, 3),
                oob     = scales::squish,
                name    = legend_title
              )
            } else {
              p <- p + scale_fill_viridis_c(
                limits = lims,
                oob    = scales::squish,
                name   = legend_title
              )
            }
          } else {
            if (!is.null(discrete_colors)) {
              p <- p + scale_fill_manual(values   = discrete_colors,
                                         na.value = na_color,
                                         name     = legend_title,
                                         drop     = FALSE)
            } else {
              p <- p + scale_fill_viridis_d(name = legend_title)
            }
          }

          p
        })
      }), recursive = FALSE)

      # tile them: use YOUR ncol so that each replicate’s row has `ncol` columns
      full <- layout_panels(p_list, ncol) +
        plot_annotation(title = grp) &
        theme(plot.title = element_text(size=12, hjust=0.5))

      out_file <- file.path(out_dir, sprintf("%s_across_replicates.pdf", grp))
      ggplot2::ggsave(out_file, full,
                      width  = pdf_width  %||% (width  * ncol),
                      height = pdf_height %||% (height * ceiling(length(p_list)/ncol)),
                      units  = "in", dpi = dpi, limitsize = FALSE)
      cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }

    return(invisible(NULL))
  }



  # ─── single-ns_list logic ───────────────────────────────────────────────────
  stresses <- rownames(ns_list[[1]]$score)
  samples  <- names(ns_list)

  # ─── stress mode ─────────────────────────────────────────────────────────────
  if (mode == "stress") {
    cli::cli_h1(sprintf("Plotting %d stresses across %d samples", length(stresses), length(samples)))

    for (stress in stresses) {
      cli::cli_h2(sprintf("Stress: %s", stress))

      zlim_global <- NULL

      # 1) compute global z‐limit
      if (zscore) {
        score_z_list <- lapply(ns_list, function(x) scale(as.matrix(x$score), center = TRUE, scale = TRUE))
        all_z <- unlist(lapply(score_z_list, function(z) z[stress, ]), use.names = FALSE)
        zlim_global <- max(abs(all_z), na.rm = TRUE)
      }

      # 2) build one plot per sample, each locally z‐scored but colored on the same limits
      p_list <- lapply(samples, function(pt) {
        dat    <- ns_list[[pt]]
        raw_sc <- dat$score[stress, ]
        is_cat <- !is.numeric(raw_sc)

        sc <- dat$score[stress, ]
        if (zscore) sc <- as.numeric(scale(sc))

        df <- tibble::tibble(
          x     = dat$coords[colnames(dat$score), "imagecol"],
          y     = dat$coords[colnames(dat$score), "imagerow"],
          score = sc
        )

        if (is.null(dot_size)) {
          # compute pairwise distances, find the minimum non‐zero

          dmat    <- as.matrix(dist(df[,c("x","y")]))
          diag(dmat) <- NA_real_
          hex_r   <- min(dmat, na.rm=TRUE) / 2 * hex_expand

          # add constant columns for sides & angle
          df$hex_r <- hex_r
          df$sides <- 6L
          df$angle <- pi/6

          p <- ggplot(df, aes(
            x0    = x,
            y0    = y,
            r     = hex_r,
            sides = sides,
            angle = angle,
            fill  = score
          )) +
            geom_regon() +
            {
              if (identical(palette, "greyblue")) {
                # 0..2 maps lightgrey→blue; <0 clamps to 0 (lightgrey), >2 clamps to 2 (blue)
                scale_fill_gradientn(
                  colours = c("lightgrey", "blue"),
                  limits  = c(0, 3),
                  oob     = scales::squish,
                  name    = legend_title
                )
              } else {
                # original viridis continuous scale
                scale_fill_viridis_c(
                  # limits = c(-zlim_global, zlim_global),
                  limits = c(-2.1, 2.1),
                  oob    = scales::squish,
                  name   = legend_title
                )
              }
            } +
            coord_fixed() +
            theme_void() +
            ggtitle(pt) +
            theme(plot.title = element_text(size = 9, hjust = 0.5))



        } else {
          p <- ggplot(df, aes(x = x, y = y, colour = score)) +
            geom_point(size = dot_size, alpha = alpha) +
            get_color_scale(
              # c(-zlim_global, zlim_global),
              c(-2.1, 2.1),

              legend_title
            ) +
            coord_fixed() +
            theme_void() +
            ggtitle(pt) +
            theme(plot.title = element_text(size = 9, hjust = 0.5))
        }

        if (reverse_y) {
          p <- p + ggplot2::scale_y_reverse()
        }

        if (is_cat) {
          # categorical mode unchanged
          if (!is.null(discrete_colors)) {
            p <- p +
              ggplot2::scale_color_manual(values = discrete_colors, na.value = na_color,  name = legend_title, drop = FALSE) +
              ggplot2::guides(color = ggplot2::guide_legend(
                override.aes = list(size = legend_dot_size)
              ))
          } else {
            p <- p +
              ggplot2::scale_color_discrete(name = legend_title, drop = FALSE) +
              ggplot2::guides(color = ggplot2::guide_legend(
                override.aes = list(size = legend_dot_size)
              ))
          }
          p <- p + ggplot2::theme(legend.position = "right")

        } else {
          # numeric: common limits only if zscore
          if (zscore && !is.null(zlim_global)) {
            # lims <- c(-zlim_global, zlim_global)
            lims <- c(-2.1, 2.1)

            p <- p +
              get_color_scale(lims, legend_title) +
              ggplot2::guides(color = ggplot2::guide_legend(
                override.aes = list(size = legend_dot_size)
              )) +
              ggplot2::theme(legend.position = "right")
          } else {
            # no z‐score: show default legend
            p <- p + ggplot2::theme(legend.position = "right")
          }
        }

        p
      })

      # 3) assemble & save
      full <- layout_panels(p_list, ncol) +
        patchwork::plot_annotation(title = stress) &
        ggplot2::theme(plot.title = ggplot2::element_text(size = 12, hjust = 0.5))

      out_file <- file.path(out_dir, sprintf("nutrient_%s_across_patients.pdf", stress))
      save_w   <- pdf_width  %||% (width  * max(ncol))
      save_h   <- pdf_height %||% (height * ceiling(length(p_list) / max(ncol)))

      ggplot2::ggsave(out_file, full,
                      width  = save_w, height = save_h,
                      units  = "in", dpi = dpi, limitsize = FALSE)
      cli::cli_alert_success(sprintf("Saved %s", basename(out_file)))
    }

    return(invisible(NULL))
  }

  # ─── patient/sample mode ──────────────────────────────────────────────────────
  cli::cli_h1(sprintf("Plotting %d patients across %d stresses", length(samples), length(stresses)))

  for (pt in samples) {
    cli_h2(sprintf("Patient: %s", pt))
    dat0   <- ns_list[[pt]]
    coords <- dat0$coords[colnames(dat0$score), c("imagecol","imagerow")]

    # 1) compute a single hex radius per patient
    dmat    <- as.matrix(dist(coords))
    diag(dmat) <- NA_real_
    hex_r   <- min(dmat, na.rm=TRUE) / 2 * hex_expand





    p_list <- lapply(stresses, function(stress) {
      raw <- dat0$score[stress, ]

      # detect truly‐numeric
      num  <- suppressWarnings(as.numeric(raw))
      is_num <- !any(is.na(num))

      # prepare a score vector for plotting
      if (is_num) {
        sc <- if (zscore) as.numeric(scale(num, center = TRUE, scale = TRUE)) else num


      } else {
        sc <- raw
        # for cats, force a factor with discrete palette’s names if given:
        if (!is.null(discrete_colors)) {
          sc <- factor(sc, levels = names(discrete_colors))
        } else {
          sc <- factor(sc)
        }
      }

      # build the plot data
      df <- tibble(
        x      = coords[ , "imagecol"],
        y      = coords[ , "imagerow"],
        score  = sc,
        hex_r  = hex_r,
        sides  = 6L,
        angle  = pi/6
      )

      # start the ggplot
      p <- ggplot(df, aes(
        x0    = x, y0    = y,
        r     = hex_r,
        sides = sides,
        angle = angle,
        fill  = score
      )) +
        geom_regon(alpha = alpha) +
        coord_fixed() +
        theme_void() +
        ggtitle(stress) +
        theme(
          plot.title      = element_text(size=9, hjust=0.5),
          legend.position = "right"
        )

      if (reverse_y) p <- p + scale_y_reverse()

      # fill scale
      if (is_num) {
        # continuous viridis
        # lims <- if (zscore) c(-max(abs(df$score), na.rm=TRUE),
        #                       max(abs(df$score), na.rm=TRUE)) else NULL
        lims <- if (zscore) c(-2.1,2.1) else NULL

        # Approximately 95% of the data falls within two standard deviations of the mean (z-scores between -2 and 2).
        # Approximately 99.7% of the data falls within three standard deviations of the mean (z-scores between -3 and 3).
        if (palette == "greyblue") {
          p <- p + scale_fill_gradientn(
            colours = c("lightgrey", "blue"),
            limits  = c(0, 3),
            oob     = scales::squish,
            name    = legend_title
          )
        } else {
          p <- p + scale_fill_viridis_c(
            limits = lims,
            oob    = scales::squish,
            name   = legend_title
          )
        }
      } else {
        # categorical fill
        if (!is.null(discrete_colors)) {
          p <- p + scale_fill_manual(
            values = discrete_colors,
            na.value = na_color,
            name   = legend_title,
            drop   = FALSE
          )
        } else {
          p <- p + scale_fill_viridis_d(
            name = legend_title,
            option = "B"
          )
        }
      }

      p
    })

    # assemble & save
    final <- layout_panels(p_list, ncol) +
      plot_annotation(title = pt) &
      theme(plot.title = element_text(size=12, hjust=0.5))

    out_file <- file.path(out_dir, sprintf("patient_%s_across_nutrients.pdf", pt))
    ggsave(out_file, final,
           width  = pdf_width  %||% (width  * ncol),
           height = pdf_height %||% (height * ceiling(length(p_list)/ncol)),
           units  = "in", dpi = dpi, limitsize = FALSE)

    cli_alert_success(sprintf("Saved %s", basename(out_file)))
  }

  invisible(NULL)
}





