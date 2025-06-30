#' @title Detect Available Cores
#' @export
detect_cores <- function(leave_free = 1L) {
  max(1, parallel::detectCores(logical = FALSE) - leave_free)
}

# internal helper: build ggspData from meta
# internal helper: build a ggspData from meta
.make_ggsp <- function(meta, pt, type, ref = NULL, method = NULL) {
  if (type == "ns") {
    # only nutrient-stress entries
    md_coords <- meta %>%
      dplyr::filter(PT_ID == pt, !is.na(nutrient_stress), Data_Type == "coords")
    md_values <- meta %>%
      dplyr::filter(PT_ID == pt, !is.na(nutrient_stress), Data_Type == "value")
  } else if (type == "ct") {
    # only deconvolution entries
    md_coords <- meta %>%
      dplyr::filter(
        PT_ID == pt,
        ref_data      == ref,
        deconv_method == method,
        Data_Type     == "coords"
      )
    md_values <- meta %>%
      dplyr::filter(
        PT_ID == pt,
        ref_data      == ref,
        deconv_method == method,
        Data_Type     == "value"
      )
  } else {
    stop("Unknown type: ", type)
  }

  # sanity check
  if (nrow(md_coords) != 1 || nrow(md_values) != 1) {
    stop("Could not uniquely find coords/value for pt=", pt, " type=", type)
  }

  coords <- read.csv(md_coords$path, row.names = 1) %>%
    tibble::rownames_to_column("spot")
  vals <- read.csv(md_values$path, row.names = 1, check.names = FALSE) %>%
    tibble::rownames_to_column("spot")

  new_ggspData(coords, vals)
}


# shared-legend helpers
.make_shared_legend_continuous <- function(obj, var) {
  df <- data.frame(x=1:3,y=1:3,v=c(-1,0,1))
  patchwork::get_legend(
    ggplot2::ggplot(df, ggplot2::aes(x,y,color=v)) +
      ggplot2::geom_point() +
      ggplot2::scale_color_viridis_c(name = var) +
      ggplot2::theme_void()
  )
}
.make_shared_legend_alpha <- function() {
  df <- data.frame(x=1:3,y=1:3,a=c(0,0.5,1))
  patchwork::get_legend(
    ggplot2::ggplot(df, ggplot2::aes(x,y,alpha=a)) +
      ggplot2::geom_point(size=4) +
      ggplot2::scale_alpha_continuous(name="Proportion",limits=c(0,1)) +
      ggplot2::theme_void()
  )
}

#' @title Per‐Patient Combined Workflow
#' @export
plot_per_patient <- function(meta,
                             ref_data,
                             deconv_method,
                             out_dir = "per_patient_combined",
                             ncol = 5) {
  future::plan(future::multisession, workers = detect_cores())
  pts <- unique(meta$PT_ID[meta$ref_data==ref_data & meta$deconv_method==deconv_method])
  furrr::future_walk(pts, function(pt) {
    obj_ns <- .make_ggsp(meta, pt, "ns")
    obj_ct <- .make_ggsp(meta, pt, "ct", ref_data, deconv_method)
    p1 <- plot_ggsp(obj_ns, vars = names(obj_ns$values)[-1],
                    map_fn = map_continuous,
                    layout = list(type="grid", ncol=ncol),
                    legend = "collect")
    p2 <- plot_ggsp(obj_ct, vars = names(obj_ct$values)[-1],
                    map_fn = map_alpha,
                    layout = list(type="grid", ncol=ncol),
                    legend = "keep")
    combined <- p1 / p2 + patchwork::plot_layout(heights=c(1,1.2))
    out <- file.path(out_dir, paste0(pt,"_",deconv_method,"_",ref_data,".pdf"))
    dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
    ggplot2::ggsave(out, combined,
                    width  = 4*ncol,
                    height = 2.5*(ceiling(length(names(obj_ns$values)[-1])/ncol) +
                                    1.2*ceiling(length(names(obj_ct$values)[-1])/ncol)))
  })
}

#' @title Across‐Patients Nutrient‐Stress
#' @export
plot_across_nutrient <- function(meta, out_dir="across_patients", ncol=5) {
  future::plan(future::multisession, workers = detect_cores())
  stresses <- rownames(read.csv(meta$path[meta$Data_Type=="value"][1], row.names=1))
  furrr::future_walk(stresses, function(s) {
    objs   <- lapply(unique(meta$PT_ID), .make_ggsp, meta=meta, type="ns")
    panels <- lapply(objs, plot_ggsp, vars = s,
                     map_fn = map_continuous,
                     layout = list(type="grid", ncol = 1),
                     legend = FALSE)
    LEG <- .make_shared_legend_continuous(objs[[1]], s)
    grid <- patchwork::wrap_plots(panels, ncol = ncol)
    full <- grid + LEG +
      patchwork::plot_layout(ncol=2, widths=c(ncol,1)) +
      patchwork::plot_annotation(title = s)
    out <- file.path(out_dir, paste0("nutrient_", s, ".pdf"))
    dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
    ggplot2::ggsave(out, full,
                    width = 2*ncol,
                    height = 1.5 * ceiling(length(panels)/ncol))
  })
}

#' @title Across‐Patients Deconvolution
#' @export
plot_across_deconv <- function(meta,
                               ref_data,
                               deconv_method,
                               out_dir="across_patients",
                               ncol=5) {
  future::plan(future::multisession, workers = detect_cores())
  sample <- meta %>%
    dplyr::filter(ref_data==ref_data,
                  deconv_method==deconv_method,
                  Data_Type=="value") %>%
    dplyr::slice(1)
  types <- colnames(read.csv(sample$path, row.names=1, check.names=FALSE))
  furrr::future_walk(types, function(cty) {
    objs   <- purrr::compact(lapply(unique(meta$PT_ID), function(pt) {
      sub <- meta %>% dplyr::filter(PT_ID==pt, ref_data==ref_data,
                                    deconv_method==deconv_method)
      if (nrow(sub) < 2) return(NULL)
      .make_ggsp(meta, pt, "ct", ref_data, deconv_method)
    }))
    panels <- lapply(objs, plot_ggsp, vars=cty,
                     map_fn = map_alpha,
                     layout = list(type="grid", ncol=1),
                     legend = FALSE,
                     point_params=list(size=0.2))
    LEG2 <- .make_shared_legend_alpha()
    grid2 <- patchwork::wrap_plots(panels, ncol = min(ncol, length(panels)))
    full2 <- grid2 + LEG2 +
      patchwork::plot_layout(ncol=2, widths=c(min(ncol, length(panels)),1)) +
      patchwork::plot_annotation(title = cty)
    out <- file.path(out_dir,
                     paste0(ref_data,"_",deconv_method,"_celltype_", gsub(" ","_",cty),".pdf"))
    dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
    ggplot2::ggsave(out, full2,
                    width  = 2 * min(ncol, length(panels)),
                    height = 2.5 * ceiling(length(panels)/ncol))
  })
}
