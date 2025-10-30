library(dplyr)
library(tidyr)
library(stringr)

# 1) cell-type deconvolution metadata
ct_meta <- list.files("cell_type_deconvolution",
                      pattern="\\.csv$", recursive=TRUE, full.names=TRUE) %>%
  tibble(path = .) %>%
  mutate(fname = basename(path)) %>%
  # GSE_ID_author_deconv_refdata_PTID_datatype.csv
  separate(fname,
           into = c("GES_ID","author","deconv_method","ref_data","PT_ID","Data_Type_ext"),
           sep = "_",
           remove = FALSE,
           fill = "right") %>%
  mutate(
    Data_Type = if_else(grepl("prop", Data_Type_ext),"value","coords"),
    nutrient_stress = NA_character_
  ) %>%
  select(GES_ID, author, ref_data, PT_ID, deconv_method, Data_Type, path, nutrient_stress) |>
  dplyr::filter(PT_ID  != "Pt-1B") |> dplyr::filter(PT_ID  != "Pt-9C")

# 2) nutrient-stress metadata
ns_paths <- c(
  list.files("nutrient_stress_score/score", pattern="\\.csv$", full.names=TRUE),
  list.files("nutrient_stress_score/coord", pattern="\\.csv$", full.names=TRUE)
)
ns_paths <- ns_paths[!grepl("_log1p\\.csv$", ns_paths)]

ns_meta <- tibble(path = ns_paths) %>%
  mutate(
    fname       = basename(path),
    # infer Data_Type strictly by which subfolder it came from:
    Data_Type   = if_else(str_detect(path, "/score/"), "value", "coords"),
    # pull out the pieces we care about via simple word() + regex
    GES_ID      = word(fname, 1, sep = "_"),
    author      = word(fname, 2, sep = "_"),
    nutrient_stress = word(fname, 3, sep = "_"),
    PT_ID       = str_extract(fname, "Pt-[0-9]+[A-Z]?")
  ) %>%
  select(GES_ID, author, nutrient_stress, PT_ID, Data_Type, path) %>%
  filter(! PT_ID %in% c("Pt-1B","Pt-9C"))

# 3) bind together if desired
meta_table <- bind_rows(
  ct_meta,
  ns_meta
)

readr::write_csv(meta_table, "plot_meta_table.csv")


library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)

# ────────────────────────────────────────────────────────────────────────────────
# PARAMETERS & SETUP
# ────────────────────────────────────────────────────────────────────────────────

out_dir  <- "per_patient_combined"
nut_cols <- 5    # nutrient‐stress panels per row
ct_cols  <- 5    # cell‐type panels per row

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# NOTE: This script assumes you already have two tibbles in your environment:
#   • ct_meta : with columns GES_ID, author, ref_data, PT_ID, deconv_method, Data_Type ("coords"/"value"), path
#   • ns_meta : with columns GES_ID, author, nutrient_stress, PT_ID, Data_Type ("coords"/"value"), path
# ────────────────────────────────────────────────────────────────────────────────

# ct_meta <- ct_meta |> dplyr::filter(ref_data == "Raghavan") |> dplyr::filter(deconv_method == "cell2location")
for (pt in unique(ct_meta$PT_ID)) {

  # ──────────────────────────────────────────────────────────────────────────────
  # 1) Build the nutrient-stress “top” block (z-scored, shared legend)
  # ──────────────────────────────────────────────────────────────────────────────
  coords_ns <- ns_meta %>%
    filter(PT_ID == pt, Data_Type == "coords") %>%
    pull(path) %>%
    read.csv(row.names = 1)

  score_ns <- ns_meta %>%
    filter(PT_ID == pt, Data_Type == "value") %>%
    pull(path) %>%
    read.csv(row.names = 1, check.names = FALSE)

  # ----> this z-scores **columns** (i.e. each barcode across the 7 stresses)
  score_mat <- as.matrix(score_ns)
  score_z   <- scale(score_mat, center = TRUE, scale = TRUE)
  zlim      <- max(abs(score_z), na.rm = TRUE)   # symmetric color limits

  stress_names <- rownames(score_z)
  nut_plots <- lapply(stress_names, function(sig) {
    barcodes <- colnames(score_z)
    df <- data.frame(
      x     = coords_ns[barcodes, "x"],
      y     = coords_ns[barcodes, "y"],
      score = score_z[sig, barcodes]
    )
    ggplot(df, aes(x, y, color = score)) +
      geom_point(size = 0.5, alpha = 0.99) +
      scale_color_viridis_c(
        name   = "Nutrient-score",
        limits = c(-zlim, zlim)
      ) +
      ggtitle(sig) +
      coord_fixed() +
      theme_void() +
      theme(plot.title     = element_text(size = 10, hjust = 0.5))
  })

  top_block <- wrap_plots(nut_plots, ncol = nut_cols, guides = "collect") &
    theme(legend.position = "right")


  # ──────────────────────────────────────────────────────────────────────────────
  # 2) Build & save the cell-type “bottom” block for each (ref_data, method)
  # ──────────────────────────────────────────────────────────────────────────────
  combos <- ct_meta %>%
    filter(PT_ID == pt, Data_Type == "value") %>%
    distinct(ref_data, deconv_method)

  for (i in seq_len(nrow(combos))) {
    ref    <- combos$ref_data[i]
    method <- combos$deconv_method[i]

    coords_ct <- ct_meta %>%
      filter(
        PT_ID         == pt,
        ref_data      == ref,
        deconv_method == method,
        Data_Type     == "coords"
      ) %>%
      pull(path) %>%
      read.csv(row.names = 1)

    prop_ct <- ct_meta %>%
      filter(
        PT_ID         == pt,
        ref_data      == ref,
        deconv_method == method,
        Data_Type     == "value"
      ) %>%
      pull(path) %>%
      read.csv(row.names = 1, check.names = FALSE)

    # If dimensions mismatch, transpose so rows = spots, cols = cell types
    if (nrow(prop_ct) != nrow(coords_ct)) {
      prop_ct <- as.data.frame(t(prop_ct), check.names = FALSE)
    }

    df_ct <- bind_cols(
      as.data.frame(coords_ct) %>% setNames(c("x", "y")),
      prop_ct
    ) %>%
      pivot_longer(
        cols      = -c(x, y),
        names_to  = "cell_type",
        values_to = "proportion"
      )

    types <- unique(df_ct$cell_type)
    pal   <- setNames(
      colorRampPalette(brewer.pal(8, "Dark2"))(length(types)),
      types
    )

    ct_plots <- lapply(types, function(cty) {
      sub <- filter(df_ct, cell_type == cty)
      ggplot(sub, aes(x, y, alpha = proportion)) +
        geom_point(color = pal[cty], size = 1) +
        scale_alpha_continuous(
          name   = "Proportion",
          limits = c(0, 1),
          range  = c(0.1, 1)
        ) +
        coord_fixed() +
        theme_void() +
        ggtitle(cty) +
        theme(plot.title     = element_text(size = 9, hjust = 0.5))
    })

    bottom_block <- wrap_plots(ct_plots, ncol = ct_cols, guides = "keep") &
      theme(legend.position = "right")

    # combine and save
    combined <- top_block / bottom_block +
      plot_layout(heights = c(1, 1.2))

    fname <- sprintf(
      "%s_%s_HPAFII_derived_nutrient_stress_and_deconv_%s_ref_%s_plots.pdf",
      unique(ct_meta$GES_ID[ct_meta$PT_ID == pt]),
      pt, method, ref
    )

    nut_rows <- ceiling(length(stress_names) / nut_cols)
    ct_rows  <- ceiling(length(types)          / ct_cols)

    ggsave(
      file.path(out_dir, fname),
      combined,
      width     = 4 * max(nut_cols, ct_cols),
      height    = 2.5 * (nut_rows + 1.2 * ct_rows),
      units     = "in",
      dpi       = 150,
      limitsize = FALSE
    )
    message("Saved ", fname)
  }
}



library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(cowplot)      # for get_legend()
library(scales)       # for squish()

out_dir <- "across_patients"
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

# 1) PER‐NUTRIENT‐STRESS ACROSS PATIENTS (fixed to 5 columns + dynamic height)
pt_order <- sort(unique(ns_meta$PT_ID))   # you can swap in mixedsort or your custom order

# figure out your 7 stresses once:
first_score_path <- ns_meta %>%
  filter(PT_ID == pt_order[1], Data_Type == "value") %>%
  pull(path)
stress_list <- rownames(
  read.csv(first_score_path, row.names = 1, check.names = FALSE)
)

for(stress in stress_list) {
  # build one panel per patient
  panels <- lapply(pt_order, function(pt) {
    coords_ns <- ns_meta %>%
      filter(PT_ID == pt, Data_Type == "coords") %>%
      pull(path) %>%
      read.csv(row.names = 1)

    score_ns <- ns_meta %>%
      filter(PT_ID == pt, Data_Type == "value") %>%
      pull(path) %>%
      read.csv(row.names = 1, check.names = FALSE)

    # z‐score *columns* (each barcode across the 7 conditions)
    score_z <- scale(as.matrix(score_ns), center = TRUE, scale = TRUE)
    zlim    <- max(abs(score_z), na.rm = TRUE)

    vals     <- score_z[stress, ]
    barcodes <- colnames(score_z)
    df <- data.frame(
      x     = coords_ns[barcodes, "x"],
      y     = coords_ns[barcodes, "y"],
      score = vals
    )

    ggplot(df, aes(x, y, color = score)) +
      geom_point(size = 0.6, alpha = 0.9) +
      scale_color_viridis_c(
        limits = c(-zlim, zlim),
        oob    = squish,
        name   = "Z‐score"
      ) +
      coord_fixed() +
      theme_void() +
      ggtitle(pt) +
      theme(
        plot.title      = element_text(size = 9, hjust = 0.5),
        legend.position = "none"
      )
  })

  # make a shared legend from a dummy plot
  dummy <- data.frame(x=1:3, y=1:3, score=c(-zlim, 0, zlim))
  LEG   <- get_legend(
    ggplot(dummy, aes(x, y, color = score)) +
      geom_point(size = 0.25) +
      scale_color_viridis_c(
        limits = c(-zlim, zlim),
        oob    = squish,
        name   = "Nutrient‐score"
      ) +
      theme_void() +
      theme(legend.position = "right")
  )

  # wrap into 5 columns
  ncol_sub <- 5
  nrow_sub <- ceiling(length(panels) / ncol_sub)
  row_grid <- wrap_plots(panels, ncol = ncol_sub)

  # add title
  row_grid <- row_grid + plot_annotation(title = stress) &
    theme(plot.title = element_text(size=12, hjust=0.5))

  # combine grid + legend
  full <- wrap_plots(
    row_grid, LEG,
    ncol   = 2,
    widths = c( ncol_sub, 1 )
  )

  # save with dynamic height
  ggsave(
    file.path(out_dir, sprintf("nutrient_%s_across_patients.pdf", stress)),
    full,
    width     = 2 * ncol_sub,        # 2″ per column, 5 columns → 10″ wide
    height    = 1.5 * nrow_sub,      # 2.5″ per row
    units     = "in",
    dpi       = 150,
    limitsize = FALSE
  )
  message("Saved nutrient_", stress, "_across_patients.pdf")
}

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(cowplot)      # for get_legend()
library(scales)       # for squish()
library(stringr)      # for str_replace_all()
library(RColorBrewer) # for brewer.pal()

# ────────────────────────────────────────────────────────────────────────────────
# PER‐DECONV_METHOD–REF_DATA–CELL_TYPE ACROSS PATIENTS
# ────────────────────────────────────────────────────────────────────────────────

out_dir <- "across_patients"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# patient order
pt_order <- sort(unique(ct_meta$PT_ID))

# maximum columns per row
max_cols <- 5

# find all (ref_data, deconv_method) combos
combos <- ct_meta %>%
  filter(Data_Type == "value") %>%
  distinct(ref_data, deconv_method)

for (i in seq_len(nrow(combos))) {
  ref    <- combos$ref_data[i]
  method <- combos$deconv_method[i]

  # ────────────────────────────────────────────────────────────────────────────
  # 1) discover all cell_types by reading one sample prop + coords
  # ────────────────────────────────────────────────────────────────────────────
  sample_prop_path   <- ct_meta %>%
    filter(ref_data==ref, deconv_method==method, Data_Type=="value") %>%
    slice(1) %>% pull(path)
  sample_coords_path <- ct_meta %>%
    filter(ref_data==ref, deconv_method==method, Data_Type=="coords") %>%
    slice(1) %>% pull(path)

  sample_prop   <- read.csv(sample_prop_path,   row.names = 1, check.names = FALSE)
  sample_coords <- read.csv(sample_coords_path, row.names = 1)
  if (nrow(sample_prop) != nrow(sample_coords)) {
    sample_prop <- as.data.frame(t(sample_prop), check.names = FALSE)
  }
  types <- colnames(sample_prop)

  # shared palette
  pal <- setNames(
    colorRampPalette(brewer.pal(8, "Dark2"))(length(types)),
    types
  )
  # half the previous point size
  point_size <- 0.2

  # ────────────────────────────────────────────────────────────────────────────
  # 2) for each cell_type, build panels only for patients with data
  # ────────────────────────────────────────────────────────────────────────────
  for (cty in types) {
    panels <- lapply(pt_order, function(pt) {
      co_path <- ct_meta %>%
        filter(PT_ID==pt, ref_data==ref,
               deconv_method==method, Data_Type=="coords") %>%
        pull(path)
      pr_path <- ct_meta %>%
        filter(PT_ID==pt, ref_data==ref,
               deconv_method==method, Data_Type=="value") %>%
        pull(path)

      if (length(co_path)==0 || length(pr_path)==0 ||
          !file.exists(co_path) || !file.exists(pr_path)) {
        return(NULL)
      }

      coords_ct <- read.csv(co_path, row.names = 1)
      prop_ct   <- read.csv(pr_path, row.names = 1, check.names = FALSE)
      if (nrow(prop_ct) != nrow(coords_ct)) {
        prop_ct <- as.data.frame(t(prop_ct), check.names = FALSE)
      }

      df_ct <- bind_cols(
        as.data.frame(coords_ct) %>% setNames(c("x", "y")),
        prop_ct
      ) %>%
        pivot_longer(
          cols      = -c(x, y),
          names_to  = "cell_type",
          values_to = "proportion"
        )

      sub <- df_ct %>% filter(cell_type == cty)
      if (nrow(sub) == 0) return(NULL)

      ggplot(sub, aes(x, y, alpha = proportion)) +
        geom_point(color = pal[cty], size = point_size) +
        scale_alpha_continuous(
          name   = "Proportion",
          limits = c(0, 1),
          range  = c(0.1, 1),
          oob    = squish
        ) +
        coord_fixed() +
        theme_void() +
        ggtitle(pt) +
        theme(
          plot.title      = element_text(size = 9, hjust = 0.5),
          legend.position = "none"
        )
    })

    # drop NULL panels
    panels <- Filter(Negate(is.null), panels)
    if (length(panels) == 0) next

    # dynamic columns/rows
    ncol_use <- min(max_cols, length(panels))
    nrow_use <- ceiling(length(panels) / ncol_use)

    # shared legend for alpha, now using pal[cty]
    leg_df <- data.frame(x = 1:3, y = 1:3, p = c(0, 0.5, 1))
    LEG2 <- get_legend(
      ggplot(leg_df, aes(x, y, alpha = p)) +
        geom_point(color = pal[cty], size = 4) +       # ← here!
        scale_alpha_continuous(
          name   = "Proportion",
          limits = c(0, 1),
          range  = c(0.1, 1),
          oob    = squish
        ) +
        theme_void() +
        theme(legend.position = "right")
    )

    # assemble
    row_grid2 <- wrap_plots(panels, ncol = ncol_use) +
      plot_annotation(title = cty) &
      theme(plot.title = element_text(size = 12, hjust = 0.5))

    full2 <- wrap_plots(row_grid2, LEG2, ncol = 2, widths = c(ncol_use, 1))

    # save
    GSE <- unique(ct_meta$GES_ID)[1]
    fname <- sprintf(
      "%s_%s_%s_celltype_%s_across_patients.pdf",
      GSE, method, ref, str_replace_all(cty, " ", "_")
    )

    ggsave(
      file.path(out_dir, fname),
      full2,
      width     = 2   * ncol_use,
      height    = 2.5 * nrow_use,
      units     = "in",
      dpi       = 150,
      limitsize = FALSE
    )
    message("Saved ", fname)
  }
}


library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(patchwork)
library(cowplot)      # for get_legend()
library(scales)       # for squish()
library(RColorBrewer) # for brewer.pal()

out_dir <- "plots_per_ref_data_cell_type_per_patient_comparing_deconv_methods"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pt_order <- unique(ct_meta$PT_ID)
ref_list <- unique(ct_meta$ref_data)

for (ref in ref_list) {
  methods <- ct_meta %>%
    filter(ref_data == ref, Data_Type=="value") %>%
    pull(deconv_method) %>%
    unique()
  if (length(methods)==0) next

  # get all cell types
  sample_types <- ct_meta %>%
    filter(ref_data==ref, deconv_method==methods[1], Data_Type=="value") %>%
    slice(1) %>% pull(path) %>%
    read.csv(row.names=1, check.names=FALSE) %>%
    {
      coords_p <- ct_meta %>%
        filter(ref_data==ref, deconv_method==methods[1], Data_Type=="coords") %>%
        slice(1) %>% pull(path)
      mat <- .
      if (nrow(mat) != nrow(read.csv(coords_p, row.names=1))) mat <- t(mat)
      mat
    } %>% colnames()

  pal_all <- setNames(
    colorRampPalette(brewer.pal(8, "Dark2"))(length(sample_types)),
    sample_types
  )

  for (pt in pt_order) {
    if (nrow(filter(ct_meta, ref_data==ref, PT_ID==pt, Data_Type=="value"))==0) next

    row_blocks <- list()

    for (cty in sample_types) {
      # --- build each method‐panel or placeholder
      plot_list <- lapply(methods, function(method) {
        coords_p <- ct_meta %>%
          filter(ref_data==ref, deconv_method==method,
                 Data_Type=="coords", PT_ID==pt) %>% pull(path)
        prop_p   <- ct_meta %>%
          filter(ref_data==ref, deconv_method==method,
                 Data_Type=="value",  PT_ID==pt) %>% pull(path)

        if (length(coords_p)==1 && length(prop_p)==1) {
          coords <- read.csv(coords_p, row.names=1)
          prop   <- read.csv(prop_p,   row.names=1, check.names=FALSE)

          if (method=="cell2location") {
            colnames(prop) <- colnames(prop) %>%
              str_remove("^q05cell_abundance_w_sf_") %>%
              str_trim()
          }
          if (nrow(prop)!=nrow(coords)) prop <- as.data.frame(t(prop), check.names=FALSE)

          df <- bind_cols(
            as.data.frame(coords) %>% setNames(c("x","y")),
            prop
          ) %>% pivot_longer(-c(x,y), names_to="cell_type", values_to="proportion") %>%
            filter(cell_type==cty)

          if (nrow(df)>0) {
            ggplot(df, aes(x,y,alpha=proportion)) +
              geom_point(color=pal_all[cty], size=0.2) +
              scale_alpha_continuous(limits=c(0,1), range=c(0.1,1), oob=squish) +
              coord_fixed() + theme_void() +
              ggtitle(method) + theme(plot.title=element_text(size=9))
          } else {
            ggplot() + theme_void() +
              ggtitle(method) +
              annotate("text", x=0.5,y=0.5, label="no data") +
              theme(plot.title=element_text(size=9))
          }
        } else {
          ggplot() + theme_void() +
            ggtitle(method) +
            annotate("text", x=0.5,y=0.5, label="no data") +
            theme(plot.title=element_text(size=9))
        }
      })

      # make a label panel with a little left margin
      label_panel <- ggplot() +
        annotate("text",
                 x    = 0,
                 y    = 0.5,
                 label= cty,
                 hjust= 0,
                 vjust= 0.5) +
        theme_void() +
        theme(
          plot.margin = margin(t = 0, r = 0, b = 0, l = 10, unit = "pt")
        )

      # combine label + method panels, bump up the first column width
      row_blocks[[cty]] <- wrap_plots(
        c(list(label_panel), plot_list),
        ncol   = length(methods) + 1,
        widths = c(1.5, rep(1, length(methods))),
        guides = "collect"
      )
    }

    if (length(row_blocks)==0) next

    # stack all rows, put legend at right
    full <- wrap_plots(row_blocks, ncol=1) & theme(legend.position="right")

    # save
    fname <- sprintf(
      "%s_%s_%s_all_celltypes_comparing_methods.pdf",
      unique(ct_meta$GES_ID[ct_meta$ref_data==ref]),
      ref, pt
    )
    ggsave(
      file.path(out_dir, fname),
      full,
      width     = 2.5   * (length(methods) + 0.5),
      height    = 1.5 * length(sample_types),
      units     = "in",
      dpi       = 150,
      limitsize = FALSE
    )
    message("Saved ", fname)
  }
}
