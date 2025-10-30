library(readxl)
library(janitor)

file_path <- "Z:/histone_pdac_nutrient/rna_seq_nutrient/heatmap_pca/combined_highconf_heatmap_cytokine_cytokine_receptor_proteins_filtered.xlsx"
out_dir   <- "C:/Users/Workstation/Desktop/ggsp-data/nutrient_stress_score/signatures_cytokine_clusters_8"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 1) Load and clean names
df <- read_excel(file_path) %>% clean_names()
names(df)[1] <- "gene"

# 2) Make sure cluster column is detected
cid <- "cluster_id"   # you already saw it's called cluster_id
df[[cid]] <- as.integer(df[[cid]])

# 3) Loop over clusters and save
clusters <- sort(unique(df[[cid]]))

for (cl in clusters) {
  gene_list <- df$gene[df[[cid]] == cl]
  out_file  <- file.path(out_dir, paste0("cluster_", cl, ".txt"))
  write.table(gene_list, out_file, quote = FALSE, row.names = FALSE, col.names = FALSE)
  message("Saved: ", out_file, " (", length(gene_list), " genes)")
}


# ── Setup ──────────────────────────────────────────────────────────────────────
library(stringr)
library(readr)
library(dplyr)
library(tibble)
library(purrr)
library(ggplot2)
library(patchwork)
library(cowplot)
library(viridisLite)   # color palettes

read_ns_pair_from_counts <- function(count_path,
                                     coord_path,
                                     stress.genes,
                                     score.name = "StressScore",
                                     ...) {
  expr.mat <- as.matrix(read.csv(count_path, row.names = 1, check.names = FALSE))
  scored   <- AddStressScore(expr.mat, stress.genes, name = score.name, ...)

  # If stress.genes is a NAMED LIST, keep those rows; else keep the single row score.name
  if (is.list(stress.genes) && !is.null(names(stress.genes))) {
    wanted <- intersect(names(stress.genes), rownames(scored))
    if (length(wanted) == 0)
      stop("None of the requested signatures found in AddStressScore output.")
    score_mat <- scored[wanted, , drop = FALSE]
  } else {
    if (!score.name %in% rownames(scored))
      stop("Row '", score.name, "' not found in AddStressScore output.")
    score_mat <- matrix(scored[score.name, ],
                        nrow = 1,
                        dimnames = list(score.name, colnames(expr.mat)))
  }

  coords_df <- read.csv(coord_path, row.names = 1, check.names = FALSE)
  list(score = score_mat, coords = coords_df)
}

# Base folders
base_dir      <- "C:/Users/Workstation/Desktop/ggsp-data/nutrient_stress_score"
sign_dir      <- file.path(base_dir, "signatures_cytokine_clusters_8")
out_dir       <- file.path(base_dir, "plots_cytokine_clusters_by_patient")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── 1) Load cluster signatures (1..8) as a named list ─────────────────────────
# Each TXT has one gene per line; names like cluster_1.txt, ..., cluster_8.txt.
sig_files <- list.files(sign_dir, pattern = "^cluster_\\d+\\.txt$", full.names = TRUE)
stopifnot(length(sig_files) >= 1)

cluster_sigs <- setNames(
  lapply(sig_files, read_lines),
  nm = gsub("\\.txt$", "", basename(sig_files)) # e.g., "cluster_1"
)
# Optional: order by numeric cluster id if desired
ord <- order(as.integer(sub("cluster_(\\d+)$", "\\1", names(cluster_sigs))))
cluster_sigs <- cluster_sigs[ord]

# ── 2) Find all counts/coords pairs (recursive) ───────────────────────────────
# Expect files named like "*_raw.csv" for counts (genes×barcodes) and "*_coord.csv" for coords
count_paths <- list.files(base_dir, pattern = "_raw\\.csv$",   full.names = TRUE, recursive = TRUE)
coord_paths <- list.files(base_dir, pattern = "_coord\\.csv$", full.names = TRUE, recursive = TRUE)

if (length(count_paths) == 0 || length(coord_paths) == 0) {
  stop("No counts or coords CSVs found under: ", base_dir)
}

# Derive a shared ID key (remove the trailing type & prefix noise if any)
strip_id <- function(p) {
  # strip folder & suffix; keep Pt label like "Pt-1a" etc.
  b <- basename(p)
  b <- sub("_raw\\.csv$",   "", b)
  b <- sub("_coord\\.csv$", "", b)
  # also strip common dataset prefixes if present (kept harmless if absent)
  b <- sub("^GSE\\d+_Pei_filtered_", "", b)
  b
}
count_ids <- vapply(count_paths, strip_id, character(1))
coord_ids <- vapply(coord_paths, strip_id, character(1))

shared_ids <- intersect(count_ids, coord_ids)
if (length(shared_ids) == 0) stop("No matched count/coord pairs found.")

# Order IDs by patient numeric then sublabel (a,b,c…)
order_ids <- function(ids) {
  # e.g., "Pt-5a" -> patient="5", sub="a"
  pat_num <- as.integer(sub("^Pt-(\\d+).*", "\\1", ids))
  sublab  <- sub("^Pt-\\d+([A-Za-z]?).*", "\\1", ids)
  o <- order(pat_num, sublab, na.last = TRUE)
  ids[o]
}
shared_ids <- order_ids(shared_ids)

# Group by patient stem "Pt-<num>"
patient_of <- function(id) sub("^(Pt-\\d+).*", "\\1", id)
patient_groups <- split(shared_ids, patient_of(shared_ids))

# ── 3) Build per-sample score/coord entries for *clusters* ────────────────────
# For each sample ID: compute AddStressScore with your cluster signatures
message("Computing cluster scores per sample…")
ns_list <- setNames(vector("list", length(shared_ids)), shared_ids)
for (id in shared_ids) {
  cnt_path <- count_paths[match(id, count_ids)]
  crd_path <- coord_paths[match(id, coord_ids)]

  # compute one row per signature (cluster) with your helper
  # score.name is ignored when stress.genes is a *named list*
  res <- read_ns_pair_from_counts(
    count_path  = cnt_path,
    coord_path  = crd_path,
    stress.genes= cluster_sigs,  # named list, e.g. "cluster_1", ...
    score.name  = "ClusterScore",# unused in list-mode
    nbin = 25, ctrl = 100, seed = 42
  )
  ns_list[[id]] <- res
}

# Replace your plot_patient_simple() with this version
plot_patient_simple <- function(patient_id, sample_ids, ns_list,
                                width_per_col = 2,
                                height_per_row = 1.4,
                                reverse_y = TRUE) {

  # fixed z-score limits: ±3 sigma
  zlims <- c(-3, 3)

  # consistent cluster order (rows)
  cluster_order <- rownames(ns_list[[ sample_ids[1] ]]$score)

  # one row-label plot per cluster (thin column on the left)
  make_row_label <- function(lbl) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = lbl, fontface = 2, size = 3.5, hjust = 1) +
      xlim(0, 1) + ylim(0, 1) +
      theme_void()
  }

  panels <- list()
  for (cl in cluster_order) {
    # prepend the row label cell
    panels[[length(panels) + 1]] <- make_row_label(cl)

    # then add one panel per tumor/sample (columns)
    for (sid in sample_ids) {
      dat  <- ns_list[[sid]]
      zvec <- scale(as.numeric(dat$score[cl, ]))[,1]  # z-score within sample

      df <- tibble::tibble(
        x = dat$coords[colnames(dat$score), "imagecol"],
        y = dat$coords[colnames(dat$score), "imagerow"],
        z = zvec
      )

      p <- ggplot(df, aes(x, y, color = z)) +
        geom_point(size = 0.25, alpha = 0.9) +
        scale_color_gradientn(
          colours = c("lightgrey", "blue"),
          limits = c(0, 3),
          oob = scales::squish,
          name = "Z-scored"
        ) +
        coord_fixed() +
        theme_void() +
        ggtitle(sid) +
        theme(plot.title = element_text(size = 9, hjust = 0.5),
              legend.position = "none")


      if (reverse_y) p <- p + scale_y_reverse()

      panels[[length(panels) + 1]] <- p
    }
  }

  # arrange: ncol = (#labels=1 + #samples)
  n_cols <- 1 + length(sample_ids)
  grid   <- patchwork::wrap_plots(panels, ncol = n_cols,
                                  widths = c(0.6, rep(1, length(sample_ids)))) +
    patchwork::plot_annotation(title = patient_id) &
    theme(plot.title = element_text(size = 12, hjust = 0.5))

  # build a single legend on the right with ±2
  leg_df <- tibble::tibble(x = 1:3, y = 1:3, z = zlims[c(1,2,2)])
  LEG <- suppressWarnings(
    cowplot::get_legend(
      ggplot(leg_df, aes(x, y, color = z)) +
        geom_point(size = 0.1) +
        scale_color_gradientn(
          colours = c("lightgrey", "blue"),
          limits = c(0, 3),
          oob = scales::squish,
          name = "Z-scored"
        ) +
        theme_void() +
        theme(legend.position = "right")
    )
  )


  full <- patchwork::wrap_plots(grid, LEG, ncol = 2, widths = c(1, 0.08))

  # page size: rows = #clusters, cols = labels+samples
  save_w <- width_per_col  * (length(sample_ids)) + 1.0  # extra for label col + legend
  save_h <- height_per_row * (length(cluster_order))

  out_file <- file.path(out_dir, sprintf("%s_clusters_across_tumors.pdf", patient_id))
  ggsave(out_file, full, width = save_w, height = save_h,
         units = "in", dpi = 150, limitsize = FALSE)
  message("Saved: ", out_file)
}


# ── 5) Run plotting for each patient ─────────────────────────────────────────
# patient_groups: list(patient_id -> character vector of sample_ids)
for (pt in names(patient_groups)) {
  sample_ids <- patient_groups[[pt]]
  sample_ids <- sample_ids[sample_ids %in% names(ns_list)]
  if (!length(sample_ids)) next

  plot_patient_simple(
    patient_id     = pt,
    sample_ids     = sample_ids,
    ns_list        = ns_list,
    width_per_col  = 2,
    height_per_row = 1.5,
    reverse_y      = TRUE
  )
}

