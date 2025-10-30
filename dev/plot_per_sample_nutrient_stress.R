# library(cli)
# library(tibble)
# library(ggplot2)
# library(scales)
# library(patchwork)
# library(ggforce)

# Step 1. plot nutrient stress --------------------------------------------
library(stringr)
library(readr)
library(ggsp)

count_dir  <- "nutrient_stress_score/Pei_count"
coord_dir  <- "nutrient_stress_score/Pei_coord"
stress_dir  <- "nutrient_stress_score/signatures_nutrient_stress"
lineage_dir <- "nutrient_stress_score/signatures_lineage_state"

count_paths <- list.files(count_dir, "\\.csv$", full.names = TRUE)
coord_paths <- list.files(coord_dir, "\\.csv$", full.names = TRUE)

# derive simple pt IDs
count_ids <- basename(count_paths) |> str_remove("_raw\\.csv$") |> str_remove("GSE274557_Pei_filtered_")
coord_ids <- basename(coord_paths) |> str_remove("_coord\\.csv$") |> str_remove("GSE274557_Pei_filtered_")
pt_ids <- intersect(count_ids, coord_ids)
pt_ids <- (s <- pt_ids[grepl("^Pt-([0-9]+)", pt_ids)])[order(as.integer(sub("Pt-([0-9]+).*", "\\1", s)), sub("Pt-[0-9]+([A-Z])", "\\1", s))]

# load all of stress signature
sig_files <- list.files(stress_dir, "\\.txt$", full.names = TRUE)
signatures <- setNames(lapply(sig_files, read_lines), basename(sig_files) |> str_remove("\\.txt$"))


# stress_type <- c("FBS", "Glc", "Met.Cys", "Gln.Arg", "BCAA", "Trp", "Lys")
unique_signatures <- vector("list", length(signatures))
names(unique_signatures) <- names(signatures)

for (sig_name in names(signatures)) {
  parts  <- strsplit(sig_name, "_")[[1]]
  stress <- parts[1]

  same_stress <- grep(paste0("^", stress, "_"), names(signatures), value = TRUE)
  other_sigs  <- setdiff(same_stress, sig_name)

  unique_signatures[[sig_name]] <- setdiff(
    signatures[[sig_name]],
    unlist(signatures[other_sigs], use.names = FALSE)
  )
}


# str(signatures)
# str(unique_signatures)
# # install.packages("writexl")   # if you don't already have it
# library(writexl)
#
# # 1. Convert 'signatures' to a data frame padded to its maximum length
# max_len_sig <- max(lengths(signatures))
# sig_df <- lapply(signatures, function(x) {
#   length(x) <- max_len_sig
#   x
# })
# sig_df <- as.data.frame(sig_df, stringsAsFactors = FALSE)
#
# # 2. Convert 'unique_signatures' similarly
# max_len_uni <- max(lengths(unique_signatures))
# uni_df <- lapply(unique_signatures, function(x) {
#   length(x) <- max_len_uni
#   x
# })
# uni_df <- as.data.frame(uni_df, stringsAsFactors = FALSE)
#
# # 3. Write both data frames to one Excel file with two sheets
# write_xlsx(
#   x = list(
#     Signatures           = sig_df,
#     Unique_Signatures    = uni_df
#   ),
#   path = "signatures_lists.xlsx"
# )

# compute stress score

ns_list <- setNames(
  lapply(pt_ids, function(id) {
    cnt <- read.csv(count_paths[count_ids == id], row.names = 1, check.names = FALSE)
    cnt2 <- AddStressScore(expr.mat = cnt, stress.genes = signatures, nbin = 25, ctrl = 100, seed = 42)

    score_mat <- as.matrix(cnt2[names(signatures), , drop = FALSE])
    crd <- read.csv(coord_paths[coord_ids == id], row.names = 1, check.names = FALSE)
    list(score = score_mat, coords = crd)
  }),
  pt_ids
)

pt_nums <- unique(stringr::str_extract(names(ns_list), "^Pt-\\d+"))
slots   <- paste0("Pt-", rep(gsub("^Pt-", "", pt_nums), each=5), LETTERS[1:5])
template <- ns_list[[1]]
stresses  <- rownames(template$score)


ns_list_full <- purrr::map(slots, function(id) {
  if (id %in% names(ns_list)) {
    # real data: keep as is
    ns_list[[id]]
  } else {
    # dummy placeholder: all zeros
    dummy_score <- matrix(
      0, nrow = length(stresses), ncol = 1,
      dimnames = list(stresses, id)
    )
    dummy_coords <- data.frame(
      imagecol = 0L,
      imagerow = 0L,
      row.names = id
    )
    list(score = dummy_score, coords = dummy_coords)
  }
})
names(ns_list_full) <- slots


# 5) verify:
length(ns_list_full)     # should be length(pt_nums)*5
setdiff(slots, names(ns_list_full))  # empty if all went well



#
# ns_list_full <- readRDS("Pei_et_al_ns_list_high_confidence_avg_log2FC_unique.rds")
ns_list_full <- readRDS("C:/Users/Workstation/Box/Yaoxiang/public_datasets/GSE274557_Pei/plots_per_nutrient_stress_across_patients_high_confidence_avg_log2FC_unique_2_sigma/Pei_et_al_ns_list_high_confidence_avg_log2FC_unique.rds")
plot_nutrient_stress(
  ns_list_full,
  out_dir    = "out/per_nutrient_stress",
  # dot_size   = 0.2,
  alpha      = 0.9,
  zscore     = TRUE,
  ncol       = 5,
  width      = 2,
  height     = 1.5,
  dpi        = 300,
  mode       = "stress",
  legend_dot_size = 2,
  reverse_y  = TRUE,
  palette = "greyblue",
  pdf_height = 25,
  pdf_width  = 10
)

saveRDS(ns_list_full, "Pei_et_al_ns_list_full.rds")


# Step 2. figure out tumor vs. non-tumor regions --------------------------
# Load Pt-5, Pt-9, Pt-13 data from Pei, et al.
library(stringr)
library(readr)
library(ggsp)

order_nutrients <- c("FBS", "Glc", "Met.Cys", "Gln.Arg", "BCAA", "Trp", "Lys")
order_celllines <- c("HPAFII", "AsPC1", "Panc1")

count_dir  <- "nutrient_stress_score/Pei_count"
coord_dir  <- "nutrient_stress_score/Pei_coord"
stress_dir  <- "nutrient_stress_score/signatures_nutrient_stress"
lineage_dir <- "nutrient_stress_score/signatures_lineage_state"

count_paths <- list.files(count_dir, "\\.csv$", full.names = TRUE)
coord_paths <- list.files(coord_dir, "\\.csv$", full.names = TRUE)

# derive simple pt IDs
count_ids <- basename(count_paths) |> str_remove("_raw\\.csv$") |> str_remove("GSE274557_Pei_filtered_")
coord_ids <- basename(coord_paths) |> str_remove("_coord\\.csv$") |> str_remove("GSE274557_Pei_filtered_")
pt_ids <- intersect(count_ids, coord_ids)
pt_ids <- (s <- pt_ids[grepl("^Pt-([0-9]+)", pt_ids)])[order(as.integer(sub("Pt-([0-9]+).*", "\\1", s)), sub("Pt-[0-9]+([A-Z])", "\\1", s))]

# load all of stress_HPAFII signature
stress_sig_files <- list.files(stress_dir, "\\.txt$", full.names = TRUE)
lineage_sig_files <- list.files(lineage_dir, "\\.txt$", full.names = TRUE)

stress_signatures <- setNames(lapply(stress_sig_files, read_lines), basename(stress_sig_files) |> str_remove("\\.txt$"))
lineage_signatures <- setNames(lapply(lineage_sig_files, read_lines), basename(lineage_sig_files) |> str_remove("\\.txt$"))


lineage_list <- setNames(
  lapply(pt_ids, function(id) {

    cnt <- read.csv(count_paths[count_ids == id], row.names = 1, check.names = FALSE)
    cnt2 <- AddStressScore(expr.mat = cnt, stress.genes = c(stress_signatures, lineage_signatures), nbin = 25, ctrl = 100, seed = 42)

    # compute per‐spot max of basal/classical
    sub_scores  <- cnt2[c("basal","classical"), , drop=FALSE]
    max_scores  <- apply(sub_scores, 2, max)

    # build the tumor classification matrix
    thresholds <- c(-0.3, -0.2, -0.1, 0, 0.1,  0.2,  0.3)
    class_mat  <- t( sapply(thresholds, function(th) {
      ifelse(max_scores > th, "Tumor", "Non-Tumor")
    }) )
    rownames(class_mat) <- paste0("Tumor_vs_NonTumor_thr", thresholds)
    # make sure the two matrices share the same colnames & type
    colnames(class_mat) <- colnames(cnt2)
    cnt2_num   <- as.matrix(cnt2)    # in case cnt2 was a data.frame/tibble
    class_mat  <- as.matrix(class_mat)

    cnt2_extended <- rbind(cnt2_num, class_mat)

    cell_names <- colnames(cnt2_extended)
    n_cells    <- length(cell_names)

    # Pre‐allocate numeric matrix
    new_rows <- matrix(
      NA_real_,
      nrow = length(thresholds)*2,
      ncol = n_cells,
      dimnames = list(
        c(paste0("basal_thr",     thresholds),
          paste0("classical_thr", thresholds)),
        cell_names
      )
    )

    for (th in thresholds) {
      flag        <- paste0("Tumor_vs_NonTumor_thr", th)
      # select tumor columns
      tumor_cells <- cell_names[cnt2_extended[flag, ] == "Tumor"]
      cols_idx    <- match(tumor_cells, cell_names)  # numeric indices

      # subset raw expression
      expr_tum  <- cnt[, tumor_cells, drop=FALSE]

      # get just basal & classical scores on tumor cells
      scored    <- AddStressScore(
        expr.mat     = expr_tum,
        stress.genes = lineage_signatures,
        nbin         = 25,
        ctrl         = 100,
        seed         = 42
      )
      # extract as plain numeric vectors
      basal_vals     <- as.numeric(scored["basal",     ])
      classical_vals <- as.numeric(scored["classical", ])

      # build two full‐length NA vectors and fill tumor slots
      full_basal     <- rep(NA_real_, n_cells)
      full_classical <- rep(NA_real_, n_cells)

      full_basal[cols_idx]     <- basal_vals
      full_classical[cols_idx] <- classical_vals

      # write them into the right rows of new_rows
      new_rows[paste0("basal_thr",     th), ] <- full_basal
      new_rows[paste0("classical_thr", th), ] <- full_classical
    }

    lineage_rows <- matrix(
      NA_character_,
      nrow = length(thresholds),
      ncol = ncol(new_rows),
      dimnames = list(
        paste0("Lineage_thr", thresholds),
        cell_names
      )
    )

    for (th in thresholds) {
      bt  <- new_rows[paste0("basal_thr",     th), ]
      ct  <- new_rows[paste0("classical_thr", th), ]
      lr  <- ifelse(
        (ct - bt) > 0.3, "Classical",
        ifelse((bt - ct) > 0.3, "Basal", "Intermediate")
      )
      lineage_rows[paste0("Lineage_thr", th), ] <- lr
    }

    cnt_final <- rbind(cnt2_extended[names(stress_signatures),], lineage_rows)

    sorted_stress <- unlist(lapply(order_celllines, function(cl) {
      sapply(order_nutrients, function(n) {
        grep(paste0("^", n, "_", cl, "_"), rownames(cnt_final), value = TRUE)
      }, USE.NAMES = FALSE)
    }), use.names = FALSE)

    # sanity check
    stopifnot(setequal(sorted_stress, names(stress_signatures)))

    lineage_rows <- grep("^Lineage_thr", rownames(cnt_final), value = TRUE)
    cnt_final_sorted <- cnt_final[c(sorted_stress, lineage_rows), ]


    crd <- read.csv(coord_paths[coord_ids == id], row.names = 1, check.names = FALSE)
    list(score = cnt_final_sorted, coords = crd)
  }),
  pt_ids
)


for(pt in names(lineage_list)) {
  mat <- lineage_list[[pt]]$score

  missing_name <- "Gln.Arg_Panc1_0_Gln.Arg"
  insert_after <- "Met.Cys_Panc1_3.125uM_Met.Cys"

  if (! missing_name %in% rownames(mat)) {
    i <- match(insert_after, rownames(mat))
    if (is.na(i)) stop("Can't find row ", insert_after, " in ", pt)
    zr <- matrix(
      0,
      nrow    = 1,
      ncol    = ncol(mat),
      dimnames= list(missing_name, colnames(mat))
    )

    # splice it in
    top    <- mat[       1:i, , drop=FALSE]
    bottom <- mat[(i+1):nrow(mat), , drop=FALSE]
    mat2   <- rbind(top, zr, bottom)

    # put it back
    lineage_list[[pt]]$score <- mat2
  }
}

# load lineage data
# lineage_list <- readRDS("Pei_et_al_lineage_list_ns_high_confidence_avg_log2FC_unique.rds")
# update nutrient_strees
# ns_list_full <- readRDS("Pei_et_al_ns_list_high_confidence_unique.rds")
common_pts <- intersect(names(lineage_list), names(ns_list_full))

for (pt in common_pts) {
  lr_score <- lineage_list[[pt]]$score
  ns_score <- ns_list_full[[pt]]$score
  lr_names <- rownames(lr_score)
  ns_names <- rownames(ns_score)

  lr_lower <- tolower(lr_names)
  ns_lower <- tolower(ns_names)
  idx <- match(lr_lower, ns_lower)
  to_upd <- which(!is.na(idx))
  if (length(to_upd)) {
    lr_score[to_upd, ] <- as.character(ns_score[idx[to_upd], , drop = FALSE])
    lineage_list[[pt]]$score <- lr_score
  }
}


discrete_colors <- c(
  Classical  = "#6893c6",
  Basal      = "#e74b5b",
  Intermediate = "#eca72e",
  `NA` = "grey90"
)


plot_nutrient_stress(lineage_list,
                     discrete_colors = discrete_colors,
                     out_dir   = "out/patient",
                     dot_size  = NULL,
                     alpha     = 0.9,
                     zscore    = TRUE,
                     ncol      = 7,
                     width     = 2,
                     height    = 1.5,
                     dpi       = 150,
                     mode      = "patient",
                     reverse_y = TRUE,
                     palette = "greyblue",
                     pdf_height= 20,
                     pdf_width = 25)

# saveRDS(lineage_list, "Pei_et_al_lineage_list_ns_high_confidence_unique.rds")



# for each nutrient stress combine celllines ------------------------------
# load lineage data
# lineage_list <- readRDS("Pei_et_al_lineage_list_ns_high_confidence_avg_log2FC_unique.rds")
lineage_list <- readRDS("C:/Users/Workstation/Box/Yaoxiang/public_datasets/GSE274557_Pei/plots_per_patient_lineage_and_nutrient_stress_high_confidence_unique_2_sigma/Pei_et_al_lineage_list_ns_high_confidence_unique.rds")

#  ordering vector
order_nutrients <- c("FBS", "Glc", "Met.Cys", "Gln.Arg", "BCAA", "Trp", "Lys")

# -----------------------------------------------------------------------------
# 1) collapse each stress by combining z-scored rows via max
# -----------------------------------------------------------------------------
combine_stress_scores <- function(score_mat, order_nutrients) {
  stress_rows <- grep("^Lineage_thr", rownames(score_mat), invert = TRUE, value = TRUE)
  stresses    <- intersect(order_nutrients, unique(sub("_.*$", "", stress_rows)))

  comb_list <- lapply(stresses, function(stress) {
    # grab all rows for this stress
    sel     <- grep(paste0("^", stress, "_"), rownames(score_mat))
    sub_mat <- score_mat[sel, , drop = FALSE]
    # numeric conversion
    num_mat <- matrix(
      as.numeric(sub_mat),
      nrow = length(sel),
      ncol = ncol(score_mat),
      byrow = FALSE
    )
    # z-score each row across columns:
    #   transpose → scale columns → transpose back
    z_mat <- t(scale(t(num_mat), center = TRUE, scale = TRUE))

    # now take the column-wise maximum of those z-scores
    apply(z_mat, 2, max, na.rm = TRUE)
  })

  comb <- do.call(rbind, comb_list)
  rownames(comb) <- stresses
  # enforce your nutrient order
  comb[order_nutrients, , drop = FALSE]
}

# -----------------------------------------------------------------------------
# 2) build labels and append into el$score
# -----------------------------------------------------------------------------
augment_lineage_scores <- function(lineage_list,
                                   order_nutrients,
                                   threshold = 2) {
  lapply(lineage_list, function(el) {
    # compute combined z-score maxima
    comb   <- combine_stress_scores(el$score, order_nutrients)

    # build a label matrix of identical dims
    labels <- matrix(
      NA_character_,
      nrow = nrow(comb),
      ncol = ncol(comb),
      dimnames = dimnames(comb)
    )
    for (stress in rownames(comb)) {
      labels[stress, ] <- ifelse(comb[stress, ] > threshold,
                                 stress,
                                 NA_character_)
    }

    # append these 7 label-rows onto the existing score matrix
    el$score <- rbind(el$score, labels)
    el
  })
}

# Testing on different threshold of stress 1 sigma vs 1.5 sigma vs 2 sigma

lineage_list <- augment_lineage_scores(
  lineage_list,
  order_nutrients,
  threshold = 1.5
)


discrete_colors <- c(
  Classical  = "#6893c6",
  Basal      = "#e74b5b",
  Intermediate = "#eca72e",
  BCAA= "#3a78af",
  FBS= "#ef812f",
  Glc= "#308a4e",
  Gln.Arg= "#414b8c",
  Lys= "#e89c84",
  Met.Cys= "#ca2f2d",
  Trp= "#916ab6"
)


plot_nutrient_stress(lineage_list,
                     discrete_colors = discrete_colors,
                     out_dir   = "out/patient",
                     dot_size  = NULL,
                     alpha     = 0.9,
                     zscore    = TRUE,
                     na_color  = "grey90",
                     ncol      = 7,
                     width     = 2,
                     height    = 1.5,
                     dpi       = 150,
                     mode      = "patient",
                     reverse_y = TRUE,
                     palette = "greyblue",
                     hex_expand  = 1.16,
                     pdf_height= 20,
                     pdf_width = 25)



# keep nutrient stress only and plot by Patient, combine each patient different tissues into one list
lineage_list <- lapply(lineage_list, function(el) {
  # sanity check: make sure all rows are present
  missing <- setdiff(order_nutrients, rownames(el$score))
  if (length(missing)) {
    warning(sprintf(
      "%s is missing rows: %s",
      deparse(substitute(el)), paste(missing, collapse=", ")
    ))
  }
  el$score <- el$score[intersect(order_nutrients, rownames(el$score)), , drop = FALSE]
  el
})

# quick check
sapply(lineage_list, function(el) rownames(el$score))

discrete_colors <- c(
  BCAA    = "#3a78af",
  FBS     = "#ef812f",
  Glc     = "#308a4e",
  Gln.Arg = "#414b8c",
  Lys     = "#e89c84",
  Met.Cys = "#ca2f2d",
  Trp     = "#916ab6"
)


grouped_plot_list <- split(
  lineage_list,
  sub("(Pt-\\d+).*", "\\1", names(lineage_list))
)


plot_nutrient_stress(
  ns_list         = grouped_plot_list,
  discrete_colors = discrete_colors,
  out_dir         = "out/patient",
  mode            = "patient",
  multi_list      = TRUE,
  dot_size        = NULL,
  alpha           = 0.9,
  zscore          = TRUE,
  reverse_y       = TRUE,
  palette = "greyblue",
  hex_expand      = 1.16,
  legend_dot_size = 0.25,
  legend_title    = "Z-score",
  na_color        = "grey90",
  ncol            = 7,
  width           = 2,
  height          = 1.5,
  dpi             = 150,
  pdf_width       = 25,
  pdf_height      = 15
)
