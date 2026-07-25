split_filename_fields <- function(paths, width) {
  if (length(paths) == 0L) {
    return(matrix(NA_character_, nrow = 0L, ncol = width))
  }
  fields <- strsplit(basename(paths), "_", fixed = TRUE)
  do.call(rbind, lapply(fields, function(parts) {
    length(parts) <- width
    parts[is.na(parts)] <- NA_character_
    parts
  }))
}

extract_patient_id <- function(x) {
  match <- regexpr("Pt-[0-9]+[A-Z]?", x, perl = TRUE)
  output <- rep(NA_character_, length(x))
  found <- match > 0L
  output[found] <- substring(
    x[found],
    match[found],
    match[found] + attr(match, "match.length")[found] - 1L
  )
  output
}

bind_rows_fill <- function(x, y) {
  columns <- union(names(x), names(y))
  for (column in setdiff(columns, names(x))) {
    x[[column]] <- rep(NA_character_, nrow(x))
  }
  for (column in setdiff(columns, names(y))) {
    y[[column]] <- rep(NA_character_, nrow(y))
  }
  rbind(x[columns], y[columns])
}

#' Read Spatial Workflow Metadata
#'
#' Scan deconvolution and nutrient-stress folders into one metadata table.
#'
#' @param ct_dir Cell-type CSV root.
#' @param ns_score_dir Nutrient-stress score CSV directory.
#' @param ns_coord_dir Nutrient-stress coordinate CSV directory.
#' @param exclude_pt Patient identifiers to exclude.
#' @return A data frame containing discovered input files.
#' @export
read_spatial_meta <- function(ct_dir,
                              ns_score_dir,
                              ns_coord_dir,
                              exclude_pt = c("Pt-1B", "Pt-9C")) {
  ct_files <- list.files(
    ct_dir,
    "\\.csv$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  ct_fields <- split_filename_fields(ct_files, 6L)
  ct <- data.frame(
    GES_ID = ct_fields[, 1L],
    author = ct_fields[, 2L],
    deconv_method = ct_fields[, 3L],
    ref_data = ct_fields[, 4L],
    PT_ID = ct_fields[, 5L],
    Data_Type = ifelse(grepl("prop", ct_fields[, 6L]), "value", "coords"),
    path = ct_files,
    nutrient_stress = rep(NA_character_, length(ct_files)),
    stringsAsFactors = FALSE
  )
  ct <- ct[!ct$PT_ID %in% exclude_pt, , drop = FALSE]

  score_paths <- list.files(
    ns_score_dir,
    "\\.csv$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  coordinate_paths <- list.files(
    ns_coord_dir,
    "\\.csv$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  ns_paths <- c(score_paths, coordinate_paths)
  ns_fields <- split_filename_fields(ns_paths, 3L)
  ns <- data.frame(
    GES_ID = ns_fields[, 1L],
    author = ns_fields[, 2L],
    nutrient_stress = ns_fields[, 3L],
    PT_ID = extract_patient_id(basename(ns_paths)),
    Data_Type = c(
      rep("value", length(score_paths)),
      rep("coords", length(coordinate_paths))
    ),
    path = ns_paths,
    stringsAsFactors = FALSE
  )
  ns$nutrient_stress <- sub("\\.[Cc][Ss][Vv]$", "", ns$nutrient_stress)
  ns <- ns[!ns$PT_ID %in% exclude_pt, , drop = FALSE]

  bind_rows_fill(ct, ns)
}
