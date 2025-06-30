#' @title Read All Spatial Metadata
#' @description Scan deconvolution & nutrient‐stress folders into one table
#' @param ct_dir cell‐type CSV root
#' @param ns_score_dir nutrient‐stress score CSVs
#' @param ns_coord_dir nutrient‐stress coord CSVs
#' @param exclude_pt PT_IDs to drop
#' @export
read_spatial_meta <- function(ct_dir,
                              ns_score_dir,
                              ns_coord_dir,
                              exclude_pt = c("Pt-1B","Pt-9C")) {
  # deconv
  ct_files <- list.files(ct_dir, "\\.csv$", recursive = TRUE, full.names = TRUE)
  ct <- tibble::tibble(path = ct_files) %>%
    dplyr::mutate(fname = basename(path)) %>%
    tidyr::separate(
      col   = fname,
      into  = c("GES_ID","author","deconv_method","ref_data","PT_ID","ext"),
      sep   = "_", fill = "right", remove = FALSE
    ) %>%
    dplyr::mutate(
      Data_Type       = ifelse(grepl("prop", ext), "value", "coords"),
      nutrient_stress = NA_character_
    ) %>%
    dplyr::select(GES_ID, author, ref_data, PT_ID, deconv_method,
                  Data_Type, path, nutrient_stress) %>%
    dplyr::filter(!PT_ID %in% exclude_pt)

  # nutrient‐stress
  ns_paths <- c(
    list.files(ns_score_dir, "\\.csv$", full.names = TRUE),
    list.files(ns_coord_dir, "\\.csv$", full.names = TRUE)
  )
  ns <- tibble::tibble(path = ns_paths) %>%
    dplyr::mutate(
      fname          = basename(path),
      Data_Type      = ifelse(grepl("/score/", path), "value", "coords"),
      GES_ID         = stringr::word(fname, 1, sep = "_"),
      author         = stringr::word(fname, 2, sep = "_"),
      nutrient_stress= stringr::word(fname, 3, sep = "_"),
      PT_ID          = stringr::str_extract(fname, "Pt-[0-9]+[A-Z]?")
    ) %>%
    dplyr::select(GES_ID, author, nutrient_stress, PT_ID, Data_Type, path) %>%
    dplyr::filter(!PT_ID %in% exclude_pt)

  dplyr::bind_rows(ct, ns)
}
