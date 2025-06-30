#' @title Spatial Data Container
#' @description Combine coordinate & value tables into one object
#' @param coords data.frame with columns `spot`, `x`, `y`
#' @param values data.frame with columns `spot` + one column per variable
#' @export
new_ggspData <- function(coords, values) {
  stopifnot(all(c("spot","x","y") %in% colnames(coords)))
  stopifnot("spot" %in% colnames(values))
  common <- intersect(coords$spot, values$spot)
  coords <- coords[coords$spot %in% common, ]
  values <- values[values$spot %in% common, ]
  structure(
    list(coords = coords, values = values),
    class = "ggspData"
  )
}

#' @export
print.ggspData <- function(x, ...) {
  cat("ggspData with", nrow(x$coords), "spots and",
      ncol(x$values)-1, "variables\n")
}
