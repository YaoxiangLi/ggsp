#' Create a Spatial Data Object
#'
#' `ggsp_data()` records which columns contain spatial coordinates while keeping
#' every other column available for colour, shape, and faceting. It accepts a
#' single data frame or joins a coordinate table to a separate value table.
#'
#' @param data A data frame containing coordinates, or the coordinate table
#'   when `values` is supplied.
#' @param x,y Names of the coordinate columns.
#' @param key Optional key column used to join `data` and `values`.
#' @param values Optional data frame containing measurements.
#' @param join One of `"inner"` or `"left"`.
#' @return An object of class `ggsp_data`.
#' @export
ggsp_data <- function(data,
                      x = "x",
                      y = "y",
                      key = NULL,
                      values = NULL,
                      join = c("inner", "left")) {
  join <- match.arg(join)
  data <- as.data.frame(data, stringsAsFactors = FALSE)

  required <- c(x, y)
  missing_coords <- setdiff(required, names(data))
  if (length(missing_coords) > 0L) {
    stop(
      "Coordinate column(s) not found: ",
      paste(missing_coords, collapse = ", "),
      call. = FALSE
    )
  }

  if (!is.null(values)) {
    values <- as.data.frame(values, stringsAsFactors = FALSE)
    if (is.null(key) || length(key) != 1L || !nzchar(key)) {
      stop("`key` is required when `values` is supplied.", call. = FALSE)
    }
    if (!key %in% names(data) || !key %in% names(values)) {
      stop("`key` must be present in both coordinate and value tables.", call. = FALSE)
    }
    if (anyDuplicated(data[[key]]) || anyDuplicated(values[[key]])) {
      stop("`key` values must be unique in both tables.", call. = FALSE)
    }
    overlapping <- intersect(setdiff(names(data), key), setdiff(names(values), key))
    if (length(overlapping) > 0L) {
      stop(
        "Non-key column(s) occur in both tables: ",
        paste(overlapping, collapse = ", "),
        call. = FALSE
      )
    }

    value_index <- match(data[[key]], values[[key]])
    keep <- if (identical(join, "inner")) !is.na(value_index) else rep(TRUE, nrow(data))
    value_columns <- setdiff(names(values), key)
    joined_values <- values[value_index[keep], value_columns, drop = FALSE]
    rownames(joined_values) <- NULL
    data <- cbind(data[keep, , drop = FALSE], joined_values)
    rownames(data) <- NULL
  } else if (!is.null(key) && !key %in% names(data)) {
    stop("`key` was not found in `data`.", call. = FALSE)
  }

  structure(
    list(data = data, x = x, y = y, key = key),
    class = c("ggsp_data", "ggspData")
  )
}

#' Convert Input to a Spatial Data Object
#'
#' @inheritParams ggsp_data
#' @return An object of class `ggsp_data`.
#' @export
as_ggsp_data <- function(data, x = "x", y = "y", key = NULL) {
  if (inherits(data, "ggsp_data")) {
    return(data)
  }
  if (
    inherits(data, "ggspData") &&
      is.list(data) &&
      !is.null(data$coords) &&
      !is.null(data$values)
  ) {
    return(new_ggspData(data$coords, data$values, key = key %||% "spot", x = x, y = y))
  }
  ggsp_data(data, x = x, y = y, key = key)
}

#' Legacy Spatial Data Constructor
#'
#' This compatibility wrapper joins coordinate and value tables. New code can
#' call [ggsp_data()] directly.
#'
#' @param coords A data frame containing the key and coordinate columns.
#' @param values A data frame containing the key and measurement columns.
#' @param key,x,y Column names used for the join and coordinates.
#' @return An object of class `ggsp_data`.
#' @export
new_ggspData <- function(coords,
                         values,
                         key = "spot",
                         x = "x",
                         y = "y") {
  object <- ggsp_data(
    coords,
    x = x,
    y = y,
    key = key,
    values = values,
    join = "inner"
  )

  value_names <- setdiff(names(values), key)
  object$coords <- object$data[c(key, x, y)]
  object$values <- object$data[c(key, value_names)]
  object
}

#' @export
print.ggsp_data <- function(x, ...) {
  value_columns <- setdiff(names(x$data), c(x$key, x$x, x$y))
  cat(
    "<ggsp_data>",
    nrow(x$data), "locations,",
    length(value_columns), "value columns\n"
  )
  invisible(x)
}

#' @export
print.ggspData <- function(x, ...) {
  print.ggsp_data(as_ggsp_data(x), ...)
}
