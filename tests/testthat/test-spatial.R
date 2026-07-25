test_that("ggsp_data records arbitrary coordinate columns", {
  data <- data.frame(
    id = letters[1:3],
    horizontal = c(1, 2, 3),
    vertical = c(3, 2, 1),
    value = c(0.2, 0.5, 0.8)
  )

  object <- ggsp_data(
    data,
    x = "horizontal",
    y = "vertical",
    key = "id"
  )

  expect_s3_class(object, "ggsp_data")
  expect_identical(object$x, "horizontal")
  expect_identical(object$y, "vertical")
  expect_equal(object$data, data)
})

test_that("ggsp_data joins separate coordinate and value tables", {
  coords <- data.frame(
    barcode = c("b", "a", "c"),
    px = 1:3,
    py = 3:1
  )
  values <- data.frame(
    barcode = c("a", "b"),
    score = c(10, 20)
  )

  object <- ggsp_data(
    coords,
    x = "px",
    y = "py",
    key = "barcode",
    values = values,
    join = "inner"
  )

  expect_setequal(object$data$barcode, c("a", "b"))
  expect_equal(
    object$data$score[match(c("a", "b"), object$data$barcode)],
    c(10, 20)
  )
})

test_that("plot_spatial handles continuous and discrete values", {
  data <- data.frame(
    px = 1:4,
    py = c(1, 2, 1, 2),
    score = c(0.1, 0.5, NA, 0.9),
    cluster = c("A", "A", "B", "B")
  )

  continuous <- plot_spatial(
    data,
    x = "px",
    y = "py",
    colour = "score",
    facet = "cluster"
  )
  discrete <- plot_spatial(
    data,
    x = "px",
    y = "py",
    color = "cluster",
    discrete_palette = c(A = "#0072B2", B = "#D55E00")
  )

  expect_s3_class(continuous, "ggplot")
  expect_s3_class(discrete, "ggplot")
  expect_length(ggplot2::ggplot_build(continuous)$data, 1L)
  expect_length(ggplot2::ggplot_build(discrete)$data, 1L)
})

test_that("plot_spatial validates inputs clearly", {
  expect_error(
    plot_spatial(data.frame(x = 1, y = 1), colour = "missing"),
    "Column\\(s\\) not found"
  )
  expect_error(
    plot_spatial(data.frame(x = "one", y = 1)),
    "must be numeric"
  )
  expect_error(
    plot_spatial(
      data.frame(x = 1, y = 1, group = "A"),
      colour = "group",
      color = "group"
    ),
    "only one"
  )
})

test_that("legacy constructors and panels use the generic core", {
  coords <- data.frame(
    spot = c("a", "b"),
    x = c(1, 2),
    y = c(2, 1)
  )
  values <- data.frame(
    spot = c("a", "b"),
    signal = c(0.25, 0.75)
  )

  object <- new_ggspData(coords, values)
  panel <- build_panel(object, "signal")

  expect_s3_class(object, "ggsp_data")
  expect_s3_class(panel, "ggplot")
  expect_equal(nrow(object$data), 2L)
})

test_that("legacy ggspData objects are upgraded transparently", {
  old <- structure(
    list(
      coords = data.frame(spot = c("a", "b"), x = 1:2, y = 2:1),
      values = data.frame(spot = c("a", "b"), signal = c(2, 4))
    ),
    class = "ggspData"
  )

  upgraded <- as_ggsp_data(old)

  expect_s3_class(upgraded, "ggsp_data")
  expect_equal(upgraded$data$signal, c(2, 4))
})

test_that("joins reject ambiguous keys and columns", {
  duplicate_keys <- data.frame(id = c("a", "a"), x = 1:2, y = 1:2)
  values <- data.frame(id = c("a", "b"), value = 1:2)
  expect_error(
    ggsp_data(duplicate_keys, key = "id", values = values),
    "must be unique"
  )

  coords <- data.frame(id = c("a", "b"), x = 1:2, y = 1:2, value = 3:4)
  expect_error(
    ggsp_data(coords, key = "id", values = values),
    "occur in both"
  )
})

test_that("AddStressScore is deterministic and keeps the input intact", {
  expression <- matrix(
    seq_len(24),
    nrow = 6,
    dimnames = list(paste0("g", 1:6), paste0("s", 1:4))
  )

  set.seed(2026)
  rng_before <- .Random.seed
  first <- AddStressScore(
    expression,
    c("g1", "g2"),
    nbin = 3,
    ctrl = 2,
    seed = 10
  )
  second <- AddStressScore(
    expression,
    c("g1", "g2"),
    nbin = 3,
    ctrl = 2,
    seed = 10
  )

  expect_equal(first, second)
  expect_equal(first[rownames(expression), ], expression)
  expect_true("StressScore" %in% rownames(first))
  expect_identical(.Random.seed, rng_before)
  expect_error(
    AddStressScore(expression, "g1", seed = 1.5),
    "finite whole number"
  )
})

test_that("legacy nutrient-stress plotting still writes grouped PDFs", {
  coords <- data.frame(x = c(1, 2), y = c(2, 1), row.names = c("a", "b"))
  entry <- list(
    score = matrix(
      c(1, 2, 3, 4),
      nrow = 2,
      dimnames = list(c("stress_a", "stress_b"), c("a", "b"))
    ),
    coords = coords
  )
  output <- tempfile("ggsp-plots-")

  result <- plot_nutrient_stress(
    list(sample_1 = entry),
    out_dir = output,
    mode = "stress",
    zscore = FALSE,
    ncol = 1
  )

  expect_null(result)
  expect_true(all(file.exists(
    file.path(
      output,
      c(
        "nutrient_stress_a_across_patients.pdf",
        "nutrient_stress_b_across_patients.pdf"
      )
    )
  )))
})

test_that("legacy nutrient-stress formals and categorical plotting stay compatible", {
  expect_identical(formals(plot_nutrient_stress)$dot_size, NULL)
  expect_false("..." %in% names(formals(plot_nutrient_stress)))

  coords <- data.frame(
    imagecol = c(1, 2),
    imagerow = c(2, 1),
    row.names = c("a", "b")
  )
  entry <- list(
    score = matrix(
      c("low", "high"),
      nrow = 1,
      dimnames = list("class", c("a", "b"))
    ),
    coords = coords
  )
  output <- tempfile("ggsp-categorical-")

  expect_null(plot_nutrient_stress(
    list(sample_1 = entry),
    discrete_colors = c(low = "#3366AA", high = "#EE7733"),
    out_dir = output,
    mode = "patient",
    ncol = 1
  ))
  expect_true(file.exists(
    file.path(output, "patient_sample_1_across_nutrients.pdf")
  ))
})

test_that("legacy plotting accepts coordinates with default row names by order", {
  entry <- list(
    score = matrix(
      c(1, 2),
      nrow = 1,
      dimnames = list("stress", c("spot_a", "spot_b"))
    ),
    coords = data.frame(imagecol = c(1, 2), imagerow = c(2, 1))
  )
  output <- tempfile("ggsp-default-rows-")

  expect_null(plot_nutrient_stress(
    list(sample_1 = entry),
    out_dir = output,
    mode = "stress",
    ncol = 1
  ))
  expect_true(file.exists(
    file.path(output, "nutrient_stress_across_patients.pdf")
  ))
})

test_that("metadata discovery handles empty and populated folders", {
  root <- tempfile("ggsp-meta-")
  ct <- file.path(root, "ct")
  score <- file.path(root, "score")
  coord <- file.path(root, "coord")
  dir.create(ct, recursive = TRUE)
  dir.create(score)
  dir.create(coord)

  empty <- read_spatial_meta(ct, score, coord, exclude_pt = character())
  expect_equal(nrow(empty), 0L)

  utils::write.csv(
    data.frame(value = 1),
    file.path(ct, "GSE_A_method_ref_Pt-2_prop.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(value = 1),
    file.path(score, "GSE_A_stress_Pt-2.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(x = 1, y = 2),
    file.path(coord, "GSE_A_stress_Pt-2.csv"),
    row.names = FALSE
  )

  populated <- read_spatial_meta(ct, score, coord, exclude_pt = character())
  expect_equal(nrow(populated), 3L)
  expect_setequal(populated$Data_Type, c("value", "coords"))
})
