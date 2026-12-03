suppressMessages({
  library(dplyr)
  library(tidyr)
  library(RColorBrewer)
  library(gplots)
})

env <- new.env()
outcome_heatmap_matrix <- load_app_function("outcome_heatmap_matrix")
heatmap_distance <- load_app_function("heatmap_distance")

## as the Outcomes tab hands it over: grouped by Subject and Outcome, with the grouping column
rows <- data.frame(Subject = "t1", Alias = rep(c("s1", "s2"), each = 2), Barcode = "b",
                   Outcome = rep(c("del", "ins"), 2), log2fraction = c(-Inf, 0.5, 7, NaN)) %>%
  group_by(Subject, Outcome)

test_that("outcome_heatmap_matrix gives samples by outcomes, cut off at the limit", {
  values <- outcome_heatmap_matrix(rows, 2)
  expect_equal(rownames(values), c("s1", "s2"))
  expect_equal(colnames(values), c("del", "ins"))
  expect_equal(as.numeric(values["s1", ]), c(-2, 0.5))
  expect_equal(as.numeric(values["s2", "del"]), 2)
  expect_true(is.na(values["s2", "ins"]))
})

test_that("with several targets the rows carry the target, a single row keeps its shape", {
  other <- data.frame(Subject = "t2", Alias = "s1", Barcode = "b", Outcome = "other", log2fraction = 1)
  values <- outcome_heatmap_matrix(bind_rows(ungroup(rows), other), 2)
  expect_equal(rownames(values), c("t1 s1", "t1 s2", "t2 s1"))
  expect_equal(colnames(values), c("del", "ins", "other"))
  expect_equal(dim(outcome_heatmap_matrix(other, 2)), c(1L, 1L))
})

test_that("heatmap_distance gives rows without a shared value the largest distance", {
  x <- rbind(a = c(0, 1, NA), b = c(0, 3, NA), c = c(NA, NA, 1))
  distances <- as.matrix(heatmap_distance(x))
  expect_true(!any(is.na(distances)))
  expect_equal(distances["a", "c"], max(as.matrix(dist(x)), na.rm = TRUE))
})

test_that("the heatmap draws for targets that share no outcomes", {
  data <- data.frame(Subject = rep(c("t1", "t2"), each = 4), Alias = rep(c("s1", "s2"), each = 2, times = 2),
                     Outcome = c("a", "b", "a", "b", "c", "d", "c", "d"),
                     log2fraction = c(1, -1, 0.5, 0, -2, 2, 1, -0.5))
  values <- outcome_heatmap_matrix(data, 2)
  pdf(NULL)
  on.exit(dev.off())
  result <- heatmap.2(values, trace = "none", col = rev(colorRampPalette(brewer.pal(11, "RdBu"))(100)),
                      distfun = heatmap_distance, na.color = "black")
  expect_equal(dim(result$carpet), c(4L, 4L))
})

test_that("the app no longer calls RdBu, which no loaded package provides", {
  lines <- readLines(app_path(), warn = FALSE)
  code <- lines[!grepl("^\\s*#", lines)]
  expect_true(!any(grepl("RdBu\\(", code)))
})

heatmap_margin <- load_app_function("heatmap_margin")
save_drawing <- load_app_function("save_drawing")

test_that("heatmap_margin grows with the labels and the text size, within the plot", {
  expect_equal(heatmap_margin(c("a", "bb"), 1, 800), 5)
  expect_equal(heatmap_margin(strrep("x", 37), 1, 800), 19)
  ## capitals need more room
  expect_equal(heatmap_margin("TANDEMDUPLICATION_COMPOUND", 1, 800), 18)
  expect_true(heatmap_margin(strrep("x", 37), 2, 2000) > heatmap_margin(strrep("x", 37), 1, 2000))
  ## never more than 45% of the plot
  expect_equal(heatmap_margin(strrep("x", 200), 1, 600), floor(0.45 * 600 / 14.4))
  expect_equal(heatmap_margin(character(0), 1, 800), 5)
})

test_that("save_drawing writes the heatmap as a PDF of the plot size", {
  values <- matrix(c(1, -1, 0.5, 0, -2, 2, 1, -0.5), 2, dimnames = list(c("s1", "s2"), c("a", "b", "c", "d")))
  file <- tempfile(fileext = ".pdf")
  devices <- length(dev.list())
  save_drawing(file, function() heatmap.2(values, trace = "none"), 800, 600)
  expect_true(file.exists(file))
  expect_true(file.size(file) > 2000)
  expect_equal(length(dev.list()), devices)
  ## a PDF holds binary parts, so blank those out before searching for the page size
  bytes <- readBin(file, "raw", file.size(file))
  bytes[bytes == 0 | bytes > 127] <- as.raw(32)
  expect_true(grepl("MediaBox [0 0 800 600]", rawToChar(bytes), fixed = TRUE))
})
