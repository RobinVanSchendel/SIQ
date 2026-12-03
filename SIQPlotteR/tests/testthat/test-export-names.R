env <- new.env()
env$export_timestamp <- load_app_function("export_timestamp", env)
export_filename <- load_app_function("export_filename", env)

test_that("export_filename puts Dutch date and time in front of the name, winter and summer", {
  expect_equal(export_filename("plotsTornado.pdf", as.POSIXct("2026-12-03 14:38:06", tz = "UTC")),
               "20261203_153806_plotsTornado.pdf")
  expect_equal(export_filename("plotsTornado.pdf", as.POSIXct("2026-07-01 23:30:00", tz = "UTC")),
               "20260702_013000_plotsTornado.pdf")
})

test_that("every PDF export uses a timestamped file name", {
  lines <- readLines(app_path(), warn = FALSE)
  names <- grep("filename = function.*\\.pdf", lines, value = TRUE)
  expect_true(length(names) >= 14)
  expect_match(names, "export_filename\\(\"[A-Za-z0-9_]+\\.pdf\"\\)")
})

test_that("the data download uses the same timestamp", {
  lines <- readLines(app_path(), warn = FALSE)
  names <- grep("filename = function.*\\.csv", lines, value = TRUE)
  expect_match(names, "export_timestamp\\(\\)")
})
