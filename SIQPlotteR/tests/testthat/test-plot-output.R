capped_height <- load_app_function("capped_height")

test_that("capped_height keeps plot images within what cairo can draw", {
  expect_equal(capped_height(600), 600)
  expect_equal(capped_height(70 * 600), 32000)
  expect_equal(capped_height(70 * 600, pixelratio = 2), 16000)
  expect_equal(capped_height(70 * 600, pixelratio = NULL), 32000)
})

test_that("combined plots can be saved when Rplots.pdf cannot be written", {
  # the app's device option, taken from app.R
  option <- Filter(function(e) is.call(e) && identical(e[[1]], as.name("options")) &&
                     "device" %in% names(e), as.list(parse(app_path(), keep.source = FALSE)))
  expect_equal(length(option), 1)

  folder <- tempfile("app")
  # a folder of that name makes the file impossible to write, like the app folder on the server
  dir.create(file.path(folder, "Rplots.pdf"), recursive = TRUE)
  old_wd <- setwd(folder)
  old_options <- options("device")
  on.exit({ graphics.off(); options(old_options); setwd(old_wd); unlink(folder, recursive = TRUE) })
  graphics.off()
  eval(option[[1]])

  p <- ggplot2::ggplot(data.frame(x = 1:3), ggplot2::aes(x, x)) + ggplot2::geom_point()
  file <- tempfile(fileext = ".pdf")
  ggplot2::ggsave(file, gridExtra::arrangeGrob(grobs = list(p, p), ncol = 2),
                  height = 4, width = 8, device = "pdf")
  expect_equal(file.exists(file), TRUE)
})
