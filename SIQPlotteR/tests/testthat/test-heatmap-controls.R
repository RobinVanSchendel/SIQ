suppressMessages(library(dplyr))

control_difference <- load_app_function("control_difference")
default_controls <- load_app_function("default_controls")
shown_values <- load_app_function("shown_values")
colour_scale_maximum <- load_app_function("colour_scale_maximum")

## target t1 has two controls (c1, c2) and a sample s; target t2 only has the sample
counts <- data.frame(Subject = c("t1", "t1", "t1", "t1", "t2"),
                     Alias = factor(c("c1", "c2", "s", "s", "s"), levels = c("s", "c2", "c1")),
                     pos = c(0, 0, 0, 5, 0), fraction = c(0.2, 0.4, 0.9, 0.1, 1)) %>%
  group_by(Alias, Subject)

pick <- function(out, alias, pos) out[out$Alias == alias & out$pos == pos, ]

test_that("control_difference subtracts the control average, an absent event counting as 0", {
  out <- control_difference(counts, "pos", "Alias", c("c1", "c2"))
  expect_equal(pick(out, "s", 0)$controls, 0.3)
  expect_equal(pick(out, "s", 0)$difference, 0.6)
  expect_equal(pick(out, "c1", 0)$difference, -0.1)
  ## no control has an event at 5: their average is 0
  expect_equal(pick(out, "s", 5)$difference, 0.1)
  ## c1 and the controls have nothing at 5, so there is nothing to show
  expect_equal(nrow(pick(out, "c1", 5)), 0)
})

test_that("control_difference shows where a row lacks what the controls have", {
  data <- data.frame(Subject = "t1", Alias = c("c", "s"), pos = c(3, 7), fraction = c(0.5, 0.2))
  out <- control_difference(data, "pos", "Alias", "c")
  expect_equal(pick(out, "s", 3)$fraction, 0)
  expect_equal(pick(out, "s", 3)$difference, -0.5)
  expect_equal(nrow(pick(out, "c", 7)), 0)
  expect_equal(nrow(out), 3)
})

test_that("control_difference leaves out targets without a control and keeps the row order", {
  out <- control_difference(counts, "pos", "Alias", "c1")
  expect_equal(unique(out$Subject), "t1")
  expect_equal(levels(out$Alias), c("s", "c2", "c1"))
  expect_equal(nrow(control_difference(counts, "pos", "Alias", "other")), 0)
  ## positions that are missing are no positions
  data <- data.frame(Subject = "t1", Alias = "c", pos = c(NA, 1), fraction = c(0.5, 0.5))
  expect_equal(control_difference(data, "pos", "Alias", "c")$pos, 1)
})

test_that("default_controls picks the non-targeting and wild-type rows", {
  rows <- c("Atm-1", "NonTargeting-0010", "non_targeting 2", "wild-type 1", "Wildtype", "Nbn-1")
  expect_equal(default_controls(rows), rows[2:5])
  expect_equal(default_controls("Atm-1"), character(0))
})

test_that("shown_values gives the values within the limits of their plot", {
  data <- data.frame(pos = c(-10, 0, 10, NA), fraction = 1:4)
  expect_equal(shown_values(data, "pos", "fraction"), 1:3)
  expect_equal(shown_values(data, "pos", "fraction", c(0, 10)), 2:3)
})

test_that("colour_scale_maximum takes the number asked for, or the largest value either way", {
  expect_equal(colour_scale_maximum(c(0.1, -0.4, NA)), 0.4)
  expect_equal(colour_scale_maximum(c(0.1, 0.4), NA), 0.4)
  expect_equal(colour_scale_maximum(c(0.1, 0.4), 0.05), 0.05)
  expect_equal(colour_scale_maximum(c(0.1, 0.4), 0), 0.4)
  expect_equal(colour_scale_maximum(c(0.1, 0.4), -1), 0.4)
  expect_equal(colour_scale_maximum(numeric(0), NULL), 1)
})

colour_scale_maxima <- load_app_function("colour_scale_maxima", list2env(list(colour_scale_maximum = colour_scale_maximum), parent = globalenv()))

test_that("colour_scale_maxima gives both plots the same end, or each its own", {
  expect_equal(colour_scale_maxima(c(0.1, 0.8), c(0.2, 0.3), TRUE), c(0.8, 0.8))
  expect_equal(colour_scale_maxima(c(0.1, 0.8), c(0.2, 0.3), TRUE, 0.5), c(0.5, 0.5))
  expect_equal(colour_scale_maxima(c(0.1, 0.8), c(-0.4, 0.3), FALSE), c(0.8, 0.4))
  ## a maximum asked for belongs to the shared scale only
  expect_equal(colour_scale_maxima(0.8, 0.3, FALSE, 0.5), c(0.8, 0.3))
  expect_equal(colour_scale_maxima(0.8, numeric(0), FALSE), c(0.8, 1))
})
