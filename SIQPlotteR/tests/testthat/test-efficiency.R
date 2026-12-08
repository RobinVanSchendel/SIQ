suppressMessages(library(dplyr))

mutation_fraction <- load_app_function("mutation_fraction")
mean_sem <- load_app_function("mean_sem")

reads <- data.frame(
  Subject = "t1",
  Alias = c("a", "a", "a", "b"),
  Type = c("WT", "DELETION", "INSERTION", "WT"),
  countEvents = c(70, 20, 10, 50))

test_that("the mutant fraction is all non wild-type reads of a sample", {
  out <- mutation_fraction(reads, c("Subject", "Alias"))
  a <- out[out$Alias == "a", ]
  expect_equal(a$n, 100)
  expect_equal(a$wt, 30)
  expect_equal(a$mut, 0.3)
})

test_that("a sample with only wild-type reads is kept with a fraction of 0", {
  out <- mutation_fraction(reads, c("Subject", "Alias"))
  expect_equal(nrow(out), 2L)
  expect_equal(out$mut[out$Alias == "b"], 0)
})

test_that("mean and SEM are given per group", {
  df <- data.frame(group = c("x", "x", "x", "y", "y"), mut = c(0.1, 0.2, 0.3, 0.4, 0.6))
  out <- mean_sem(df, "group", "mut")
  expect_equal(out$samples, c(3L, 2L))
  expect_equal(out$mean, c(0.2, 0.5))
  expect_equal(out$sem, c(0.1 / sqrt(3), 0.1))
})

test_that("a group of one sample has a mean and no SEM", {
  out <- mean_sem(data.frame(group = "x", mut = 0.25), "group", "mut")
  expect_equal(out$mean, 0.25)
  expect_true(is.na(out$sem))
})
