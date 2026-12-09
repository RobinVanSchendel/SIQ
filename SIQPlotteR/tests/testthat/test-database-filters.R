filter_experiments <- load_app_function("filter_experiments")
experiment_runs <- load_app_function("experiment_runs")

experiments <- data.frame(id = 1:3, name = c("e1", "e2", "e3"),
                          owner = c("anna", "bob", "anna"))
exp_samples <- data.frame(experiment_id = c(1, 1, 2, 3, 3),
                          run = c("runA", "runB", "runB", "runC", NA))

test_that("no selection keeps every experiment", {
  expect_equal(nrow(filter_experiments(experiments, exp_samples)), 3L)
  expect_equal(nrow(filter_experiments(experiments, exp_samples, character(0), character(0))), 3L)
})

test_that("owner filters on the experiment owner", {
  expect_equal(filter_experiments(experiments, exp_samples, owners = "anna")$name, c("e1", "e3"))
  expect_equal(filter_experiments(experiments, exp_samples, owners = c("anna", "bob"))$name, c("e1", "e2", "e3"))
})

test_that("run keeps the experiments with a sample from that run", {
  expect_equal(filter_experiments(experiments, exp_samples, runs = "runB")$name, c("e1", "e2"))
  expect_equal(filter_experiments(experiments, exp_samples, runs = c("runA", "runC"))$name, c("e1", "e3"))
})

test_that("owner and run combine, and can leave nothing", {
  expect_equal(filter_experiments(experiments, exp_samples, owners = "anna", runs = "runB")$name, "e1")
  expect_equal(nrow(filter_experiments(experiments, exp_samples, owners = "bob", runs = "runC")), 0L)
})

test_that("the runs of an experiment are listed once and without empty runs", {
  expect_equal(experiment_runs(experiments, exp_samples), c("runA, runB", "runB", "runC"))
})
