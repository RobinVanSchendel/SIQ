apply_single_target <- load_app_function("apply_single_target")

df <- data.frame(Subject = c("ref_1", "ref_2"), Alias = c("a", "b"), countEvents = c(1, 2))

test_that("apply_single_target overwrites every Subject when enabled", {
  out <- apply_single_target(df, TRUE)
  expect_equal(out$Subject, c("Single target", "Single target"))
  expect_equal(out[c("Alias", "countEvents")], df[c("Alias", "countEvents")])
})

test_that("apply_single_target leaves the data unchanged when off or not yet set", {
  expect_identical(apply_single_target(df, FALSE), df)
  expect_identical(apply_single_target(df, NULL), df)
})

test_that("apply_single_target handles missing Subject and no data", {
  expect_identical(apply_single_target(df["Alias"], TRUE), df["Alias"])
  expect_null(apply_single_target(NULL, TRUE))
})
