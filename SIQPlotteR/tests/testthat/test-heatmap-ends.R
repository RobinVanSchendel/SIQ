suppressMessages(library(dplyr))

group_end_fractions <- load_app_function("group_end_fractions")
sorted_groups <- load_app_function("sorted_groups")

test_that("sorted_groups follows the sort list and keeps groups it does not know about", {
  values <- c("b", "a", "c", "a", NA)
  expect_equal(sorted_groups(values, c("c", "a", "b")), c("c", "a", "b"))
  expect_equal(sorted_groups(values, c("stale", "c")), c("c", "a", "b"))
  expect_equal(sorted_groups(values, NULL), c("a", "b", "c"))
})

test_that("group_end_fractions takes start and end together as one position", {
  two <- data.frame(Subject = "ref", Alias = c("a1", "a1", "a2"), Group = "A",
                    start = c(-1, -1, -1), end = c(2, 3, 2), fraction = c(0.4, 0.2, 0.2))
  two <- rbind(two, data.frame(Subject = "ref", Alias = "a2", Group = "A", start = -1, end = NA, fraction = 0.8))
  out <- group_end_fractions(two, two, c("start", "end"), "Group", relative = FALSE)
  expect_equal(nrow(out), 2)
  expect_equal(out$fraction[out$end == 2], 0.3)
  expect_equal(out$fraction[out$end == 3], 0.1)
})

## group A has samples a1 and a2, group B has b1 and b2; b2 has no event at all
events <- data.frame(
  Subject = "ref",
  Alias = c("a1", "a1", "a2", "b1"),
  Group = c("A", "A", "A", "B"),
  pos = c(-1, -2, -1, -3),
  fraction = c(0.2, 0.2, 0.6, 0.5)
)
samples <- rbind(events, data.frame(Subject = "ref", Alias = "b2", Group = "B", pos = NA, fraction = NA))

value <- function(out, group, pos) out$fraction[out$Group == group & out$pos == pos]

test_that("group_end_fractions averages over the samples of a group, absent counting as 0", {
  out <- group_end_fractions(events, samples, "pos", "Group", relative = FALSE)
  expect_equal(nrow(out), 3)
  expect_equal(value(out, "A", -1), 0.4)
  expect_equal(value(out, "A", -2), 0.1)
  expect_equal(value(out, "B", -3), 0.25)
  expect_equal(out$samples[out$Group == "B"], 2)
})

test_that("group_end_fractions in relative mode scales each sample and skips empty samples", {
  out <- group_end_fractions(events, samples, "pos", "Group", relative = TRUE)
  expect_equal(value(out, "A", -1), 0.75)
  expect_equal(value(out, "A", -2), 0.25)
  expect_equal(value(out, "B", -3), 1)
  expect_equal(out$samples[out$Group == "B"], 1)
})

test_that("group_end_fractions keeps targets apart", {
  two <- rbind(events, transform(events, Subject = "other", fraction = fraction / 2))
  out <- group_end_fractions(two, two, "pos", "Group", relative = FALSE)
  expect_equal(out$fraction[out$Subject == "other" & out$Group == "A" & out$pos == -1], 0.2)
  expect_equal(out$fraction[out$Subject == "ref" & out$Group == "A" & out$pos == -1], 0.4)
})
