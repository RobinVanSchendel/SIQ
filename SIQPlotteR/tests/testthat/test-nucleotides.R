suppressMessages(library(dplyr))

reference_sequences <- load_app_function("reference_sequences")
nucleotide_labels <- load_app_function("nucleotide_labels")

## reference ACGTACGTAC with position 0 between the 4th (T) and 5th (A) nucleotide
rows <- data.frame(Subject = "ref", Type = c("WT", "WT", "DELETION"), countEvents = c(0, 0, 5),
                   Raw = c("acgtacgtac", "acgtacgtac", "ACGTAC"), delStart = c(4, 4, 3),
                   delRelativeStart = c(0, 0, -1))

test_that("reference_sequences takes the sequence and offset from the reference rows", {
  refs <- reference_sequences(rows)
  expect_equal(nrow(refs), 1)
  expect_equal(refs$Raw, "ACGTACGTAC")
  expect_equal(refs$offset, 4)
})

test_that("reference_sequences leaves out targets with differing references or no columns", {
  other <- rows[1, ]
  other$Raw <- "TTTTTTTTTT"
  expect_equal(nrow(reference_sequences(rbind(rows, other))), 0)
  expect_equal(nrow(reference_sequences(rows["Subject"])), 0)
})

test_that("nucleotide_labels gives the nucleotide before or after each junction", {
  refs <- reference_sequences(rows)
  counts <- data.frame(Subject = "ref", pos = c(-1, 2))
  left <- nucleotide_labels(refs, counts, "pos", "left")
  expect_equal(left$position, -1:2)
  expect_equal(left$base, c("G", "T", "A", "C"))
  right <- nucleotide_labels(refs, counts, "pos", "right")
  expect_equal(right$base, c("T", "A", "C", "G"))
})

test_that("nucleotide_labels follows the axis limits and stays inside the sequence", {
  refs <- reference_sequences(rows)
  counts <- data.frame(Subject = c("ref", "unknown"), pos = c(0, 0))
  out <- nucleotide_labels(refs, counts, "pos", "left", limits = c(-10, 10))
  expect_equal(out$position, -3:6)
  expect_equal(paste(out$base, collapse = ""), "ACGTACGTAC")
  expect_equal(unique(out$Subject), "ref")
  expect_equal(nrow(nucleotide_labels(refs[0, ], counts, "pos", "left")), 0)
})
