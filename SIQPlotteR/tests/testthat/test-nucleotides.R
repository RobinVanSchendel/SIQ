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

target_sites <- load_app_function("target_sites")
site_markers <- load_app_function("site_markers")
positions_on_axis <- load_app_function("positions_on_axis")
nucleotide_layout <- load_app_function("nucleotide_layout")

## reference rows pointing at a second site at +4
nicks <- rows
nicks$delRelativeStart <- c(4, 4, -1)
nicks$delRelativeEnd <- c(4, 4, 2)

test_that("target_sites gives 0 and the sites of the reference rows, not those of events", {
  sites <- target_sites(nicks)
  expect_equal(sites$site, c(0, 4))
  expect_equal(unique(sites$Subject), "ref")
  expect_equal(target_sites(rows)$site, 0)
  expect_equal(target_sites(rows["Subject"])$site, 0)
  expect_equal(nrow(target_sites(NULL)), 0)
})

test_that("site_markers puts a site on the junction next to its position in either plot", {
  sites <- target_sites(nicks)
  counts <- data.frame(Subject = "ref", pos = c(-2, 6))
  left <- site_markers(sites, counts, "pos", "left")
  expect_equal(left$x, c(0.5, 4.5))
  expect_equal(left$label, c("0", "+4"))
  expect_equal(site_markers(sites, counts, "pos", "right")$x, c(-0.5, 3.5))
  ## only sites within what is shown
  expect_equal(site_markers(sites, counts, "pos", "left", limits = c(-2, 2))$label, "0")
})

test_that("positions_on_axis takes the widest target, or the limits", {
  counts <- data.frame(Subject = c("a", "a", "b", "b"), pos = c(-2, 6, 0, 20))
  expect_equal(positions_on_axis(counts, "pos"), 21)
  expect_equal(positions_on_axis(counts, "pos", limits = c(-10, 10)), 21)
  expect_equal(positions_on_axis(counts[1:2, ], "pos"), 9)
})

test_that("nucleotide_layout widens the figure and gives every position the same room", {
  layout <- nucleotide_layout(c(91, 345), label_width = 150, width = 1000)
  expect_equal(layout$width, 2300)
  expect_equal((layout$widths - 150) / c(91, 345), rep(layout$per_position, 2))
  expect_equal(sum(layout$widths), layout$width)
  ## never narrower than asked for, never widened beyond the maximum
  expect_equal(nucleotide_layout(c(21, 21), 150, 1000)$width, 1000)
  expect_equal(nucleotide_layout(c(600, 600), 150, 1000)$width, 5000)
  expect_equal(nucleotide_layout(c(21, 21), 150, 6000)$width, 6000)
})

test_that("nucleotide_layout does not widen when the letters would not fit anyway", {
  expect_null(nucleotide_layout(c(2000, 2000), 150, 1000))
  ## boxes need more room than letters alone
  expect_false(is.null(nucleotide_layout(c(700, 700), 150, 1000, letter_width = 0.65)))
  expect_null(nucleotide_layout(c(700, 700), 150, 1000, letter_width = 0.8))
})

suppressMessages(library(ggplot2))
add_target_sites <- load_app_function("add_target_sites")

## builds a plot with one panel per target, each with the given number of rows
build_sites <- function(n_rows, plot_height){
  counts <- do.call(rbind, lapply(names(n_rows), function(subject){
    data.frame(Subject = subject, Alias = sprintf("%s%02d", subject, seq_len(n_rows[[subject]])),
               pos = 0, fraction = 1)
  }))
  markers <- data.frame(Subject = names(n_rows), x = 0.5, label = "0")
  plot <- ggplot(counts, aes(x = pos, y = Alias, fill = fraction)) + geom_tile() +
    facet_wrap(Subject ~ ., ncol = 1, scales = "free")
  ggplot_build(add_target_sites(plot, markers, counts, "Alias", 12, plot_height))
}

## the part of a panel above the line, which is where the label goes
above_line <- function(built, panel){
  range_y <- built$layout$panel_params[[panel]]$y.range
  top <- built$data[[2]]$yend[panel]
  (range_y[2] - as.numeric(top)) / diff(range_y)
}

test_that("the target site lines stop at the top row", {
  built <- build_sites(c(a = 3, b = 1), 600)
  expect_equal(as.numeric(built$data[[2]]$yend), c(3.5, 1.5))
  expect_equal(built$layout$panel_params[[1]]$y.range[1], 0.4)
})

test_that("every panel gets room for its label according to its own number of rows", {
  ## six panels of very different sizes: all keep half of their height for the label, a panel with
  ## one row is not stretched to suit the one with twenty
  built <- build_sites(c(a = 1, b = 20, c = 1, d = 3, e = 1, f = 9), 600)
  for(panel in 1:6) expect_equal(above_line(built, panel), 0.5)
  expect_equal(built$layout$panel_params[[1]]$y.range, c(0.4, 2.6))
  ## one tall panel needs only a small share
  expect_equal(above_line(build_sites(c(a = 22), 600), 1), (12 + 4) / (600 - 60 - 60))
})

test_that("the bottom strand gives the complementary nucleotide at the same positions", {
  refs <- reference_sequences(rows)
  counts <- data.frame(Subject = "ref", pos = c(-1, 2))
  top <- nucleotide_labels(refs, counts, "pos", "left")
  bottom <- nucleotide_labels(refs, counts, "pos", "left", strand = "bottom")
  expect_equal(bottom$position, top$position)
  expect_equal(bottom$base, c("C", "A", "T", "G"))
  expect_equal(nucleotide_labels(refs, counts, "pos", "right", strand = "bottom")$base, c("A", "T", "G", "C"))
  ## anything but A, C, G and T stays as it is
  other <- data.frame(Subject = "ref", Raw = "ANGT", offset = 1)
  expect_equal(nucleotide_labels(other, counts, "pos", "left", limits = c(0, 1), strand = "bottom")$base,
               c("T", "N"))
})
