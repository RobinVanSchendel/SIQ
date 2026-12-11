#
# 
# Author: rvanschendel
###############################################################################


#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    http://shiny.rstudio.com/
#

library(shiny)
library(IRanges)
if(!require(lobstr)){
  install.packages("lobstr", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(lobstr)
}
if(!require(colourpicker)){
  install.packages("colourpicker", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(colourpicker)
}
if(!require(grid)){
  install.packages("grid", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(grid)
}
if(!require(gridExtra)){
  install.packages("gridExtra", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(gridExtra)
}
if(!require(ggplot2)){
  install.packages("ggplot2", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(ggplot2)
}
if(!require(readxl)){
  install.packages("readxl", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(readxl)
}
if(!require(shinyWidgets)){
  install.packages("shinyWidgets", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(shinyWidgets)
}
if(!require(dplyr)){
  install.packages("dplyr", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(dplyr)
}
if(!require(tidyr)){
  install.packages("tidyr", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(tidyr)
}
if(!require(RColorBrewer)){
  install.packages("RColorBrewer", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(RColorBrewer)
}
if(!require(sortable)){
  install.packages("sortable", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(sortable)
}
if(!require(ggpubr)){
  install.packages("ggpubr", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(ggpubr)
}
## used (as stringi::) to read large Excel sheets, see xlsx_stream.R
if(!requireNamespace("stringi", quietly = TRUE)){
  install.packages("stringi", repos = "https://mirror.lyrahosting.com/CRAN/")
}
if(!require(ggrepel)){
  install.packages("ggrepel", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(ggrepel)
}
if(!require(DT)){
  install.packages("DT", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(DT)
}
if(!require(gplots)){
  install.packages("gplots", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(gplots)
}
if(!require(FactoMineR)){
  install.packages("FactoMineR", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(FactoMineR)
}
if(!require(factoextra)){
  install.packages("factoextra", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(factoextra)
}
if(!require(umap)){
  install.packages("umap", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(umap)
}
if(!require(data.table)){
  install.packages("data.table", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(data.table)
}
if(!require(spatstat)){
  install.packages("spatstat", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(spatstat)
}
if(!require(dbplyr)){
  install.packages("dbplyr", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(dbplyr)
}
if(!require(RSQLite)){
  install.packages("RSQLite", repos = "https://mirror.lyrahosting.com/CRAN/")
  library(RSQLite)
}
#if(!require(heatmaply)){
#  install.packages("heatmaply", repos = "https://mirror.lyrahosting.com/CRAN/")
#  library(heatmaply)
#}

source("saved_views.R")
source("xlsx_stream.R")

## SIQPlotteR is released together with SIQ, so it reports SIQ's version. The VERSION file is
## generated from siq.version in SIQ/pom.xml by the Maven build (the server only receives this folder).
siq_version <- function(version_file = "VERSION"){
  v <- tryCatch(trimws(readLines(version_file, n = 1, warn = FALSE)), error = function(e) character(0))
  if(length(v) == 0 || is.na(v) || !nzchar(v)) "unknown" else v
}
SIQ_VERSION <- siq_version()

## The reference sequence per target, from the reference rows of the data (WT without reads).
## offset is the index in that sequence of the last nucleotide left of position 0. Targets of which
## the reference rows disagree are left out
reference_sequences <- function(df){
  needed = c("Subject", "Raw", "delStart", "delRelativeStart", "countEvents", "Type")
  if(is.null(df) || !all(needed %in% colnames(df))){
    return(data.frame(Subject = character(0), Raw = character(0), offset = numeric(0)))
  }
  df %>% ungroup() %>%
    filter(countEvents == 0, Type %in% c("WT", "Reference"), !is.na(Raw), Raw != "") %>%
    transmute(Subject = as.character(Subject), Raw = toupper(as.character(Raw)),
              offset = delStart - delRelativeStart) %>%
    filter(!is.na(offset)) %>% distinct() %>%
    group_by(Subject) %>% filter(n() == 1) %>% ungroup() %>% as.data.frame()
}

## The nucleotides along the HeatmapEnds x axis of every target, over limits when given and
## otherwise over the target's own positions. A position is the junction between nucleotides
## offset + position and offset + position + 1: side "left" gives the one before the junction
## (the end of the left flank), "right" the one after it (the start of the right flank). The reference
## is the top strand; strand "bottom" gives the complementary nucleotide at the same positions
nucleotide_labels <- function(refs, counts, position, side, limits = NULL, strand = "top"){
  labels = lapply(unique(as.character(counts$Subject)), function(subject){
    ref = refs[refs$Subject == subject, ]
    range_x = if(is.null(limits)) counts[[position]][counts$Subject == subject] else limits
    range_x = range_x[!is.na(range_x)]
    if(nrow(ref) != 1 || length(range_x) == 0) return(NULL)
    positions = seq(ceiling(min(range_x)), floor(max(range_x)))
    index = ref$offset + positions + (if(side == "right") 1 else 0)
    inside = index >= 1 & index <= nchar(ref$Raw)
    base = substring(ref$Raw, index[inside], index[inside])
    if(identical(strand, "bottom")) base = chartr("ACGT", "TGCA", base)
    data.frame(Subject = rep(subject, sum(inside)), position = positions[inside], base = base)
  })
  bind_rows(labels)
}

## The presumed target sites per target, as positions on the HeatmapEnds x axis: 0 and, where the
## reference rows (WT without reads) point elsewhere, such as a second nick at +49, those positions
target_sites <- function(df){
  if(is.null(df) || !"Subject" %in% colnames(df)){
    return(data.frame(Subject = character(0), site = numeric(0)))
  }
  sites = data.frame(Subject = unique(as.character(df$Subject)), site = 0)
  if(all(c("countEvents", "Type") %in% colnames(df))){
    ref = df %>% ungroup() %>% filter(countEvents == 0, Type %in% c("WT", "Reference"))
    for(column in intersect(c("delRelativeStart", "delRelativeEnd"), colnames(ref))){
      sites = rbind(sites, data.frame(Subject = as.character(ref$Subject), site = as.numeric(ref[[column]])))
    }
  }
  sites %>% filter(!is.na(site)) %>% distinct() %>% arrange(Subject, site)
}

## Where to draw the target sites in a HeatmapEnds plot. A site is a junction between two
## nucleotides: in the left plot position p shows the nucleotide before junction p, so the site is
## half a position to the right; in the right plot it is half a position to the left. Only sites
## within the shown positions are kept
site_markers <- function(sites, counts, position, side, limits = NULL){
  markers = lapply(unique(as.character(counts$Subject)), function(subject){
    range_x = if(is.null(limits)) counts[[position]][counts$Subject == subject] else limits
    range_x = range_x[!is.na(range_x)]
    if(length(range_x) == 0) return(NULL)
    site = sites$site[sites$Subject == subject]
    x = site + (if(side == "left") 0.5 else -0.5)
    inside = x >= min(range_x) - 0.5 & x <= max(range_x) + 0.5
    data.frame(Subject = rep(subject, sum(inside)), x = x[inside],
               label = ifelse(site[inside] > 0, paste0("+", site[inside]), as.character(site[inside])))
  })
  bind_rows(markers)
}

## Number of positions along a HeatmapEnds x axis: that of limits when given, otherwise that of the
## target with the widest range
positions_on_axis <- function(counts, position, limits = NULL){
  if(!is.null(limits)) return(diff(limits) + 1)
  spans = tapply(counts[[position]], as.character(counts$Subject),
                 function(x) diff(range(x, na.rm = TRUE)) + 1)
  max(1, spans)
}

## Size of the two HeatmapEnds plots with nucleotides. Every position gets the same room in both, so
## their widths follow their number of positions. The total is made wide enough for readable (7 pt)
## letters, up to max_width, and is never narrower than asked for. letter_width is the room one
## letter needs relative to its font size. NULL when the letters would still be under 5 pt, as there
## is no point in widening then
nucleotide_layout <- function(n_positions, label_width, width, letter_width = 0.65, max_width = 5000){
  needed = ceiling((2 * label_width + sum(n_positions) * 7 * letter_width) / 100) * 100
  width = max(width, min(needed, max_width))
  per_position = max(1, width - 2 * label_width) / sum(n_positions)
  if(per_position / letter_width < 4.99) return(NULL)
  list(width = width, widths = label_width + n_positions * per_position, per_position = per_position)
}

## A dashed line at every target site, with its position above it. The lines stop at the top row and
## room is made above that row for the labels. That room is set per panel, as panels have their own
## number of rows
add_target_sites <- function(plot, markers, counts, row_column, font, plot_height){
  if(nrow(markers) == 0) return(plot)
  label = geom_text(data = markers, aes(x = x, label = label), y = Inf, inherit.aes = FALSE,
                    vjust = 1.2, colour = "darkorange3", fontface = "bold", size = font * 0.85 / .pt)
  ##rows at numbers rather than names have no known top, there the lines span the whole panel
  if(is.numeric(counts[[row_column]])){
    return(plot + geom_vline(data = markers, aes(xintercept = x), linetype = "dashed",
                             colour = "darkorange") + label)
  }
  rows = tapply(as.character(counts[[row_column]]), as.character(counts$Subject),
                function(x) length(unique(x)))
  n_rows = as.numeric(rows[as.character(markers$Subject)])
  markers$top = n_rows + 0.5
  ##estimated height of one panel, without its title and x axis, and the share of it that the
  ##label needs (at most half)
  panel_height = max(1, (plot_height - 60) / length(rows) - 60)
  share = min(0.5, (font + 4) / panel_height)
  ##where the panel has to reach for that, in rows; a panel starts 0.4 above 0
  markers$label_top = markers$top + share / (1 - share) * (n_rows + 0.1)
  plot +
    geom_segment(data = markers, aes(x = x, xend = x, y = -Inf, yend = top), inherit.aes = FALSE,
                 linetype = "dashed", colour = "darkorange") +
    label +
    ##draws nothing, but makes the axis of its panel reach this far
    geom_blank(data = markers, aes(y = label_top), inherit.aes = FALSE)
}

## HeatmapEnds as a difference from the controls: per target, every row minus the average of the
## control rows at the same position, a row without an event there counting as 0. Positions without
## an event in the row or in any control are left out. So are targets without a control row, as there
## is nothing to compare them with
control_difference <- function(counts, position, row_column, controls){
  counts = as.data.frame(ungroup(counts))
  counts = counts[!is.na(counts[[position]]) & !is.na(counts[[row_column]]), ]
  parts = lapply(unique(as.character(counts$Subject)), function(subject){
    part = counts[as.character(counts$Subject) == subject, ]
    rows = unique(as.character(part[[row_column]]))
    used = intersect(rows, controls)
    if(length(used) == 0) return(NULL)
    positions = sort(unique(part[[position]]))
    values = matrix(0, length(rows), length(positions), dimnames = list(rows, NULL))
    values[cbind(match(part[[row_column]], rows), match(part[[position]], positions))] =
      ifelse(is.na(part$fraction), 0, part$fraction)
    average = colMeans(values[used, , drop = FALSE])
    out = data.frame(Subject = subject, row = rep(rows, times = length(positions)),
                     position = rep(positions, each = length(rows)),
                     fraction = as.vector(values), controls = rep(average, each = length(rows)))
    out[out$fraction != 0 | out$controls != 0, ]
  })
  out = bind_rows(parts)
  if(nrow(out) == 0) return(counts[0, ])
  out$difference = out$fraction - out$controls
  names(out)[names(out) == "row"] = row_column
  names(out)[names(out) == "position"] = position
  out[[row_column]] = factor(out[[row_column]], levels = levels(factor(counts[[row_column]])))
  rownames(out) = NULL
  out
}

## The rows that are preselected as controls: non-targeting and wild-type ones
default_controls <- function(rows){
  rows[grepl("non[-_. ]?targeting|wild[-_. ]?type", rows, ignore.case = TRUE)]
}

## The values of a HeatmapEnds plot that are in view: those at a position, within limits when given
shown_values <- function(counts, position, value, limits = NULL){
  x = counts[[position]]
  inside = !is.na(x)
  if(!is.null(limits)) inside = inside & x >= limits[1] & x <= limits[2]
  counts[[value]][inside]
}

## The end of a HeatmapEnds colour scale: the number asked for, or otherwise the largest value shown,
## in either direction
colour_scale_maximum <- function(values, wanted = NULL){
  if(length(wanted) == 1 && is.finite(wanted) && wanted > 0) return(wanted)
  largest = max(0, abs(values[is.finite(values)]))
  if(largest > 0) largest else 1
}

## The end of the colour scale of the left and of the right HeatmapEnds plot. Shared, both get the
## same, which may be a number asked for. Otherwise each ends at its own largest value
colour_scale_maxima <- function(left, right, shared, wanted = NULL){
  if(shared) return(rep(colour_scale_maximum(c(left, right), wanted), 2))
  c(colour_scale_maximum(left), colour_scale_maximum(right))
}

## The matrix of the Outcomes heatmap: a row per sample, a column per outcome, holding the log2
## fraction compared to the controls, cut off at plus and minus limit. With several targets the row
## names include the target
outcome_heatmap_matrix <- function(data, limit){
  df = data %>% ungroup() %>%
    transmute(Subject = as.character(Subject), Alias = as.character(Alias), Outcome = as.character(Outcome),
              value = pmin(pmax(log2fraction, -limit), limit)) %>%
    distinct() %>%
    spread(Outcome, value) %>%
    as.data.frame()
  values = as.matrix(df[, setdiff(colnames(df), c("Subject", "Alias")), drop = FALSE])
  rownames(values) = if(length(unique(df$Subject)) > 1) paste(df$Subject, df$Alias) else df$Alias
  values
}

## Distances for clustering the heatmap. Rows (or columns) without any value in common have no
## distance, which hclust cannot handle: they count as far apart as the furthest pair
heatmap_distance <- function(x){
  distances = dist(x)
  distances[is.na(distances)] = if(all(is.na(distances))) 0 else max(distances, na.rm = TRUE)
  distances
}

## Margin of a heatmap, in text lines, that holds the longest of its labels at text size cex. At most
## 45% of the plot size in pixels, so that room remains for the heatmap itself
heatmap_margin <- function(labels, cex, size_pixels){
  ##in lines of text, capitals and underscores are about 0.6 wide and other characters 0.45; two
  ##lines are spare. A line is at most 14.4 pixels
  wide = nchar(labels) - nchar(gsub("[A-Z_]", "", labels))
  wanted = ceiling(max(0, 0.45 * nchar(labels) + 0.15 * wide) * cex) + 2
  max(5, min(wanted, floor(0.45 * size_pixels / 14.4)))
}

## Saves a base graphics drawing, such as heatmap.2, as a PDF of the size of the plot on screen
save_drawing <- function(file, draw, width_pixels, height_pixels){
  grDevices::pdf(file, width = width_pixels / 72, height = height_pixels / 72)
  on.exit(grDevices::dev.off())
  draw()
  invisible(file)
}

## The colours IGV uses for the nucleotides
nucleotide_colours <- c(A = "#009600", C = "#0000FF", G = "#D17105", T = "#FF0000")

## Date and time as used in the names of downloads, in Dutch time (the server clock is on UTC)
export_timestamp <- function(time = Sys.time()){
  format(time, "%Y%m%d_%H%M%S", tz = "Europe/Amsterdam")
}

## File name of an export, starting with date and time: 20261203_143806_plotsTornado.pdf
export_filename <- function(name, time = Sys.time()){
  paste0(export_timestamp(time), "_", name)
}

## A plot on screen is a png of at most 32767 pixels high (more fails with a cairo error), and
## high-resolution screens use several image pixels per plot pixel
capped_height <- function(height, pixelratio = 1){
  min(height, floor(32000 / max(1, pixelratio)))
}

## The groups of a column in the order of the sort list, also when that list is not (yet) up to date
sorted_groups <- function(values, order){
  groups = sort(unique(as.character(values)))
  c(intersect(order, groups), setdiff(groups, order))
}

## HeatmapEnds and HeatmapTwoEnds with grouping: per target, group and position (one column, or
## start and end) the mean of the samples' fractions, a sample without an event at that position
## counting as 0. samples_data holds every sample to average over. With relative = TRUE each sample
## is first scaled to its own total, so samples without any event have no distribution and are left
## out of the mean
group_end_fractions <- function(data, samples_data, position, group, relative){
  id_cols = unique(c("Subject", group, "Alias"))
  group_cols = unique(c("Subject", group))
  per_sample = data %>% ungroup() %>%
    filter(!is.na(.data[[group]]), if_all(all_of(position), ~ !is.na(.x))) %>%
    group_by(across(all_of(c(id_cols, position)))) %>%
    summarise(fraction = sum(fraction, na.rm = TRUE), .groups = "drop") %>%
    filter(fraction > 0)
  if(relative){
    per_sample = per_sample %>% group_by(across(all_of(id_cols))) %>%
      mutate(fraction = fraction / sum(fraction)) %>% ungroup()
    samples = per_sample
  } else{
    samples = samples_data %>% ungroup() %>% filter(!is.na(.data[[group]]))
  }
  nSamples = samples %>% select(all_of(id_cols)) %>% distinct() %>%
    group_by(across(all_of(group_cols))) %>% summarise(samples = n(), .groups = "drop")
  per_sample %>% group_by(across(all_of(c(group_cols, position)))) %>%
    summarise(fraction = sum(fraction), .groups = "drop") %>%
    inner_join(nSamples, by = group_cols) %>%
    mutate(fraction = fraction / samples)
}

## Targeting efficiency per sample: all reads (n), mutant reads (wt) and the mutant fraction (mut).
## A sample with only wild-type reads stays in, with a fraction of 0.
mutation_fraction <- function(df, groups){
  total = df %>% group_by(across(all_of(groups))) %>% dplyr::count(wt = countEvents)
  mutant = df[df$Type != "WT",] %>% group_by(across(all_of(groups))) %>%
    dplyr::count(wt = countEvents, name = "wt")
  out = merge(total, mutant, by = groups, all.x = TRUE)
  out$wt[is.na(out$wt)] = 0
  out$mut = out$wt / out$n
  out
}

## mean and standard error of the mean per group; a group of one sample has no SEM (NA)
mean_sem <- function(df, groups, value){
  df %>% group_by(across(all_of(groups))) %>%
    summarise(samples = n(), mean = mean(.data[[value]]),
              sem = sd(.data[[value]]) / sqrt(n()), .groups = "drop")
}

## Database tab, Experiments: the experiments of the given owners that have a sample from one of the
## given runs. An empty owners or runs means no filter on that column.
filter_experiments <- function(experiments, exp_samples, owners = NULL, runs = NULL){
  if(length(owners) > 0){
    experiments <- experiments[experiments$owner %in% owners, , drop = FALSE]
  }
  if(length(runs) > 0){
    ids <- unique(exp_samples$experiment_id[exp_samples$run %in% runs])
    experiments <- experiments[experiments$id %in% ids, , drop = FALSE]
  }
  experiments
}

## the runs the samples of each experiment come from, as one text per experiment ("run1, run2")
experiment_runs <- function(experiments, exp_samples){
  vapply(experiments$id, function(id){
    runs <- exp_samples$run[exp_samples$experiment_id == id]
    paste(sort(unique(runs[!is.na(runs) & runs != ""])), collapse = ", ")
  }, character(1))
}

## "Assume single target": give every row the same Subject, returning a copy so the loaded data
## stays intact. Samples that share a name across targets then count as one sample.
apply_single_target <- function(df, enabled, name = "Single target"){
  if(isTRUE(enabled) && !is.null(df) && "Subject" %in% colnames(df)){
    df$Subject = name
  }
  df
}

## SIQ Amplicon DB
## Where the database lives is set per operating system in config.yml, which is not in git
## because it holds internal paths (see config.example.yml). Without it there is no Database tab.
siq_config_file <- "config.yml"
siq_db_config <- if(file.exists(siq_config_file)){
  tryCatch(yaml::read_yaml(siq_config_file)$siq_db[[tolower(Sys.info()[["sysname"]])]],
           error = function(e){
             message("SIQ DB: cannot read ", siq_config_file, " (", conditionMessage(e), ")")
             NULL
           })
}
siq_is_windows <- .Platform$OS.type == "windows"

## returns the database file to use, or NULL when there is none:
## either a fixed db_path, or the most recent snapshot in snapshot_dir
siq_db_resolve_path <- function(){
  if(!is.null(siq_db_config$db_path)){
    return(if(file.exists(siq_db_config$db_path)) siq_db_config$db_path else NULL)
  }
  siq_db_snapshot_dir <- siq_db_config$snapshot_dir
  if(is.null(siq_db_snapshot_dir)) return(NULL)
  latest <- file.path(siq_db_snapshot_dir, "latest.json")
  if(file.exists(latest)){
    f <- tryCatch(jsonlite::fromJSON(latest)$file, error = function(e) NULL)
    if(!is.null(f) && file.exists(file.path(siq_db_snapshot_dir, f))){
      return(file.path(siq_db_snapshot_dir, f))
    }
  }
  ## no (usable) latest.json: take the newest snapshot file
  snaps <- list.files(siq_db_snapshot_dir, pattern = "^snapshot_.*\\.db$", full.names = TRUE)
  if(length(snaps) == 0) return(NULL)
  snaps[which.max(file.mtime(snaps))]
}

## runs queries on a read-only connection. A WAL database in a directory we cannot write
## to can refuse a read-only open (no -shm); then query a private copy of .db + -wal instead.
## The result's "siq_mode" attribute says how it was read: "live", "copy", or "copy without WAL"
## when the -wal file could not be read: the data is then only as recent as the last checkpoint.
siq_db_query <- function(path, queries){
  run <- function(p, flags = RSQLite::SQLITE_RO){
    con <- dbConnect(RSQLite::SQLite(), dbname = p, flags = flags)
    on.exit(dbDisconnect(con))
    lapply(queries, function(q) dbGetQuery(con, q))
  }
  res <- tryCatch({
    r <- run(path)
    attr(r, "siq_mode") <- "live"
    r
  }, error = function(e){
    message("SIQ DB: read-only open of ", path, " failed (", conditionMessage(e), "), using a temporary copy")
    tmp <- file.path(tempdir(), "siq_db_copy")
    dir.create(tmp, showWarnings = FALSE)
    unlink(list.files(tmp, full.names = TRUE))
    copy <- file.path(tmp, basename(path))
    if(!file.copy(path, copy)) stop("cannot copy ", path)
    mode <- "copy"
    wal <- paste0(path, "-wal")
    if(file.exists(wal) && !file.copy(wal, paste0(copy, "-wal"))){
      message("SIQ DB: cannot read ", wal, ": the data is only as recent as the last checkpoint")
      mode <- "copy without WAL"
    }
    ##the copy is ours: open it writable so SQLite can replay the copied WAL
    r <- run(copy, RSQLite::SQLITE_RW)
    attr(r, "siq_mode") <- mode
    r
  })
  res
}

## SIQ output path as stored in the DB (a Windows UNC path) -> path usable on this machine,
## using output_path_map from config.yml to swap the share for where it is mounted here
siq_local_path <- function(p){
  map <- siq_db_config$output_path_map
  if(!is.null(map$from) && !is.null(map$to)){
    hit <- startsWith(tolower(p), tolower(map$from))
    p[hit] <- paste0(map$to, substring(p[hit], nchar(map$from) + 1))
  }
  if(!siq_is_windows) p <- gsub("\\", "/", p, fixed = TRUE)
  p
}

## bind_rows for SIQ output files: fread guesses column types per file (a column that is
## empty in one file is logical there, text in another), so make each column one type first.
## Columns that are entirely NA in a file do not count; mixed numbers become numeric, anything
## else mixed becomes character. Empty cells of a column that becomes character get "" rather
## than NA, as fread gives "" for the empty cells of a text column: otherwise empty would be ""
## for some samples and NA for others, and the same event would not match across samples.
siq_bind_rows <- function(dfs){
  cols <- unique(unlist(lapply(dfs, colnames)))
  for(col in cols){
    classes <- unique(unlist(lapply(dfs, function(d){
      if(col %in% colnames(d) && !all(is.na(d[[col]]))) class(d[[col]])[1]
    })))
    if(length(classes) == 0) classes <- "logical"
    target <- if(length(classes) == 1) classes
              else if(all(classes %in% c("logical", "integer", "numeric"))) "numeric"
              else "character"
    ## a column of the target type, to give the all-NA columns of other files that type
    ## (e.g. integer64 or Date, which the conversions below do not cover)
    template <- NULL
    for(d in dfs){
      if(col %in% colnames(d) && class(d[[col]])[1] == target){ template <- d[[col]]; break }
    }
    dfs <- lapply(dfs, function(d){
      if(col %in% colnames(d) && class(d[[col]])[1] != target){
        if(target != "character" && !is.null(template) && all(is.na(d[[col]]))){
          d[[col]] <- template[rep(NA_integer_, nrow(d))]
          return(d)
        }
        d[[col]] <- switch(target,
          numeric   = as.numeric(d[[col]]),
          integer   = as.integer(d[[col]]),
          logical   = as.logical(d[[col]]),
          coalesce(as.character(d[[col]]), ""))
      }
      d
    })
  }
  bind_rows(dfs)
}

siq_db_path <- siq_db_resolve_path()
## only show the Database tab when the database can actually be read
siq_db_available <- !is.null(siq_db_path) && tryCatch({
  siq_db_query(siq_db_path, list("SELECT 1 FROM experiments LIMIT 1"))
  TRUE
}, error = function(e){
  message("SIQ DB: ", siq_db_path, " cannot be read (", conditionMessage(e), "), hiding the Database tab")
  FALSE
})

## Saved plots ("Saved plots" tab): only with a readable database and a writable state_path
## in config.yml. Shiny's server-side bookmarks are kept there instead of in the app folder,
## so a deploy does not wipe them. Shiny Server refuses saving to the server unless both
## interfaces are given, so they are always set.
set_state_path(siq_db_config$state_path)
BOOKMARKS_ENABLED <- siq_db_available && bookmark_state_ready()
if(BOOKMARKS_ENABLED){
  message("[saved plots] stored in ", state_path())
  enableBookmarking("server")
  shinyOptions(
    save.interface = function(id, callback){
      dir = bookmark_dir(id)
      if(!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
      callback(dir)
    },
    load.interface = function(id, callback){
      callback(bookmark_dir(id))
    }
  )
} else if(siq_db_available){
  message("[saved plots] no writable state_path in config.yml, saving plots is off")
}

##Music DB name
dbname = "data/MBCrisprMBAgain_1_1.db"
dbnameSubScreen = "data/MBCrisprMBSubscreeen_Full_1.db"
dbNameSubScreenTUDelft = "data/MBCrisprMBSubscreeen_TUDelft_1.db"

options(shiny.maxRequestSize=4048*1024^2)
## Combining plots (arrangeGrob) outside a plot opens R's default graphics device, which would
## write Rplots.pdf in the app folder. The server cannot write there, so the PDF export failed.
## Use a default device without a file.
options(device = function(...) grDevices::pdf(NULL, ...))

#exampleExcel = "data/20210305_093157_SIQ.xlsx"
#exampleExcel = "data/20220127_103430_SIQ_complete.xlsx"
exampleExcel = "data/20220609_220725_SIQ.xlsx"  ## for testing
#exampleExcel = "Z:\\Datasets - NGS, UV_TMP, MMP\\Targeted Sequencing\\Hartwig\\GenomeScan104596\\Analysis\\20200928_GenomeScan104269_104596_NMS_part_for_siq_testing.xlsx"
#exampleExcel = "Z:\\Projects\\2023_HPRT_sites\\SIQ\\Old\\20230829_SIQ_NMS_total_gt1000_p404_405_mm.xlsx"
exampleData = NULL
if(file.exists(exampleExcel)){
  exampleData = read_excel(exampleExcel, sheet = "rawData", guess_max = 100000)
}

seleced_input = 2
selected_tab = "Welcome"

debug = FALSE

###test
TranslocationColorReal = "Translocation"

##maximum number of tornado plots to be shown
MAXTORNADOS = 100


# Define UI for application that draws a histogram
## the UI is a function of `request` for saved plots: Shiny only puts the saved input values
## in place while it builds the page for a request that carries ?_state_id_=...
ui <- function(request) fluidPage(

  uiOutput("sidebar_width_css"),

  ## the user name: the LDAP proxy (nginx) sends it back as a response header
  if(BOOKMARKS_ENABLED) tags$script(HTML("
    $(document).on('shiny:connected', function(){
      var client = new XMLHttpRequest();
      client.open('HEAD', window.location.pathname, true);
      client.onreadystatechange = function(){
        if(client.readyState === 4){
          Shiny.setInputValue('USERNAME', client.getResponseHeader('xv-nginx-remote_user') || '');
        }
      };
      client.send();
    });
    $(document).on('shiny:connected', function(){
      Shiny.addCustomMessageHandler('siq_open_saved_plot', function(id){
        window.location = window.location.pathname + '?_state_id_=' + encodeURIComponent(id);
      });
    });")),

  # Sidebar with a slider input for number of bins
  sidebarLayout(
    sidebarPanel(width = 4,
      #h1("SIQPlotteR"),
      img(src="SIQ_title.png",width=200),
      if(BOOKMARKS_ENABLED)
        actionButton("saved_plot_save", "Save current view", icon = icon("bookmark"),
                     style = "width:100%; margin-bottom:8px;"),
      radioButtons(
        "data_input", "",
        choices = {
          base <- list("Load example SIQ paper data" = 1,
                       "Upload file (TSV, Text, Excel)" = 2)
          if(siq_db_available) c(base, list("Load from SIQ database" = 6)) else base
        },
        selected = seleced_input),
      conditionalPanel(
        condition = "input.data_input=='2'",
        fileInput("file1",
                  "Select Excel or tab-separated File:",
                  accept=c(".xlsx",".txt")),
        ## the file of an opened saved plot, which the upload box does not show
        uiOutput("restored_upload_note")
      ),
      radioButtons(
        "keepOverlap",
        "Filter reads by distance from expected cut site:",
        c("disabled","≤10bp", "≤2bp"),
        selected = "disabled",
        inline = T),
      
      pickerInput(
        inputId = "Types", 
        label = "Select Mutation Type(s):",
        choices = NULL,
        options = list(
          `actions-box` = TRUE, 
          size = 10,
          #`live-search`=TRUE,
          `selected-text-format` = "count > 3"
        ), 
        multiple = TRUE
      ),
      pickerInput(
        inputId = "Aliases", 
        label = "Select Sample(s):",
        choices = NULL,
        options = list(
          `actions-box` = TRUE, 
          size = 10,
          `live-search`=TRUE,
          `selected-text-format` = "count > 3"
        ), 
        multiple = TRUE
      ),
      pickerInput(
        inputId = "Subject", 
        label = "Select Target(s):",
        choices = NULL,
        options = list(
          `actions-box` = TRUE, 
          size = 10,
          `live-search`=TRUE,
          `selected-text-format` = "count > 3"
        ), 
        multiple = TRUE
      ),
      selectInput(
        "GroupColumn",
        tags$span(
          "Select Grouping/Replicate Column:",
          tags$i(
            class = "fa fa-info-circle",
            title = "Only columns with at most as many unique values as the selected Sample column are shown.",
            style = "cursor:help; color:#aaa; margin-left:4px;"
          )
        ),
        c("-"),
        selected = "-"
      ),
      sliderInput("plotHeight", "Plot height (# pixels): ",
                  value = 600,
                  min = 100,
                  max = 5000,
                  step = 50
      ),
      sliderInput("plotWidth", "Plot width (# pixels):", 
                  value = 800,
                  min = 100,
                  max = 5000,
                  step = 50
      ),
      dropdownButton(
        label = "Theme settings",
        tooltip = T,
        circle = F,
        icon = icon("gears"),
        checkboxInput(inputId = "theme_text_vertical",
                      label = "X-axis text vertical",
                      value = T),
        checkboxInput(inputId = "theme_background",
                      label = "theme background blank",
                      value = T),
        checkboxInput(inputId = "theme_grid",
                      label = "add gridlines",
                      value = F),
        numericInput(inputId = "theme_font",
                     label = "font size",
                     value = 13),
        numericInput(inputId = "theme_line_thickness",
                     label = "line thickness",
                     value = 0.25),
        sliderInput(inputId = "sidebar_width",
                    label = "Sidebar width",
                    min = 1, max = 4, value = 4, step = 1)
      ),
      conditionalPanel(
        condition = "input.tabs == 'Efficiency'",
        checkboxInput(inputId = "mutFreqBarPlot", label = "Show bar (mean ± SEM)", value = F),
        conditionalPanel(
          condition = "!input.mutFreqBarPlot",
          checkboxInput(inputId = "mutFreqBoxPlot", label = "Show boxplot",value = T),
          checkboxInput(inputId = "mutFreqViolinPlot", label = "Show violin", value = T)
        ),
        checkboxInput(inputId = "mutFreqColour", label = "A colour per group", value = F),
        checkboxInput(inputId = "mutFreqTableSummary", label = "Show data summary", value = T)
      ),
      ##diversity plot only ###
      conditionalPanel(
        condition = "input.tabs == 'Diversity'",
        sliderInput("diversityTop", "Number of top outcomes shown:",
                    min = 5, max = 1000, value = 100, step = 5),
        radioButtons("diversityScale", "Fraction of:",
                     c("Selected events" = "selected", "All reads" = "all"),
                     selected = "selected", inline = TRUE),
        checkboxInput("diversitySameY", "Same y-axis for all samples", value = TRUE),
        checkboxInput("diversitySameX", "Same x-axis for all samples", value = TRUE),
        checkboxInput("diversityLog", "Log10 y-axis", value = FALSE),
        sliderInput("diversityCols", "Number of columns:", min = 1, max = 6, value = 2),
        downloadButton('exportDiversity', "Export to PDF")
      ),
      ##type plot only ###
      conditionalPanel(
        condition = "input.tabs == 'Type'",
        downloadButton('exportType',"Export to PDF"),
        #uiOutput("subject_selectionType"),
        radioButtons(
          "fraction",
          "Set fraction:",
          c("relative","absolute"),
          inline = T),
        radioButtons(
          "datatableFraction",
          "Set counts:",
          c("relative","absolute"),
          inline = T),
        radioButtons(
          "datatableGrouped",
          "Set display:",
          c("per Alias","by Group"),
          inline = T),
      ),
      ##type plot only ###
      conditionalPanel(
        condition = "input.tabs == 'Homology'",
        downloadButton('exportHom',"Export to PDF"),
      ),
      conditionalPanel(
        condition = "input.tabs == '1bp insertion'",
        downloadButton('export1bpInsertion',"Export to PDF"),
      ),
      
      
      ###hom insert plot
      conditionalPanel(
        condition = "input.tabs == 'HomologyInsert'",
        #downloadButton('exportHom',"Export to PDF"),
        #uiOutput("subject_selectionHomologyIns"),
        uiOutput("homRange"),
        radioButtons(
          "display",
          "display selection:",
          c("total","fraction"),
          selected = "total",
          inline = TRUE),
      ),
      ##Target plot only ###
      #conditionalPanel(
      #  condition = "input.tabs == 'Target'",
      #),
      ##sizeDiff plot only ###
      conditionalPanel(
        condition = "input.tabs == 'SizeDiff'",
        radioButtons(
          "fractionSizeDiff",
          "Set fraction:",
          c("relative","absolute"),
          inline = T),
        uiOutput("xminmaxRangeSizeDiff"),
        radioButtons(
          "colors",
          "# of colors:",
          c(3,5),
          selected = 3,
          inline = TRUE),
        downloadButton('exportSizeDiff',"Export to PDF"),
      ),
      ##TORNADO plot only stuff##
      conditionalPanel(
        condition = "input.tabs == 'Tornado'",
        uiOutput("column_selection"),
        sliderInput("nrCols",
                    "Number of columns:",
                    min = 1,
                    max = 10,
                    value = 4),
        sliderInput(inputId = "xminmaxRange",
                    "X-axis range:",
                    min = -1000,
                    max = 1000,
                    value = c(-300,300),
                    step = 10
        ),
        #uiOutput("xminmaxRange"),
        #uiOutput("xmax"),
        radioButtons(
          "yaxis",
          "Set y-value",
          c(1,"not set", "max of plots"),
          inline = T),
        radioButtons(
          "Sort",
          "Select Sort:",
          c("Start position","End position","Mid position","Size","Type","Type and homology","Closest position"),
          selected = "Start position",
          inline = TRUE),
        radioButtons(
          "Type",
          "Select Tornado type:",
          c("Regular","Inverted","Inverted - show middle", "Closest to 0"),
          selected = "Regular",
          inline = TRUE),
        radioButtons(
          "YaxisValue",
          "Y-axis value:",
          c("Fraction","#Reads"),
          selected = "Fraction",
          inline = TRUE),
        radioButtons(
          "tornadoSubjectAlias",
          "Order by:",
          c("Target - Alias","Alias - Target"),
          inline = TRUE),
        checkboxInput(
          "expandYaxis",
          "Expand y-axis",
          value = T
        ),
        downloadButton('export',"Export to PDF"),
      ),
      conditionalPanel(
        condition = "input.tabs == 'Size'",
        checkboxInput("ymaxRangeDiffLimitaxis","Set manual y-axis", value = F),
        #uiOutput("ymaxRangeDiff"),
        checkboxInput("group_first","Perform grouping first?", value = F),
        checkboxInput("split_alias","Separate samples", value = F),
        radioButtons(
          "Column",
          "Select what to plot :",
          c("deletion+inserts","deletions","inserts"),
          selected = "deletion+inserts",
          inline = TRUE),
        radioButtons(
          "TypePlot",
          "Select type of plot :",
          c("kernel_density", "heatmap","violin", "lineplot", "median size", "boxplot"),
          selected = "kernel_density",
          inline = TRUE),
        radioButtons(
          "fractionSize",
          "Set fraction:",
          c("relative","absolute"),
          inline = T),
        downloadButton('exportSize',"Export to PDF"),
      ),
      conditionalPanel(
        condition = "input.tabs == 'SNVs'",
        radioButtons(
          "sepBySubject",
          "Plot type:",
          c("Combined plot","Per Alias"),
          selected = "Per Alias",
          inline = T),
        radioButtons(
          "yaxisSNV",
          "Set y-value",
          c("not set", "max of plots"),
          inline = T),
        sliderInput(inputId = "snvrange",
                    "SNVS of size:",
                    min = 1,
                    max = 5,
                    value = 1,
                    step = 1
        ),
        checkboxInput("snvrangesplit","Split SNVs ≥2bp", value = F),
        downloadButton('exportSNVs',"Export to PDF"),
      ),
      
      conditionalPanel(
        condition = "input.tabs == 'Target'",
        checkboxInput("split_alias_target","Separate samples", value = F),
        downloadButton('exportTarget',"Export to PDF"),
      ),
      conditionalPanel(
        condition = "input.tabs == 'Templated Insertions'",
        radioButtons(
          "sortTypeTI",
          "Select Sort:",
          c("Start position","End position"),
          selected = "Start position",
          inline = TRUE),
        radioButtons(
          "yaxisTINS",
          "Set y-value",
          c("not set", "max of plots", "max of junction"),
          inline = T),
        radioButtons(
          "posTINS",
          "Set calculated position",
          c("relative to junction", "relative to reference"),
          inline = T),
        downloadButton('exportTI',"Export to PDF"),
      ),
      conditionalPanel(
        condition = "input.tabs == 'Sample Info'",
        radioButtons("sampleInfoRelative",
                     "Set counts:",
                     c("relative","absolute"),
                     inline = T),
        downloadButton('exportSampleInfo',"Export to PDF"),
      ),
      conditionalPanel(
        condition = "input.tabs == 'Alleles'",
        radioButtons("alleleFractionBasedOn",
                     "Set fraction:",
                     c("relative","absolute","mutagenic"),
                     inline = T),
        numericInput("alleleTopOutcomes","Set the number of alleles to be shown:", 
                     min =0, max=100, value = 10),
        numericInput("alleleDecimals","Set the number of decimals in the table:", 
                     min =3, max=20, value = 4),
        radioButtons("alleleTopOutcomesChoice",
                     "Set top alleles based on:",
                     c("Total","Sample"),
                     inline = T),
        downloadButton('exportAlleles',"Export to PDF")
      ),
      conditionalPanel(
        condition = "input.tabs == 'Table'",
        radioButtons("tableFraction",
                     "Set fraction of events:",
                     c("Absolute","Relative"),
                     inline = TRUE),
        checkboxInput("tableReference",
                      "Add Reference to table",
                      value = F),
        pickerInput(
          inputId = "tableColumn", 
          label = "Show columns:",
          choices = NULL,
          options = list(
            `actions-box` = TRUE, 
            size = 10,
            `live-search`=TRUE,
            `selected-text-format` = "count > 3"
          ), 
          multiple = T
        ),
        numericInput("alleleDecimalsTable","Set the number of decimals in the table (-1 = all):", 
                     min=-1, max=20, value = -1)
      ),
      conditionalPanel(
        condition = "input.alleleTopOutcomesChoice == 'Sample'",
        pickerInput(
          inputId = "alleleTopOutcomesSample", 
          label = "Show outcomes based on Sample:",
          choices = NULL,
          options = list(
            `actions-box` = TRUE, 
            size = 10,
            `live-search`=TRUE,
            `selected-text-format` = "count > 3"
          ), 
          multiple = F
        ),
      ),
      conditionalPanel(
        condition = "input.tabs == 'HeatmapEnds'",
        radioButtons("HeatmapEndsRelative",
                     "Set counts:",
                     c("relative","absolute"),
                     inline = T),
        radioButtons("HeatmapEndsFilter",
                     "Set max distance to Cas9 target site(s):",
                     c("disabled","-2bp"),
                     inline = T),
        radioButtons("HeatmapEnds_set_xaxis",
                      "How to set heat map xaxis",
                     choices = c("Automatic","Manual"),
                     inline = T
                     ),
        conditionalPanel(
          condition = "input.HeatmapEnds_set_xaxis == 'Manual'",
          sliderInput("HeatmapEnds_Xaxis_left",
                      "X-axis limits of the left plot:",
                      min = -500,
                      max = 500,
                      value = c(-100,100),
                      step = 5),
          sliderInput("HeatmapEnds_Xaxis_right",
                      "X-axis limits of the right plot:",
                      min = -500,
                      max = 500,
                      value = c(-100,100),
                      step = 5)
        ),
        checkboxInput("HeatmapEnds_nucleotides", "Show every position with its nucleotide", value = TRUE),
        conditionalPanel(
          condition = "input.HeatmapEnds_nucleotides",
          checkboxInput("HeatmapEnds_nucleotide_colours", "Colour the nucleotides (IGV colours)", value = TRUE),
          radioButtons("HeatmapEnds_strand_left", "Strand shown under the left plot:",
                       c("top", "bottom"), inline = TRUE),
          radioButtons("HeatmapEnds_strand_right", "Strand shown under the right plot:",
                       c("top", "bottom"), inline = TRUE)
        ),
        checkboxInput("HeatmapEnds_target_sites", "Mark the target sites", value = TRUE),
        checkboxInput("HeatmapEnds_difference", "Show the difference from control rows", value = FALSE),
        conditionalPanel(
          condition = "input.HeatmapEnds_difference",
          pickerInput(
            inputId = "HeatmapEnds_controls",
            label = "Select the control samples or groups:",
            choices = NULL,
            options = list(
              `actions-box` = TRUE,
              size = 10,
              `live-search` = TRUE,
              `selected-text-format` = "count > 3"
            ),
            multiple = TRUE
          )
        ),
        conditionalPanel(
          condition = "!input.HeatmapEnds_difference",
          radioButtons("HeatmapEnds_gradient",
                       "Select color gradient:",
                       c("white, black, red",
                         "white, blue")
                       )
        ),
        checkboxInput("HeatmapEnds_shared_scale", "One colour scale for both plots", value = TRUE),
        conditionalPanel(
          condition = "input.HeatmapEnds_shared_scale",
          numericInput("HeatmapEnds_colour_max", "Colour scale maximum (empty: automatic):",
                       value = NA, min = 0, step = 0.05)
        ),
        downloadButton('exportheatmapEnd','Download PDF')
      ),
      conditionalPanel(
        condition = "input.tabs == 'Alleles'",
        sliderInput("alleleOutcomeTable","Set the size around the flanks:", 
                     min=-500, max=500, value = c(-20,20), step = 5),
      ),
      conditionalPanel(
        condition = "input.tabs == 'Outcomes'",
        dropdown(
          label = "Outcomes",
          icon = icon("barcode"),
          tags$h3("How to combine outcomes"),
          checkboxGroupInput(
            inputId = "outcomeDEL",
            label = "DEL",
            choices = c("by size" = "size","by homology" = "homology" ,"all combined" = "allcombined"),
            inline = T,
          ),
          checkboxGroupInput(
            inputId = "outcomeDELINS",
            label = "DELINS",
            choices = c( "by size" = "size","all combined" = "allcombined"),
            inline = T,
          ),
        ),
        pickerInput(
          inputId = "controls", 
          label = "Select Control Sample(s):",
          choices = NULL,
          options = list(
            `actions-box` = TRUE, 
            size = 10,
            `live-search`=TRUE,
            `selected-text-format` = "count > 3"
          ), 
          multiple = T
        ),
        pickerInput(
          inputId = "controlsX", 
          label = "Select Type X:",
          choices = NULL,
          options = list(
            `actions-box` = TRUE, 
            size = 10,
            `live-search`=TRUE,
            `selected-text-format` = "count > 3"
          ), 
          multiple = F
        ),
        pickerInput(
          inputId = "controlsY", 
          label = "Select Type(s) Y:",
          choices = NULL,
          options = list(
            `actions-box` = TRUE, 
            size = 10,
            `live-search`=TRUE,
            `selected-text-format` = "count > 3"
          ), 
          multiple = T
        ),
        numericInput(
          inputId = "numberOfOutcomes",
          label = "Set number of outcomes",
          value = 10,
          min = 1,
          max = 100
        ),
        radioButtons(
          "OutcomeResolve",
          "What to do with outcomes?",
          c("nothing","remove non-informative","merge non-informative"),
          selected = "nothing",
          inline = TRUE),
        radioButtons(
          "OutcomeCalc",
          "Calculate frequency by?",
          c("selected types" = 0,"mutagenic reads" = 1),
          selected = 0,
          inline = TRUE),
        conditionalPanel(
          condition = "input.OutcomeResolve == 'remove non-informative'",
          numericInput(
            inputId = "OutcomeMinimumPerGroup",
            label = "Set minimum number of Alias per group",
            value = 1,
            min = 1,
            max = Inf
          ),
        ),
        radioButtons(
          "typePlotOutcome",
          "Select type of plot :",
          c("line","heatmap","pca","XY", "umap","volcano"),
          selected = "volcano",
          inline = TRUE),
        radioButtons(
          "outcome_volcano_type",
          "Select calculation type :",
          c("mean", "log2fraction"),
          selected = "mean",
          inline = TRUE),
        checkboxInput(
          "OutcomeLegend",
          "Legend",
          value = F),
        numericInput(
          inputId = "OutcomeSize",
          label = "Set text size",
          value = 4,
          min = 0,
          max = 20
        ),
        numericInput(
          inputId = "OutcomeDotSize",
          label = "Set dot size",
          value = 4,
          min = 1,
          max = 20
        ),
        numericInput(
          inputId = "OutcomeStrokeSize",
          label = "Set stroke size",
          value = 1,
          min = 0.25,
          max = 20
        ),
        numericInput(
          inputId = "OutcomeAlpha",
          label = "Set alpha",
          value = 1,
          min = 0,
          max = 1
        ),
        sliderInput("OutcomeNrCols",
                    "Number of columns:",
                    min = 1,
                    max = 10,
                    value = 2),
        numericInput(
          inputId = "OutcomePartQuartile",
          label = "Set number of SDs",
          value = 3,
          min = 1,
          max = 100
        ),
        numericInput(
          inputId = "heatmapLimits",
          label = "Set log2 limits",
          value = 5,
          min = 0,
          max = 100
        ),
        checkboxInput(
          "OutcomeUmapLabels",
          "UMAP show only 1 label per group",
          value = F),
        checkboxInput(
          "OutcomePCAScale",
          "Scale",
          value = F),
        checkboxInput(
          "OutcomeXYoutliers",
          "Only display outlier labels in XY plot",
          value = T),
        numericInput(
          inputId = "pca_max_overlap",
          label = "Set max overlap for labels:",
          value = 100,
          step = 10
        ),
        downloadButton('exportOutcome',"Export to PDF"),
      ),
      h3("Advanced Settings"),
      selectInput(
        "AliasColumn",
        "Select Sample Column:", 
        c("Alias"),
        selected = "Alias"
      ),
      checkboxInput("singleTarget",
                    "Assume single target",
                    value=F),
      checkboxGroupInput(
        inputId = "CollapseTypes",
        label = "how to treat Type(s):",
        choices = c("collapse TDs" = "collapseTD", "split TINS" = "splitTINS" , "split nickase DELs" = "splitDELS", "split DELINS" = "splitDELINS"),
        inline = T
      ),
      checkboxInput("facet_wrap",
                    "Separate targets",
                    value=T),
      uiOutput("minEvents"),
      radioButtons(
        "minReadsOn",
        "Filter number of reads on:",
        c("all reads","mutagenic reads", "selected types"),
        inline = T
      ),
      checkboxInput("correctHomologyCutsite",
                    "Correct homology to not cross cut site",
                    value = FALSE),
      ##disabled
      #radioButtons(
      #  "homologyColumn",
      #  "homologyLength:",
      #  c("homologyLength","homologyLengthMismatch10%"),
      #  inline = TRUE),
      uiOutput("type_list"),
      uiOutput("multi_list"),
      uiOutput("multi_list_group"),
      radioButtons("colorPalette", "Color palette:", c("Classical", "Beach"),
                   selected = "Classical", inline = TRUE),
      uiOutput("color_test"),
    ),
    
    # Show a plot of the generated distribution
    mainPanel(
      tabsetPanel(id="tabs", type = "tabs",
                  tabPanel("Welcome",
                           h3("Welcome to SIQPlotteR!"),
                           p("We are pleased to introduce you to SIQPlotteR, a powerful tool for visualizing mutation profiles from targeted sequencing data. This application is designed to assist researchers in analyzing and interpreting targeted sequencing data with ease and precision."),
                           hr(),
                           HTML('<center><img src="flanks.jpg" width="400px"></center>'),
                           hr(),
                           p("If you want to explore SIQPlotteR and its powerful visualisations right away, simply click on 'Load example SIQ paper data' to get started"),
                           
                           p("Below we describe the details that are required to generated targeted sequencing data"),
                           #img(src="SIQ_title.png",width=200),
                           tags$ol(
                             HTML("<h3><li>Select the genes or genomic regions of interest</li></h3>
                             <p>We generally select a region of DNA surrounding a CRISPR target site. However SIQ can be used to analyze any target site: TALENs, I-SceI, G4 sites, base editors, nickases </p>
                             <h3><li>Design your primers</li></h3>
                             <p>Our work horse at the moment is Illumina sequencing and more specifically 2x150bp PE reads. In most situations you want to design your primer set such that SIQ can merge both 150bp reads.
                             So ideally your PCR fragment is < 290bp to overlow for some overlap. If you also expect insertions and you would like SIQ to call them you want to go for primer sets located between 200-250bp.
                             For Illumina Sequencing we add flaps to our primers with the following sequences:</p>
                             <p>Forward: <code>GATGTGTATAAGAGACAG[your_fwd_primer]</code></p>
                             <p>Reverse: <code>CGTGTGCTCTTCCGATCT[your_rv_primer]</code></p>

                             <p><em>Remember: the primers themselves are also sequenced so ensure you take that into account in your primer design. The flaps are NOT sequenced.</em></p>
                             <p>For ONT and PacBio sequencing we generally use PCR products of about 3kb, but there is no real limit.
        <h3><li>Prepare the DNA library by PCRing the DNA and adding adapters.</li></h3>
        <p>To add adapters and barcodes to your PCR product you need to order P5 and P7 primers with barcodes on them. The following primers are examples of P5 and P7 primers that we use regularly in the lab:
        <table>
          <tr>
            <th>Name</th>
            <th>Sequence (barcode is in lowercase (8bp))</th>
          </tr>
          <tr>
            <td>P5_1</td>
            <td><code>AATGATACGGCGACCACCGAGATCTACACaagcgttgTCGTCGGCAGCGTCAGATGTGTATAAGAGACA*G</code></td>
          </tr>
          <tr>
            <td>P5_2</td>
            <td><code>AATGATACGGCGACCACCGAGATCTACACagtataacTCGTCGGCAGCGTCAGATGTGTATAAGAGACA*G</code></td>
          </tr>
          <tr>
            <td>P7_1</td>
            <td><code>CAAGCAGAAGACGGCATACGAGATattaactgGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T</code></td>
          </tr>
          <tr>
            <td>P7_2</td>
            <td><code>CAAGCAGAAGACGGCATACGAGATattacgctGTGACTGGAGTTCAGACGTGTGCTCTTCCGATC*T</code></td>
          </tr>
        </table>
        </p>
        <p><em>When you order this primers, ensure to also order the (*) as that keeps them more stable.</em></p>
        
        <p>We then perform the following PCRs</p>
        <p>PCR1: 20ul reactions. 19ul PCR mix with the primers with flaps (from step #2) + 1ul DNA template (50-150ng/ul). For the polymerase we use either Phusion (ThermoFisher) or NebNext Ultra II Q5 (NEB)</p>
        <p>PCR1 is purified with Ampure XF beads at a ratio of 1.2x. So we add 24ul Ampure XP beads to the PCR and perform cleanup.</p>
        <p>PCR2: 20ul reactions. 5-10ng of purified first round PCR is used (measured with qubit). 5 cycli with the P5 and P7 primers.
        <p>PCR2 is purified with Ampure XF beads at a ratio of 0.8x to lose the primers and clean up the PCR fragments. Check concentration on the qubit
        <p>We then makes pools of the same PCR products bases on the concentrations.</p>
        <p>A final check is performed on a DNA chip to ensure you have indeed PCR fragments of the expected size (don't forget to include the size of the P5 and P7 primers up till the barcode!)
        <h3><li>Perform sequencing using platforms such as Illumina, PacBio, or Oxford Nanopore Technologies</li></h3>
        <p>This is typically done by your sequencing provider. Please do ensure that you discussed the P5 and P7 barcodes that you have added in the previous step (Illumina only) are compatible with the barcodes used by your
        sequencing provider.</p>
        <h3><li>Analyze your sequencing data using SIQ (Sequence Interrogation and Qualification)</li></h3>
        <p>To analyse your data, please take a look <a href=\"https://github.com/RobinVanSchendel/SIQ\">here</a></p>
        <h3><li>Visualize the mutation profiles with SIQPlotteR</li></h3>
        <p>Begin by uploading your output Excel file from SIQ into 'Select Excel or tab-separated File'</p>
        <p>A good point to start is in the tab 'Sample Info'. This provides information on the number of reads and the number of reads that could be used by SIQ to output events.</p>
        <p>Once you convinced yourself that the data looks solid you can try different type of plots. Remember that there is not a single visualisation that will be appropriate for everyone.
        A typical visualisation that people use is the Tornado visualisation. That plot tries to capture everything in a single plot, but can also be a little bit overwhelming.</p>
        
                                  ")
                             
                           )
                           ),
                  tabPanel("Tornado",
                           h3("Tornado Plot"),
                           p("A newly designed interactive plot to show all different mutation types and weights in one.
														The plot can be customized by altering the settings on the left. NOTE: max 100 plots are shown"),
                           uiOutput("ui_plot"),
                           uiOutput("hover_info")),
                  tabPanel("Alleles",
                           h3("Mutational Outcomes"),
                           uiOutput("ui_alleles"),
                           div(DT::dataTableOutput("allele_data",width = 8), style = "font-family: Courier,courier")
                           ),
                  tabPanel("Diversity",
                           h3("Outcome diversity"),
                           p("For each sample the distinct outcomes are ranked from most to least frequent and numbered.
                             The top outcomes are shown individually; all other outcomes are combined in the 'rest' bar.
                             The table below lists which event each number is."),
                           uiOutput("ui_diversity"),
                           DT::dataTableOutput("diversity_data_table", width = "100%")
                           ),
                  tabPanel("Efficiency",h3("Targeting efficiency"),
                           p("For each sample the fraction of non wild-type reads are shown."),
                           uiOutput("ui_info"),
                           DT::dataTableOutput("mutFreqTable",width = 8)
                           ),
                  tabPanel("Type",
                           h3("Mutation types"),
                           p("for each sample the mutation types are shown in this interactive plot. Both relative and absolute fractions can be shown."),
                           uiOutput("ui_typeplot"),
                           DT::dataTableOutput("plot1_data",width = 8)),
                  tabPanel("Homology",
                           h3("Homology plot - Deletions and Tandem duplications only"),
                           p("the homology that was used for repair. NOTE: only deletions and tandem duplications can be included in this plot."),
                           uiOutput("ui_homplot"),
                           DT::dataTableOutput("plot_hom_data",width = 8)),
                  tabPanel("Size",
                           h3("Size Plot"),
                           p("a representation of the sizes of all events. Deletion size or Insertion size can be specified in a heatmap or violin plot representation."),
                           uiOutput("ui_sizeplot"),
                  ),
                  tabPanel("SNVs",
                           h3("Single-nucleotide variations (SNVs)"),
                           p("The frequency of SNVs at each position is shown. SNVs can be combined in one plot to compare rates at each position.
														NOTE: the SNV fraction is based on the mutation type(s) selected."),
                           uiOutput("ui_snvplot")),
                  #tabPanel("Correlation",uiOutput("ui_corplot")),
                  tabPanel("Target", 
                           h3("Target Alteration plot"),
                           p("For each location relative to the target site the fraction of alteration is shown. Note: Insertions and TDs are not included in the plot."),
                           uiOutput("ui_SizeFreq")),
                  tabPanel("Sample Info",
                           h3("Sample Information plots"),
                           p("This page contains a number of plots to help you assess which samples should be included in the analysis.
														Samples with low number of reads can be excluded using the slider on the left.
														A second plot is shown with the fraction of correct reads from the total of merged reads. 
														This gives an indication of how many merged reads pass various filter (e.g. primers included, minimum quality).
														A third plot shows for all the samples analyzed the number of merged reads from the total reads."
                           ),
                           uiOutput("ui_statplot")),
                  tabPanel("Templated Insertions",
                           h3("Tornado Plot - Templated Insertions"),
                           p("A newly designed interactive plot to show the origin of templated flank insertions.
														The plot can be customized by altering the settings on the left.
                             NOTE: only deletions with templated inserts are shown"),
                           uiOutput("ui_tornadplot_flankinsertions")),
                  tabPanel("Outcomes",
                           h3("Outcomes"),
                           p("The outcomes plot is specifically designed to view all your data simultaneously. Especially when you have many samples
                           this is a powerful method to look at differences between samples. It currently
                             supports: UMAP, PCA, XY scatter, heatmap  and Top X alleles."),
                           uiOutput("ui_outcome"),
                           DT::dataTableOutput("outcome_data",width = 8)
                           ),
                  tabPanel("HeatmapEnds",
                           h3("HeatmapEnds"),
                           p("Plot of the end locations for each event"),
                           verbatimTextOutput(outputId='heatmapend_warning'),
                           uiOutput("ui_heatmapend"),
                           DT::dataTableOutput("heatmap_end_data",width = 8)
                  ),
                  tabPanel("HeatmapTwoEnds",
                           h3("HeatmapTwoEnds"),
                           p("Plot of the start and end location for each event"),
                           uiOutput("ui_heatmapstartend")
                  ),
									tabPanel("1bp insertion",
									         h3("1bp insertion"),
									         p("display the contribution of the 1bp insertions"),
									         uiOutput("ui_1bpinsertion"),
									         DT::dataTableOutput("plot_1bp_data",width = 8)
									),
									tabPanel("Table",
									         downloadButton("downloadAllData", "Download all data", icon = icon("download")),
									         br(), br(),
									         DT::dataTableOutput("datatable",width = "100%"),
									),
                  if(siq_db_available) tabPanel("Database",
                    h3("Load samples from SIQ database"),
                    fluidRow(
                      column(9, uiOutput("siq_db_info")),
                      column(3, actionButton("siq_db_refresh", "Refresh database",
                                             icon = icon("sync"), class = "pull-right"))
                    ),
                    tabsetPanel(id = "siq_db_mode",
                    tabPanel("Experiments",
                    br(),
                    h4("Experiments"),
                    fluidRow(
                      column(4, pickerInput("siq_exp_filter_owner", "Owner:",
                        choices = NULL, multiple = TRUE,
                        options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                       `selected-text-format` = "count > 3",
                                       `none-selected-text` = "All owners"))),
                      column(4, pickerInput("siq_exp_filter_run", "Run:",
                        choices = NULL, multiple = TRUE,
                        options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                       `selected-text-format` = "count > 3",
                                       `none-selected-text` = "All runs")))
                    ),
                    DT::dataTableOutput("siq_exp_table"),
                    hr(),
                    uiOutput("siq_exp_details"),
                    actionButton("siq_exp_load", "Load experiment",
                                 icon = icon("upload"), class = "btn-primary"),
                    verbatimTextOutput("siq_exp_load_status"),
                    DT::dataTableOutput("siq_exp_samples_table")
                    ),
                    tabPanel("Browse samples",
                    br(),
                    fluidRow(
                      column(3,
                        h4("Filters"),
                        pickerInput("siq_filter_target", "Target:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_cell_line", "Cell Line:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_genotype", "Genotype:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_treatment", "Treatment (Cas):",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_drug", "Drug Treatment:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_selection", "Selection:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_species", "Species:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_owner", "Owner:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                        pickerInput("siq_filter_run", "Run:",
                          choices = NULL, multiple = TRUE,
                          options = list(`actions-box` = TRUE, `live-search` = TRUE,
                                         `selected-text-format` = "count > 3")),
                      ),
                      column(9,
                        h4("Matching samples — select rows to load"),
                        p(em("Use filters on the left to narrow down, then select rows and click Load.")),
                        fluidRow(
                          column(6,
                            actionButton("siq_db_select_all",   "Select all",    icon = icon("check-square")),
                            actionButton("siq_db_deselect_all", "Deselect all",  icon = icon("square"))
                          )
                        ),
                        br(),
                        DT::dataTableOutput("siq_db_table"),
                        br(),
                        actionButton("siq_db_load", "Load selected samples",
                                     icon = icon("upload"), class = "btn-primary"),
                        verbatimTextOutput("siq_db_load_status")
                      )
                    )
                    )
                    )
                  ),
                  tabPanel("About",
                           h3("About SIQPlotteR"),
                           p("The SIQPlotteR web app is a dedicated tool for exploring data that has been generated by SIQ. Users can explore their data by generating different kind
                              of plots. Every plot can be adjusted in terms of filtering of type of events, changing sort order, altering colors. There is also the possibility to 
                             explore data from the SIQ paper."),
                           p("You can find more information on SIQ and SIQPlotter, including a detailed ",shiny::tags$b("user guide")," and ",
                             shiny::tags$b("video tutorials "), a(href="https://github.com/RobinVanSchendel/SIQ", "here", target="_blank")),
                           p(paste0("SIQPlotteR Version - ", SIQ_VERSION, " (same as SIQ) created by Robin van Schendel")),
                           a(href="https://github.com/RobinVanSchendel/SIQ/releases","Download SIQ here", target="_blank")),
                  if(BOOKMARKS_ENABLED) tabPanel("Saved plots",
                    h3("Saved plots"),
                    p("Every PDF export stores the settings and the data that produced it. Opening a saved plot ",
                      "reloads the app with those settings and that data, so the figure can be made again or adjusted further. ",
                      "Use 'Save current view' in the sidebar to save without exporting."),
                    uiOutput("saved_plot_user"),
                    checkboxInput("saved_plot_show_all", "Also show saved plots of other users", value = FALSE),
                    actionButton("saved_plot_open",      "Open",      icon = icon("folder-open")),
                    actionButton("saved_plot_rename",    "Rename",    icon = icon("pen")),
                    actionButton("saved_plot_duplicate", "Duplicate", icon = icon("copy")),
                    actionButton("saved_plot_delete",    "Delete",    icon = icon("trash")),
                    actionButton("saved_plot_refresh",   "Refresh",   icon = icon("sync")),
                    br(), br(),
                    DT::dataTableOutput("saved_plots_table")
                  ),
                  ## the tab is not restored by Shiny itself
                  selected = restoreInput("tabs", selected_tab)
      )
    )
  )
)

# Define server logic required to draw a histogram
server <- function(input, output, session) {

  output$sidebar_width_css <- renderUI({
    w <- if (is.null(input$sidebar_width)) 4 else input$sidebar_width
    sidebar_pct <- round(w / 12 * 100, 4)
    main_pct    <- round((12 - w) / 12 * 100, 4)
    tags$style(HTML(paste0(
      ".col-sm-4 { width: ", sidebar_pct, "% !important; }",
      ".col-sm-8 { width: ", main_pct, "% !important; }"
    )))
  })


  ## ── Saved plots: state shared with the bookmark callbacks at the end ──
  ## name and origin of the saved view that is about to be written
  pending_bookmark <- reactiveVal(NULL)
  ## saved values that only fit once the data is loaded (BOOKMARK_MANUAL_RESTORE). A value
  ## stays here until its input shows it, or until it is clear that it will not fit
  pending_restore <- reactiveVal(list())
  ## the colours of a saved view; kept until the user picks another palette
  restored_colours <- reactiveVal(list())
  ## an uploaded file that came with a saved view: list(name, datapath)
  restored_upload <- reactiveVal(NULL)
  ## bumped after every write, so the Saved plots table reads the folder again
  bookmark_refresh <- reactiveVal(0L)

  ## the LDAP user, or "unknown" when the app runs outside the LUMC proxy
  user_name <- function(){
    user = isolate(input$USERNAME)
    if(is.null(user) || !nzchar(user)){
      request = session$request
      user = c(request$HTTP_X_REMOTE_USER, request$HTTP_REMOTE_USER)[1]
    }
    if(is.null(user) || is.na(user) || !nzchar(user)) return("unknown")
    user
  }

  ## the selection for an input whose choices come from the data: the saved value as far
  ## as it is one of the choices, otherwise the normal default. The saved value is kept
  ## either way: the choices may still be those of an earlier step (e.g. the targets
  ## before the saved targets are selected)
  restore_selection <- function(id, choices, default){
    value = isolate(pending_restore())[[id]]
    restore_choice(value, choices, default, id %in% BOOKMARK_ORDERED)
  }

  ## TRUE while a saved plot is being restored: the defaults for MUSIC data are then not applied
  restoring <- reactiveVal(FALSE)

  ## a saved value counts as restored once its input shows it, checked only once the data is
  ## there (before that an input can show the saved value by chance) and after the observers
  ## that fill the inputs (low priority)
  observe({
    pending = pending_restore()
    if(length(pending) == 0){
      if(isolate(restoring())) restoring(FALSE)
      return()
    }
    req(loaded_data())
    done = names(pending)[vapply(names(pending), function(id){
      restore_done(pending[[id]], input[[id]], id %in% BOOKMARK_ORDERED)
    }, logical(1))]
    if(length(done) > 0) pending_restore(pending[setdiff(names(pending), done)])
  }, priority = -10)

  ## whatever could not be restored a minute after the data is there is let go, so it does
  ## not keep overriding later changes
  restore_deadline <- reactiveVal(NULL)
  observeEvent(loaded_data(), {
    if(length(pending_restore()) > 0 && is.null(restore_deadline())) restore_deadline(Sys.time() + 60)
  })
  observe({
    deadline = restore_deadline()
    req(deadline)
    remaining = as.numeric(difftime(deadline, Sys.time(), units = "secs"))
    if(remaining > 0){
      invalidateLater(ceiling(remaining * 1000) + 100)
      return()
    }
    left = isolate(pending_restore())
    if(length(left) > 0) message("[saved plots] not restored: ", paste(names(left), collapse = ", "))
    pending_restore(list())
    restore_deadline(NULL)
    restoring(FALSE)
  })

  ## new data chosen by the user: the saved values no longer apply
  forget_restore <- function(){
    pending_restore(list())
    restoring(FALSE)
  }

  ## a PDF export that also saves the settings and data that made it (when saving is on)
  pdf_download_handler <- function(filename, content){
    downloadHandler(filename = filename, content = function(file){
      content(file)
      if(!BOOKMARKS_ENABLED || !file.exists(file) || file.size(file) == 0) return(invisible())
      ## a download runs in a reactive context, so the view can be saved from here
      tryCatch({
        pending_bookmark(list(name = default_bookmark_name(isolate(input$tabs)),
                              source = "pdf_export", file = filename()))
        session$doBookmark()
      }, error = function(e){
        message("[saved plots] could not save the settings of ", filename(), ": ", conditionMessage(e))
      })
    })
  }

  ## the data a saved view was made from, as text for the Saved plots table
  data_description <- function(){
    switch(as.character(isolate(input$data_input)),
      "1" = "Example data",
      "2" = { f = isolate(upload_file()); if(is.null(f)) "Upload" else paste("Upload:", f$name) },
      "6" = { s = isolate(siq_db_loaded_samples())
              if(is.null(s)) "SIQ database"
              else if("experiment" %in% colnames(s) && length(unique(s$experiment)) == 1)
                paste0("Experiment ", s$experiment[1], " (", nrow(s), " samples)")
              else paste0("SIQ database (", nrow(s), " samples)") },
      "")
  }

  if(BOOKMARKS_ENABLED){

    ## called just before Shiny writes input.rds and values.rds into <state path>/<id>
    onBookmark(function(state){
      state$exclude = bookmark_exclude_names(names(isolate(reactiveValuesToList(input))))
      ## the data: the database samples, or the uploaded file (stored once)
      data_input = as.character(isolate(input$data_input))
      if(identical(data_input, "6")) state$values$db_samples = isolate(siq_db_loaded_samples())
      if(identical(data_input, "2")){
        f = isolate(upload_file())
        if(!is.null(f)){
          stored = store_upload(f$datapath, f$name)
          if(is.null(stored)) message("[saved plots] the uploaded file could not be stored")
          else state$values$upload = list(name = f$name, stored = stored)
        }
      }
      wanted = isolate(pending_bookmark())
      if(is.null(wanted)) wanted = list(name = default_bookmark_name(isolate(input$tabs)), source = "manual")
      now = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
      write_bookmark_meta(basename(state$dir), list(
        id       = basename(state$dir),
        name     = wanted$name,
        user     = user_name(),
        tab      = isolate(input$tabs),
        data     = data_description(),
        file     = if(is.null(wanted$file)) "" else wanted$file,
        source   = wanted$source,
        renamed  = FALSE,
        created  = now,
        modified = now
      ))
      message("[saved plots] saved '", wanted$name, "' as ", basename(state$dir))
    })

    ## defining this replaces Shiny's "here is your bookmark URL" dialog
    onBookmarked(function(url){
      pending_bookmark(NULL)
      prune_bookmarks(user_name())
      bookmark_refresh(isolate(bookmark_refresh()) + 1L)
      showNotification("Settings saved, see the 'Saved plots' tab.", type = "message")
    })

    ## runs before any output is drawn
    onRestore(function(state){
      ids = intersect(names(state$input), BOOKMARK_MANUAL_RESTORE)
      pending = state$input[ids]
      ## the read count slider has its numbers written out in full (also for older saves)
      if(!is.null(pending$minEvents)){
        n = suppressWarnings(as.numeric(pending$minEvents))
        pending$minEvents = if(is.na(n)) NULL else format(n, scientific = FALSE, trim = TRUE)
      }
      pending_restore(pending)
      restored_colours(state$input[grepl("Picker$", names(state$input))])
      restoring(TRUE)
      upload = state$values$upload
      if(!is.null(upload)){
        path = upload_path(upload$stored)
        if(is.null(path)){
          showNotification("The uploaded file of this saved plot is no longer there.", type = "error", duration = NULL)
        } else {
          restored_upload(list(name = upload$name, datapath = path))
        }
      }
      message("[saved plots] restoring ", basename(state$dir), " (", length(ids), " value(s) applied by the server)")
    })

    ## runs once the restored page is in the browser
    onRestored(function(state){
      samples = state$values$db_samples
      if(!is.null(samples) && nrow(samples) > 0){
        siq_db_set_loaded(siq_db_load_files(samples), samples, restoring = TRUE)
      }
      meta = read_bookmark_meta(basename(state$dir))
      showNotification(paste0("Opened: ", if(is.null(meta)) "saved plot" else meta_value(meta, "name", "saved plot")),
                       type = "message")
    })

    ## a palette chosen by the user replaces the colours of the saved plot
    observeEvent(input$colorPalette, {
      restored_colours(list())
    }, ignoreInit = TRUE)

    output$saved_plot_user <- renderUI({
      input$USERNAME
      user = user_name()
      if(user == "unknown"){
        p(icon("exclamation-triangle"), " Your user name is not known here, so your plots are saved as 'unknown'.",
          style = "color: #b94a48;")
      } else {
        p("Saved plots of ", strong(user), ".")
      }
    })

    ## "Save current view" in the sidebar
    observeEvent(input$saved_plot_save, {
      showModal(modalDialog(
        title = "Save current view",
        textInput("saved_plot_save_name", "Name:", value = default_bookmark_name(isolate(input$tabs))),
        footer = tagList(modalButton("Cancel"), actionButton("saved_plot_save_confirm", "Save")),
        easyClose = TRUE
      ))
    })

    observeEvent(input$saved_plot_save_confirm, {
      name = input$saved_plot_save_name
      removeModal()
      if(is.null(name) || !nzchar(trimws(name))) name = default_bookmark_name(isolate(input$tabs))
      pending_bookmark(list(name = trimws(name), source = "manual"))
      session$doBookmark()
    })

    ## the table of saved views
    saved_plots <- reactive({
      bookmark_refresh()
      input$USERNAME
      df = list_bookmarks()
      if(is.null(df) || nrow(df) == 0) return(NULL)
      if(!isTRUE(input$saved_plot_show_all)) df = df[df$user == user_name(), , drop = FALSE]
      if(nrow(df) == 0) return(NULL)
      df
    })

    output$saved_plots_table <- DT::renderDataTable({
      df = saved_plots()
      validate(need(!is.null(df), "No saved plots yet. Export a PDF, or use 'Save current view'."))
      DT::datatable(
        data.frame(
          Name        = df$name,
          `Plot type` = df$tab,
          Data        = df$data,
          PDF         = df$file,
          Saved       = df$created,
          Owner       = df$user,
          Origin      = ifelse(df$source == "pdf_export", "PDF export", "saved by hand"),
          check.names = FALSE,
          stringsAsFactors = FALSE
        ),
        selection = "single",
        rownames  = FALSE,
        options   = list(pageLength = 25, order = list(list(4, "desc")), scrollX = TRUE)
      )
    })

    selected_saved_plot <- reactive({
      df  = saved_plots()
      row = input$saved_plots_table_rows_selected
      if(is.null(df) || length(row) != 1) return(NULL)
      df[row, , drop = FALSE]
    })

    ## the selected row, or NULL plus a warning when there is nothing to act on
    require_saved_plot <- function(owned_only = FALSE){
      sel = selected_saved_plot()
      if(is.null(sel)){
        showNotification("Select a saved plot first.", type = "warning")
        return(NULL)
      }
      if(owned_only && !identical(sel$user, user_name())){
        showNotification("This plot belongs to another user, make a duplicate instead.", type = "warning")
        return(NULL)
      }
      sel
    }

    observeEvent(input$saved_plot_refresh, {
      bookmark_refresh(isolate(bookmark_refresh()) + 1L)
    })

    observeEvent(input$saved_plot_open, {
      sel = require_saved_plot()
      if(is.null(sel)) return()
      ## restoring happens while the page is built, so the app is opened again with the id
      session$sendCustomMessage("siq_open_saved_plot", sel$id)
    })

    observeEvent(input$saved_plot_rename, {
      sel = require_saved_plot(owned_only = TRUE)
      if(is.null(sel)) return()
      showModal(modalDialog(
        title = "Rename saved plot",
        textInput("saved_plot_new_name", "Name:", value = sel$name),
        footer = tagList(modalButton("Cancel"), actionButton("saved_plot_rename_confirm", "Rename")),
        easyClose = TRUE
      ))
    })

    observeEvent(input$saved_plot_rename_confirm, {
      sel  = selected_saved_plot()
      name = input$saved_plot_new_name
      removeModal()
      if(is.null(sel) || is.null(name) || !nzchar(trimws(name))) return()
      if(!identical(sel$user, user_name())) return()
      rename_bookmark(sel$id, trimws(name))
      bookmark_refresh(isolate(bookmark_refresh()) + 1L)
    })

    observeEvent(input$saved_plot_duplicate, {
      sel = require_saved_plot()
      if(is.null(sel)) return()
      duplicate_bookmark(sel$id, paste0(sel$name, " (copy)"), user_name())
      bookmark_refresh(isolate(bookmark_refresh()) + 1L)
    })

    observeEvent(input$saved_plot_delete, {
      sel = require_saved_plot(owned_only = TRUE)
      if(is.null(sel)) return()
      showModal(modalDialog(
        title = "Delete saved plot",
        paste0("Delete '", sel$name, "'? This cannot be undone."),
        footer = tagList(modalButton("Cancel"),
                         actionButton("saved_plot_delete_confirm", "Delete", class = "btn-danger")),
        easyClose = TRUE
      ))
    })

    observeEvent(input$saved_plot_delete_confirm, {
      sel = selected_saved_plot()
      removeModal()
      if(is.null(sel) || !identical(sel$user, user_name())) return()
      delete_bookmark(sel$id)
      bookmark_refresh(isolate(bookmark_refresh()) + 1L)
    })
  }
  
  ## event types: label and Classical colour. A new type in the data that is not listed here is
  ## still shown, with its own name as label and a colour from typeFallbackColors
  typesTable = tibble::tribble(
    ~Type,                        ~Text,                                  ~Color,
    "WT",                         "wild-type",                            "green",
    "DELETION",                   "deletion",                             "#1E90FF",
    "INSERTION",                  "insertion",                            "#B3B3B3",
    "INSERTION_1bp",              "1bp insertion",                        "#9400D3",
    "DELINS",                     "deletion with insert",                 "#4D4D4D",
    "DELINS_1,2",                 "deletion with insert (ins 1-2bp)",     "#2D2D2D",
    "DELINS_3,4",                 "deletion with insert (ins 3-4bp)",     "#0D0D0D",
    "DELINS_DUAL",                "delins (likely two events)",           "grey50",
    "DELINS_SNV",                 "deletion plus snv",                    "grey30",
    "TINS",                       "deletion with templated insert",       "#FF0000",
    "TINS_FW",                    "deletion with templated insert (FW)",  "#FF0000",
    "TINS_RC",                    "deletion with templated insert (RC)",  "#AA0000",
    "TANDEMDUPLICATION",          "tandem duplication (td)",              "#FF7F00",
    "TANDEMDUPLICATION_COMPOUND", "tandem duplication plus (td+)",        "#F4A460",
    "SNV",                        "snv",                                  "#8B4500",
    "HDR",                        "homology-directed repair",             "#FF6A6A",
    "HDR1MM",                     "homology-directed repair mismatch",    "#F08D8D",
    "0bp_homology",               "deletion/td 0bp microhomology",        "#DAE8F5",
    "1bp_homology",               "deletion/td 1bp microhomology",        "#B9D5E9",
    "2bp_homology",               "deletion/td 2bp microhomology",        "#88BDDC",
    "3bp_homology",               "deletion/td 3bp microhomology",        "#539CCB",
    "4bp_homology",               "deletion/td 4bp microhomology",        "#2A7ABA",
    "5-15bp_homology",            "deletion/td 5-15bp microhomology",     "#0E559F",
    "15bp_homology",              "deletion/td >15bp microhomology",      "#0e2b9f",
    "DELETION_FILLIN_NO",         "deletion no fill-in",                  "#B03060",
    "DELETION_FILLIN_LEFT",       "deletion fill-in left",                "#9CCA86",
    "DELETION_FILLIN_RIGHT",      "deletion fill-in right",               "#1E9099",
    "DELETION_FILLIN_LEFT_RIGHT", "deletion fill-in left right",          "#4784C5"
  )
  ## the colours another palette uses instead of the Classical ones
  typePalettes = list(
    Beach = c("DELINS" = "#00868B", "INSERTION" = "#FFF68F", "INSERTION_1bp" = "#D6B200",
              "WT" = "#E5E5E5", "DELINS_SNV" = "#047070")
  )
  typeFallbackColors = c("#E7298A", "#66A61E", "#E6AB02", "#7570B3", "#A6761D", "#1B9E77", "#D95F02", "#666666")

  ## Type, Text and Color of every event type for a palette ("Classical" or a name in
  ## typePalettes), plus the types in extraTypes that are not in typesTable
  hardcodedTypesDFnonreactive <- function(palette = "Classical", extraTypes = NULL){
    df = as.data.frame(typesTable, stringsAsFactors = FALSE)
    if(!is.null(palette) && palette %in% names(typePalettes)){
      colors = typePalettes[[palette]]
      df$Color[match(names(colors), df$Type)] = colors
    }
    extra = setdiff(extraTypes, c(df$Type, NA, ""))
    if(length(extra) > 0){
      df = rbind(df, data.frame(Type = extra, Text = extra, stringsAsFactors = FALSE,
                                Color = rep_len(typeFallbackColors, length(extra))))
    }
    df = df[order(df$Type), ]
    rownames(df) = NULL
    df
  }

  ## event types in the loaded data that typesTable does not know; only changes (and so only
  ## redraws the colour pickers) when that set changes
  extraTypes <- reactiveVal(character(0))
  observe({
    types = tryCatch(unique(as.character(in_data()$Type)), error = function(e) character(0))
    extraTypes(sort(setdiff(types, c(typesTable$Type, NA, ""))))
  })

  hardcodedTypesDF <- reactive({
    hardcodedTypesDF = hardcodedTypesDFnonreactive(input$colorPalette, extraTypes())
    #set colours from input
    for(colour in hardcodedTypesDF$Type){
      if(!is.null(input[[paste0(colour,"Picker")]])){
        #print(paste("print",colour,input[[paste0(colour,"Picker")]]))
        hardcodedTypesDF$Color[hardcodedTypesDF$Type==colour] <- input[[paste0(colour,"Picker")]]
      }
    }
    # strip "/td" from homology labels when no tandem duplications are in the displayed data
    hasTD = tryCatch({
      el = filter_in_data()
      !is.null(el) && any(el$Type == "TANDEMDUPLICATION", na.rm = TRUE)
    }, error = function(e) TRUE)
    if(!hasTD) {
      homTypes = c("0bp_homology","1bp_homology","2bp_homology","3bp_homology",
                   "4bp_homology","5-15bp_homology","15bp_homology")
      idx = hardcodedTypesDF$Type %in% homTypes
      hardcodedTypesDF$Text[idx] = gsub("/td", "", hardcodedTypesDF$Text[idx])
    }
    hardcodedTypesDF
  })
  output$datatable <- DT::renderDataTable({
    req(filter_in_data())
    el = filter_in_data()
    
    el = el |>
      select_at(input$tableColumn)
    
    ##remove the Reference?
    if(!input$tableReference){
      el = el |> filter(Type != "Reference")
    }
    
    ##display the data as absolute or as fraction
    if(input$tableFraction == "Relative"){
      el = el |> group_by(Subject, Alias) |>
        mutate(fraction = fraction/sum(fraction))
    }
    
    ##added a safety for the colnames to be present
    if(input$alleleDecimalsTable != -1 & "fraction" %in% colnames(el)){
      el = el |> mutate(fraction = round(fraction,input$alleleDecimalsTable))
    }
    
    ##change the order a bit
    ordered = c("Subject","Alias","fraction","countEvents","delSize", "insSize", "Type")
    ordered = intersect(ordered, input$tableColumn)
    
    el = el %>% relocate(all_of(ordered))
    
    dt = DT::datatable(el,rownames = FALSE,extensions = 'Buttons', 
                       filter = "top",
                       class = "display nowrap",
                       options = list(
                         pageLength = 10,
                         lengthMenu = list( c(10,25,50,100, 1000, 5000, -1) # declare values
                                            , c(10,25,50,100, 1000, 5000, "All")), # declare titles
                         scrollX = TRUE,  
                         scrollY = TRUE,
                         autoWidth = TRUE,
                         dom = 'lftpB',
                         buttons = 
                           list("copy", "excel","csv")
                       ))
    dt
  })

  output$downloadAllData <- downloadHandler(
    filename = function() paste0("SIQPlotteR_data_", export_timestamp(), ".csv"),
    content  = function(file) {
      req(filter_in_data())
      el = filter_in_data()
      if(!input$tableReference) el = el %>% filter(Type != "Reference")
      if(input$tableFraction == "Relative")
        el = el %>% group_by(Subject, Alias) %>% mutate(fraction = fraction / sum(fraction))
      write.csv(el, file, row.names = FALSE)
    }
  )

  d_xminmaxRange <- reactive({
    input$xminmaxRange
  }) %>% debounce(1000)
  
  d_minEvents <- reactive({
    ## a number, also when the slider sends its choice as text
    as.numeric(input$minEvents)
  }) %>% debounce(500)
  
  # ── SIQ database tab ────────────────────────────────────────────────────────

  siq_db_loaded_data <- reactiveVal(NULL)
  ## which samples were loaded (their output files and experiment names), for saved plots
  siq_db_loaded_samples <- reactiveVal(NULL)

  ## reads everything the Database tab shows from the database file at 'path'
  siq_db_read <- function(path){
    res <- siq_db_query(path, list(
      meta = "
        SELECT s.id AS sample_pk, s.sample_id, f.run_name AS run,
               r.output_path, r.finished_at, r.siq_jar,
               t.name          AS target,
               l.name          AS cell_line,
               l.genotype,
               l.species,
               s.treatment     AS cas,
               s.drug_treatment,
               s.selection_method AS selection,
               s.owner
        FROM siq_runs r
        JOIN samples         s  ON s.id           = r.sample_row_id
        LEFT JOIN files      f  ON f.id           = s.file_id
        LEFT JOIN subtargets st ON s.subtarget_id = st.id
        LEFT JOIN targets    t  ON t.id = COALESCE(st.target_id, s.target_id)
        LEFT JOIN lines      l  ON s.line_id      = l.id
        WHERE r.status = 'ran_ok'
        ORDER BY r.finished_at DESC",
      experiments = "
        SELECT e.id, e.name, e.description, e.owner, e.pubmed_id, e.reference_url,
               e.created_at, e.updated_at, e.final_at, e.final_by, e.reopened_at, e.reopened_by,
               COUNT(es.sample_id) AS n_samples
        FROM experiments e
        LEFT JOIN experiment_samples es ON es.experiment_id = e.id
        GROUP BY e.id
        ORDER BY e.updated_at DESC",
      ## experiment_samples.sample_id and siq_runs.sample_row_id are samples.id; the text
      ## samples.sample_id is only a name and not unique, so never join on it
      exp_samples = "
        SELECT es.experiment_id, es.sample_id AS sample_pk, s.sample_id, es.sample_name,
               es.label, es.replicate,
               t.name AS target, l.name AS cell_line, l.genotype,
               s.treatment AS cas, s.drug_treatment, f.run_name AS run,
               r.output_path, r.finished_at
        FROM experiment_samples es
        JOIN samples s       ON s.id = es.sample_id
        LEFT JOIN files f    ON f.id = s.file_id
        LEFT JOIN targets t  ON t.id = s.target_id
        LEFT JOIN lines l    ON l.id = s.line_id
        LEFT JOIN siq_runs r ON r.sample_row_id = s.id AND r.status = 'ran_ok'
        ORDER BY es.experiment_id, es.label, es.replicate, es.sample_name"
    ))
    ## samples without a target, line, ... would otherwise drop out of the filter pickers
    filter_cols <- c("run", "target", "cell_line", "genotype", "species", "cas", "drug_treatment", "selection", "owner")
    res$meta[filter_cols] <- lapply(res$meta[filter_cols],
                                    function(x) ifelse(is.na(x) | x == "", "(none)", x))
    res$path    <- path
    res$mode    <- attr(res, "siq_mode")
    res$read_at <- Sys.time()
    res
  }

  ## reads the SIQ output files of 'meta' (needs output_path; label/replicate/experiment optional)
  ## and returns them as one data frame, or NULL when nothing could be read
  siq_db_load_files <- function(meta){
    no_run <- is.na(meta$output_path) | meta$output_path == ""
    if(any(no_run)){
      showNotification(paste(sum(no_run), "sample(s) have no SIQ output and are skipped."), type = "warning")
    }
    meta <- meta[!no_run, , drop = FALSE]
    dup <- duplicated(meta$output_path)
    if(any(dup)){
      showNotification(paste(sum(dup), "sample(s) point to an output file that is already loaded and are skipped."),
                       type = "warning")
    }
    meta <- meta[!dup, , drop = FALSE]
    if(nrow(meta) == 0) return(NULL)
    dfs <- list()
    withProgress(message = paste("Loading", nrow(meta), "samples..."), value = 0, {
      for(i in seq_len(nrow(meta))){
        path <- siq_local_path(meta$output_path[i])
        incProgress(1 / nrow(meta))
        if(!file.exists(path)){
          showNotification(paste("File not found:", path), type = "warning")
          next
        }
        el <- tryCatch(fread(path, header = TRUE, stringsAsFactors = FALSE, data.table = FALSE, fill = TRUE, integer64 = "double"),
                       error = function(e){
                         showNotification(paste("Cannot read", path, ":", conditionMessage(e)), type = "warning")
                         NULL
                       })
        if(is.null(el)) next
        if("experiment" %in% colnames(meta)) el$Experiment <- meta$experiment[i]
        ## experiments name their samples: the label becomes the Alias (so samples with the same
        ## label are pooled), otherwise the experiment's sample name; the replicate is kept as a
        ## column to group on
        if(all(c("label", "replicate", "sample_name") %in% colnames(meta))){
          lab  <- meta$label[i]
          name <- meta$sample_name[i]
          rep  <- meta$replicate[i]
          el$SIQ_Alias <- as.character(el$Alias)
          el$Replicate <- if(!is.na(rep)) as.character(rep) else NA_character_
          if(!is.na(lab) && lab != "") el$Alias <- lab
          else if(!is.na(name) && name != "") el$Alias <- name
        }
        dfs[[length(dfs) + 1]] <- el
      }
    })
    if(length(dfs) == 0) return(NULL)
    tryCatch(siq_bind_rows(dfs), error = function(e){
      showNotification(paste("Combining the sample files failed:", conditionMessage(e)), type = "error", duration = NULL)
      NULL
    })
  }

  ## "90 samples loaded as 18 Aliases ...": samples (SIQ_Alias) with the same label share an Alias
  siq_db_loaded_text <- function(d){
    nAliases = length(unique(d$Alias))
    nSamples = if("SIQ_Alias" %in% colnames(d)) length(unique(d$SIQ_Alias)) else nAliases
    if(nSamples == nAliases) paste(nSamples, "sample(s) loaded")
    else paste(nSamples, "samples loaded as", nAliases, "Aliases (samples with the same label are pooled)")
  }

  ## samples: the rows the data was loaded from; restoring: TRUE when a saved plot loads them
  siq_db_set_loaded <- function(d, samples = NULL, restoring = FALSE){
    if(is.null(d)){
      showNotification("No data loaded.", type = "error")
      return()
    }
    if(!restoring) forget_restore()
    keep <- intersect(c("sample_pk", "sample_id", "output_path", "experiment", "label", "replicate", "sample_name"),
                      colnames(samples))
    siq_db_loaded_samples(if(is.null(samples)) NULL else as.data.frame(samples)[, keep, drop = FALSE])
    siq_db_loaded_data(d)
    updateRadioButtons(session, "data_input", selected = 6)
    showNotification(paste0(siq_db_loaded_text(d), ". Switch to any plot tab to explore."), type = "message")
  }

  if(siq_db_available){

    siq_db_state <- reactiveVal(siq_db_read(siq_db_path))

    observeEvent(input$siq_db_refresh, {
      path <- siq_db_resolve_path()
      if(is.null(path)){
        showNotification("SIQ database could not be found, keeping the current data.", type = "error")
        return()
      }
      state <- tryCatch(siq_db_read(path), error = function(e){
        showNotification(paste("Reading the SIQ database failed:", conditionMessage(e)), type = "error")
        NULL
      })
      if(!is.null(state)){
        siq_db_state(state)
        showNotification("SIQ database refreshed.", type = "message")
      }
    })

    output$siq_db_info <- renderUI({
      st <- siq_db_state()
      ##in WAL mode recent changes are in the -wal file, not yet in the .db file itself
      modified <- max(file.mtime(c(st$path, paste0(st$path, "-wal"))), na.rm = TRUE)
      tagList(
        p(icon("database"), " ", code(st$path),
          " (modified ", format(modified, "%Y-%m-%d %H:%M"), ") — ",
          nrow(st$meta), " samples with SIQ output, ",
          nrow(st$experiments), " experiments. Read at ", format(st$read_at, "%H:%M:%S"),
          if(identical(st$mode, "copy")) " from a temporary copy", "."),
        if(identical(st$mode, "copy without WAL"))
          p(icon("exclamation-triangle"), strong(" The -wal file of the database cannot be read: "),
            "the latest changes are missing (the data is only as recent as the last checkpoint). ",
            "Check the file permissions of ", code(paste0(st$path, "-wal")), ".", style = "color: #b94a48;")
      )
    })

    # ── experiments ──

    ## nothing selected in the Owner or Run picker means every experiment; a refresh keeps
    ## the selections that still exist
    observe({
      st <- siq_db_state()
      owners <- sort(unique(st$experiments$owner[!is.na(st$experiments$owner) & st$experiments$owner != ""]))
      runs   <- sort(unique(st$exp_samples$run[!is.na(st$exp_samples$run) & st$exp_samples$run != ""]))
      updatePickerInput(session, "siq_exp_filter_owner", choices = owners,
                        selected = intersect(isolate(input$siq_exp_filter_owner), owners))
      updatePickerInput(session, "siq_exp_filter_run", choices = runs,
                        selected = intersect(isolate(input$siq_exp_filter_run), runs))
    })

    siq_exp_filtered <- reactive({
      st <- siq_db_state()
      filter_experiments(st$experiments, st$exp_samples,
                         input$siq_exp_filter_owner, input$siq_exp_filter_run)
    })

    output$siq_exp_table <- DT::renderDataTable({
      st <- siq_db_state()
      filtered <- siq_exp_filtered()
      ex <- filtered %>%
        mutate(status = ifelse(is.na(final_at), "open", "final"),
               runs = experiment_runs(filtered, st$exp_samples)) %>%
        select(name, owner, samples = n_samples, runs, status, updated = updated_at)
      DT::datatable(ex,
        rownames  = FALSE,
        selection = list(mode = "single", selected = if(nrow(ex) > 0) 1 else NULL),
        options   = list(pageLength = 25, dom = "ftip", scrollX = TRUE))
    })

    ## the row numbers of the table refer to the filtered experiments
    siq_exp_selected <- reactive({
      row <- input$siq_exp_table_rows_selected
      req(length(row) == 1)
      siq_exp_filtered()[row, ]
    })

    siq_exp_samples <- reactive({
      ex <- siq_exp_selected()
      samples <- siq_db_state()$exp_samples %>% filter(experiment_id == ex$id)
      samples$experiment <- rep(ex$name, nrow(samples))
      samples$note <- ifelse(is.na(samples$output_path), "no SIQ output",
                      ifelse(duplicated(samples$output_path) & !is.na(samples$output_path),
                             "same output file as another sample", ""))
      shared <- siq_shared_labels(samples)
      n_shared <- shared$samples[match(samples$label, shared$label)]
      samples$note <- ifelse(is.na(n_shared), samples$note,
                             paste0(ifelse(samples$note == "", "", paste0(samples$note, "; ")),
                                    "label shared by ", n_shared, " samples"))
      samples
    })

    ## labels used by more than one sample: those samples are pooled into one Alias on loading
    siq_shared_labels <- function(samples){
      samples %>% filter(!is.na(label), label != "") %>%
        count(label, name = "samples") %>% filter(samples > 1) %>% arrange(desc(samples))
    }

    siq_shared_labels_text <- function(shared, n_labels){
      examples <- paste0("'", head(shared$label, 3), "' (", head(shared$samples, 3), " samples)", collapse = ", ")
      paste0(nrow(shared), " of the ", n_labels, " labels are used by more than one sample (",
             sum(shared$samples), " samples), e.g. ", examples, ". Samples with the same label are pooled ",
             "into one Alias: the replicate does not keep them apart. To keep samples separate, give each ",
             "its own label.")
    }

    output$siq_exp_details <- renderUI({
      ex <- siq_exp_selected()
      links <- list()
      if(!is.na(ex$pubmed_id) && ex$pubmed_id != ""){
        links[[length(links) + 1]] <- a(paste("PubMed", ex$pubmed_id), target = "_blank",
          href = paste0("https://pubmed.ncbi.nlm.nih.gov/", ex$pubmed_id, "/"))
      }
      if(!is.na(ex$reference_url) && ex$reference_url != ""){
        links[[length(links) + 1]] <- a(ex$reference_url, href = ex$reference_url, target = "_blank")
      }
      status <- if(is.na(ex$final_at)) "open" else paste0("final (", ex$final_at, " by ", ex$final_by, ")")
      if(!is.na(ex$reopened_at)) status <- paste0(status, ", reopened ", ex$reopened_at, " by ", ex$reopened_by)
      samples <- siq_exp_samples()
      shared <- siq_shared_labels(samples)
      tagList(
        h4(ex$name),
        if(!is.na(ex$description) && ex$description != "") p(ex$description),
        p(strong("Owner: "), ex$owner, br(), strong("Status: "), status,
          if(length(links) > 0) tagList(br(), strong("Reference: "), links)),
        p(em("All samples are loaded, or only the selected rows if you select any. ",
             "Samples get their label as Alias, or their sample name when there is no label (SIQ's own name is kept in SIQ_Alias); ",
             "the replicate is in the Replicate column, which you can select as Grouping/Replicate column.")),
        if(nrow(shared) > 0)
          p(icon("exclamation-triangle"), strong(" Shared labels: "),
            siq_shared_labels_text(shared, length(unique(samples$label[!is.na(samples$label) & samples$label != ""]))),
            style = "color: #b94a48;")
      )
    })

    output$siq_exp_samples_table <- DT::renderDataTable({
      s <- siq_exp_samples() %>%
        select(sample_name, label, replicate, run, target, cell_line, genotype, cas, drug_treatment, note)
      DT::datatable(s,
        rownames  = FALSE,
        selection = "multiple",
        options   = list(pageLength = 100, dom = "ftip", scrollX = TRUE))
    })

    observeEvent(input$siq_exp_load, {
      samples <- siq_exp_samples()
      rows <- input$siq_exp_samples_table_rows_selected
      if(length(rows) > 0) samples <- samples[rows, ]
      if(nrow(samples) == 0){
        showNotification("This experiment has no samples.", type = "warning")
        return()
      }
      shared <- siq_shared_labels(samples)
      if(nrow(shared) > 0){
        showNotification(siq_shared_labels_text(shared, length(unique(samples$label[!is.na(samples$label) & samples$label != ""]))),
                         type = "warning", duration = 15)
      }
      siq_db_set_loaded(siq_db_load_files(samples), samples)
    })

    output$siq_exp_load_status <- renderText({
      d <- siq_db_loaded_data()
      if(is.null(d)) return("No data loaded yet.")
      paste0(siq_db_loaded_text(d), ", ", nrow(d), " events total.")
    })

    # ── browse samples ──

    populate_picker <- function(id, values){
      updatePickerInput(session, id,
        choices  = sort(unique(values)),
        selected = unique(values))
    }

    observe({
      meta <- siq_db_state()$meta
      populate_picker("siq_filter_target",     meta$target)
      populate_picker("siq_filter_cell_line",  meta$cell_line)
      populate_picker("siq_filter_genotype",   meta$genotype)
      populate_picker("siq_filter_species",    meta$species)
      populate_picker("siq_filter_treatment",  meta$cas)
      populate_picker("siq_filter_drug",       meta$drug_treatment)
      populate_picker("siq_filter_selection",  meta$selection)
      populate_picker("siq_filter_owner",      meta$owner)
      populate_picker("siq_filter_run",        meta$run)
    })

    siq_db_filtered <- reactive({
      meta <- siq_db_state()$meta
      if(length(input$siq_filter_target)    > 0) meta <- meta %>% filter(target         %in% input$siq_filter_target)
      if(length(input$siq_filter_cell_line) > 0) meta <- meta %>% filter(cell_line      %in% input$siq_filter_cell_line)
      if(length(input$siq_filter_genotype)  > 0) meta <- meta %>% filter(genotype       %in% input$siq_filter_genotype)
      if(length(input$siq_filter_species)   > 0) meta <- meta %>% filter(species        %in% input$siq_filter_species)
      if(length(input$siq_filter_treatment) > 0) meta <- meta %>% filter(cas            %in% input$siq_filter_treatment)
      if(length(input$siq_filter_drug)      > 0) meta <- meta %>% filter(drug_treatment %in% input$siq_filter_drug)
      if(length(input$siq_filter_selection) > 0) meta <- meta %>% filter(selection      %in% input$siq_filter_selection)
      if(length(input$siq_filter_owner)     > 0) meta <- meta %>% filter(owner          %in% input$siq_filter_owner)
      if(length(input$siq_filter_run)       > 0) meta <- meta %>% filter(run            %in% input$siq_filter_run)
      meta
    })

    output$siq_db_table <- DT::renderDataTable({
      meta <- siq_db_filtered() %>%
        select(sample_id, run, target, cell_line, genotype, species, cas, drug_treatment, selection, owner, finished_at, siq_jar)
      DT::datatable(meta,
        rownames  = FALSE,
        selection = "multiple",
        filter    = "top",
        options   = list(
          pageLength = 100,
          lengthMenu = c(25, 50, 100, 250, 500, 1000),
          scrollX = TRUE,
          dom = "lftip"))
    })

    observeEvent(input$siq_db_select_all, {
      meta <- siq_db_filtered()
      DT::dataTableProxy("siq_db_table") %>% DT::selectRows(seq_len(nrow(meta)))
    })

    observeEvent(input$siq_db_deselect_all, {
      DT::dataTableProxy("siq_db_table") %>% DT::selectRows(NULL)
    })

    observeEvent(input$siq_db_load, {
      rows <- input$siq_db_table_rows_selected
      if(length(rows) == 0){
        showNotification("Select at least one row in the table first.", type = "warning")
        return()
      }
      samples <- siq_db_filtered()[rows, ]
      siq_db_set_loaded(siq_db_load_files(samples), samples)
    })

    output$siq_db_load_status <- renderText({
      d <- siq_db_loaded_data()
      if(is.null(d)) return("No data loaded yet.")
      paste0(siq_db_loaded_text(d), ", ", nrow(d), " events total.")
    })

  }

  # ── end SIQ database tab ────────────────────────────────────────────────────

  ## what the rest of the app works with: the loaded data plus the target override
  in_data <- reactive({
    apply_single_target(loaded_data(), input$singleTarget)
  })

  ## the uploaded file: a new upload, or the one that came with a saved plot
  upload_file <- reactive({
    if(!is.null(input$file1)) return(input$file1)
    restored_upload()
  })
  observeEvent(input$file1, {
    restored_upload(NULL)
    forget_restore()
  })
  output$restored_upload_note <- renderUI({
    f = restored_upload()
    if(is.null(f) || !is.null(input$file1)) return(NULL)
    p(icon("bookmark"), " Using the file of the saved plot: ", strong(f$name),
      style = "margin-top: -10px; font-size: 90%;")
  })

  loaded_data <- reactive({
    req(input$data_input)
    if(input$data_input == 1){
      el = exampleData
    }
    ##upload a file
    else if(input$data_input == 2){
      fileNameXLS = upload_file()
      req(fileNameXLS)
      if(grepl('xlsx$', fileNameXLS$datapath)){
        sheets = excel_sheets(fileNameXLS$datapath)
        sheet = sheets[1]
        if("rawData" %in% sheets){
          sheet = "rawData"
        }
        ## an Excel file over 150 MB is read in pieces (see xlsx_stream.R): readxl would need about ten
        ## times the size of the sheet's XML in memory
        el = withProgress(message = "Reading the Excel file", value = 0, {
          read_excel_sheet(fileNameXLS$datapath, sheet, guess_max = 100000,
                           progress = function(p) setProgress(p, detail = paste0(round(100 * p), "%")))
        })
      }
      else{
        ## <200Mb
        #if(fileNameXLS$size<200*1024*1024){
          #el = read.csv(fileNameXLS$datapath, header=T, stringsAsFactors = FALSE, sep = "\t")
        #}
        #else{
        #  start_time = start_time <- Sys.time()
        el = fread(fileNameXLS$datapath, header=T, stringsAsFactors = FALSE, data.table = F, fill = T, integer64 = "double")
        #  end_time <- Sys.time()
        #  print(paste("fread",end_time-start_time, "seconds"))
        #}
      }
    }
    ## SIQ database — data pre-loaded by the Database tab
    else if(input$data_input == 6){
      req(siq_db_loaded_data())
      el <- siq_db_loaded_data()
      el
    }
    
    
    if("Remarks" %in% colnames(el)){
      el = el %>% filter(is.na(Remarks) | Remarks %in% c("NA", ""))
    }
    #el = el[el$Type!="",]
    el$Alias <- as.character(el$Alias)
    
    
    if(!"countEvents" %in% colnames(el)){
      el$countEvents = 1
      el$fraction = 1
      ##the ref seq needs to have 0 count
    }
    if("Name" %in% colnames(el)){
      el = el %>% mutate(countEvents = ifelse(el$Name == "wt_query",0, countEvents))
      el = el %>% mutate(fraction = ifelse(el$Name == "wt_query",0, fraction))
    }
    #overwrite insertions of 1bp
    el = el %>% mutate(Type = ifelse(Type == "INSERTION" & insSize == 1,"INSERTION_1bp",Type))
    
    #collapse TDs?
    if("collapseTD" %in% input$CollapseTypes){
      el = el %>% mutate(Type = ifelse(Type == "TANDEMDUPLICATION" | Type == "TANDEMDUPLICATION_COMPOUND","INSERTION",Type))
    }
    ##somehow that makes the type dissappear probably move to another location!
    el = split_tins(el)
    el = split_dels(el)
    el = split_delins(el)
    
    print("endOf in_data")
    return(el)
  })
  
  split_dels <- function(df){
    if("splitDELS" %in% input$CollapseTypes){
      ##here we go
      #print("1")
      nickases = df %>% filter(countEvents == 0, delRelativeStart > 0) %>% 
        select(Alias, delRelativeStart) %>% 
        rename(nickase = delRelativeStart) %>%
        ##ensure that this is only there once per alias
        distinct()
      if(nrow(nickases) > 0){
        ##only alter if anything has changed
        df = dplyr::left_join(df,nickases, by="Alias")
        
        ##now change the type
        df = df %>% mutate(Type = case_when(
          !is.na(nickase) & Type == "DELETION" & delRelativeStart <= 0 & delRelativeEnd >= nickase ~ "DELETION_FILLIN_NO",
          !is.na(nickase) & Type == "DELETION" & delRelativeStart > 0 & delRelativeEnd >= nickase ~ "DELETION_FILLIN_LEFT",
          !is.na(nickase) & Type == "DELETION" & delRelativeStart <= 0 & delRelativeEnd < nickase ~ "DELETION_FILLIN_RIGHT",
          !is.na(nickase) & Type == "DELETION" & delRelativeStart > 0 & delRelativeEnd < nickase ~ "DELETION_FILLIN_LEFT_RIGHT",
          TRUE ~ Type
        )) %>% 
          ##remove the nickase
          select(-nickase)
      }
      
    }
    df
  }
  
  split_delins <- function(df){
    if("splitDELINS" %in% input$CollapseTypes){
      df = df %>% mutate(Type = case_when(
        Type == "DELINS" & insSize <= 2 ~ "DELINS_1,2",
        Type == "DELINS" & insSize <= 4 ~ "DELINS_3,4",
        TRUE ~  Type
      ))
    }
    df
  }
  
  split_tins <- function(df){
    ##somehow that makes the type dissappear probably move to another location!
    if("splitTINS" %in% input$CollapseTypes & "isFirstHit" %in% colnames(df)){
      df = df %>%
        mutate(rc = ifelse(grepl("rc",isFirstHit),"RC","FW")) %>% 
        mutate(Type = ifelse(Type == "TINS",paste0(Type,"_",rc),Type)) %>%
        select(-rc)
    }  
    return(df)
  }
  
  pre_pre_filter_in_data <- reactive({
    req(in_data())
    if(!is.null(input$AliasColumn)){
      print(paste("startOf in_data",input$AliasColumn))
    } else{
      print(paste("startOf in_data","null"))
    }
    el = in_data()
    ##overwrite Alias column if requested
    if(!is.null(input$AliasColumn) && input$AliasColumn %in% colnames(el)){
      el$Alias = el[[input$AliasColumn]]
    }
    #make sure the fractions will be set to 1 here already
    #sometimes dummies have NA as fraction
    el = el %>% group_by(Alias, Subject) %>% 
      mutate(totalFraction = sum(fraction, na.rm = TRUE), fraction = fraction/totalFraction)
    return(el)
    
  })
  pre_filter_in_data <- reactive({
    req(pre_pre_filter_in_data())
    print("pre_filter_in_data")
    el = pre_pre_filter_in_data()
    #filter data if required
    if(input$keepOverlap!="disabled"){
      if(input$keepOverlap == "≤2bp"){
        size = 2
      }
      else{
        size = 10
      }
      #incorrect for TDs => fixed
      #+1 needed
      
      el = el[el$delRelativeStartRight<=size & el$delRelativeEnd>=-size+1,]
      #for SNVs be more stringent
      el = el[el$Type != "SNV" | (el$Type == "SNV" & ((el$delRelativeStartRight<=size & el$delRelativeStartRight>=-size
                                                       &el$delRelativeStartRight<=size) | 
                                                        (el$delRelativeEnd>=-size+1 & el$delRelativeEnd<=size))),]
    }
    return(el)
  })
  
  ##function to retrieve the mutagenic fraction per Alias/Subject
  ##hooks into pre_filter_in_data as all events are still in here
  mutagenic_fractions <- reactive({
    req(pre_filter_in_data())
    req(input$Aliases)
    df = pre_filter_in_data()
    df = df %>% filter(Type != "WT") %>%
      group_by(Subject, Alias) %>%
      summarise(mutagenicFraction = sum(fraction))
    df
  })
  
  total_reads <- reactive({
    req(pre_filter_in_data())
    req(input$Aliases)
    df = pre_filter_in_data()
    group_col = c("Subject", "Alias")
    if(is_grouped()){
      group_col = c(group_col,get_group_column())
    }
    df = df %>% group_by_at(group_col) %>%
      summarise(counts = sum(countEvents), counts_mut = sum(countEvents[Type!="WT"]),
                fraction_mut = sum(fraction[Type!="WT"]))
    df
  })
  
  filter_in_data <- reactive({
    req(pre_filter_in_data())
    req(input$Aliases)
    
    ##remove aliases not plotted
    el = pre_filter_in_data()
    
    
    #rename the references accordingly
    refType = "Reference"
    el = el %>% mutate(Type = ifelse(countEvents == 0 & Type == "WT",refType,Type))
    
    el = el[el$Alias %in% input$Aliases & el$Type %in% c(input$Types,refType) & el$Subject %in% input$Subject,]
    
    ##alter 1bp insertions
    #if("getHomologyColor" %in% colnames(el)){
      el = el %>% mutate(getHomologyColor = ifelse(Type == "INSERTION_1bp","INSERTION_1bp",getHomologyColor))
    #}
    
    
    ##add dummy rows
    aliases = unique(el$Alias)
    remAliases = setdiff(input$Aliases, aliases)
    if(length(aliases)>0 && length(remAliases)>0){
      req(in_stat())
      dummies = in_stat()[in_stat()$Alias %in% remAliases,]
      bind_rows(el,dummies)
    }
    
    ##alter homology Column as required
    ##disabled for now
    #if(input$homologyColumn == "homologyLengthMismatch10%"){
    #  ##only update the homologies if the mismatch amount is larger
    #  if("homologyLengthMismatch10.ref" %in% colnames(el)){
    #    el = el %>% mutate(
    #      homologyLength = ifelse( homologyLengthMismatch10.ref > homologyLength,homologyLengthMismatch10.ref,homologyLength)
    #    )
    #  }
    #  else{
    #    el = el %>% mutate(
    #      homologyLength = ifelse( `homologyLengthMismatch10%ref` > homologyLength,`homologyLengthMismatch10%ref`,homologyLength)
    #    )
    #  }
    #}

    ##correct homologyLength for deletions spanning the cut site:
    ##when a deletion is around position 0 the homology may be seen to the left of that
    ##for example xxxxTAG----[T|AG|]xxxxx where the TAG is the microhomology but the T is left
    ##to the cut site
    if(input$correctHomologyCutsite)  {
      eligible = el$Type == "DELETION" &
                 el$delRelativeStart < 0 &
                 el$delRelativeEndRight >= 0 &
                 el$homologyLength > 0 &
        ##delRelativeEnd is needed to also ensure it works for dual sgRNAs
                 el$delRelativeEnd < el$homologyLength
      if(any(eligible)) {
        idx = which(eligible)
        ##alter the homology if needed
        homs = substr(el$homology[idx], el$homologyLength[idx]-el$delRelativeEndRight[idx]+1,el$homologyLength[idx])
        ##set it back in the df
        ##NOTE: homologyLengthMismatch is now not adapted
        el$homology[idx] = homs
        el$homologyLength[idx] = nchar(homs)
      }
    }

    print(paste("filter_in_data",Sys.time()))
    return(el)
  })
  
  in_stat <- reactive({
    if(input$data_input == 6) return(NULL)
    if(input$data_input == 1){
      fileNameXLS = exampleExcel
    }else{
      fileNameXLS = upload_file()$datapath
    }
    if(!is.null(fileNameXLS)){
      if(grepl('xlsx$', fileNameXLS)){
        sheets = excel_sheets(fileNameXLS)
        if("Information" %in% sheets){
          el = read_excel(fileNameXLS, sheet = "Information")
          if("File" %in% colnames(el)){
            el$File = gsub(".fastq.gz","",el$File)
            el$File = gsub(".assembled","",el$File)
            el$File = gsub(".fastq","",el$File)
            el$File = gsub(".extendedFrags","",el$File)
            return (apply_single_target(el, input$singleTarget))
          }
        }
      }
    }
    return(NULL)
  })
  
  ##for the plots
  plotsForDownload <- reactiveValues(tornados=NULL, homs=NULL,sizeDiffs=NULL,types=NULL, size=NULL
                                     , snvs=NULL, target=NULL, tornadoTI=NULL, tornadoTIcols=NULL, outcomes=NULL, samples=NULL,
                                     alleles=NULL, plot1bpInsertion = NULL, heatmapEnds = NULL, diversity = NULL)

  applyColor <- function(el){
    start_time <- Sys.time()
    if(!is.data.frame(el)){
      return()
    }
    print("applyColor")
    el = el %>% mutate(getHomologyColor = case_when(
      Type == "TANDEMDUPLICATION_COMPOUND" ~ "INSERTION",
      !Type %in% c("DELETION", "TANDEMDUPLICATION") ~ Type,
      homologyLength<=4 ~ paste0(homologyLength,"bp_homology"),
      homologyLength>=5 & homologyLength<15 ~ "5-15bp_homology",
      homologyLength>=15 ~ "15bp_homology"
      ##these were there for Jip, but now not anymore
      #homologyLength>=5 & homologyLength<11 ~ "5-15bp_homology",
      #homologyLength>=11 ~ "15bp_homology"
    ))
    
    el$TDcolor = "white"
    el$TDcolor[el$Type=="TANDEMDUPLICATION"] <- "TANDEMDUPLICATION"
    el$TDcolor[el$Type=="TANDEMDUPLICATION_COMPOUND"] <- "TANDEMDUPLICATION_COMPOUND"
    #el$TypeHom = ""
    el$TypeTD = "other"
    el$TypeTD[el$Type=="TANDEMDUPLICATION_COMPOUND"] <- "TANDEMDUPLICATION_COMPOUND"
    el$TypeTD[el$Type=="TANDEMDUPLICATION"] <- "TANDEMDUPLICATION"
    
    end_time <- Sys.time()
    print(paste("applyColor",end_time-start_time, "seconds"))
    return(el)
  }
  ###
  
  renewPlotData <- function(el){
    ##remove in newer version as del and insertions should always be there
    if(!"del" %in% colnames(el)){
      el$del = ""
    }
    if(!"insertion" %in% colnames(el)){
      el$insertion = ""
    }
    ##for Lejon
    if(!"Translocation" %in% colnames(el)){
      el$Translocation = FALSE
    }
    ##end of to be removed###
    if("fraction" %in% colnames(el)) {
      plot.data <- data.frame(size = el$delRelativeEndTD-el$delRelativeStartTD, start.points = el$delRelativeStartTD, 
                              end.points = el$delRelativeEndTD, typeTD=el$TypeTD, color=el$getHomologyColor, code=el$Alias, 
                              yheight = el$fraction, typeOrig = el$Type, left = el$delRelativeStartTD+(el$delRelativeEndTD-el$delRelativeStartTD)/2, 
                              startTD=el$delRelativeStart, countEvents = el$countEvents, Pool = el$Subject, tdColor = el$TDcolor, insSize = el$insSize,
                              Subject = el$Subject, Alias = el$Alias, del = el$del, insert = el$insertion, homology = el$homologyLength, Translocation = el$Translocation,
                              SecondaryType = el$SecondaryType)
      return(plot.data)
    }
    else{
      plot.data <- data.frame(size = el$delRelativeEndTD-el$delRelativeStartTD, start.points = el$delRelativeStartTD, 
                              end.points = el$delRelativeEndTD, typeTD=el$TypeTD, color=el$getHomologyColor, code=el$Alias, 
                              typeOrig = el$Type, left = el$delRelativeStartTD+(el$delRelativeEndTD-el$delRelativeStartTD)/2, 
                              startTD=el$delRelativeStart, Pool = el$Subject, tdColor = el$TDcolor, insSize = el$insSize,
                              Subject = el$Subject, Alias = el$Alias, del = el$del, insert = el$insertion, homology = el$homologyLength)
      plot.data$yheight <- 1
      plot.data$countEvents <- 1
      return(plot.data)  
    }
  }
  
  ##the function that handles calculations of the 1bp insert data
  get1bpinsertion_data <- function(df){
    ##recalculate fraction per Alias
    df = df %>% group_by(Subject, Alias) %>%
      mutate(fraction = fraction/sum(fraction))
    
    
    
    columns = c("Subject","Alias", "insertion")
    if(is_grouped()){
      columns = c(columns, get_group_column())
    }
    
    df = df %>% filter(Type == "INSERTION_1bp") %>%
      #complete() %>%
      group_by_at(columns) %>%
      summarise(total = sum(fraction)) 
    
    ##make complete
    samples = total_reads() %>% select(Subject, Alias)  %>%
      filter(Alias %in% input$Aliases)
    df = dplyr::left_join(samples, df, by = c("Subject","Alias"))
    group_by = c("Subject")
    if(is_grouped()){
      group_by = c("Subject",get_group_column())
    }
    df = df %>% as.data.frame() %>% group_by_at(group_by) %>%
      complete(Alias, insertion, fill = list(total = 0)) %>%
      filter(!is.na(insertion))
    
    
    if(is_grouped()){
      group_now = c("Subject","insertion", get_group_column())
      group_now_sd_pos = c("Subject",get_group_column())
      ##missing values
      df = df %>% group_by_at(group_now) %>%
        summarise(mean = mean(total), sd = sd(total), samples = n()) %>%
        ungroup() %>%
        group_by_at(group_now_sd_pos) %>%
        arrange(desc(insertion)) %>%
        mutate(sdpos = cumsum(mean))
      
      #make group a factor
      df[[get_group_column()]] = factor(df[[get_group_column()]], levels = input$multiGroupReplicateOrder)
    }
    
    df
  }
  
  ##get the grouping column
  get_group_column <- function(){
    return(input$GroupColumn)
  }
  
  ##is the data supposed to be grouped?
  ##disable grouping if same column is selected
  is_grouped <- function(){
    return(input$GroupColumn != "-" & input$GroupColumn != input$AliasColumn)
  }
  
  output$plot1bpinsertion <- renderPlot({
    req(filter_in_data())
    data = filter_in_data()
    data = get1bpinsertion_data(data)
    
    x_axis_value = "Alias"
    y_axis_value = "total"
    if(is_grouped()){
      x_axis_value = get_group_column()
      y_axis_value = "mean"
    }
    
    plot = ggplot(data, aes(x=!!as.symbol(x_axis_value), y = !!as.symbol(y_axis_value), fill = insertion)) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
      geom_bar(stat = "identity") +
      facet_wrap(Subject ~ ., scales = "free")+
      theme_object()+
      NULL
    ##for grouped add SD
    if(is_grouped()){
      ##need to recalculate the sdPos
      ##perhaps this needs to be done somewhere else
      plot = plot + geom_errorbar(aes(ymin=sdpos-sd, ymax=sdpos+sd), width=.2, stat = "identity") 
      
    }
    ##save for PDF
    plotsForDownload$plot1bpInsertion = plot
    plot
  })

  ##outcome diversity: per sample, or per group when a grouping column is selected, the distinct
  ##outcomes ranked by fraction. Returns list(outcomes = one row per Unit and outcome with its rank,
  ##samples = the fraction of every sample for every outcome of its Unit, 0 when absent)
  diversity_data <- reactive({
    req(filter_in_data())
    ##the event types come from the type selection (filter_in_data)
    el = filter_in_data() %>% ungroup()
    grouped = is_grouped()
    ##the samples that make up each Unit, taken before events are dropped so that a sample
    ##without any selected event still counts (as 0) in its group's mean
    el$Unit = if(grouped) as.character(el[[get_group_column()]]) else el$Alias
    units = el %>% filter(!is.na(Alias), !is.na(Unit)) %>% distinct(Subject, Unit, Alias)

    el = el %>% filter(countEvents > 0)
    req(nrow(el) > 0)
    ##an outcome is a distinct event; files that share an Alias add up
    outcome_cols = intersect(c("Type", "delRelativeStart", "delRelativeEnd", "del", "insertion", "SNVMutation"),
                             colnames(el))
    ##an empty value is NA in some files and "" in others (a column that is empty in a whole
    ##file is read as NA), which would split one outcome in two
    el = el %>% mutate(across(any_of(c("del", "insertion", "SNVMutation")), ~ coalesce(as.character(.x), "")))
    samples = el %>% group_by(across(all_of(c("Subject", "Unit", "Alias", outcome_cols)))) %>%
      summarise(countEvents = sum(countEvents), fraction = sum(fraction), .groups = "drop") %>%
      group_by(Subject, Alias)
    if(input$diversityScale == "selected"){
      samples = samples %>% mutate(fraction = fraction / sum(fraction))
    }
    samples = samples %>% ungroup()
    samples$OutcomeKey = do.call(paste, c(samples[outcome_cols], sep = "|"))

    ##a Unit's fraction of an outcome is the mean over its samples; absent means 0
    nSamples = units %>% count(Subject, Unit, name = "nSamples")
    outcomes = samples %>%
      group_by(across(all_of(c("Subject", "Unit", "OutcomeKey", outcome_cols)))) %>%
      summarise(countEvents = sum(countEvents), fraction = sum(fraction), nWithOutcome = n(), .groups = "drop") %>%
      left_join(nSamples, by = c("Subject", "Unit")) %>%
      mutate(fraction = fraction / nSamples) %>%
      group_by(Subject, Unit) %>%
      arrange(desc(fraction), desc(countEvents), .by_group = TRUE) %>%
      mutate(Outcome = row_number(), nOutcomes = n()) %>%
      ungroup()

    ##every sample of a Unit for every outcome of that Unit, for the dots
    samples = units %>%
      inner_join(outcomes %>% select(Subject, Unit, OutcomeKey, Outcome), by = c("Subject", "Unit"),
                 relationship = "many-to-many") %>%
      left_join(samples %>% select(Subject, Alias, OutcomeKey, fraction), by = c("Subject", "Alias", "OutcomeKey")) %>%
      mutate(fraction = coalesce(fraction, 0))
    list(outcomes = outcomes, samples = samples, grouped = grouped)
  })

  ##one panel per sample or group (and target when there are several)
  diversity_panels <- function(div){
    df = div$outcomes
    units = unique(df$Unit)
    order = if(div$grouped) input$multiGroupReplicateOrder else input$multiGroupOrder
    if(!is.null(order)){
      units = c(intersect(order, units), setdiff(units, order))
    }
    panels = df %>% distinct(Subject, Unit, nSamples, nOutcomes) %>%
      arrange(match(Unit, units), Subject) %>%
      mutate(Panel = if(n_distinct(Subject) > 1) paste0(Subject, " - ", Unit) else Unit,
             Panel = if(div$grouped) paste0(Panel, "\n(", nSamples, ifelse(nSamples == 1, " sample, ", " samples, "),
                                            nOutcomes, " outcomes)")
                     else paste0(Panel, "\n(", nOutcomes, " outcomes)"))
    panels$Panel = factor(panels$Panel, levels = unique(panels$Panel))
    panels
  }

  output$diversityPlot <- renderPlot({
    div = diversity_data()
    df = div$outcomes
    top_n = input$diversityTop
    ##the x-axis runs to the most outcomes any panel shows, with the rest bar after a gap
    shown_n = min(top_n, max(df$Outcome))
    has_rest = any(df$Outcome > top_n)
    rest_x = shown_n + max(3, ceiling(shown_n * 0.08))
    panels = diversity_panels(div) %>% select(Subject, Unit, Panel)

    top = df %>% filter(Outcome <= top_n) %>% mutate(x = Outcome, Fill = Type) %>%
      left_join(panels, by = c("Subject", "Unit"))
    rest = df %>% filter(Outcome > top_n) %>%
      group_by(Subject, Unit) %>%
      summarise(fraction = sum(fraction), nRest = n(), .groups = "drop") %>%
      mutate(x = rest_x, Fill = "rest") %>%
      left_join(panels, by = c("Subject", "Unit"))
    ##dots: each sample's fraction of the outcome (or of the rest), only for groups
    dots = NULL
    if(div$grouped){
      dots = div$samples %>% mutate(x = ifelse(Outcome <= top_n, Outcome, rest_x)) %>%
        group_by(Subject, Unit, Alias, x) %>%
        summarise(fraction = sum(fraction), .groups = "drop") %>%
        left_join(panels, by = c("Subject", "Unit"))
      ##a sample without the outcome has no place on a log scale
      if(input$diversityLog) dots = dots %>% filter(fraction > 0)
    }
    ##the "+n" label of the rest bar goes above its bar and dots
    rest$labelY = rest$fraction
    if(!is.null(dots) && nrow(rest) > 0){
      restDots = dots %>% filter(x == rest_x) %>% group_by(Subject, Unit) %>%
        summarise(maxDot = max(fraction), .groups = "drop")
      rest = rest %>% left_join(restDots, by = c("Subject", "Unit")) %>%
        mutate(labelY = pmax(fraction, coalesce(maxDot, 0)))
    }

    types = hardcodedTypesDF()
    colors = c(setNames(types$Color, types$Type), rest = "grey45")
    labels = c(setNames(types$Text, types$Type), rest = "rest (all other outcomes)")
    fills = intersect(names(colors), c(unique(top$Fill), unique(rest$Fill)))

    ##x breaks per panel (the x-axis can be free): outcome numbers plus the rest bar
    x_breaks = function(lims){
      b = pretty(c(max(1, lims[1]), min(shown_n, lims[2])))
      b = b[b >= 1 & b <= shown_n & b == round(b)]
      if(has_rest && rest_x <= lims[2]) b = c(b, rest_x)
      b
    }
    x_labels = function(b) ifelse(b == rest_x, "rest", b)
    x_max = if(has_rest) rest_x + 1 else shown_n + 0.5
    facet_scales = paste0(if(input$diversitySameX) "fixed" else "free_x", "/",
                          if(input$diversitySameY) "fixed" else "free_y")
    facet_scales = switch(facet_scales, "fixed/fixed" = "fixed", "free_x/fixed" = "free_x",
                          "fixed/free_y" = "free_y", "free_x/free_y" = "free")
    y_label = if(input$diversityScale == "selected") "Fraction of selected events" else "Fraction of all reads"
    if(div$grouped) y_label = paste(y_label, "(mean of samples)")

    ##bars are drawn from a baseline: 0, or on a log scale the power of 10 below the smallest
    ##fraction (geom_col would start log bars at 1 and let them hang down)
    base = 0
    if(input$diversityLog){
      smallest = c(top$fraction, rest$fraction, if(!is.null(dots)) dots$fraction)
      base = 10^floor(log10(min(smallest[smallest > 0])))
    }
    top = top %>% mutate(xmin = x - 0.45, xmax = x + 0.45)
    rest = rest %>% mutate(xmin = x - 0.75, xmax = x + 0.75)

    plot = ggplot(mapping = aes(xmin = xmin, xmax = xmax, ymin = base, ymax = fraction, fill = Fill)) +
      geom_rect(data = top) +
      geom_rect(data = rest) +
      geom_text(data = rest, aes(x = x, y = labelY, label = paste0("+", nRest)),
                inherit.aes = FALSE, vjust = -0.3, size = 3) +
      scale_fill_manual(values = colors, breaks = fills, labels = labels[fills], name = "Type") +
      facet_wrap(~ Panel, ncol = input$diversityCols, scales = facet_scales) +
      labs(x = "Outcome (ranked by fraction)", y = if(input$diversityLog) paste(y_label, "(log10)") else y_label) +
      theme_object()
    if(!is.null(dots)){
      plot = plot + geom_point(data = dots, aes(x = x, y = fraction), inherit.aes = FALSE,
                               size = 1, alpha = 0.7, position = position_jitter(width = 0.2, height = 0, seed = 1))
    }
    ##a fixed x-axis runs to the most outcomes any panel shows; a free one fits each panel
    if(input$diversitySameX){
      plot = plot + scale_x_continuous(breaks = x_breaks, labels = x_labels,
                                       limits = c(0.5, x_max), expand = c(0, 0))
    } else{
      plot = plot + scale_x_continuous(breaks = x_breaks, labels = x_labels,
                                       expand = expansion(add = 0.3))
    }
    if(input$diversityLog){
      plot = plot + scale_y_log10(expand = expansion(mult = c(0, 0.1)))
    } else{
      plot = plot + scale_y_continuous(expand = expansion(mult = c(0, 0.08)))
    }
    plotsForDownload$diversity = plot
    plot
  })

  diversity_height <- function(){
    rows = ceiling(nrow(diversity_panels(diversity_data())) / input$diversityCols)
    max(1, rows) * input$plotHeight / 2
  }

  output$ui_diversity <- renderUI({
    req(diversity_data())
    plotOutput("diversityPlot", height = screen_height(diversity_height()), width = input$plotWidth)
  })

  output$diversity_data_table <- DT::renderDataTable({
    div = diversity_data()
    df = div$outcomes %>%
      select(any_of(c("Subject", "Unit", "Outcome", "Type", "delRelativeStart", "delRelativeEnd",
                      "del", "insertion", "SNVMutation", "countEvents", "fraction", "nWithOutcome", "nSamples")))
    if(div$grouped){
      df = df %>% rename(!!get_group_column() := Unit, `mean fraction` = fraction,
                         `samples with outcome` = nWithOutcome, samples = nSamples)
      fraction_col = "mean fraction"
    } else{
      df = df %>% rename(Alias = Unit) %>% select(-nWithOutcome, -nSamples)
      fraction_col = "fraction"
    }
    DT::datatable(df, rownames = FALSE, filter = "top",
                  options = list(pageLength = 25, scrollX = TRUE)) %>%
      DT::formatSignif(fraction_col, 4)
  })

  output$exportDiversity = pdf_download_handler(
    filename = function() {export_filename("plotsDiversity.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$diversity)){
        ggsave(file, plotsForDownload$diversity, height = diversity_height() / 72,
               width = input$plotWidth / 72, limitsize = FALSE)
      }
    }
  )

  output$heatmap_end_data <- DT::renderDataTable({
    req(heatmap_end_values())

    ##the values as plotted
    data = heatmap_end_values()

    ##combined the data.frames
    totalData = dplyr::bind_rows(data[[1]], data[[2]])

    ##ensure a different order
    totalData = totalData %>% relocate(delRelativeEndTD, .after = delRelativeStartTD)
    if(data$grouped){
      totalData = totalData %>% rename(`mean fraction` = fraction)
    }
    if(data$difference){
      totalData = totalData %>% rename(`control average` = controls)
    }

    dt = DT::datatable(totalData,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      #columnDefs = list(list( targets = target, width = '600px')),
      #scrollX = TRUE,
      dom = 'tB',
      buttons = c('copy', 'excelHtml5')
    ))
  })
  
  heatmapStartEndData_data <- reactive({
    req(filter_in_data())
    req(input$Aliases)
    data = filter_in_data()
    ##one panel per sample, or per group of samples
    panel_column = "Alias"
    grouped = is_grouped()
    if(grouped){
      panel_column = get_group_column()
      req(panel_column %in% colnames(data))
      calculation = group_end_fractions(data, data, c("delRelativeStartTD", "delRelativeEndTD"),
                                        panel_column, relative = FALSE) %>%
        rename(total_fraction = fraction)
      calculation[[panel_column]] = factor(calculation[[panel_column]],
                                           levels = sorted_groups(data[[panel_column]], input$multiGroupReplicateOrder))
    } else{
      calculation = data %>% group_by(Alias, Subject, delRelativeStartTD, delRelativeEndTD) %>% summarise(total_fraction = sum(fraction))
    }
    list(data = calculation, panel_column = panel_column, grouped = grouped)
  })
  
  heatmapEndData_data <- reactive({
    req(filter_in_data())
    req(input$Aliases)
    data = filter_in_data()
    ##all samples, taken before filtering so a sample without events left still counts in its group
    all_data = data

    ##filter for events that are outside of the region of interest
    if(input$HeatmapEndsFilter == "-2bp"){
      data = data %>% filter(delRelativeEndTD >= -2) 
    }
    
    ####TAKE THE RIGHT column. These ones are not correct!!!
    grouped = is_grouped()
    ##the rows of the heat map: samples, or groups of samples
    row_column = "Alias"
    if(grouped){
      row_column = get_group_column()
      req(row_column %in% colnames(data))
      relative = input$HeatmapEndsRelative == "relative"
      counts1 = group_end_fractions(data, all_data, "delRelativeStartTD", row_column, relative)
      counts2 = group_end_fractions(data, all_data, "delRelativeEndTD", row_column, relative)
      row_order = sorted_groups(all_data[[row_column]], input$multiGroupReplicateOrder)
    } else{
      counts1 = data %>% group_by(Alias, Subject, delRelativeStartTD) %>% summarise(fraction = sum(fraction))
      counts2 = data %>% group_by(Alias, Subject, delRelativeEndTD) %>% summarise(fraction = sum(fraction))
      if(input$HeatmapEndsRelative == "relative"){
        ##make the counts relative to the total selected fraction
        counts1 = counts1 %>% ungroup() %>% group_by(Alias, Subject) %>% mutate(fraction = fraction/sum(fraction))
        counts2 = counts2 %>% ungroup() %>% group_by(Alias, Subject) %>% mutate(fraction = fraction/sum(fraction))
      }
      row_order = input$multiGroupOrder
    }
    counts1[[row_column]] = factor(counts1[[row_column]], levels = rev(row_order))
    counts2[[row_column]] = factor(counts2[[row_column]], levels = rev(row_order))

    retList = list()
    retList[[1]] = as.data.frame(counts1)
    retList[[2]] = as.data.frame(counts2)
    retList$row_column = row_column
    retList$grouped = grouped

    return(retList)
  })
  
  output$outcomeHeatmapStartEnd <- renderPlot({
    req(heatmapStartEndData_data())
    
    result = heatmapStartEndData_data()
    validate(need(nrow(result$data) > 0, "No events to show for the current selection."))
    plot = ggplot(result$data,aes(x = delRelativeStartTD , y = delRelativeEndTD , fill = total_fraction )) +
      geom_tile() +
      facet_wrap(unique(c(result$panel_column, "Subject"))) +
      ##perhaps change later
      #scale_fill_gradientn(colours = c("white", "black", "red")) +
      scale_fill_viridis_c() +
      theme_object() +
      NULL
    if(result$grouped){
      plot = plot + labs(fill = "mean fraction")
    }
    plot
  })
  
  
  ##offer the rows of HeatmapEnds as controls. A selection is kept as long as its rows exist,
  ##otherwise the non-targeting and wild-type rows are selected
  heatmap_end_control_choices <- reactiveVal(NULL)
  observe({
    req(isTRUE(input$HeatmapEnds_difference))
    data = heatmapEndData_data()
    row_column = data$row_column
    present = unique(c(as.character(data[[1]][[row_column]]), as.character(data[[2]][[row_column]])))
    choices = intersect(rev(levels(data[[1]][[row_column]])), present)
    if(identical(choices, isolate(heatmap_end_control_choices()))) return()
    heatmap_end_control_choices(choices)
    selected = intersect(isolate(input$HeatmapEnds_controls), choices)
    if(length(selected) == 0) selected = default_controls(choices)
    updatePickerInput(session, "HeatmapEnds_controls", choices = choices, selected = restore_selection("HeatmapEnds_controls", choices, selected))
  })

  ##what HeatmapEnds shows: the fractions, or their difference from the control rows
  heatmap_end_values <- reactive({
    data = heatmapEndData_data()
    data$difference = isTRUE(input$HeatmapEnds_difference)
    data$value = "fraction"
    data$without_controls = character(0)
    if(data$difference){
      validate(need(length(input$HeatmapEnds_controls) > 0,
                    "Select the control samples or groups to compare with."))
      subjects = unique(as.character(c(data[[1]]$Subject, data[[2]]$Subject)))
      data[[1]] = control_difference(data[[1]], "delRelativeStartTD", data$row_column, input$HeatmapEnds_controls)
      data[[2]] = control_difference(data[[2]], "delRelativeEndTD", data$row_column, input$HeatmapEnds_controls)
      validate(need(nrow(data[[1]]) > 0 && nrow(data[[2]]) > 0,
                    "None of the selected controls has events to compare with."))
      data$without_controls = setdiff(subjects, as.character(c(data[[1]]$Subject, data[[2]]$Subject)))
      data$value = "difference"
    }
    data
  })

  ##the manual x-axis limits of the left and right HeatmapEnds plot, NULL when set automatically
  heatmap_end_limits <- reactive({
    if(identical(input$HeatmapEnds_set_xaxis, "Manual")){
      list(left = input$HeatmapEnds_Xaxis_left, right = input$HeatmapEnds_Xaxis_right)
    }
  })
  
  ##size of HeatmapEnds with nucleotides, NULL when switched off, without any reference sequence or
  ##when the letters do not fit
  heatmap_end_layout <- reactive({
    if(!isTRUE(input$HeatmapEnds_nucleotides)) return(NULL)
    data = heatmap_end_values()
    refs = reference_sequences(in_data())
    if(!any(as.character(data[[1]]$Subject) %in% refs$Subject)) return(NULL)
    ##the room next to the positions (row names, legend), estimated in pixels
    font = if(is.null(input$theme_font)) 12 else input$theme_font
    rows = unique(as.character(data[[1]][[data$row_column]]))
    label_width = max(nchar(rows), 1) * font * 0.5 + 110
    n_positions = c(positions_on_axis(data[[1]], "delRelativeStartTD", heatmap_end_limits()$left),
                    positions_on_axis(data[[2]], "delRelativeEndTD", heatmap_end_limits()$right))
    ##boxes need a bit more room than letters alone
    letter_width = if(isTRUE(input$HeatmapEnds_nucleotide_colours)) 0.8 else 0.65
    layout = nucleotide_layout(n_positions, label_width, input$plotWidth, letter_width)
    if(!is.null(layout)) c(layout, list(letter_width = letter_width, font = font))
  })
  
  ##a tick at every position and, where there is room for them, the nucleotides of each target
  ##under the ticks of its panel
  add_nucleotides <- function(plot, labels, limits, layout){
    per_position = layout$per_position
    steps = c(5, 10, 20, 50, 100, 200, 500, 1000)
    step = c(steps[steps * per_position >= 30], 1000)[1]
    ##no expansion, so there is no tick without a position (and nucleotide) at either end
    plot = plot + scale_x_continuous(
      limits = if(!is.null(limits)) limits + c(-0.5, 0.5),
      expand = c(0, 0),
      breaks = if(per_position < 2) waiver() else function(lims) seq(ceiling(lims[1]), floor(lims[2])),
      labels = if(per_position < 2) waiver() else function(b) ifelse(b %% step == 0, b, ""))
    ##a monospace letter is about 0.6 of the font size wide
    letter = min(layout$font, per_position / layout$letter_width)
    if(letter < 4.99 || nrow(labels) == 0) return(plot)
    ##length of the axis ticks (ggplot default), the letters go below them
    tick = 2.75
    boxes = isTRUE(input$HeatmapEnds_nucleotide_colours)
    pad = if(boxes) min((per_position - 0.6 * letter) / 2, 0.2 * letter) else 0
    ##a capital is about 0.72 of the font size high
    height = 0.72 * letter + 2 * pad
    ##drawn outside the panel, just under the ticks, with the position numbers moved below them.
    ##vjust counts in heights of the letter or box
    vjust = 1 + (tick + 1.5) / height
    if(boxes){
      ##one layer per nucleotide, as the fill scale is already used by the heatmap
      for(base in unique(labels$base)){
        plot = plot +
          geom_label(data = labels[labels$base == base, ], aes(x = position, y = -Inf, label = base),
                     inherit.aes = FALSE, vjust = vjust, family = "mono", fontface = "bold",
                     size = letter / .pt, colour = "white",
                     fill = if(base %in% names(nucleotide_colours)) nucleotide_colours[[base]] else "grey50",
                     label.padding = unit(pad, "pt"), label.r = unit(0, "pt"))
      }
    } else {
      plot = plot +
        geom_text(data = labels, aes(x = position, y = -Inf, label = base), inherit.aes = FALSE,
                  vjust = vjust, family = "mono", size = letter / .pt)
    }
    plot +
      coord_cartesian(clip = "off") +
      theme(axis.text.x = element_text(margin = margin(t = height + tick + 4)))
  }
  
  output$outcomeHeatmapEnd <- renderPlot({
    ##nothing to download or to note until the plot below is made
    plotsForDownload$heatmapEnds <- NULL
    messages$heatmapend_warning <- NULL
    req(heatmap_end_values())

    data = heatmap_end_values()
    counts1 = data[[1]]
    counts2 = data[[2]]
    value = data$value
    limits = heatmap_end_limits()

    ##one colour scale for both plots, so that a colour means the same left and right, or one each
    shown1 = shown_values(counts1, "delRelativeStartTD", value, limits$left)
    shown2 = shown_values(counts2, "delRelativeEndTD", value, limits$right)
    top = colour_scale_maxima(shown1, shown2, isTRUE(input$HeatmapEnds_shared_scale),
                              input$HeatmapEnds_colour_max)
    gradient = function(maximum){
      if(data$difference){
        return(scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                                    limits = c(-maximum, maximum), oob = scales::squish))
      }
      colours = if(input$HeatmapEnds_gradient == "white, black, red") c("white", "black", "red") else c("white", "blue")
      scale_fill_gradientn(colours = colours, limits = c(0, maximum), oob = scales::squish)
    }
    row_column = data$row_column
    plot1 = ggplot(counts1, aes(x=delRelativeStartTD, y = .data[[row_column]] , fill = .data[[value]])) +
      geom_tile() +
      #scale_fill_viridis_c()
      gradient(top[1]) +
      theme_object()+
      labs(y = row_column)+
      NULL
    plot2 = ggplot(counts2, aes(x=delRelativeEndTD, y = .data[[row_column]] , fill = .data[[value]])) +
      geom_tile() +
      gradient(top[2]) +
      theme_object()+
      labs(y = row_column)+
      NULL
    legend = if(data$difference) "difference\nfrom controls" else if(data$grouped) "mean fraction" else "fraction"
    plot1 = plot1 + labs(fill = legend)
    plot2 = plot2 + labs(fill = legend)
    if(length(unique(counts1$Subject))>1){
      plot1 = plot1 + facet_wrap(Subject ~., ncol = 1, scales = "free")
      plot2 = plot2 + facet_wrap(Subject ~., ncol = 1, scales = "free")
    }
    ##option to manually plot the x-axis
    notes = character(0)
    if(!is.null(limits)){
      ##check if nothing is missing. Display a warning message if some data is missing
      measured = heatmapEndData_data()
      nrows1 = measured[[1]] %>% filter(delRelativeStartTD < limits$left[1] | delRelativeStartTD > limits$left[2]) %>% nrow()
      nrows2 = measured[[2]] %>% filter(delRelativeEndTD < limits$right[1] | delRelativeEndTD > limits$right[2]) %>% nrow()
      total_rows = nrows1 + nrows2
      ##if >0 there is data not being plotted
      if(total_rows > 0 ){
        notes = paste("Some data is not displayed now, number of rows (",total_rows,")")
      }
    }
    ##only possible with a maximum asked for
    beyond = sum(abs(shown1) > top[1] * (1 + 1e-9), na.rm = TRUE) +
      sum(abs(shown2) > top[2] * (1 + 1e-9), na.rm = TRUE)
    if(beyond > 0){
      notes = c(notes, paste("Values beyond the colour scale maximum get its end colour (", beyond, ")"))
    }
    if(length(data$without_controls) > 0){
      notes = c(notes, paste("Not shown, no control among its rows:", paste(data$without_controls, collapse = ", ")))
    }
    if(isTRUE(input$HeatmapEnds_target_sites)){
      sites = target_sites(in_data())
      font = if(is.null(input$theme_font)) 12 else input$theme_font
      plot1 = add_target_sites(plot1, site_markers(sites, counts1, "delRelativeStartTD", "left", limits$left),
                               counts1, row_column, font, input$plotHeight)
      plot2 = add_target_sites(plot2, site_markers(sites, counts2, "delRelativeEndTD", "right", limits$right),
                               counts2, row_column, font, input$plotHeight)
    }
    layout = heatmap_end_layout()
    if(isTRUE(input$HeatmapEnds_nucleotides)){
      refs = reference_sequences(in_data())
      missing = setdiff(unique(as.character(c(counts1$Subject, counts2$Subject))), refs$Subject)
      if(length(missing) > 0){
        notes = c(notes, paste("No single reference sequence in the data for:", paste(missing, collapse = ", ")))
      }
      if(is.null(layout) && any(counts1$Subject %in% refs$Subject)){
        notes = c(notes, "Nucleotides not shown, the positions do not fit.\n  Narrow the x-axis (Manual).")
      }
    }
    if(!is.null(layout)){
      plot1 = add_nucleotides(plot1, nucleotide_labels(refs, counts1, "delRelativeStartTD", "left", limits$left,
                                                       input$HeatmapEnds_strand_left),
                              limits$left, layout)
      plot2 = add_nucleotides(plot2, nucleotide_labels(refs, counts2, "delRelativeEndTD", "right", limits$right,
                                                       input$HeatmapEnds_strand_right),
                              limits$right, layout)
      ##say it on the plot, as the letters alone do not show which strand they are of
      if(identical(input$HeatmapEnds_strand_left, "bottom")){
        plot1 = plot1 + labs(x = "delRelativeStartTD (nucleotides of the bottom strand)")
      }
      if(identical(input$HeatmapEnds_strand_right, "bottom")){
        plot2 = plot2 + labs(x = "delRelativeEndTD (nucleotides of the bottom strand)")
      }
    } else if(!is.null(limits)){
      ##half a position extra on both sides, otherwise the outermost columns are cut off
      plot1 = plot1 + scale_x_continuous(limits = limits$left + c(-0.5, 0.5))
      plot2 = plot2 + scale_x_continuous(limits = limits$right + c(-0.5, 0.5))
    }
    messages$heatmapend_warning <- if(length(notes) > 0) paste(notes, collapse = "\n")
    
    widths = if(is.null(layout)) c(1, 1) else layout$widths
    plotsForDownload$heatmapEnds <- list(first = plot1, second = plot2)
    plotsForDownload$heatmapEnds_size <- list(width = if(is.null(layout)) input$plotWidth else layout$width,
                                              widths = widths)
    
    grid.arrange(plot1, plot2, ncol=2, widths = widths)
  })

  ##this function still needs to be implemented
  ##will save a lot of time
  outcomePlotData <- reactive({
    req(filter_in_data())
    req(input$Aliases)
    data = filter_in_data()
    ##calculate fraction from selection
    if(input$OutcomeCalc == 0){
      data <- data %>%
        group_by(Subject, Alias) %>%
        mutate(fraction = fraction/sum(fraction))
    } else if(input$OutcomeCalc == 1){
      totalDF = total_reads() %>% select(-counts, -counts_mut)
      ##merge goes wrong if group column is there
      if(is_grouped()){
        totalDF = totalDF %>% select(-!!sym(get_group_column()))
      }
      data <- dplyr::left_join(data, totalDF, by = c("Subject", "Alias")) %>%
        mutate(fraction = fraction / fraction_mut)
    }
      
    if(nrow(data)==0){
      return()
    }
    ##add Outcomes
    data = data %>% mutate(Outcome = paste(Type,delRelativeStart,delRelativeEnd,insSize,sep = "|"))
    
    if(!"insertion" %in% colnames(data)){
      data$insertion = ""
    }
    #specify outcomes
    ##in the future the rules might change dynamically
    #keep DELINS separate already
    data = data %>%
      mutate(Outcome = case_when(
        Type == "DELETION" ~ paste(Type,delRelativeStart,delRelativeEnd,paste0(homologyLength,"bp"),sep = "|"),
        Type == "DELINS" ~ paste(Type,delRelativeStart,delRelativeEnd,insertion,sep = "|"),
        Type == "SNV" ~ paste(Type,delRelativeStart,delRelativeEnd,insertion,sep="|"),
        Type == "INSERTION" & insSize < 7 ~ paste(Type,delRelativeStart,delRelativeEnd,insertion,sep="|"),
        Type == "INSERTION_1bp" ~ paste(Type,delRelativeStart,delRelativeEnd,insertion,sep="|"),
        ##combine TD, TINS and DELINS
        Type == "TANDEMDUPLICATION" | 
          Type == "TANDEMDUPLICATION_COMPOUND" | 
          Type == "TINS" |
          Type == "TINS_FW" | 
          Type == "TINS_RC" ~ paste(Type,sep="|"),
        TRUE ~ Outcome
      ))
    
    if(!is.null(input$outcomeDEL)){
      delSizeLabels = c(0,1,2,5,10,15,20,25,30,max(data$delSize))
      homologySteps = c(0,0.9,2.1,5.1,100)
      if("size" %in% input$outcomeDEL & "homology" %in% input$outcomeDEL){
        data = data %>%
          mutate(Outcome = case_when(
            Type == "DELETION" ~ paste(Type, "size:",cut(delSize, breaks = delSizeLabels),
                                       "hom:",cut(homologyLength, breaks = homologySteps,include.lowest = T)),
            TRUE ~ Outcome
          ))
      }
      else if("size" %in% input$outcomeDEL){
        data = data %>%
          mutate(Outcome = case_when(
            Type == "DELETION" ~ paste(Type, "size:",cut(delSize, breaks = delSizeLabels)),
            TRUE ~ Outcome
          ))
      }
      else if("homology" %in% input$outcomeDEL){
        data = data %>%
          mutate(Outcome = case_when(
            Type == "DELETION" ~ paste(Type, "hom:",cut(homologyLength, breaks = homologySteps, include.lowest = T)),
            TRUE ~ Outcome
          ))
      }
    }
    ##DELINS
    if(!is.null(input$outcomeDELINS)){
      if("size" %in% input$outcomeDELINS){
        data = data %>%
          mutate(Outcome = case_when(
            Type == "DELINS" ~ paste(Type, "size:",cut(delSize, breaks = delSizeLabels)),
            TRUE ~ Outcome
          ))
      }
      else if("allcombined" %in% input$outcomeDELINS){
        data = data %>%
          mutate(Outcome = case_when(
            Type == "DELINS" ~ paste(Type),
            TRUE ~ Outcome
          ))
      }
    }
    
    
    print("outcomePlotData")
    data
  })
  
  outcomePlotDataFiltered <- reactive({
    req(outcomePlotData())
    req(input$controls)
    data = outcomePlotData()
    
    ##this option processes its own info, so leave it alone here
    if(input$OutcomeResolve == "merge non-informative"){
      data = redoOutcomes(data)
      return(data)
    }

    ##do we need to add the grouping column
    select_var = c("Subject","Alias")
    group_var = c("Subject","Outcome")
    group_var_all = c("Subject","Outcome","Alias")
    if(is_grouped()){
      select_var = c(select_var,get_group_column())
      group_var = c(group_var,get_group_column())
      group_var_all = c(group_var_all,get_group_column())
    }
    
    ##we need this dummy because in some cases we lose Aliases because
    ##they do not have outcomes and if we select a single outcome they are gone
    dummyOutcome = data %>% select_at(select_var) %>% distinct() %>% mutate(Outcome = "dummy", fraction = 0)
    
    ##remove dummy now if present (e.g. in Gene/Barcode)  
    if(is_grouped()){
      dummyOutcome = dummyOutcome %>%
        filter(!!as.symbol(get_group_column()) != "dummy")  
    }
    
    ##first get the top outcomes
    dataOutcomeControls = data %>% 
      filter(Alias %in% input$controls) %>%
      group_by_at(group_var_all) %>%
      summarise(fraction = sum(fraction)) %>% 
      data.frame()
    
    ##here we already need to add missing values I think!
    
    dataOutcomeControlsTotal = dataOutcomeControls %>%
      ungroup() %>%
      group_by(Subject, Outcome) %>%
      summarise(fraction = sum(fraction)) %>% 
      data.frame()
    
    ##select the top outcomes
    keepOutcomes = dataOutcomeControlsTotal %>% group_by(Subject) %>%
      slice_max(fraction, n = input$numberOfOutcomes, with_ties = TRUE) %>%
      arrange(desc(fraction)) %>%
      select(-fraction)
    
    ##now subselect the entire data
    ##and because some outcomes are not unique you need to calculate them now!
    dataPlot1 = keepOutcomes %>%
      left_join(data) %>%
      group_by_at(group_var_all) %>%
      summarise(fraction = sum(fraction)) %>%
      data.frame() 
    
    ##the magic happens here: bind the dummy row to get all Aliases per Subject in
    ##then complete the outcomes and remove the dummy
    dataPlot1 = dplyr::bind_rows(dataPlot1,dummyOutcome) %>%
      group_by(Subject) %>%
      complete(Outcome, Alias, fill = list(fraction = 0)) %>%
      filter(Outcome != "dummy")
    
    if(is_grouped()){
      #need to put the group column back in through the dummy
      groupsDF = dummyOutcome %>% select(!!as.symbol(get_group_column()), Alias)
      
      dataPlot1 = dataPlot1 %>% select(-!!as.symbol(get_group_column()))
      dataPlot1 = dplyr::left_join(dataPlot1, groupsDF)      
    }
    dataPlot1 = redoOutcomes(dataPlot1)
    dataPlot1
  })
  
  getUMAPDataDF <- reactive({
    req(outcomePlotDataFiltered())
    if(input$typePlotOutcome != "umap"){
      return()
    }
    dfFull = outcomePlotDataFiltered()
    ##add a call to redo here?
    
    
    if(nrow(dfFull) == 0){
      return()
    }
    subjects = sort(unique(dfFull$Subject))
    
    ##init umap
    custom.config = umap.defaults
    custom.config$random_state = 123
    custom.config$min_dist = 0.01
    
    dfUmap = NULL
    for(subject in subjects ){
      df = dfFull %>% 
        ungroup() %>%
        filter(Subject == subject) %>%
        select (Alias, Outcome, fraction) %>%
        spread(Outcome,fraction) %>%
        as.data.frame()
      rownames(df) = df[,1]
      df = df[,-1]
      df[is.na(df)] <- 0
      
      if(nrow(df)<15){
        custom.config$n_neighbors = 2
      } else{
        #default value
        custom.config$n_neighbors = 15
      }
      test = umap(df, config = custom.config)
      dfTest = data.frame('Subject' = subject, 'Alias' = rownames(df),test$layout)
      ##get the grouping column in there if present
      if(is_grouped()){
        dfParts = dfFull %>% filter(Subject == subject) %>%
          ungroup() %>%
          select (Alias, !!as.symbol(get_group_column())) %>% 
          distinct()
        dfTest = dplyr::left_join(dfTest, dfParts, by = c("Alias"))
      }
      dfUmap = dplyr::bind_rows(dfUmap, dfTest)
    }
    
    if(is_grouped()){
      dfUmap$label = dfUmap[[get_group_column()]]
    } else{
      dfUmap$label = dfUmap$Alias
    }
    dfUmap
  })
  
  getSD_From_OutcomeDF <- function(df){
    ##these are log2 based
    ##for the plot of the mean you need to get the mean of the mean
    if(input$outcome_volcano_type == "log2fraction"){
      sdControls = df %>% 
        filter(Alias %in% input$controls) %>%
        group_by(Subject, Outcome) %>%
        summarise(lower = mean(log2fraction)-input$OutcomePartQuartile*sd(log2fraction),
                  upper = mean(log2fraction)+input$OutcomePartQuartile*sd(log2fraction))
    } else if(input$outcome_volcano_type == "mean"){
      sdControls = df %>% 
        filter(Alias %in% input$controls) %>%
        group_by(Subject, Outcome) %>%
        summarise(lower = mean(fraction)-input$OutcomePartQuartile*sd(fraction),
                  upper = mean(fraction)+input$OutcomePartQuartile*sd(fraction))
    }
    return(sdControls)
  }
  ##place function to filter outcomes
  redoOutcomes <- function(dataPlot1){
    start_time = Sys.time()
    dataPlot1 = dataPlot1 %>% 
      group_by(Subject, Outcome) %>% 
      mutate(meanControls = mean(fraction[Alias %in% input$controls], na.rm = T)) %>% 
      mutate(log2fraction = log2(fraction/meanControls))
    
    if(input$OutcomeResolve == "remove non-informative"){
      if(input$GroupColumn == "-"){
        return(as_ggplot(text_grob("Please select a Grouping column for this to work", size = 15)))
      }
      
      sdControls = getSD_From_OutcomeDF(dataPlot1)
      
      if(input$outcome_volcano_type == "mean"){
        x_name = "fraction"
      } else if(input$outcome_volcano_type == "log2fraction"){
        x_name = "log2fraction"
      }
      
      ##which ones are non-informative?
      comparisonDF = dplyr::left_join(dataPlot1, sdControls, by = c("Subject","Outcome"))
      comparisonDF = comparisonDF %>% filter(!!as.symbol(x_name) < lower | !!as.symbol(x_name) > upper) %>%
        group_by_at(c("Subject","Outcome",input$GroupColumn)) %>%
        count() %>% filter(n>=input$OutcomeMinimumPerGroup) %>%
        ungroup %>%
        select(Subject, Outcome) %>% distinct()
      ##only keep stuff that is in comparisonDF
      dataPlot1 =  dplyr::inner_join(dataPlot1, comparisonDF, by = c("Subject","Outcome"))
      sdControls = dplyr::inner_join(sdControls, comparisonDF, by = c("Subject","Outcome"))
    } else if(input$OutcomeResolve == "merge non-informative"){
      ##all the aggregation takes place here
      ##assumption is that dataPlot1 already has an initial outcome
      
      
      
      dfCombined = combineOutcomes(dataPlot1)
      
      dfComplete = completeOutcomes(dfCombined)
      
      controls = input$controls
      
      minAlias = 3
      sigLevel = 1
      
      dfComplete = calculateControls(dfComplete, controls)
      
      deviantOutcomes = getDeviantOutcomes(dfComplete, minAlias)
      
      dataPlot1 = markOutcomesAsDone(dataPlot1, deviantOutcomes)
      
      ##adjust Outcomes
      dataPlot1 = changeOutcome(dataPlot1, sigLevel) 
      
      dfRemain = dataPlot1 %>%
        filter(deviant == F) %>%
        combineOutcomes() %>%
        completeOutcomes() %>%
        calculateControls(controls) 
      
      deviantOutcomes = dfRemain %>%
        getDeviantOutcomes(minAlias)
      
      dataPlot1 = markOutcomesAsDone(dataPlot1, deviantOutcomes)
      
      ##adjust outcomes
      sigLevel = 2
      
      ##adjust Outcomes
      dataPlot1 = changeOutcome(dataPlot1, sigLevel) 
      
      dfRemain = dataPlot1 %>%
        filter(deviant == F) %>%
        combineOutcomes() %>%
        completeOutcomes() %>%
        calculateControls(controls) 
      
      deviantOutcomes = dfRemain %>%
        getDeviantOutcomes(minAlias)
      
      dataPlot1 = markOutcomesAsDone(dataPlot1, deviantOutcomes)
      
      groupColumn = get_group_column()
      
      dataPlot1 = dataPlot1 %>% filter(deviant == T) %>%
        group_by(Subject, !!sym(groupColumn), Alias, Outcome) %>%
        summarise(fraction = sum(fraction)) %>%
        ungroup() %>%
        completeOutcomes() %>% 
        ##get the meanControls in there
        group_by(Subject, Outcome) %>% 
        mutate(meanControls = mean(fraction[Alias %in% input$controls])) %>%
        mutate(log2fraction = log2(fraction/meanControls))
      
    }
    end_time = Sys.time()-start_time
    print(paste("redoOutcomes took",end_time))
    
    return(dataPlot1)
  }
  
  
  output$outcomePlot <- renderPlot({
    #req(filter_in_data())
    #req(input$Aliases)
    #req(outcomePlotData)
    ##what is drawn below is what Download PDF saves, nothing of an earlier plot may remain
    plotsForDownload$outcomes <- NULL
    plotsForDownload$outcomeHeatmap <- NULL
    if(is.null(input$controls) | length(input$controls) == 0){
      as_ggplot(text_grob("Please select a control sample on the left", size = 15))
    }else{
      data = outcomePlotData()
      
      #scale data to fraction
      start_time = Sys.time()
      print("outcomePlot")
      if(nrow(data)==0){
        return()
      }
      
      ###not for all needed
      if(input$typePlotOutcome!="XY"){
        end_time = Sys.time()-start_time
        print(paste("half2: outcomePlot",end_time))
        
        dataPlot1 = outcomePlotDataFiltered()
        
        #dataPlot1 = redoOutcomes(dataPlot1)
        
        # Order top outcomes
        #maxSizeString = 50
        #dataNT1TopOutcomes = dataNT1TopOutcomes %>%
        #  mutate(Outcome=stringr::str_trunc(Outcome,maxSizeString))
        #dataPlot1 = dataPlot1 %>%
          #mutate(Outcome=stringr::str_trunc(Outcome,maxSizeString))
        
        #ordered <- unique(dataNT1TopOutcomes$Outcome)
        
        end_time = Sys.time()-start_time
        print(paste("outcomePlot took",end_time))
        
      }
      plots = list()
      if(input$typePlotOutcome=="line"){
        ##get the SDs        
        sdControls = getSD_From_OutcomeDF(dataPlot1)
        
        dataPlot1 = dplyr::left_join(dataPlot1,sdControls, by = c("Subject","Outcome"))
        
        displayName = "Alias"
        if(is_grouped()){
          displayName = get_group_column()
        }
        
        dataPlot1 = dataPlot1 %>% group_by(Outcome) %>%
          mutate(rank = ifelse(fraction<lower | fraction > upper, !!sym(displayName), NA))
        
        
        #outliers = unique(dataPlot1$Alias[!is.na(dataPlot1$rank)])
        #dataPlot1$rank[dataPlot1$Alias %in% outliers] = dataPlot1$Alias[dataPlot1$Alias %in% outliers]
        
        if(is_grouped()){
          
          
          remainder = dataPlot1 |> group_by(Subject, Alias, !!sym(get_group_column())) |> 
            summarise(fraction = 1-sum(fraction)) |>
            mutate(Outcome = "remainder")
          
          dataPlot1 = dataPlot1 %>% bind_rows(remainder)
          
          #adjust the outcomes if multiple subject
          if(length(unique(dataPlot1$Subject)) > 1){
            dataPlot1 = dataPlot1 %>% mutate(Outcome = paste(Subject, Outcome))
          }
          
          ordered = dataPlot1 %>% select(Subject, Outcome, meanControls) %>% distinct() %>% arrange(meanControls)
          dataPlot1$Outcome = factor(dataPlot1$Outcome, levels = ordered$Outcome)
          
          dataPlot1Grouped = dataPlot1 %>% group_by(Subject, Outcome, !!sym(displayName)) %>%
            summarise(meanFraction = mean(fraction), sdFraction = sd(fraction),
                      meanSDmin = meanFraction-sdFraction,
                      meanSDmax = meanFraction+sdFraction) %>%
            #ensure that the minimum is 0
            mutate(meanSDmin = ifelse(meanSDmin<0,NA,meanSDmin))
          
          ##for control samples
          dataPlot1GroupedControl = dataPlot1 %>% 
            filter(Alias %in% input$controls) %>%
            group_by(Subject, Outcome, !!sym(displayName)) %>%
            summarise(meanFraction = mean(fraction), sdFraction = sd(fraction),
                      meanSDmin = meanFraction-sdFraction,
                      meanSDmax = meanFraction+sdFraction) %>%
            #ensure that the minimum is 0
            mutate(meanSDmin = ifelse(meanSDmin<0,0,meanSDmin))
          
          plot <- ggplot(dataPlot1Grouped,aes(x = Outcome, y = meanFraction, group = !!sym(displayName), color = !!sym(displayName))) +
            geom_line(size=0.25, alpha=0.4) +
            geom_point(size=input$OutcomeDotSize, alpha=input$OutcomeAlpha) +
            #geom_errorbar(aes(ymin = meanSDmin, ymax = meanSDmax))+
            geom_ribbon(data = dataPlot1GroupedControl, aes(ymin = meanSDmin, ymax = meanSDmax,
                            ),
                        fill = "darkgrey",
                        linetype = 2, alpha = .6)+
            scale_y_log10() +
            theme_grey()+
            theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
            theme_object()+
            coord_flip()+
            facet_wrap(Subject ~ ., ncol = input$OutcomeNrCols, scales = "free")+
            NULL
          plots[['line']] <- plot
          
          plotsForDownload$outcomes <- plots
          render = grid.arrange(grobs = plots, ncol=1)
          return(render)
        }
        
        #order the outcomes
        ordered = dataPlot1 %>% select(Subject, Outcome, meanControls) %>% distinct() %>% arrange(desc(meanControls))
        
        dataPlot1$Outcome = factor(dataPlot1$Outcome, levels = ordered$Outcome)
        
        
        ##only draw colors if we have something to color
        if(length(na.omit(dataPlot1$rank))>0){
          plot <- ggplot(dataPlot1,aes(x = Outcome, y = fraction, group = Alias, color = rank))
          if(input$OutcomeSize > 0){
            plot <- plot + geom_text_repel(aes(label=rank, color = rank), na.rm = T, size=input$OutcomeSize, position = position_dodge(0.5), max.overlaps = Inf)
          }
        }
        ##if there is no rank, do not use color as rank
        else{
          plot <- ggplot(dataPlot1,aes(x = Outcome, y = fraction, group = Alias, color = Alias))
        }
          #scale_colour_manual()
          plot <- plot + geom_line(size=1.2, alpha=0.4) +
          scale_y_log10() +
          theme_grey() +
          #scale_color_manual(values = colValues) +
          theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
          #ggtitle(paste(Title, "Most frequent outcomes in RVsg_mmNT-1", sep=": ")) +
          theme(plot.title = element_text(hjust = 0.5)) +
          labs(
            x = "Outcome",
            y = "Fraction"
          )
          if(!input$OutcomeLegend){
            plot <- plot + theme(legend.position = "none")
          }
          plots[['line']] <- plot + theme_object()
          
      } else if(input$typePlotOutcome=="volcano"){
        
        ##add the read counts to the Aliases
        total_reads = total_reads()
        if(is_grouped()){
          ##remove the Gene here as it breaks the join
          total_reads = total_reads |> select(-!!sym(get_group_column()))
        }
        ##get the total number of mutagenic reads in
        dataPlot1 = dplyr::left_join(dataPlot1, total_reads, by = c("Subject", "Alias"))
        ##overwrite WT with the counts and not the mutagenic counts
        dataPlot1 = dataPlot1 %>% mutate(counts_mut = ifelse(grepl("WT",Outcome),counts,counts_mut))
        
        ##ensure the outcomes are ordered by abundance
        orderOutcome = dataPlot1 |> select(Outcome, meanControls) %>% distinct() %>% arrange(desc(meanControls))
        dataPlot1$Outcome = factor(dataPlot1$Outcome, levels = unique(orderOutcome$Outcome))
        
        ##set limits for the log2
        dataPlot1 = dataPlot1 %>% mutate(log2fraction = ifelse(log2fraction < (-input$heatmapLimits),-input$heatmapLimits,
                                                               log2fraction))
        dataPlot1 = dataPlot1 %>% mutate(log2fraction = ifelse(log2fraction > (input$heatmapLimits),input$heatmapLimits,
                                                               log2fraction))
        
        sdControls = getSD_From_OutcomeDF(dataPlot1)
        
        if(input$outcome_volcano_type == "mean"){
          x_name = "fraction"
        } else if(input$outcome_volcano_type == "log2fraction"){
          x_name = "log2fraction"
        }
        
        color_column = get_group_column()
        if(!is_grouped()){
          color_column = "Alias"
        }
          plot = ggplot(dataPlot1, aes(x = !!as.symbol(x_name), y = counts_mut, color = !!as.symbol(color_column) )) +
            geom_point(size = input$OutcomeDotSize) +
            geom_vline(aes(xintercept = lower), data = sdControls)+
            geom_vline(aes(xintercept = upper), data = sdControls)+
            scale_y_log10()+
            facet_wrap(Subject ~ Outcome, scales = "free", ncol = input$OutcomeNrCols)+
            theme_object()+
            NULL

        plotsForDownload$outcomes <- list(volcano = plot)
        return(plot)
      } else if(input$typePlotOutcome=="heatmap"){
        values = outcome_heatmap_matrix(dataPlot1, input$heatmapLimits)
        validate(need(nrow(values) >= 2 && ncol(values) >= 2,
                      "A heatmap needs at least two samples and two outcomes."))
        scale = "none"
        if(input$OutcomePCAScale){
          #is that useful?
          scale = "row"
        }
        cex = input$OutcomeSize/4
        ##room for the column names below and the row names on the right
        margins = c(heatmap_margin(colnames(values), cex, input$plotHeight),
                    heatmap_margin(rownames(values), cex, input$plotWidth))
        ##base graphics, so keep the drawing itself for the PDF download
        draw = function(){
          heatmap.2(values, trace = "none",
                    col = rev(colorRampPalette(brewer.pal(11, "RdBu"))(100)),
                    distfun = heatmap_distance,
                    scale = scale,
                    cexRow = cex,
                    cexCol = cex,
                    margins = margins,
                    na.color = "black")
        }
        plot = draw()
        plotsForDownload$outcomeHeatmap <- draw
        return(invisible(plot))
      }else if(input$typePlotOutcome=="pca"){
        if(length(unique(dataPlot1$Subject))>1){
          dataPlot1 = dataPlot1 %>% mutate(Outcome = paste(Outcome, Subject))
        } 
        
        df = dataPlot1 %>% 
          ungroup() %>%
          select (Alias, Outcome, fraction) %>%
          spread(Outcome,fraction) %>%
          as.data.frame()
        rownames(df) = df[,1]
        df = df[,-1]
        df[is.na(df)] <- 0
        pca_res <- prcomp(df, scale. = input$OutcomePCAScale)
        
        dtp <- data.frame('Alias' = rownames(df), pca_res$x[,1:2]) # the first two components are selected (NB: you can also select 3 for 3D plottings or 3+)
        
        if(is_grouped()){
          dfPart = data %>% select(Alias, Subject,!!as.symbol(get_group_column())) %>% distinct(Alias, .keep_all = T)
          dtp = merge(dtp,dfPart,by = "Alias")
          dtp$label = dtp[[get_group_column()]]
          col_column = get_group_column()
        } else{
          dtp$label = dtp$Alias
          col_column = "Alias"
        }
        
        
        plot1 = ggplot(data = dtp,aes_string(x = "PC1", y = "PC2", fill = col_column)) + 
          geom_point(shape = 21, size = input$OutcomeDotSize, stroke = input$OutcomeStrokeSize) +
          geom_text_repel(size = input$OutcomeSize,aes(label = label), max.overlaps = input$pca_max_overlap)+
          #geom_label(size = input$OutcomeSize,aes(label = rownames(df)))+
          theme_minimal()+
          theme(legend.position = "none") +
          theme_object()+
          NULL
        plots[['pca']] = plot1
        fviz = fviz_pca_var(pca_res, col.var = "cos2",
                            gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"), 
                            repel = TRUE # Avoid text overlapping
        )
        plots[['pcaFviz']] = fviz
      } else if(input$typePlotOutcome=="XY"){
        start_time = Sys.time()
        ##get the fraction per type
        ##per Subject/Alias: the same Alias can exist in multiple Subjects
        dataDF = data %>%
          group_by(Subject,Alias,Type) %>%
          count(wt=fraction, name = "fraction")
        test = 1
        dataSpread = dataDF %>%
          spread(Type,fraction)
        
        #add mean homology usage from deletions as needed
        if("mean_homology_deletion" %in% input$controlsY | "mean_homology_deletion" %in% input$controlsX){
          dataDF = data %>%
            filter(Type=="DELETION")%>%
            group_by(Subject,Alias) %>%
            summarise(mean_homology_deletion = weighted.mean(homologyLength,countEvents))
          dataSpread = merge(dataSpread,dataDF,by=c("Subject","Alias"), all.x=T)
        }
        if("mean_homology_TD" %in% input$controlsY | "mean_homology_TD" %in% input$controlsX){
          dataDF = data %>%
            filter(Type=="TANDEMDUPLICATION")%>%
            group_by(Subject,Alias) %>%
            summarise(mean_homology_TD = weighted.mean(homologyLength,countEvents))
          dataSpread = merge(dataSpread,dataDF,by=c("Subject","Alias"), all.x=T)
        }
        
        print(paste("means",Sys.time()-start_time))
        
        ##add the Subject to the label if the same Alias can occur in multiple Subjects
        if(length(unique(dataSpread$Subject)) > 1){
          dataSpread = dataSpread %>% mutate(label = paste(Alias, Subject))
        } else{
          dataSpread = dataSpread %>% mutate(label = Alias)
        }
        
        ##color samples based on SD difference
        dfForOutliers = dataSpread %>%
          filter(Alias %in% input$controls) %>%
          select(!!as.name(input$controlsX)) %>%
          ungroup() %>%
          summarise(avg=mean(!!as.name(input$controlsX),na.rm = T), sd=sd(!!as.name(input$controlsX),na.rm = T))
        
        print(paste("outliers",Sys.time()-start_time))
        
        ##replace sd with 0 as required
        dfForOutliers[is.na(dfForOutliers)] = 0
        
        minValue = dfForOutliers$avg- input$OutcomePartQuartile*dfForOutliers$sd
        maxValue = dfForOutliers$avg+ input$OutcomePartQuartile*dfForOutliers$sd
        print(paste(minValue,maxValue))
        ##only show outliers
        if(input$OutcomeXYoutliers){
          dataSpread = dataSpread %>%
            mutate(rank = ifelse(!!as.name(input$controlsX)<minValue | !!as.name(input$controlsX)>maxValue,label,NA))
        } else {
          ##show all labels
          dataSpread = dataSpread %>%
            mutate(rank = label)
        }
       
        print(paste("mutate outliers",Sys.time()-start_time))
        
        for(controlY in input$controlsY){
          plot = ggplot(dataSpread, aes_string(x=input$controlsX,y=controlY)) +
            geom_point() +
            geom_vline(xintercept = c(minValue,maxValue), linetype="dashed",color="grey")
          ##only draw colors if we have something to color
          if(length(na.omit(dataSpread$rank))>0){
             plot = plot+geom_text_repel(aes(label = rank,color = rank), size = input$OutcomeSize)
          }
          plot = plot +theme_minimal()+
            ggtitle(paste(input$controlsX, controlY))
           if(!input$OutcomeLegend){
             plot <- plot + theme(legend.position = "none")
           }
          plots[[controlY]] <- plot + theme_object()
        }
        end_time = Sys.time()
        print(paste("outcomeXY ",end_time-start_time, "seconds"))
      } else if(input$typePlotOutcome=="umap"){
        
        dfTest = getUMAPDataDF()
        if(input$OutcomeUmapLabels){
          dfTest = dfTest %>% group_by_at(c("Subject",get_group_column())) %>%
            mutate(displayLabel = ifelse(row_number() == 1,label,NA))
        } else{
          dfTest = dfTest %>% mutate(displayLabel = label)
        }
        
        plot = ggplot(dfTest,aes(x=X2,y=X1, fill = label))+
          geom_point(shape=21, size = input$OutcomeDotSize, stroke = input$OutcomeStrokeSize,
                     alpha = input$OutcomeAlpha) +
          theme_minimal() +
          theme_object()+
          NULL
        if(input$OutcomeSize>0){
          plot <- plot + geom_text_repel(size = input$OutcomeSize,aes(label = displayLabel), max.overlaps = Inf)
        }
        if(!input$OutcomeLegend){
          plot <- plot + theme(legend.position = "none")
        }
        plot = plot + facet_wrap(Subject ~ ., scales = "free", ncol = input$OutcomeNrCols)
        
        plots[['umap']] <- plot
      }
      plotsForDownload$outcomes <- plots
      grid.arrange(grobs = plots, ncol=1)
    }
    
  })
  
  is_outlier <- function(x) {
    return(x < quantile(x, 0.25) - 1.5 * IQR(x) | x > quantile(x, 0.75) + 1.5 * IQR(x))
  }
  
  output$tornadoPlotFI <- renderPlot({
      req(filter_in_data())
      req(input$yaxis)
      req(input$Aliases)
      req(d_xminmaxRange())
      #speedup multigroup order is lagging behind Aliases
      if(length(input$Aliases) != length(input$multiGroupOrder)){
        return()
      }
      el = filter_in_data()
      if(!"isFirstHit" %in% colnames(el)){
        plots = list()
        plot = text_grob(paste("Columns with specific information is missing from your data that prevents showing Templated Insertions. \nYou need to rerun SIQ as some columns were stripped from your data."), size = 15)
        plots[["empty"]] = plot
        return(grid.arrange(grobs=plots, ncol=1))
      }
      el = el[el$Type=="TINS" | el$Type == "DELINS",]
      plots=list()
      el$junction = el$isFirstHit
      
      el$junction = gsub("rc","",el$junction)
      el$junction = gsub("<0L>","L",el$junction)
      el$junction = gsub("<R0>","R",el$junction)
      el$junction = gsub("<","",el$junction)
      el$junction = gsub(">","",el$junction)
      el$junctionType = "FW"
      el$junctionType[grep("rc",el$isFirstHit)] <- "RC"
      
      #set the positions and length
      el$position = el$getFirstPos
      el$length = el$isGetLargestMatch
      
      #change positions and junctions as required
      if(input$posTINS == "relative to reference"){
        el = el %>% mutate(position =
                             case_when(junction == "L" ~ isStartPosRel, 
                                       junction == "R"  ~ isStartPosRel,
                                       TRUE ~ position)
        )
        el$junction[el$junction=="L" | el$junction=="R"] <- "ref"
      }
      ##added plot based on secondary Type
      el = el %>% mutate(SecondaryTypeHit = paste(SecondaryType,junction,sep = "_"))
      elCount = el %>% filter(Type == "DELINS" | Type == "TINS") %>% group_by(Subject, Alias) %>% count(SecondaryTypeHit,wt=fraction)
      plotBars = ggplot(elCount, aes(x = Alias, y=n, fill = SecondaryTypeHit)) + geom_bar(stat = "identity") + 
        facet_grid(~Subject, scales = "free_x", space = "free_x") +
        scale_fill_viridis_d() + 
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
        theme_object() +
        NULL
      
      plots[['bars']] = plotBars
      
      #drop delins
      el = el[el$Type=="TINS",]
      
      
      
      junctions = unique(el$junction)
      counts = el %>% group_by(Subject,Alias,junction) %>% count(wt=fraction)
      ymax=-1
      if(input$yaxisTINS == "max of plots"){
        ymax = max(counts$n)
      }
      
      
      
      ##one row per Subject/Alias: the same Alias can exist in multiple Subjects
      aliasSubjects = filter_in_data() %>% ungroup() %>% select(Subject, Alias) %>% distinct()
      multiSubject = length(unique(aliasSubjects$Subject)) > 1
      for(subject in sort(unique(aliasSubjects$Subject))){
        for(alias in intersect(input$multiGroupOrder, aliasSubjects$Alias[aliasSubjects$Subject == subject])){
          for(junction in junctions){
            if(input$yaxisTINS == "max of junction"){
              ymax = max(counts$n[counts$junction == junction])
            }
            xmin = min(el$position[el$junction == junction])-20
            xmax = max(el$position[el$junction == junction])+20

            dfSub = el[el$Subject == subject & el$Alias ==alias & el$junction == junction,]
            label = if(multiSubject) paste(alias, subject) else alias
            if(nrow(dfSub)>0){
              plot = tornadoPlatFlankInsert(dfSub,ymax, xmin, xmax, sortType = input$sortTypeTI)
              if(multiSubject){
                plot = plot + ggtitle(paste(label, " ", junction))
              }
            }else{
              plot = text_grob(paste(label,"\nNO DATA"), size = 10)
            }
            plots[[paste0(subject,alias,junction)]] <- plot
          }
        }
      }
      plotsForDownload$tornadoTI <- plots
      plotsForDownload$tornadoTIcols <- length(junctions)
      grid.arrange(grobs=plots, ncol=length(junctions))
  })
  
  tornadoPlatFlankInsert <- function(df, ymax, xmin, xmax, sortType = "Start postion"){
    junction = unique(df$junction)
    title = paste(unique(df$Alias)," ",junction)
    
    if(sortType == "Start position"){
      df <- df[order(-df$position, -df$length), ]
    } else if(sortType == "End position"){
      df <- df[order(-(df$position+df$length), -df$length), ]
    }
    
    df$y_end = cumsum(df$fraction)
    df$y_start = df$y_end - df$fraction
    
    plot <- ggplot(df) + 
      geom_rect(aes(xmin=position,xmax=position+length,ymin=y_start,ymax=y_end, fill=junctionType))+
      ggtitle(title) +
      theme_object()+
      NULL
    
    if(ymax!=-1){
      plot <- plot + ylim(c(0,ymax))
    }
    if(junction=="L"){
        #xmax before xmin otherwise it break!
        plot <- plot + scale_x_reverse(lim = c(xmax,xmin))
    }else{
      if(xmin!=-1 & xmax!=-1){
        plot <- plot + xlim(c(xmin,xmax))
      }
    }
    plot <- plot +
      theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
            legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title=element_blank(), legend.title = element_text(size = 10))
    
    return(plot)
  }
  
  tornadoPlotData <- reactive({
    req(filter_in_data())
    #speedup multigroup order is lagging behind Aliases
    if(length(input$Aliases) != length(input$multiGroupOrder)){
      return()
    }
    el = filter_in_data()
    if(nrow(el) == 0){
      return()
    }

    ## Reference rows (countEvents==0 WT, e.g. from a dummy Barcode) have NA fractions
    ## and are stripped by tornadoplot() anyway – remove them here so they cannot
    ## corrupt sum(fraction) and cumsum(yheight) for the groups they belong to.
    el = el %>% filter(Type != "Reference")
    if(nrow(el) == 0){
      return()
    }

    print("start: tornadoPlotData")
    start_time = Sys.time()
    

    ##identical events from different samples in one tornado have to be merged later on
    needsMerge = FALSE
    ##respect the grouping if selected
    if(is_grouped()){
      ##each Alias already sums to 1 (pre_pre_filter_in_data), which also averages files that
      ##share an Alias. A group holds several Aliases, so its fraction is the mean over them,
      ##not their sum (which matters when the y-axis is not scaled to 1)
      el = el %>% group_by(Subject, !!as.name(input$GroupColumn)) %>%
        mutate(nAliasesGroup = n_distinct(Alias)) %>% ungroup()
      needsMerge = any(el$nAliasesGroup > 1)
      el = el %>% mutate(Alias = !!as.name(input$GroupColumn)) %>%
        filter(countEvents > 0) %>%
        mutate(fraction = fraction / nAliasesGroup)
    }
    ##files that share an Alias: totalFraction is then the number of files (it is set before
    ##any filtering, in pre_pre_filter_in_data); the margin ignores rounding in a single file
    needsMerge = needsMerge || any(el$totalFraction > 1.0001, na.rm = TRUE)
    
    # FIX this 100 limit
    subjectAliasList = el %>% select(Subject,Alias) %>% distinct() %>% ungroup()
    if(nrow(subjectAliasList) > MAXTORNADOS){
      subjectAliasListSub = subjectAliasList %>% slice_head(n = MAXTORNADOS)
      el = el %>% filter(Subject %in% subjectAliasListSub$Subject, Alias %in% subjectAliasListSub$Alias)
    }
    
    el = applyColor(el)
    if(input$yaxis == 1 & input$YaxisValue != "#Reads"){
      el = el %>%
        group_by(Alias, Subject) %>%
        mutate (fraction = fraction/sum(fraction))
    } else if(input$YaxisValue == "#Reads"){
      el = el %>% ungroup() %>% mutate(fraction = countEvents)
    }
    newdata = renewPlotData(el)
    
    end_time = Sys.time()-start_time
    print(paste("half: tornadoPlotData",end_time))
    
    ##this code compresses events that are the same, but come from different files
    ##into a single event
    ##this expensive call is usually not needed, but sometimes it is (see needsMerge)
    if(needsMerge){
      newdata = newdata %>% group_by(across(c(-yheight, -countEvents))) %>%
        summarise(yheight = sum(yheight), countEvents = sum(countEvents))
    }
    
    end_time = Sys.time()-start_time
    print(paste("half2: tornadoPlotData",end_time))
    
    
    sortType = input$Sort
    
    newdata$y.start <- 0
    newdata$y.end <- 0
    yoffset = 0
    #get the right column
    newdata$closestto0[abs(newdata$start.points)<=abs(newdata$end.points)] = newdata$start.points[abs(newdata$start.points)<=abs(newdata$end.points)]
    newdata$closestto0[abs(newdata$start.points)>abs(newdata$end.points)] = newdata$end.points[abs(newdata$start.points)>abs(newdata$end.points)]
    #sorting
    if(sortType == "Start position"){
      newdata <- newdata[order(newdata$start.points, -newdata$size,newdata$typeOrig), ]
    } else if(sortType == "End position"){
      newdata <- newdata[order(-newdata$end.points, -newdata$size,newdata$typeOrig), ]
    } else if(sortType == "Mid position"){
      newdata$middle = (newdata$end.points + newdata$start.points)/2
      newdata <- newdata[order(newdata$middle, -newdata$size,newdata$typeOrig), ]
    } else if(sortType == "Closest position"){
      newdata <- newdata[order(-newdata$closestto0, -newdata$size,newdata$typeOrig), ]
    }
    else if(sortType == "Size"){
      newdata <- newdata[order(-newdata$size, newdata$typeOrig, newdata$start.points), ] 
    } else if(sortType == "Type"){
      ##added this merge to allow the Type to be influenced by the order of the types
      newdata = merge(newdata, hardcodedTypesDF(), by.x ="typeOrig", by.y = "Type")
      newdata$Text = factor(newdata$Text, levels = rev(input$multiType$order))
      newdata <- newdata[order(newdata$Text,-newdata$size, newdata$start.points), ] 
    } else if(sortType == "Type and homology"){
      ##added this merge to allow the Type to be influenced by the order of the types
      newdata = merge(newdata, hardcodedTypesDF(), by.x ="typeOrig", by.y = "Type")
      newdata$Text = factor(newdata$Text, levels = rev(input$multiType$order))
      ##add sort on homology
      newdata <- newdata[order(newdata$Text, newdata$homology,-newdata$size, newdata$start.points), ] 
    }
    
    newdata = newdata %>% group_by(Alias, Subject) %>% mutate(y.end = cumsum(yheight), y.start = y.end-yheight)
    
    ##added this for hover later
    if(length(unique(newdata$Subject)) > 1){
      newdata <- newdata %>% mutate(SubjectAlias = paste(Subject, Alias, sep = " - "))
    }
    else{
      ##keep it as Alias to ensure it can still be sorted
      newdata <- newdata %>% mutate(SubjectAlias = Alias)
    }
    end_time = Sys.time()-start_time
    print(paste("end: tornadoPlotData",end_time))
    
    newdata
  })
  
  output$subjectPlot <- renderPlot({
    req(tornadoPlotData())
    req(input$yaxis)
    #req(input$Aliases)
    req(d_xminmaxRange())
    start_time = Sys.time()
    #speedup multigroup order is lagging behind Aliases
    if(length(input$Aliases) != length(input$multiGroupOrder)){
      return()
    }
    if(debug){
      print("subjectPlot renderPlot")
      print(Sys.time())
    }
    plot.data = tornadoPlotData()
    
    end_time = Sys.time()-start_time
    print(paste("half: subjectPlot",end_time))
    
    
    ##recalculate the frequencies here:
    ### done
    if(input$yaxis == "not set"){
      ymaxInput = input$yaxis
    }
    else if(input$yaxis =="1"){
      ymaxInput = 1
    }
    else{
      #get the maximum ymax value
      testDF = plot.data %>% group_by(code) %>% summarise(total = sum(yheight))
      yAllMax = max(testDF$total)
      ymaxInput = yAllMax
    }
    end_time = Sys.time()-start_time
    print(paste("half2: subjectPlot",end_time))
    
        
    newdata <- plot.data
    if(nrow(newdata)>0){
      ##ensure the factor is from the grouping column if that is set
      if(is_grouped()){
        newdata$Alias = factor(newdata$Alias, levels = input$multiGroupReplicateOrder)
      } else{
        newdata$Alias = factor(newdata$Alias, levels = input$multiGroupOrder)
      }
        plot = tornadoplot(newdata, ymax = ymaxInput, xmin = d_xminmaxRange()[1],
                             xmax = d_xminmaxRange()[2],
                             Type = input$Type)
    }
    end_time = Sys.time()-start_time
    print(paste("half3: subjectPlot",end_time))
    plotsForDownload$tornados <- plot
    end_time = Sys.time()-start_time
    print(paste("end: subjectPlot",end_time))
    
    plot
  })
  
  output$exportheatmapEnd = pdf_download_handler(
    filename = function() {export_filename("plotsHeatmapEnds.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$heatmapEnds)){
        #fixed cols and rows for now
        size = plotsForDownload$heatmapEnds_size
        ggsave(file, arrangeGrob(grobs=plotsForDownload$heatmapEnds, ncol=2, nrow = 1, widths = size$widths),height=input$plotHeight/72, width=size$width/72,limitsize = FALSE, device = "pdf")

      }
    }
  )
  
  output$exportSizeDiff = pdf_download_handler(
    filename = function() {export_filename("plotsSizeDiff.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$sizeDiffs)){
        ggsave(file, plotsForDownload$sizeDiffs,height=input$plotHeight/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")
        
      }
    }
  )
  output$exportSNVs = pdf_download_handler(
    filename = function() {export_filename("plotsSNVs.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$snvs)){
        if(input$sepBySubject == "Combined plot"){
          ggsave(file, plotsForDownload$snvs,height=input$plotHeight/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")
        }
        else{
          nrow = length(plotsForDownload$snvs)
          #print(nrow)
          ggsave(file, arrangeGrob(grobs=plotsForDownload$snvs, ncol=1, nrow = nrow),height=(nrow*input$plotHeight)/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")
        }
        
      }
    }
  )
  output$exportTarget = pdf_download_handler(
    filename = function() {export_filename("plotsTarget.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$target)){
        plots = length(input$multiGroupOrder)
        if(is_grouped()){
          plots = length(input$multiGroupReplicateOrder)
        }
        ggsave(file, arrangeGrob(grobs=plotsForDownload$target, ncol=1, nrow = plots),height=(plots*input$plotHeight)/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")  
      }
    }
  )
  
  
  output$exportSize = pdf_download_handler(
    filename = function() {export_filename("plotsSize.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$size)){
        #print(paste("height: ",input$plotHeight/72))
        #print(paste("width: ",input$plotWidth/72))
        ggsave(file, plotsForDownload$size,height=input$plotHeight/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")
        
      }
    }
  )
  output$exportType = pdf_download_handler(
    filename = function() {export_filename("plotsType.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$types)){
        ggsave(file, plotsForDownload$types[["type"]],height=input$plotHeight/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")
      }
    }
  )
  output$exportOutcome = pdf_download_handler(
    filename = function() {export_filename("plotsOutcome.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$outcomeHeatmap)){
        save_drawing(file, plotsForDownload$outcomeHeatmap, input$plotWidth, input$plotHeight)
      } else if(!is.null(plotsForDownload$outcomes)){
        nrow = length(plotsForDownload$outcomes)
        ncol = 1
        height = nrow*input$plotHeight/72
        width = input$plotWidth/72
        useMatrix = matrix(1:(nrow*ncol),nrow=nrow,ncol = ncol, byrow=TRUE)
        ggsave(file, arrangeGrob(grobs=plotsForDownload$outcomes, ncol=ncol, nrow = nrow, layout_matrix = useMatrix),height=height, width = width,limitsize = FALSE, device = "pdf")
      }
    }
  )
  
  output$exportHom = pdf_download_handler(
    filename = function() {export_filename("plotsHom.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$homs)){
        ggsave(file, plotsForDownload$homs,height=input$plotHeight/72, width=input$plotWidth/72, limitsize = FALSE)
      }
    }
  )
  
  output$export1bpInsertion = pdf_download_handler(
    filename = function() {export_filename("plots1bpInsertion.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$plot1bpInsertion)){
        ggsave(file, plotsForDownload$plot1bpInsertion,height=input$plotHeight/72, width=input$plotWidth/72, limitsize = FALSE)
      }
    }
  )
  
  output$export = pdf_download_handler(
    filename = function() {export_filename("plotsTornado.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$tornados)){
        parts = plotsForDownload$tornados$data %>% select(Alias, Subject) %>% distinct() %>% nrow
        ncol = input$nrCols
        nrow = ceiling(parts/ncol)
        height = nrow*input$plotHeight/72
        width = input$plotWidth/72
        ggsave(file, plotsForDownload$tornados,height=height, width=width,limitsize = FALSE, device = "pdf")  
      }
    }
  )
  output$exportAlleles = pdf_download_handler(
    filename = function() {export_filename("plotsAlleles.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$alleles)){
        parts = length(plotsForDownload$alleles)
        height = parts*input$plotHeight/72
        width = input$plotWidth/72
        ggsave(file, arrangeGrob(grobs=plotsForDownload$alleles, ncol=1, nrow=parts), height=height, width = width,limitsize = FALSE, device = "pdf")
      }
    }
  )
  
  output$exportTI = pdf_download_handler(
    filename = function() {export_filename("plotsTornadoTI.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$tornadoTI)){
        nrow = ceiling(length(plotsForDownload$tornadoTI)/plotsForDownload$tornadoTIcols)
        ncol = plotsForDownload$tornadoTIcols
        height = nrow*input$plotHeight/72
        width = input$plotWidth/72
        useMatrix = matrix(1:(nrow*ncol),nrow=nrow,ncol = ncol, byrow=TRUE)
        ggsave(file, arrangeGrob(grobs=plotsForDownload$tornadoTI, ncol=ncol, nrow = nrow, layout_matrix = useMatrix),height=height, width = width,limitsize = FALSE, device = "pdf")
      }
    }
  )
  
  output$exportSampleInfo = pdf_download_handler(
    filename = function() {export_filename("SIQ_SampleInfo.pdf")},
    content = function(file) {
      if(!is.null(plotsForDownload$samples)){
        if(!is.null(in_stat())){
          plots = 3
          ggsave(file, arrangeGrob(grobs=plotsForDownload$samples, ncol=1, nrow = plots),height=(plots*input$plotHeight)/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")  
        } else{
          plots = 1
          ggsave(file, plotsForDownload$samples,height=input$plotHeight/72, width=input$plotWidth/72,limitsize = FALSE, device = "pdf")  
        }
      }
    }
  )
  
  output$allele_data <- DT::renderDataTable({
    req(allelePlotData())
    el = allelePlotData()
    colnames = c("OutcomeText", "insertion", "Outcome", "Alias", "fraction")
    
    if(length(unique(el$Subject))>1){
      colnames = c("Subject", colnames)
    }
    
    el = el %>% select_at(colnames)
    el = el %>% mutate(insertion = ifelse(nchar(insertion)<60, insertion, paste(nchar(insertion),"bp")))
    
    ##summarise same events for spread
    el = el %>% group_by_at(vars(-fraction)) %>% summarise(fraction = sum(fraction)) %>% ungroup()
    
    el = el %>%
      mutate(fraction = round(fraction,input$alleleDecimals)) %>%
      spread(key = Alias, value = fraction)
    
    if(input$alleleTopOutcomesChoice == "Total"){
      if("Subject" %in% colnames(el)){
        el = el %>% mutate(Total = rowSums(select_if(., is.numeric), na.rm = T)) %>% arrange(Subject, desc(Total)) %>% select(-Total)
      } else{
        el = el %>% mutate(Total = rowSums(select_if(., is.numeric), na.rm = T)) %>% arrange(desc(Total)) %>% select(-Total)
      }
    } else {
      input$alleleTopOutcomesSample
      if("Subject" %in% colnames(el)){
        el = el %>% arrange(Subject, desc(!!as.name(input$alleleTopOutcomesSample)))
      } else{
        el = el %>% arrange(desc(!!as.name(input$alleleTopOutcomesSample)))
      }
    }
    
    dt = DT::datatable(el,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      #columnDefs = list(list( targets = target, width = '600px')),
      #scrollX = TRUE,
      dom = 'tB',
      buttons = c('copy', 'excelHtml5')
    ))
    dt %>% formatStyle(names(el),"white-space"="nowrap")
  })
  
  
  output$plot_1bp_data <- DT::renderDataTable({
    req(filter_in_data())
    data = filter_in_data()
    df = get1bpinsertion_data(data)
    
    ##round
    df <- df %>% mutate(across(where(is.numeric), round, 8))
    
    if(is_grouped()){
      if("sdpos" %in% colnames(df)){
        df <- df %>% select(-sdpos)
      }
      values_from_columns = c("mean", "sd","samples")
      names_glue = "{insertion}_{.value}"
    } else{
      values_from_columns = c("total")
      names_glue = NULL
    }
      
    df = df %>% pivot_wider(names_from = insertion, values_from = values_from_columns, 
                                                   names_glue = names_glue,
                                                   names_vary = "slowest")
    
    dt = DT::datatable(df,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      dom = 'tB',
      buttons = c('copy', 'excelHtml5')
    ))
    dt 
  })
  
  
  ## dispay table for the homology
  output$plot_hom_data <- DT::renderDataTable({
    req(homologyData())
    ##get and round the data to 8 decimals
    df = homologyData() %>% 
      mutate(across(where(is.numeric), round, 8))
      
    
    if(!is_grouped()){
      dfSpread = df %>% 
        select(-n) %>%
        pivot_wider(names_from = Alias, values_from = fraction, values_fill = 0)
    } else{
      if("sdpos" %in% colnames(df)){
        df <- df %>% select(-sdpos)
      }
      values_from_columns = c("mean", "sd","samples")
      names_glue = paste0("{",get_group_column(),"}_{.value}")
      df[[get_group_column()]] = factor(df[[get_group_column()]], levels = input$multiGroupReplicateOrder)
      dfSpread = df %>% pivot_wider(names_from = get_group_column(), values_from = values_from_columns, 
                         names_glue = names_glue,
                         names_vary = "slowest",
                         names_sort = FALSE,
                         names_expand = TRUE)
    }
    
    dt = DT::datatable(dfSpread,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      dom = 'tB',
      buttons = c('copy', 'excelHtml5')
    ))
    dt 
  })
  
  ##outcome data table
  output$outcome_data <- DT::renderDataTable({
    req(getUMAPDataDF())
    df = getUMAPDataDF()
    
    dt = DT::datatable(df,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      dom = 'tB',
      buttons = c('copy', 'excelHtml5')
    ))
  })
  
  ##type data table
  output$plot1_data <- DT::renderDataTable({
    req(filter_in_data())
    el = filter_in_data()
    
    group_names = c("Alias","Subject")
    if(input$GroupColumn != "-")  {
      group_names = c(input$GroupColumn, group_names)
    }
    
    if(input$datatableFraction == "relative"){
      countDF = el %>% group_by_at(group_names) %>%  
        dplyr::count(Type = Type, wt = fraction, .drop = FALSE)
      
      ##for relative recalculate the fractions
      if(input$fraction=="relative"){
        countDF = countDF %>%
          mutate(n = n/sum(n))
      }
    }
    ##show the actual read counts
    else if(input$datatableFraction == "absolute"){
      countDF = el %>% 
        group_by_at(group_names) %>%  
        dplyr::count(Type = Type, wt = countEvents, .drop = FALSE) 
    }
    ##remove the Reference type (used for alleles)
    countDF = countDF %>% 
      filter(Type != "Reference")
    
    names_glue = NULL
    values_from_columns = c("n")
    
    if(input$datatableGrouped == "by Group"){
      group_by_name = c(input$GroupColumn, "Subject","Type")
      group_by_complete = c("Subject","Type","Alias")
      countDF = countDF %>% as.data.frame() %>%
        group_by_at(input$GroupColumn) %>%
        complete(Subject,Type, Alias, fill = list(n = 0)) %>%
        group_by_at(group_by_name) %>%
        summarise(mean = mean(n, na.rm=T), sd = sd(n, na.rm=T), samples = n())
      ##these are for the spread later
      values_from_columns = c("mean","sd","samples")
      names_glue = "{Type}_{.value}"
    }
    
    ##spread for viewing
    if(is_grouped()){
      countDF[[input$GroupColumn]] = factor(countDF[[input$GroupColumn]], levels = input$multiGroupReplicateOrder)
    }
    countDFSpread = countDF %>% pivot_wider(names_from = Type, values_from = values_from_columns, 
                                            names_glue = names_glue,
                                            names_vary = "slowest",
                                            names_sort = FALSE,
                                            names_expand = TRUE
                                            )
    if(is_grouped()){
      countDFSpread = countDFSpread %>% arrange(.data[[input$GroupColumn]])
    }
    columns = ncol(countDFSpread)
    
    ##round the numbers because the table will get too large otherwise
    if(input$datatableFraction == "relative"){
      countDFSpread <- countDFSpread %>% mutate(across(where(is.numeric), round, 8))
    }
    
    dt = DT::datatable(countDFSpread,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      dom = 'tB',
      buttons = c('copy', 'excelHtml5')
    ))
    dt 
  })
  
  ## type plot
  output$typePlot <- renderPlot({
    req(filter_in_data())
    req(input$Aliases)
    
    el = filter_in_data()
    ##remove the refs from here
    el = el %>% filter(Type != "Reference")
    
    if(nrow(el) == 0){
      return()
    }
    
    plot = typeplot(el, types = input$Types, fraction = input$fraction)
    #plot <- plot + coord_flip()
    plots=list()
    plots[["type"]] <- plot
    plotsForDownload$types <- plots
    plot
  })
  
  homologyData <- reactive({
    req(filter_in_data())
    
    df = filter_in_data()
    group_columns = c("Alias", "Subject")
    if(is_grouped()){
      group_columns = c(group_columns,get_group_column())
    }
    
    test = df %>% filter(Type == "DELETION" | Type == "TANDEMDUPLICATION") %>% 
      group_by_at(group_columns) %>% 
      dplyr::count(homologyLength = homologyLength, wt = countEvents) %>%   
      mutate(fraction = n / sum(n))
    
    if(is_grouped()){
      columns = c("Subject","homologyLength",get_group_column())
      group_now_sd_pos = c("Subject",get_group_column())
      test = test %>% group_by_at(group_now_sd_pos) %>%
        ##ensure all values are filled in when absent
        complete(Alias, homologyLength, fill = list(fraction = 0, n = 0)) %>%
        group_by_at(columns) %>%
        summarise(mean = mean(fraction), sd = sd(fraction), samples = n()) %>%
        ungroup() %>%
        group_by_at(group_now_sd_pos) %>%
        arrange(homologyLength) %>%
        mutate(sdpos = cumsum(mean))
      
      ##ensure grouped column is now a factor
      ##perhaps this slows down too much here?
      test[[get_group_column()]] = factor(test[[get_group_column()]], levels = input$multiGroupReplicateOrder)
    }
    
    test
  })
  
  #homology plot call
  output$homPlot <- renderPlot({
    req(filter_in_data())
    el = filter_in_data()
    ##now use this data instead
    ##also add a datatable
    dfTest = homologyData()
    
    if(!is_grouped()){
      dfTest$Alias = factor(dfTest$Alias, levels = input$multiGroupOrder)
      x_axis = "Alias"
      y_axis = "fraction"
    } else{
      x_axis = get_group_column()
      y_axis = "mean"
    }
    
    dfTest$homologyLength <- factor(dfTest$homologyLength, levels = unique(sort(dfTest$homologyLength)))
    
    ##get the colors correct, also if there are missing values in homologyLength
    getPalette = colorRampPalette(brewer.pal(9, "PuBu"), bias = 1.5)
    colourCount2 = max(as.numeric(levels(dfTest$homologyLength)),na.rm = T)
    colValues = getPalette(colourCount2+1)
    colValues = setNames(colValues,0:colourCount2)
    
    p = ggplot(dfTest, aes(x=!!as.symbol(x_axis), y=!!as.symbol(y_axis), fill=homologyLength))
    p <- p + geom_bar(stat="identity",position = position_stack(reverse = TRUE))
    
    if(is_grouped()){
      ##add error bars
      p = p + geom_errorbar(aes(ymin=sdpos-sd, ymax=sdpos+sd), width=.2, stat = "identity") 
    }
    
    p<- p +scale_fill_manual(values = colValues)
    #get the names of the types displayed
    typesInData = intersect(c("DELETION", "TANDEMDUPLICATION"),unique(el$Type))
    hdDF = hardcodedTypesDF() %>% filter(Type %in% typesInData)
    names = paste("Type(s) in plot:",paste(hdDF$Text, collapse=", "))
    
    p<- p + 
      ggtitle(names) +
      theme_object()+
      NULL
    if(input$facet_wrap == TRUE){
      p<- p + facet_grid(~Subject, scales = "free_x", space = "free_x")
    }
    ###save for the PDF export
    plotsForDownload$homs = p
    return(p)
  })
  
  #homology plot call
  output$homInsPlot <- renderPlot({
    req(input$homRange)
    req(filter_in_data())
    el = filter_in_data()
    el = el[el$homologyLength>=input$homRange,]
    el$Alias = factor(el$Alias, levels = input$multiGroupOrder)
    plot = homplot(el, flipped = TRUE, types = c("DELETION","INSERTION"), fraction = input$display)
    plots=list()
    plots[["hom"]] <- plot
    #plotsForDownload$homsIns <- plots
    plot
  })
  
  
  
  #sizeDiffPlot calls
  output$sizeDiffPlot <- renderPlot({
    req(input$fractionSizeDiff)
    el = filter_in_data()
    el$Alias = factor(el$Alias, levels = input$multiGroupOrder)
    plot = sizeDiffPlot(el, xmin = input$xminmaxRangeSizeDiff[1], xmax = input$xminmaxRangeSizeDiff[2], colors = input$colors, fraction = input$fractionSizeDiff)
    plotsForDownload$sizeDiffs <- plot
    plot
  })
  
  ##deprecated
  output$sizePlot <- renderPlot({
    req(input$Column)
    req(input$fractionSize)
    if(input$TypePlot == "kernel_density"){
      return(sizePlot2())
    }
    
    el = filter_in_data()
    el$Alias = factor(el$Alias, levels = input$multiGroupOrder)
    plot = sizePlot(el, column = input$Column, fraction = input$fractionSize, ymin = input$ymaxsize[1], ymax = input$ymaxsize[2], useylimit = input$ymaxRangeDiffLimitaxis)
    plotsForDownload$size = plot 
    plot
  })
  
  
  sizePlot2 <- reactive({
    req(filter_in_data())
    el = filter_in_data()
    
    ##make x-axis label
    xlab = "Deletion size"
    ##adjust data if needed
    if(input$Column == "deletion+inserts"){
      el = el %>% mutate(delSize = insSize-delSize)
      if(min(el$delSize) < 0){
        xlab = "insert size - deletion size ( < 0 is deletion )"
      }
    }
    ##overwrite delSize
    else if(input$Column == "inserts"){
      el = el %>% mutate(delSize = insSize)
      xlab = "Insert size"
    }
    
    ##first adjust the fractions to 1
    el = el %>% group_by(Subject, Alias) %>% mutate(fraction = fraction/sum(fraction)) %>% ungroup()
    
    
    
    ##preprocess the data first
    color_by = "Alias"
    if(is_grouped()){
      color_by = get_group_column()
      ##adjust the fraction per group
      select_by = c("Subject",color_by,"Alias")
      group_by = c("Subject",color_by)
      ##get the total number of Aliases per group
      elTotal = el %>% select_at(select_by) %>% distinct() %>% 
        group_by_at(group_by) %>% summarise(total = n())
      
      ##get that into the DF and divide the fractions
      el = dplyr::left_join(el, elTotal, by = group_by) %>%
        mutate(fraction = fraction/total)
    }

    ##should we also group the data beforehand?
    if(input$group_first){
      el = el %>% group_by_at(c("Subject",color_by,"delSize")) %>%
        summarise(fraction = sum(fraction))
    }
    
    ##just start here
    p4 <- ggplot(el, aes(x = delSize, color = !!as.symbol(color_by), fill = !!as.symbol(color_by), weight = fraction)) +
      geom_density(alpha = 0.5) +
      labs(x = xlab, y = "Density") +
      theme_minimal() +
      theme_object()+
      NULL
    
    ##separate targets?
    split_alias = input$split_alias
    ##overwrite the split in Alias if this is a grouped view
    if(is_grouped()){
      split_alias = F
    }
    if(input$split_alias & input$facet_wrap){
      p4 <- p4 + facet_wrap(Subject~Alias, ncol = 1, scales = "free_y")
    }
    else if(input$split_alias){
      p4 <- p4 + facet_wrap(~Alias, ncol = 1, scales = "free_y")
    }
    else if(input$facet_wrap){
      p4 <- p4 + facet_wrap(~Subject, ncol = 1, scales = "free_y")
    }
    
    ##also make it available for download
    plotsForDownload$size = p4 
    p4
  })
  
  
  
  output$corPlot <- renderPlot({
    req(filter_in_data())
    req(input$Aliases)
    
    el = filter_in_data()
    el = el[el$Alias %in% input$Aliases,]
    corPlot(el)
  })
  output$statPlot <- renderPlot({
    req(filter_in_data())
    
    #speedup multigroup order is lagging behind Aliases
    if(length(input$Aliases) != length(input$multiGroupOrder)){
      return()
    }
    plots=list()
    
    ## to plot at least something if the stats df is not present
    if(is.null(in_stat())){
      ##sample information is only stored in the 'Information' sheet of SIQ .xlsx files
      if(input$data_input == 2 && !is.null(upload_file()$name) && grepl("\\.txt$", upload_file()$name, ignore.case = TRUE)){
        plotsForDownload$samples = NULL
        return(as_ggplot(text_grob("Sample information is not available for .txt files.\nUpload the SIQ .xlsx file (with an 'Information' sheet) to see this.", size = 15)))
      }
      el = filter_in_data()
      testDF = el %>% group_by(Subject, Alias) %>% dplyr::count(wt=countEvents)
      
      AliasSubject = getAliasSubjectDF(in_stat(),input$multiGroupOrder)
      AliasSubject = AliasSubject[AliasSubject$Subject %in% input$Subject,]
      testDF = merge(AliasSubject,testDF,by = c("Alias","Subject"),all.x=T)

      ##e.g. when the Alias column was overwritten, the raw data Aliases do not match the selection
      if(nrow(testDF) == 0){
        plotsForDownload$samples = NULL
        return(as_ggplot(text_grob("Sample information is not available for the selected samples.\nUpload the SIQ .xlsx file (with an 'Information' sheet) to see this.", size = 15)))
      }

      testDF$Alias = factor(testDF$Alias, levels = union(input$multiGroupOrder,testDF$Alias))
      
      plot <- ggplot(testDF, aes(x=Alias, y=n)) + geom_bar(stat = "identity") +
        geom_hline(yintercept=d_minEvents(), color = "red")+
        theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
              legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title.x=element_blank(), legend.title = element_text(size = 10))+
        ylab("CountEvents") +
        theme_object() +
        NULL
      
      if(input$facet_wrap == TRUE){
        plot <- plot + facet_grid(~Subject, scales = "free_x", space = "free_x")
      }
      
      plotsForDownload$samples = plot
      
      plots[["CountEvents"]] <- plot
    }
    if(!is.null(in_stat())){
      df = in_stat()
      
      if("Alias" %in% colnames(df)){
        df = df %>% filter(Alias %in% input$multiGroupOrder)
      }
      
      
      testDF = df %>% spread(key = Type, value = Reads)
      testDF$Unmerged = testDF$TotalReads-testDF$MergedReads
      testDF$FailedFilter = testDF$MergedReads-testDF$MergedCorrect
      testDF = testDF %>% select(Alias,File,Subject,Unmerged,FailedFilter,MergedCorrect) %>% 
        rename(correct = MergedCorrect, "not merged" = Unmerged, "failed filter" = FailedFilter) %>% 
        gather("Type","n",4:6)
      
      testDF$Type = factor(testDF$Type, levels = c("failed filter","not merged","correct"))
      colors = c("correct" = "black", "not merged" = "#D4D4D4", "failed filter" = "#FDE0DF")
      
      if(input$sampleInfoRelative == "relative"){
        testDF = testDF %>% group_by(Alias, Subject) %>% mutate(n = n/sum(n))
      }
      
      plotTest = ggplot(testDF, aes(x=Alias,y=n,fill=Type)) + 
        geom_bar(stat="identity", position = position_stack()) +
        scale_fill_manual(values = colors) +
        theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
              legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title.x=element_blank(), legend.title = element_text(size = 10)) +
        theme_object() +
        NULL
      if(input$facet_wrap == TRUE){
        plotTest <- plotTest + facet_grid(~Subject, scales = "free_x", space = "free_x")
      }
      if(input$sampleInfoRelative == "absolute"){
        plotTest <- plotTest + geom_hline(yintercept=d_minEvents(), color = "red")
      }
      plots[["CountEvents2"]] <- plotTest
      
      #don't do this for now as sometimes there is a file here with no reads
      if("Alias" %in% colnames(df)){
        df = df[df$Alias %in% input$multiGroupOrder,]
      }
      else{
        df$Alias = df$File
      }
      if(nrow(df)==0){
        return()
      }
      #df$File = factor(df$File, levels = unique(df$File))
      df$Alias = factor(df$Alias, levels = union(input$multiGroupOrder,df$Alias))
      if("UnmergedCorrectPositionFR" %in% df$Type){
        keepNames = c("TotalReads","MergedReads","MergedCorrect","MergedBadQual")
        dfPart = df[grepl("Fraction", df$Type ,fixed = TRUE),] ##works
        fraction <- ggplot(dfPart, aes(x=Alias,y=Reads, fill=Type))+geom_bar(stat = "identity", position = position_dodge())+
          theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
                legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title.x=element_blank(), legend.title = element_text(size = 10))+
          ylab("Fraction correct reads")
        if("Subject" %in% colnames(dfPart)){
          fraction = fraction + facet_grid(~Subject, scales = "free_x", space = "free_x")
        }
      }
      else{
        keepNames = c("TotalReads","MergedCorrect","MergedBadQual")
        dfPart = df[grepl("CorrectFractionTotal", df$Type ,fixed = TRUE),] ##works
        fraction <- ggplot(dfPart, aes(x=Alias,y=Reads))+geom_bar(stat = "identity", position = position_dodge())+
          theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
                legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title.x=element_blank(), legend.title = element_text(size = 10))+
          ylab("Fraction correct reads")
        if("Subject" %in% colnames(dfPart)){
          fraction = fraction + facet_grid(~Subject, scales = "free_x", space = "free_x")
        }
      }
      ##not sure if this is the right place for the theme object
      plots[["fraction"]] <- fraction + theme_object()
      
      dfPart = df[df$Type %in% keepNames ,] ##works
      dfPart$Type = factor(dfPart$Type,levels=keepNames)
      #sometimes we have the same names...
      if("Subject" %in% colnames(dfPart)){
        dfPart = dfPart %>% group_by(Subject, Alias, Type) %>% count(wt = Reads, name = "Reads")
        dfPart$Alias = factor(dfPart$Alias, levels = union(input$multiGroupOrder,dfPart$Alias))
        total <- ggplot(dfPart, aes(x=Alias,y=Reads,fill=Type))+geom_bar(stat = "identity", position = position_dodge())+
          theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
                legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title.x=element_blank(), legend.title = element_text(size = 10))+
          ylab("Number of reads")+
          theme_object() +
          facet_grid(~Subject, scales = "free_x", space = "free_x")
        plots[["total"]] <- total
      } else {
        dfPart = dfPart %>% group_by(Alias, Type) %>% count(wt = Reads, name = "Reads")
        dfPart$Alias = factor(dfPart$Alias, levels = union(input$multiGroupOrder,dfPart$Alias))
        total <- ggplot(dfPart, aes(x=Alias,y=Reads,fill=Type))+geom_bar(stat = "identity", position = position_dodge())+
          theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
                legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), axis.title.x=element_blank(), legend.title = element_text(size = 10))+
          ylab("Number of reads") +
          theme_object() +
          NULL
        plots[["total"]] <- total
      }
    }
    plotsForDownload$samples = plots
    grid.arrange(grobs=plots, ncol=1)
  })
  
  ## the target selection to bring back when "Assume single target" is unchecked again;
  ## the priority makes sure it is stored before the picker is replaced
  subjectsBeforeSingle <- reactiveVal(NULL)
  observeEvent(input$singleTarget, {
    if(input$singleTarget) subjectsBeforeSingle(input$Subject)
  }, priority = 10)

  observeEvent(
    rv$subjects,{
    choices = rv$subjects
    if(input$data_input == 1 || input$data_input == 6){
      selected = choices
    } else{
      selected = choices[1]
    }
    previous = subjectsBeforeSingle()
    if(!isTRUE(input$singleTarget) && !is.null(previous)){
      if(all(previous %in% choices)) selected = previous
      subjectsBeforeSingle(NULL)
    }
    print("updatePickerInput Subject")
    updatePickerInput(session, "Subject", choices = choices, selected = restore_selection("Subject", choices, selected))
  })
  
  observe({
    req(input$data_input)
    if(debug){
      print("just an observe AliasColumn")
    }
  })
  
  
  ## actual column name matching `name` ignoring case (MUSIC exports use Barcode / Barcode_And_Replicate)
  findColumn <- function(cols, name){
    hit = cols[tolower(cols) == tolower(name)]
    if(length(hit) > 0) hit[1] else NA_character_
  }

  ## ── Fires only when new data loads ──────────────────────────────────────────
  ## watches loaded_data so that "Assume single target" does not reset these choices
  observeEvent(loaded_data(), {
    if(debug) print(paste("updateSelectInput","AliasColumn+GroupColumn on data load"))
    df = loaded_data()
    currentCols   = colnames(df)
    isMusicScreen = "music_screen" %in% currentCols
    colNamesChar  = colnames(df[, sapply(df, is.character)])

    ## AliasColumn default
    musicAlias = findColumn(currentCols, "barcode_and_replicate")
    if(isMusicScreen && !is.na(musicAlias)){
      aliasSelected = musicAlias
    } else {
      prev = isolate(input$AliasColumn)
      aliasSelected = if(!is.null(prev) && prev %in% colNamesChar) prev else "Alias"
    }
    aliasSelected = restore_selection("AliasColumn", colNamesChar, aliasSelected)
    updateSelectInput(session, "AliasColumn", choices = colNamesChar, selected = aliasSelected)

    ## GroupColumn choices and default (computed from aliasSelected, not from
    ## input$AliasColumn which may still hold the previous dataset's value)
    nAlias = n_distinct(df[[aliasSelected]])
    validGroupCols = c("-", colnames(df)[
      sapply(colnames(df), function(col) n_distinct(df[[col]]) <= nAlias)
    ])
    musicGroup = findColumn(validGroupCols, "barcode")
    if(isMusicScreen && !is.na(musicGroup)){
      groupSelected = musicGroup
    } else {
      prev = isolate(input$GroupColumn)
      groupSelected = if(!is.null(prev) && prev %in% validGroupCols) prev else "-"
    }
    groupSelected = restore_selection("GroupColumn", validGroupCols, groupSelected)
    updateSelectInput(session, "GroupColumn", choices = validGroupCols, selected = groupSelected)

    ## a saved plot brings its own palette
    if(isMusicScreen && !isolate(restoring())){
      updateRadioButtons(session, "colorPalette", selected = "Beach")
      showNotification(
        tags$span(icon("dna"), " MUSIC screen output detected — Sample column set to Barcode_And_Replicate, Grouping set to Barcode, palette set to Beach."),
        type = "message", duration = 10
      )
    }
  }, ignoreNULL = TRUE)

  ## ── Fires when AliasColumn changes (user action OR echo after data load) ─────
  ## The echo from a data load always arrives with the correct MUSIC defaults
  ## already set by the data-load observer, so we don't need to suppress it —
  ## we simply re-apply MUSIC defaults here too when appropriate.
  observeEvent(input$AliasColumn, {
    req(in_data())
    if(debug) print(paste("updateSelectInput","GroupColumn on AliasColumn change"))
    df = isolate(in_data())
    isMusicScreen = "music_screen" %in% colnames(df)
    nAlias = n_distinct(df[[input$AliasColumn]])
    validGroupCols = c("-", colnames(df)[
      sapply(colnames(df), function(col) n_distinct(df[[col]]) <= nAlias)
    ])
    g = isolate(if(is.null(input$GroupColumn)) "-" else input$GroupColumn)
    musicGroup = findColumn(validGroupCols, "barcode")
    if(isMusicScreen && !isolate(restoring()) && tolower(input$AliasColumn) == "barcode_and_replicate" && !is.na(musicGroup)){
      groupSelected = musicGroup
    } else {
      groupSelected = if(g %in% validGroupCols) g else "-"
    }
    groupSelected = restore_selection("GroupColumn", validGroupCols, groupSelected)
    updateSelectInput(session, "GroupColumn",
                      choices  = validGroupCols,
                      selected = groupSelected)
  }, ignoreInit = TRUE)

  observeEvent(
    rv$types,
    {
      if(debug){
        print("updatePickerInput Types observeEvent")
      }
      updatePickerInput(session, "Types", choices = rv$types, selected = restore_selection("Types", rv$types, rv$types))
    }
  )
  
  observe({
    req(in_data())
    req(hardcodedTypesDF())
    if(debug){
      print(paste("updatePickerInput Types observe"))
    }
    ##need to set the types for the screen
    if(input$data_input > 2 && input$data_input != 6){
      ##perhaps change the TINS still, depending on presence of 'split TINS'
      types = c("HDR","DELETION","DELINS","INSERTION","TINS","WT","INSERTION_1bp", "TINS_FW", "TINS_RC")
      choices = hardcodedTypesDF()[hardcodedTypesDF()$Type %in% types,]
    } else{
      choices = hardcodedTypesDF()[hardcodedTypesDF()$Type %in% unique(in_data()$Type),]
    }
    choices = choices[order(choices$Text), ]
    choicesInv = setNames(choices$Type, choices$Text)
    rv$types = choicesInv
  })
  
  observe({
    req(filter_in_data())
    if(debug){
      print("updatePickerInput alleleTopOutcomesSample")
    }
    el = filter_in_data() %>% select(Alias) %>% distinct()
    updatePickerInput(session, "alleleTopOutcomesSample", choices = el$Alias, selected = restore_selection("alleleTopOutcomesSample", el$Alias, NULL))
    
  })
  
  observe({
    req(filter_in_data())
    if(debug){
      print("updatePickerInput tableColumn")
    }
    keepColumns = c("countEvents","fraction","Alias", "Subject", "leftFlank","del","rightFlank","insertion", "Type",
                    "delRelativeStart", "delRelativeEnd", "delSize","insSize")
    cols = colnames(filter_in_data())
    updatePickerInput(session, "tableColumn", choices = cols, selected = restore_selection("tableColumn", cols, keepColumns))
  })
  
  output$minEvents <- renderUI({
    #req(in_data())
    #df = in_data()
    #testDF = df %>% group_by(Alias) %>% dplyr::count(wt=countEvents)
    #maxSize = max(testDF$n)
    maxNr = 6
    ## written out in full: as numbers 10^5 and 10^6 become "1e+05" and "1e+06", which a saved
    ## value (100000) does not match, so restoring such a saved plot failed
    choices = format(c(0,1,10,100,1000,2000,3000,4000,5000,6000,7000,8000,9000,10^(4:maxNr)), scientific = FALSE, trim = TRUE)
    ## a saved plot: take the saved value away from the widget, which restores it by itself and
    ## stops at a value that is not one of its choices; restore_selection gives it instead
    restoreInput("minEvents", NULL)
    sliderTextInput(
      inputId = "minEvents",
      label = "Minimum number of reads for Alias to be shown:", 
      choices = choices,
      selected = restore_selection("minEvents", choices, "1"),
      grid = TRUE
    )
  })
  
  ##I need this one to store rv$aliases in
  
  rv <- reactiveValues()
  
  messages <- reactiveValues()
  
  ##set the target/subject options
  observe({
    req(in_data())
    if(debug){
      print("set the target/subject options")
    }
    rv$subjects = sort(unique(in_data()$Subject))
  })
  
  ##set the Aliases
  observe({
    req(pre_filter_in_data())
    req(d_minEvents())
    if(debug){
      print("set the aliases")
    }
    totalAliases = in_stat()
    if("Alias" %in% colnames(totalAliases) & "Subject" %in% colnames(totalAliases)){
      aliases = totalAliases$Alias[totalAliases$Subject %in% input$Subject]
      aliases = sort(unique(aliases))
    } else {
      subAliases = in_data() %>% filter(Subject %in% input$Subject)
      aliases = sort(unique(subAliases$Alias))
    }
    pre_filter_DF = pre_filter_in_data()
    ##additionalFilter for the max fraction to be included
    #remove Aliases that don't have enough counts
    if(d_minEvents()>0){
      if(input$minReadsOn == "mutagenic reads"){
        pre_filter_DF = pre_filter_DF %>%
          filter(Type !="WT")
      } else if(input$minReadsOn == "selected types"){
        pre_filter_DF = pre_filter_DF %>%
          filter(Type %in% input$Types)
      }
      testDF = pre_filter_DF %>% 
        filter(Subject %in% input$Subject) %>%
        group_by(Alias) %>% 
        count(wt = countEvents) %>% 
        filter(n>=d_minEvents())
      plotAliases = testDF$Alias
    } else{
      ##==0 add all
      plotAliases = aliases
    }
    if(input$AliasColumn == "Alias"){
      aliases = aliases[aliases %in% plotAliases]
    } else{
      aliases = plotAliases
    }
    rv$aliases = aliases
  })
  
  ##only trigger a change in the picker if Alias is actually changed
  ##also only update the selected part if the selected Alias is not there anymore
  observeEvent(
    rv$aliases,
    {
      aliases = rv$aliases
      
      if(length(aliases)<100){
        selected = aliases
      }
      #else 
      else {
          selected = NULL
      } 
      ##this does not contain the samples that have 0 reads anymore
      ##which may be an issue for the SampleInfo tab
      #print("updatePickerInput Aliases")
      updatePickerInput(session, "Aliases", choices = aliases, selected = restore_selection("Aliases", aliases, selected))
      #updatePickerInput(session, "Aliases", choices = aliases)
    }
  )
  
  observe({
    req(input$Aliases)
    ##for testing
    controls = input$Aliases[grepl("wild-type",input$Aliases)]
    updatePickerInput(session, "controls", choices = input$Aliases, selected = restore_selection("controls", input$Aliases, controls))
  })
  
  observe({
    req(input$Types)
    choices = c(input$Types,"mean_homology_deletion","mean_homology_TD")
    updatePickerInput(session, "controlsX", choices = choices, selected = restore_selection("controlsX", choices, NULL))
    updatePickerInput(session, "controlsY", choices = choices, selected = restore_selection("controlsY", choices, choices[1]))
  })
  
  observe({
    req(in_data())
    df = in_data()
    updatePickerInput(session, "genotype", choices = colnames(df), selected = restore_selection("genotype", colnames(df), "Gene"))
    updatePickerInput(session, "dose", choices = colnames(df), selected = restore_selection("dose", colnames(df), "Gene"))
  })
  
  
  
  output$color_test <- renderUI({
    start_time <- Sys.time()
    colours <- list()
    ##switching the palette redraws the pickers with its colours (replacing picked colours)
    hardCodedTypes = hardcodedTypesDFnonreactive(input$colorPalette, extraTypes())
    ## a saved plot brings its own colours, until another palette is chosen
    saved_colours = isolate(restored_colours())
    for(colour in hardCodedTypes$Type){
      #print(paste0(colour," ",colourCode[[colour]]))
      ##TODO: ensure that this is done properly when adding types
      if(grepl("bp",colour, fixed = TRUE) | grepl("HDR1MM",colour, fixed = TRUE) |
         grepl("DELETION_",colour, fixed = TRUE) |
         grepl("DELINS_",colour, fixed = TRUE)){
        palette = "square" 
      }
      else{
        palette = "limited"
      }
      colours[[colour]]<- colourInput(
        paste0(colour,"Picker"),
        colour,
        value = if(is.null(saved_colours[[paste0(colour, "Picker")]])) hardCodedTypes$Color[hardCodedTypes$Type==colour] else saved_colours[[paste0(colour, "Picker")]],
        showColour = "background",
        palette = palette
      )
    }
    end_time <- Sys.time()
    dropdown(
      tags$h3("Select colors"),
      colours,
      icon = icon("palette"),
      label = "Select colors"
    )
  })
  
  plot_rows <- function() {
    req(filter_in_data())
    
    if(length(input$Aliases) == 0){
      return(1)
    }
    if(debug){
      print("plot_rows")
    }
    aliasColumn = "Alias"
    if(is_grouped()){
      aliasColumn = get_group_column()
    }
    df = filter_in_data() %>%
      group_by_at(aliasColumn) %>%
      summarise(Subjects = n_distinct(Subject))
    nrows = sum(df$Subjects)
    ##ensure the max row is used
    nrows = min(MAXTORNADOS, nrows)
    return(ceiling((nrows)/input$nrCols))
  }
  plot_rows_no_col <- function() {
      req(filter_in_data())
      if(length(input$Aliases) == 0){
        return(1)
      }
      df = filter_in_data() %>%
        group_by(Alias) %>%
        summarise(Subjects = n_distinct(Subject))
      nrows = sum(df$Subjects)
      ##add one for the legend
      return(nrows+1)
  }
  
  ##the height of plots that grow with the number of samples
  screen_height <- function(height){
    capped_height(height, session$clientData$pixelratio)
  }

  output$ui_plot <- renderUI({
    req(plot_rows())
    if(debug){
      print(paste("subjectPlot",plot_rows()))
    }
    plotOutput("subjectPlot", height = plot_rows()*input$plotHeight, width = input$plotWidth,
               hover = hoverOpts("plot_hover", delay = 10, delayType = "debounce"))
  })
  
  output$ui_tornadplot_flankinsertions <- renderUI({
    plotOutput("tornadoPlotFI", height = screen_height(plot_rows_no_col()*input$plotHeight), width = input$plotWidth)
  })
  
  output$ui_outcome <- renderUI({
    if(input$typePlotOutcome=="XY"){
      height = input$plotHeight*length(input$controlsY)
    } else if(input$typePlotOutcome=="pca"){
      height = input$plotHeight*2
    } else{
      height = input$plotHeight
    }
      plotOutput("outcomePlot", height = screen_height(height), width = input$plotWidth)
  })
  output$ui_1bpinsertion <- renderUI({
    height = input$plotHeight
    plotOutput("plot1bpinsertion", height = height, width = input$plotWidth)
  })
  
  output$ui_heatmapend <- renderUI({
    height = input$plotHeight
    ##wider than set when needed to fit the nucleotides; without data (yet) the set width
    layout = tryCatch(heatmap_end_layout(), error = function(e) NULL)
    width = if(is.null(layout)) input$plotWidth else layout$width
    plotOutput("outcomeHeatmapEnd", height = height, width = width)
  })
  
  output$ui_heatmapstartend <- renderUI({
    height = input$plotHeight
    plotOutput("outcomeHeatmapStartEnd", height = height, width = input$plotWidth)
  })
  
  
  
  output$ui_homplot <- renderUI({
    plotOutput("homPlot", height = input$plotHeight, width = input$plotWidth)
  })
  
  output$ui_hominsplot <- renderUI({
    plotOutput("homInsPlot", height = input$plotHeight, width = input$plotWidth)
  })
  
  output$ui_typeplot <- renderUI({
    plotOutput("typePlot", height = input$plotHeight, width = input$plotWidth)
  })
  
  output$ui_sizediffplot <- renderUI({
    plotOutput("sizeDiffPlot", height = input$plotHeight, width = input$plotWidth)
  })
  
  output$ui_sizeplot <- renderUI({
    plotOutput("sizePlot", height = input$plotHeight, width = input$plotWidth)
  })
  output$ui_corplot <- renderUI({
    plotOutput("corPlot", height = input$plotHeight, width = input$plotWidth)
  })
  output$ui_statplot <- renderUI({
    #2 graphs
    if(is.null(in_stat())){
      plotOutput("statPlot", height = input$plotHeight, width = input$plotWidth)
    }
    else{
      plotOutput("statPlot", height = 3*input$plotHeight, width = input$plotWidth)
    }
  })
  output$ui_alleles <- renderUI({
    req(filter_in_data())
    nrSubjects = length(unique(filter_in_data()$Subject))
    if(nrSubjects >0){
      #actually we have only one subject if we base it on Sample
      if(input$alleleTopOutcomesChoice == "Sample"){
        nrSubjects = 1
      }
      plotOutput("allelePlot", height = screen_height(nrSubjects*input$plotHeight), width = input$plotWidth)
    }
  })
  output$ui_info <- renderUI({
    plotOutput("mutFreq", height = input$plotHeight, width = input$plotWidth)
  })
  output$ui_snvplot <- renderUI({
    if(input$sepBySubject =="Combined plot"){
      plotOutput("snvplot", height = input$plotHeight, width = input$plotWidth)
    }
    else{
      plotOutput("snvplot", height = screen_height((plot_rows_no_col()-1)*input$plotHeight), width = input$plotWidth)
    }
  })
  output$ui_SizeFreq <- renderUI({
    req(filter_in_data())
    plots = length(input$multiGroupOrder)
    if(is_grouped()){
      ##overwrite with number of groups
      plots = length(input$multiGroupReplicateOrder)
    }
    plotOutput("SizeFreq", height = screen_height(plots*input$plotHeight), width = input$plotWidth)
  })
  
  sizeFreqData <- reactive({
    req(filter_in_data())
    start = Sys.time()
    el = filter_in_data() #%>% 
      #mutate(range = delRelativeEnd-1-delRelativeStart) %>%
      #filter(range>=0)
    ##recalculate fraction based on the data
    el = el |> group_by(Subject, Alias) |>
      mutate(fraction = fraction/sum(fraction))
    
    ##calculate shift size
    coverageTotal = NULL
    shiftSize = min(el$delRelativeStart)
    if(shiftSize < 1){
      shiftSize = -shiftSize+1
    }
    
    ##let's make the df ready
    if(is_grouped()){
      for(subject in unique(el$Subject)){
        elSub = el %>% filter(Subject == subject)
        for(groupName in unique(elSub[[get_group_column()]])){
          elGroup = elSub %>% filter(!!as.symbol(get_group_column()) == groupName)
          ##how many samples in this group?
          nrAlias = length(unique(elGroup$Alias))
          ir = IRanges(start = elGroup$delRelativeStart+shiftSize, end = elGroup$delRelativeEnd-1+shiftSize)
          ##divide the fraction by the number of Aliases to get to max 1
          coverage_ir <- coverage(ir, weight = elGroup$fraction/nrAlias)
          coverage_df <- as.data.frame(coverage_ir)
          coverage_df$pos <- as.numeric(rownames(coverage_df))
          coverage_df$total_fraction <- coverage_df$value
          ##this may be a problem at some point!!
          coverage_df$Alias = groupName
          coverage_df$Subject = subject
          coverageTotal = dplyr::bind_rows(coverageTotal, coverage_df)
        }
      }
      
    } else{
      for(subject in unique(el$Subject)){
        elSub = el %>% filter(Subject == subject)
        for(alias in unique(elSub$Alias)){
          elAlias = elSub %>% filter(Alias == alias)
          ##coverage only works on >0 locations, so shift the delRelativeStart by shiftSize
          ##use the elAlias df here
          ir = IRanges(start = elAlias$delRelativeStart+shiftSize, end = elAlias$delRelativeEnd-1+shiftSize)
          coverage_ir <- coverage(ir, weight = elAlias$fraction)
          coverage_df <- as.data.frame(coverage_ir)
          coverage_df$pos <- as.numeric(rownames(coverage_df))
          coverage_df$total_fraction <- coverage_df$value
          coverage_df$Alias = alias
          coverage_df$Subject = subject
          coverageTotal = dplyr::bind_rows(coverageTotal, coverage_df)
        }
      }
    }
    ##ensure the shiftSize is removed now
    coverageTotal$pos = coverageTotal$pos - shiftSize
    pos = coverageTotal
    end = Sys.time()
    totalTime = end - start
    print(paste("Took",totalTime))
    pos
  })
  
  output$SizeFreq <- renderPlot({
    req(filter_in_data())
    
    el = filter_in_data()
    el = el %>% 
      mutate(range = delRelativeEnd-1-delRelativeStart) %>%
      filter(range>=0)
                       
    
    plots = list()
    dfs = list()
    xmin = min(el$delRelativeStart)
    xmax = max(el$delRelativeEnd)
    
    ##let's get the data
    pos = sizeFreqData()
    
    p = ggplot(pos,aes(x = pos, y = total_fraction, color = Alias, fill = Alias)) + 
      geom_bar(stat = "identity", position="identity", alpha = .6) + 
      theme(plot.title = element_text(size=10),panel.border = element_blank(), panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black", size =0.25),axis.text.x = element_text(angle = 90, hjust = 1 ,vjust = 0.5, size = 10),
            legend.text = element_text( size = 10), legend.key.size = unit(8, "mm"), legend.title = element_text(size = 10)) +
      xlab("location")+ylab("fraction of total") +
      theme_object() +
      NULL
    
    if(input$facet_wrap & input$split_alias_target){
      p = p + facet_wrap(Subject ~ Alias, ncol = 1,scales = "free_y")
    }
    else if(input$facet_wrap){
      p = p + facet_wrap(Subject ~ ., ncol = 1,scales = "free_y")
    }
    else if(input$split_alias_target){
      p = p + facet_wrap(Alias ~., ncol = 1,scales = "free_y")
    }
    
    plots[["test"]] = p
    
    plotsForDownload$target = plots
    grid.arrange(grobs = plots, ncol=1)
  })
  
  
  observe({
    req(filter_in_data())
    ##only if the tab is on tornado
    if(input$tabs != "Tornado"){
      return()
    }
    el = filter_in_data()
    if(nrow(el)==0){
      return()
    }
    if(is.null(input$Subject)){
      maxValue = min(el$delRelativeStartTD)
      minValue = max(el$delRelativeEndTD)
    }
    else{
      maxValue = min(el$delRelativeStartTD[el$Subject %in% input$Subject])
      minValue = max(el$delRelativeEndTD[el$Subject %in% input$Subject])
    }
    if(maxValue<(-1000)){
      minValueX = min(-2000, maxValue-20)
    }
    else{
      minValueX = min(-1000,maxValue-20)
    }
    if(minValue>500){
      maxValueX = max(2000, minValue+20)
    }
    else{
      maxValueX = max(1000,minValue+20)
    }
    print(paste("updateSliderInput", minValueX, maxValueX))
    updateSliderInput(session, "xminmaxRange", min = minValueX, max = maxValueX)
  })
  
  #output$homRange <- renderUI({
 #   req(in_data())
  #  req(input$Subject)
  #  sliderInput("homRange",
  #              "from Homology:",
  #              min = 0,
#max = max(in_data()[in_data()$Type=="DELETION",]$homologyLength,na.rm=T),
  #              value = 2,
  #              step = 1
  #  )
    
  #})
  #output$xminmaxRangeSizeDiff <- renderUI({
  #  el = in_data()
  #  if(is.null(input$Subject)){
  #    minValue = -max(el$delSize)
  #    maxValue = max(el$insSize)
  #  }
  #  else{
  #    minValue = -max(el$delSize[el$Subject %in% input$Subject])
  #    maxValue = max(el$insSize[el$Subject %in% input$Subject])
  #  }
  #  print(minValue)
  #  print(maxValue)
  #  sliderInput("xminmaxRangeSizeDiff",
  #              "x-axis minimum",
  #              min = minValue,
  #              max = maxValue,
  # #             value = c(minValue, maxValue)
  #  )
 #   
 # })
 # output$ymaxRangeDiff <- renderUI({
#    el = filter_in_data()
#    if(nrow(el)==0){
#      return()
#    }
#    if(is.null(input$Subject)){
#      maxValue = max(el$insSize)
#      minValue = -max(el$delSize)
#    }
#    else{
#      maxValue= max(el$insSize[el$Subject %in% input$Subject])
#      minValue = -max(el$delSize[el$Subject %in% input$Subject])
#    }
#    sliderInput("ymaxsize",
#                "y-axis maximum",
#                min = minValue,
#                max = maxValue,
#                value = c(minValue,maxValue)
#    )
#  })
  
  filterAliases <- function(df, minEvents, aliases){
    if(minEvents==0){
      return(aliases)
    } else {
      countDF = df %>% group_by(Alias) %>% count(wt=countEvents)
      countDFAliasesQualify = countDF$Alias[countDF$n>=minEvents]
      return(aliases[aliases %in% countDFAliasesQualify])
    }
  }
  
  getAliasSubjectDF <- function(df, aliases){
    if("Subject" %in% colnames(df)){
      df = df[df$Alias %in% aliases,]
      return(unique(df[c("Alias", "Subject")]))
    } else {
      #legacy option
      req(in_data())
      el = in_data()
      tempDF = unique(el[c("Alias", "Subject")])
      tempDF = tempDF[tempDF$Alias %in% aliases,]
      return(tempDF)
    }
  }
  
  typeplot <- function(el, types = c(), fraction = "relative"){
    addGroup = F
    if(input$GroupColumn != "-" & input$GroupColumn %in% colnames(el)){
      addGroup = T
      group_by_columns = c("Subject", "Alias", input$GroupColumn)
    } else{
      group_by_columns = c("Subject", "Alias")
    }
    ##to enable sorting the levels have to be set
    ##but not if we will display the group as that removes the error bars
    el$Alias = factor(el$Alias, levels = input$multiGroupOrder)
    if(addGroup){
      el[[input$GroupColumn]] = factor(el[[input$GroupColumn]], levels = input$multiGroupReplicateOrder)      
    }
    
    if(fraction=="relative"){
      test2 = el %>% group_by_at(group_by_columns) %>%  dplyr::count(Type = Type, wt = fraction) %>%   mutate(fraction = n / sum(n))
    }
    else{
      test2 = el %>% group_by_at(group_by_columns) %>%  dplyr::count(Type = Type, wt = fraction) %>%   mutate(fraction = n ) 
    }
    #convert
    #keep all.x in case of 0 events in a sample
    test2 = merge(test2,hardcodedTypesDF(),by = "Type", all.x=T)
    colorType = hardcodedTypesDF()$Color
    colorType = setNames(colorType,hardcodedTypesDF()$Text)
    ## remove the unused values as scale_fill_manual now show all of them
    colorType = colorType[names(colorType) %in% unique(test2$Text)]
    
    
    test2$Text = factor(test2$Text, levels = input$multiType$order)
    
    ##experimental way to show erro bars on grouping variables
    if(addGroup){
      
      test2 = test2 %>% group_by_at(c("Subject", input$GroupColumn,"Text")) %>% 
        summarise(meanFraction = mean(fraction, na.rm=T), sdFraction = sd(fraction, na.rm=T))
      test3 = test2 %>% ungroup() %>% group_by_at(c("Subject", input$GroupColumn)) %>% arrange(desc(Text)) %>%
        mutate(sdpos = cumsum(meanFraction))
      
      plot <- ggplot(test3, aes_string(x=input$GroupColumn, y="meanFraction", fill="Text")) +
        geom_bar(stat="identity") +
        geom_errorbar(aes(ymin=sdpos-sdFraction, ymax=sdpos+sdFraction), width=.2, stat = "identity") +
        NULL
      if(input$facet_wrap == TRUE){
        plot <- plot + facet_grid(~Subject, scales = "free_x", space = "free_x")
      }
      
    } else {
      
      
      plot <- ggplot(test2, aes(fill=Text,y=fraction, x=Alias)) + geom_bar(stat = "identity") +
        NULL
        
      if(input$facet_wrap == TRUE){
        plot <- plot + facet_grid(~Subject, scales = "free_x", space = "free_x")
      }
    }
    plot = plot +
      scale_fill_manual(values = colorType) + 
      theme_object() +
      NULL
      
    
    return(plot)
  }
  
  homplot <- function(el,types = c(), flipped = FALSE, fraction = "total"){
    if(nrow(el)==0){
      return()
    }
    
    el = el[el$Type %in% types,]
    el$homologyLength <- factor(el$homologyLength, levels = unique(sort(el$homologyLength)))
    if(fraction=="total"){
      test = el[el$Type %in% types,] %>% group_by(Alias, Subject) %>% dplyr::count(homologyLength = homologyLength, wt = fraction) %>%   mutate(fraction = n / sum(n))
    }
    else{
      test = el[el$Type %in% types,] %>% group_by(Alias, Subject) %>% dplyr::count(homologyLength = homologyLength, wt = fraction) %>%   mutate(totalFraction = sum(n))
    }
    
    colourCount = length(unique(test$homologyLength))
    getPalette = colorRampPalette(brewer.pal(9, "PuBu"), bias = 1.5)
    
    colourCount2 = max(as.numeric(levels(el$homologyLength)),na.rm = T)
    
    colValues = getPalette(colourCount2+1)
    colValues = setNames(colValues,0:colourCount2)
    
    #title = paste0(unique(el$Subject)," ",unique(el$Type))
    
    #for data labels
    test$n[test$n==0] <- ""
    
    if(!is.null(test[['totalFraction']])){
      p = ggplot(test, aes(x=reorder(Alias,totalFraction), y=n, fill=homologyLength))
    } else{
      p = ggplot(test, aes(x=Alias, y=fraction, fill=homologyLength))
    }
    p <- p + geom_bar(stat="identity",position = position_stack(reverse = TRUE))
      
    if("INSERTION" %in% types){
      p<- p +scale_fill_manual(values = c(colourCode[["INSERTION"]],getPalette(colourCount-1)))
    }
    else{
      p<- p +scale_fill_manual(values = colValues)
    }
    #get the names of the types displayed
    hdDF = hardcodedTypesDF()
    hdDF = hdDF[hdDF$Type %in% unique(el$Type),]
    names = paste(hdDF$Text, collapse=", ")
    names = paste("Type(s) in plot:",names)
    
    p<- p + 
      ggtitle(names) +
      theme_object() +
      NULL
    if(flipped){
      #p = p + coord_flip()
    }
    #this is broken now as it only displays relative labels. I want to avoid using countEvents as it might not be correct
    if(input$data_labels_hom==TRUE){
      p <- p + geom_text(aes(label = n),
                         position=position_stack(0.5, reverse = TRUE))  
    }
    if(input$facet_wrap == TRUE){
      p<- p + facet_grid(~Subject, scales = "free_x", space = "free_x")
    }
    
    return(p)
  }
  
  sizeDiffPlot <- function(el, xmin = xmin, xmax = xmax, colors = 3, fraction = "absolute"){
    testData = el %>% group_by(Subject, Alias) %>% dplyr::count(sizeDiff = insSize-delSize, wt = fraction)
    if(fraction == "relative"){
      testData = testData %>% group_by(Subject, Alias) %>% mutate(n = n / sum(n))
    }
    testData = testData %>% ungroup() %>% mutate(n = if_else(sizeDiff < 0, -1*n, n))
    #title = paste0(unique(el$Subject)," sizeDiff ",unique(el$Type))
    
    
    p <- ggplot(testData)+geom_tile(aes(x=Alias,y=sizeDiff, fill=n))+
      theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(), panel.background = element_blank(), axis.title=element_blank(), legend.title = element_text(size = 8),legend.text = element_text( size = 6)) + 
      scale_y_continuous(limits = c(xmin,xmax)) +
      #facet_grid(. ~ Subject, scales = "free_y", space = "free_y") 
      facet_grid(. ~ Subject)
    if(colors == 3){
      p<- p+ scale_fill_gradientn(colours=c("blue4","white", "red4"), values = scales::rescale(c(min(testData$n),0,max(testData$n)))) 
    }
    else if(colors == 5){
      p<- p + scale_fill_gradientn(colours=c("blue4","lightblue","white", "lightcoral", "red4"), values = scales::rescale(c(min(testData$n),0-.Machine$double.eps,0,0+.Machine$double.eps,max(testData$n)))) 
    }
    p <- p + theme_object()
    return(p)
  }
  
  allelePlotData <- reactive({
    req(filter_in_data())
    req(input$Aliases)
    if(length(input$Aliases) != length(input$multiGroupOrder)){
      return()
    }
    
    el = filter_in_data()
    validate(
      need(el$insertion != "", "Column 'Insertion' is not present, plot cannot be displayed")
    )

        ##recalculate fraction as this is not done within filter_in_data
    if(input$alleleFractionBasedOn == "relative"){
      ##normalise per Subject/Alias: the same Alias (e.g. Barcode) can exist in multiple Subjects
      el = el %>% filter(fraction != Inf) %>% group_by(Subject, Alias) %>% mutate(fraction = fraction/sum(fraction)) %>% ungroup()
    } else if(input$alleleFractionBasedOn == "mutagenic"){
      ##Get the mutagenic fraction per Alias/Subject through this call
      mutFractions = mutagenic_fractions()
      el = merge(el, mutFractions, by = c("Subject","Alias")) %>% mutate(fraction = fraction/mutagenicFraction) 
    }
    ##bug in the next part of the code, you need to determine the actual outcomes to be shown asap
    dnaRefStrings = getDNARefStrings(el) %>% mutate(Outcome = "Reference", totalFraction = Inf, fraction = Inf)
    el = el %>% mutate(OutcomeDigital = paste(Subject, delRelativeStart, delRelativeEnd, insertion))
    if(input$alleleTopOutcomesChoice == "Total"){
      keepOutcomes = el %>% select(OutcomeDigital, Subject, fraction) %>% group_by(Subject, OutcomeDigital) %>% 
        summarise(totalFraction = sum(fraction)) %>% slice_max(totalFraction, n = input$alleleTopOutcomes + 1)
    } else{
      subject = el %>% select(Alias, Subject) %>% distinct() %>% filter(Alias == input$alleleTopOutcomesSample)
      #only take one subject here
      subject = subject$Subject[1]
      #and filter test2 otherwise it still does not work
      el = el %>% filter(Subject == subject)
      
      keepOutcomes = el %>% filter(Alias == input$alleleTopOutcomesSample & Subject == subject) %>% 
        mutate(totalFraction = fraction) %>%
        select(Subject, OutcomeDigital, totalFraction) %>% 
        slice_max(totalFraction, n = input$alleleTopOutcomes + 1)
    }
    elSub = el %>% filter(OutcomeDigital %in% keepOutcomes$OutcomeDigital)
    
    el = dplyr::bind_rows(elSub, dnaRefStrings)
    
    el = el %>% ungroup() %>% mutate(Category = paste(Type,delSize))
    
    colorType = hardcodedTypesDF()$Color
    colorType = setNames(colorType,hardcodedTypesDF()$Text)
    
    ###only keep the important ones
    test2 = merge(el,hardcodedTypesDF(),by = "Type", all.x=T)
    
    ##changed into case_when and added missing type
    test2 = test2 %>% mutate(Outcome = case_when(
      Type == "DELETION" & homologyLength == 0 ~ paste(Text, delSize, "bp, pos:",delRelativeStart),
      Type == "DELETION" ~ paste(Text, delSize,"bp, hom:", paste0(homologyLength,"bp"), homology, ", pos:",delRelativeStart),
      Type == "WT" ~ paste(Text),
      Type == "HDR" ~ paste(Text, SecondaryType),
      Type == "INSERTION_1bp" ~ paste(Text, insertion),
      Type == "SNV" ~ paste(Text, del,">", insertion,"pos:",delRelativeStart),
      Type == "DELINS" & insSize < 6 ~ paste(Text, "del:" ,delSize,", ins:", insSize, " ,ins:",insertion, ", pos:",delRelativeStart),
      Type %in% c("TINS","TINS_FW","TINS_RC") ~ paste(Text, "del:", delSize, ", ins:", insSize, ", ins:", ifelse(nchar(insertion) > 10, paste0(substr(insertion, 1, 10), "..."), insertion), ", pos:", delRelativeStart),
      Type == "DELINS" ~ paste(Text, "del:" ,delSize,", ins:", insSize, ", pos:",delRelativeStart),
      Type == "TANDEMDUPLICATION" | Type == "TANDEMDUPLICATION_COMPOUND" ~ paste(Text, insSize, "bp, pos:",delRelativeStart),
      Type == "HDR1MM" ~ paste(Text, insSize, "bp"),
      Type == "Reference" ~ Type,
      TRUE ~ paste(Text,"pos:",delRelativeStart),
    ))
    
    #this needs to be adapted based on user input
    if(input$alleleTopOutcomesChoice == "Total"){
      keepOutcomes = test2 %>% select(Outcome, Subject, fraction) %>% group_by(Subject, Outcome) %>% 
        summarise(totalFraction = sum(fraction)) %>% slice_max(totalFraction, n = input$alleleTopOutcomes + 1)
    } else{
      subject = test2 %>% select(Alias, Subject) %>% distinct() %>% filter(Alias == input$alleleTopOutcomesSample)
      #only take one subject here
      subject = subject$Subject[1]
      #and filter test2 otherwise it still does not work
      test2 = test2 %>% filter(Subject == subject)
      
      keepOutcomes = test2 %>% filter(Alias == input$alleleTopOutcomesSample & Subject == subject) %>% 
        mutate(totalFraction = fraction) %>%
        select(Subject, Outcome, totalFraction) %>% 
        slice_max(totalFraction, n = input$alleleTopOutcomes + 1)
    }
    
    
    
    keepOutcomes = rbind(keepOutcomes, dnaRefStrings %>% ungroup() %>% select(Outcome, Subject, totalFraction) %>% distinct())
    
    test2 = test2 %>% filter(Outcome %in% keepOutcomes$Outcome)
    test2$Outcome = factor(test2$Outcome, levels = unique(keepOutcomes$Outcome))
    test2 = addOutcomeText(test2, dnaRefStrings, leftSize = input$alleleOutcomeTable[1], rightSize = input$alleleOutcomeTable[2])
    
    return(test2)
  })
  
  getDNARefStrings <- function(df){
    return(df %>% filter(countEvents == 0))
  }
  
  addOutcomeText <- function(df, dnaStrings, leftSize, rightSize){
    if(nrow(dnaStrings) == 0 || !"Raw" %in% colnames(df)){
      df$OutcomeText = paste(df$leftFlank, tolower(df$del), df$del, df$insertion)
      return(df)
    }
    
    for(row in 1:nrow(df)){
      left = df$leftFlank[row]
      del = df$del[row]
      right = df$rightFlank[row]
      leftPos = df$delRelativeStart[row]
      rightPos = df$delRelativeEnd[row]
      alias = df$Alias[row]
      subject = df$Subject[row]
      delString = ""
      dnaStringRow = dnaStrings %>% filter(Alias == alias & Subject == subject)
      ##safety to at least select a reference
      if(nrow(dnaStringRow) == 0 | nrow(dnaStringRow) > 1){
        dnaStringRow = dnaStrings %>% ungroup () %>% filter(Subject == subject) %>% filter(row_number() == 1)
      }
      
      #dnaStringRow$delRelativeStart can be >0 which means we have two cut sites!
      startPosLeftDNA = dnaStringRow$delStart-dnaStringRow$delRelativeStart+leftSize
      endPosLeftDNA = dnaStringRow$delStart-dnaStringRow$delRelativeStart+leftPos
      startPosRightDNA = dnaStringRow$delStart-dnaStringRow$delRelativeStart+rightPos+1
      endPosRightDNA = dnaStringRow$delStart+rightSize
      inserted = F
      
      leftDNA = ""
      rightDNA = ""
      if(endPosLeftDNA>startPosLeftDNA){
        leftDNA = substr(dnaStringRow$Raw, start = startPosLeftDNA, stop = endPosLeftDNA)
      }
      if(endPosRightDNA>startPosRightDNA){
        rightDNA = substr(dnaStringRow$Raw, start = startPosRightDNA, stop = endPosRightDNA)
      }
      #delstring depends on size of left and right DNA
      if(df$delSize[row] > 0){
        ##should be adjustable
        #dnaStringRow$delRelativeStart can be >0 which means we have two cut sites!
        totalSize = -leftSize+rightSize+dnaStringRow$delRelativeStart+1
        totalRemains = totalSize - nchar(leftDNA) - nchar(rightDNA)
        if(totalRemains<0) totalRemains = 0
        delStringSizeAdjusted = min(totalRemains, df$delSize[row])
        delString = paste(replicate(delStringSizeAdjusted, "-"), collapse = "")
      } else if(df$insSize[row] >0){
        #to identify the position of the insert, only done if delsize == 0
        delString = "^"
        inserted = T
      }
      
      test = paste0(leftDNA, delString, rightDNA)
      #insert the cut positions
      if(dnaStringRow$delRelativeStart==0){
        leftSizeCalc = -leftSize+1
        if(inserted && nchar(leftDNA)<leftSizeCalc){
          leftSizeCalc = leftSizeCalc + 1
        }
        test = paste0(substr(test, start = 0, stop = leftSizeCalc),"|",substr(test, start = leftSizeCalc+1, stop = nchar(test)))
      } else{
        ##two sites
        leftSizeCalc = -leftSize+1
        middleSizeCalc = leftSizeCalc+dnaStringRow$delRelativeStart
        if(inserted){
          if(nchar(leftDNA)<leftSizeCalc){
            leftSizeCalc = leftSizeCalc + 1
          } else if(nchar(leftDNA)<middleSizeCalc){
            middleSizeCalc = middleSizeCalc+1
          }
        }
        testLeft = paste0(substr(test, start = 0, stop = leftSizeCalc),"|")
        testMiddle = paste0(substr(test, start = leftSizeCalc+1, stop = middleSizeCalc),"|")
        testRight = substr(test, start = middleSizeCalc+1, stop = nchar(test))
        test = paste0(testLeft, testMiddle, testRight)
      }
      df$OutcomeText[row] = test
    }
    
    df
  }
  
  
  output$allelePlot <- renderPlot({
    req(allelePlotData())

    test2 = allelePlotData()
    #kick out the Reference here!
    test2 = test2 %>% filter(Type != "Reference")
    colorType = hardcodedTypesDF()$Color
    colorType = setNames(colorType,hardcodedTypesDF()$Text)
    
    colorType = colorType[names(colorType) %in% unique(test2$Text)]
    
    plots = list()
    
    test2$Alias = factor(test2$Alias, levels = input$multiGroupOrder)
    #colnames = c("Outcome", "insertion", "Alias", "fraction")
    
    addGroup = F
    if(is_grouped()){
      addGroup = T
    }
    
    #normal situation
    if(!addGroup) {
      for(subject in unique(test2$Subject)){
        test2Sub = test2 %>% filter(Subject == subject)
        colorTypeSub = colorType[names(colorType) %in% unique(test2Sub$Text)] 
        plot2 = ggplot(test2Sub, aes(x=fraction, y = Outcome, fill = Text)) + geom_bar(stat="identity") +
          #scale_fill_gradientn(colours = c("white","red")) +
          scale_fill_manual(values = colorTypeSub) +
          scale_y_discrete(limits = rev) +
          facet_wrap(Alias ~ ., nrow = 1) +
          ggtitle(subject) +
          theme_object() +
          #theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
          #      panel.grid.minor = element_blank(), panel.background = element_blank(),  legend.title = element_text(size = 8),legend.text = element_text( size = 6)) +
          NULL
        plots[[subject]] = plot2
      }
    }
    ##grouped viewing
    else{
      ##there is a problem here as the list of events might not be complete
      for(subject in unique(test2$Subject)){
        test2Sub = test2 %>% filter(Subject == subject)
        
        ##get the grouped columns as text
        group_column = c(get_group_column(),"Outcome","Text")
        
        ## add zero for samples that do not have that outcome?!!!!
        ##########
        test2Sub = test2Sub %>% select_at(c("fraction","Text","Subject", "Alias",group_column))
        reads = total_reads() %>% select_at(c("Subject", "Alias",get_group_column()))
        ##ensure only the Alias/Subject combinations are added that are selected
        reads = reads %>% filter(Subject %in% input$Subject & Alias %in% input$Aliases )
        
        test2Sub = dplyr::left_join(reads,test2Sub, by = c("Alias","Subject",get_group_column())) %>% 
          group_by_at("Subject") %>% complete(Alias, !!sym(get_group_column()), nesting(Outcome, Text))
        
        
        ##first ensure that the events are combined per Alias
        test2Sub = test2Sub %>% ungroup %>% group_by_at(vars(-fraction)) %>%
          summarise(fraction = sum(fraction))
        

        ##calculate mean to be displayed
        #####still an issue here with the complete function!
        test2Sub = test2Sub %>% ungroup() %>% group_by_at(group_column) %>% 
          summarise(mean = mean(fraction, na.rm = T), sd = sd(fraction, na.rm=T)) %>%
          filter(Outcome != "Reference")
        
        
        
        colorTypeSub = colorType[names(colorType) %in% unique(test2Sub$Text)] 
        ##ensure allele plot listens to ordering
        test2Sub[[input$GroupColumn]] = factor(test2Sub[[input$GroupColumn]], levels = input$multiGroupReplicateOrder)
        plot2 = ggplot(test2Sub, aes(x=mean, y = Outcome, fill = Text)) + 
          geom_bar(stat="identity") +
          geom_errorbar(aes(xmin=mean-sd, xmax=mean+sd), width=.2, stat = "identity") +
          #scale_fill_gradientn(colours = c("white","red")) +
          scale_fill_manual(values = colorTypeSub) +
          scale_y_discrete(limits = rev) +
          #special way to get the formula
          facet_wrap(as.formula(paste(input$GroupColumn,"~",".")), nrow = 1) +
          
          ggtitle(subject) +
          theme_object() +
          #theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
          #      panel.grid.minor = element_blank(), panel.background = element_blank(),  legend.title = element_text(size = 8),legend.text = element_text( size = 6)) +
          NULL
        plots[[subject]] = plot2
      }
      
    }
    #forTable = el %>% select(OutcomeText, Category) %>% distinct()
    #table = tableGrob(forTable)
    plotsForDownload$alleles = plots
    grid.arrange(grobs = plots, ncol = 1)
    #plot2
  })
  
  ##get the mutation frequency data
  mutFreqData <- reactive({
    req(filter_in_data())
    req(input$Aliases)
    #speedup multigroup order is lagging behind Aliases
    if(length(input$Aliases) != length(input$multiGroupOrder)){
      return()
    }
    df = filter_in_data()
    #Get the totals
    if(is_grouped()){
      df = mutation_fraction(df, c("Subject","Alias", get_group_column()))
      ##set factor
      df[[get_group_column()]] = factor(df[[get_group_column()]], levels = input$multiGroupReplicateOrder)
      return(df)
    } else{
      df = mutation_fraction(df, c("Subject","Alias"))
      ##set factor
      df$Alias = factor(df$Alias, levels = input$multiGroupOrder)
      return(df)
    }
  })
  
  output$mutFreqTable <- DT::renderDataTable({
    req(mutFreqData())
    dfMutFreq = mutFreqData() %>% 
      dplyr::rename(total_reads = n, mut_reads = wt, mut_fraction = mut)
    
    if(input$mutFreqTableSummary & is_grouped()){
      groups = c("Subject", get_group_column())
      ##overwrite with summary info
      dfMutFreq = dfMutFreq %>% group_by_at(groups) %>%
        summarise(Samples = n(),
                  Mean = mean(mut_fraction),
                  SEM = sd(mut_fraction) / sqrt(n()),
                  Median = median(mut_fraction),
                  Min = min(mut_fraction),
                  Max = max(mut_fraction)
        )
      
    }
    dt = DT::datatable(dfMutFreq,rownames = FALSE,extensions = 'Buttons', options = list(
      pageLength = -1,
      dom = 'tB',
      buttons = list("copy", "excel","csv")
    ))
    dt 
  })
  
  output$mutFreq <- renderPlot({
    req(mutFreqData())
    dfMutFreq = mutFreqData()
    faceted = input$facet_wrap == TRUE && "Subject" %in% colnames(dfMutFreq)
    #Get the totals
    if(is_grouped()){
      group = as.symbol(get_group_column())
      plot <- ggplot(dfMutFreq, aes(x=!!group, y = mut))
      if(input$mutFreqColour){
        plot <- plot + aes(fill = !!group)
      }
      ##without a colour per group the bars and violins are all grey
      grey_fill = if(input$mutFreqColour) list() else list(fill = "grey80")

      if(input$mutFreqBarPlot){
        ##one bar per facet and group
        means = mean_sem(dfMutFreq, c(if(faceted) "Subject", get_group_column()), "mut")
        plot <- plot +
          do.call(geom_col, c(list(data = means, mapping = aes(y = mean), width = 0.7), grey_fill)) +
          geom_errorbar(data = means, aes(y = mean, ymin = mean - sem, ymax = mean + sem),
                        width = 0.35, na.rm = TRUE)
      } else {
        if(input$mutFreqViolinPlot){
          plot <- plot + do.call(geom_violin, c(list(trim = FALSE, alpha = 0.5), grey_fill)) # Violin plot with transparency
        }

        if(input$mutFreqBoxPlot){
          plot <- plot + geom_boxplot(width = 0.1, color = "black", fill = "white", alpha = 0.7)   # Distinct boxplot
        }
      }
      plot <- plot +
        ##height = 0 keeps every point at its own value
        geom_jitter(width = 0.2, height = 0, size = 1.5, alpha = 0.6) +
        scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        theme(legend.position = "none") +  # Remove legend
        labs(y = "Mutagenic fraction") +
        theme_object() +
        NULL
      
    }else {
      
      plot <- ggplot(dfMutFreq, aes(x=Alias,y=mut)) + geom_bar(stat = "identity") +
        theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(), panel.background = element_blank(),  legend.title = element_text(size = 8),legend.text = element_text( size = 6)) +
        xlab("Sample") + ylab("Fraction") +
        theme_object() +
        NULL
    }
    if(faceted){
      plot <- plot + facet_grid(~Subject, scales = "free_x", space = "free_x")
    }
    plot

  })

  output$snvplot <- renderPlot({
    req(filter_in_data())
    req(input$Aliases)
    
    #speedup multigroup order is lagging behind Aliases
    if(length(input$Aliases) != length(input$multiGroupOrder)){
      return()
    }
    el = filter_in_data()
    ##ensure the total fraction is set to 1 per Subject/Alias
    el = el %>% 
      group_by(Subject, Alias) %>% 
      mutate(fraction = fraction / sum(fraction)) %>%
      ungroup()
    
    
    if(input$snvrange>1){
      el$sizeChange = el$delSize-el$insSize
      el = el %>% filter(Type == "SNV" |
                           (Type == "DELINS" & sizeChange ==0 & delSize<=input$snvrange))
      
      if(input$snvrangesplit){
        ##ok now change the data a bit to ensure >1 DELINS are spread onto the graph
        el = el %>% mutate(rowNr = row_number()) %>%
          slice(rep(1:n(), times = delSize)) %>% 
          group_by(rowNr) %>% 
          mutate(duplicateNr = row_number()) %>%
          mutate(del = substring(del,duplicateNr,duplicateNr)) %>%
          mutate(insertion = substring(insertion, duplicateNr, duplicateNr)) %>%
          mutate(delRelativeStart = delRelativeStart + duplicateNr)
      }
      
      insOption = unique(el$insertion)
      insOptionSorted = insOption[order(nchar(insOption),insOption)]
      el$insertion = factor(el$insertion,levels = insOptionSorted)
              
    } else{
      ##only SNVS
      el = el %>% filter(Type == "SNV")
    }

    if(nrow(el) == 0){
      plotsForDownload$snvs = NULL
      return(as_ggplot(text_grob("No SNVs present in the selected samples", size = 15)))
    }

    if(input$sepBySubject == "Combined plot"){
      test = el %>% group_by(Subject, Alias) %>% count (delRelativeStart,wt = fraction, name = "snv") 
      #test = merge(testDF,test,by="Alias")
      #test$snv = test$n/test$total
      if(length(input$Subject) > 1){
        test$Sample = paste(test$Alias, test$Subject)
      } else{
        test$Sample = test$Alias
      }
      
      
      plot = ggplot(test, aes(x=delRelativeStart,y=snv, group=Subject, color=Sample)) + geom_point() +
        theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(), panel.background = element_blank(), legend.title = element_text(size = 8),legend.text = element_text( size = 6)) +
        xlab("Location")+ylab("Frequency") +
        theme_object() +
        NULL
      #facet_grid(~Subject, scales = "free_x", space = "free_x") 
      plotsForDownload$snvs = plot
      plot
    }
    else{
      #colours are fixed for now
      #snvColors = c("GC->TA" = "#C1252B", "GC->CG" = "#211C1D", "GC->AT" = "#989797",
      #              "AT->TA" = "#89BAD4", "AT->GC" = "#2574B5", "AT->CG" = "#332B6E")
      #Get the info
      test = el %>% group_by(Subject, Alias,insertion) %>% count (delRelativeStart,wt = fraction, name = "snv")
      plots <- list()
      minX = min(test$delRelativeStart)-1
      maxX = max(test$delRelativeStart)+1
      
      yAllMax = -1
      if(input$yaxisSNV == "max of plots"){
        countMax = test %>% group_by(Subject, Alias,delRelativeStart) %>% count (wt = snv)
        yAllMax = max(countMax$n)
      }
      subjects = intersect(input$Subject, unique(test$Subject))
      for(subject in subjects){
        for(alias in input$multiGroupOrder){
          testPart = test[test$Alias == alias & test$Subject == subject,]
          if(length(input$Subject)>1){
            name = paste(subject, alias, sep = " - ")
          } else{
            name = alias
          }
          plot <- ggplot(testPart, aes(x=delRelativeStart,y=snv, fill=insertion)) + geom_bar(stat = "identity", position = "stack") +
            theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(), panel.background = element_blank(), legend.title = element_text(size = 8),legend.text = element_text( size = 6)) +
            ggtitle(name)+
            scale_fill_viridis_d()+
            scale_x_continuous(limits = c(minX,maxX)) +
            xlab("Location")+ylab("Frequency") +
            theme_object() +
            NULL
          if(yAllMax!=-1){
            plot = plot + scale_y_continuous(limits = c(0,yAllMax))
          }
          plots[[name]] <- plot 
        }
      }
      plotsOut = grid.arrange(grobs = plots, ncol=1)
      plotsForDownload$snvs = plots
      plotsOut
    }
  })
  
  
  sizePlot <- function(el, column = "delSize", fraction = "absolute", ymin, ymax, useylimit){
    
    if(column == "delSize"){
      testData = el %>% group_by(Subject, Alias) %>% dplyr::count(sizeDiff = delSize, wt = fraction)
    }
    else if(column == "insSize"){
      testData = el %>% group_by(Subject, Alias) %>% dplyr::count(sizeDiff = insSize, wt = fraction)
    }
    else{
      testData = el[el$delSize>0,] %>% group_by(Subject, Alias) %>% dplyr::count(sizeDiff = -delSize, wt = fraction)
      testData2 = el[el$insSize>0,] %>% group_by(Subject, Alias) %>% dplyr::count(sizeDiff = insSize, wt = fraction)
      #count the 0 separate
      testData3 = el[el$insSize==0 & el$delSize==0,] %>% group_by(Subject, Alias) %>% dplyr::count(sizeDiff = insSize, wt = fraction)
      testData = rbind(testData,testData2,testData3)
    }
    if(fraction == "relative"){
      testData = testData %>% group_by(Subject, Alias) %>% mutate(n = n / sum(n))
    }
    
    #disabled as change of Alias column might lead to loss of Subject separation
    #get the subject in there
    #AliasSubject = getAliasSubjectDF(in_stat(),keepAliases)
    #if(nrow(AliasSubject)>0){
    #  testData = merge(AliasSubject,testData,by = "Alias", all.x=T)
    #}
    testData$Alias = factor(testData$Alias, levels = input$multiGroupOrder)
    
    if(input$TypePlot == "heatmap"){
      p <- ggplot(testData, aes(x=Alias,y=sizeDiff, fill=n))+geom_tile()+
        scale_fill_gradientn(colours=c("white", "blue"), limits = c(0,max(testData$n)))
    } else if(input$TypePlot == "violin"){ 
      p <- ggplot(testData,aes(x=Alias,y=sizeDiff, weight=n))+geom_violin(lwd = 0.25)+
        geom_boxplot(width=0.1, lwd = 0.25,outlier.shape = NA)
    }  else if(input$TypePlot == "boxplot"){ 
      p <- ggplot(testData,aes(x=Alias,y=sizeDiff, weight=n))+
        geom_boxplot(lwd = 0.25,outlier.shape = NA)
    } else if(input$TypePlot == "median size"){
      #median size
      if("Subject" %in% colnames(testData)){
        medians = testData %>% group_by(Subject, Alias) %>% summarise(median = weighted.median(sizeDiff,n))
      } else{
        medians = testData %>% group_by(Alias) %>% summarise(median = weighted.median(sizeDiff,n))
      }
      p <- ggplot(medians,aes(x=Alias,y=median))+geom_point(color = "red", size = 5)+
        NULL
    } else if(input$TypePlot == "lineplot"){
      p <- ggplot(testData, aes(x = sizeDiff, y = n, color = Alias)) +
        geom_line() +
        geom_point()+
        NULL
    }
    
    p = p + 
      theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(), panel.background = element_blank(), axis.title=element_blank(), legend.title = element_text(size = 8),legend.text = element_text( size = 6)) +
      theme_object() +
      NULL
    if(input$facet_wrap == TRUE  && "Subject" %in% colnames(testData)){
      p = p + facet_grid(~Subject, scales = "free_x", space = "free_x")
    }
    if(useylimit){
      if(column == "delSize" | column == "insSize"){
        ##for line plot the info is on the x-axis
        if(input$TypePlot == "lineplot"){
          p = p+ scale_x_continuous(limits = c(-1,ymax))
          
        }else {
          p = p+ scale_y_continuous(limits = c(-1,ymax))
        }
      } else{
        if(input$TypePlot == "lineplot"){
          p = p+ scale_x_continuous(limits = c(ymin,ymax))
          
        }else {
          p = p+ scale_y_continuous(limits = c(ymin,ymax))
        }
      }
    }
    p
  }
  
  corPlot <- function(el){
    
    testData = el[el$Type=="DELETION",] %>% group_by(Alias) %>% dplyr::count(homologyLength = homologyLength, wt = countEvents, .drop = FALSE)
    means = testData %>% group_by(Alias) %>% summarise(homologyLengthAvg=weighted.mean(homologyLength,n))
    
    el$ins1bpvsrest <- 0
    el$ins1bpvsrest[el$Type=="INSERTION" & el$insSize==1] <- 1
    testData2 = el %>% group_by(Alias) %>% dplyr::count(ins1bp = ins1bpvsrest, wt = countEvents, .drop = FALSE)
    meansIns = testData2 %>% group_by(Alias) %>% summarise(ins1bp=weighted.mean(ins1bp,n))
    
    merged = merge(means,meansIns,by = "Alias",all = T)
    #c("relative","absolute fraction")
    #testData = testData %>% mutate(n = if_else(sizeDiff < 0, -1*n, n))
    #title = paste0(unique(el$Subject)," size ",unique(el$Type))
    merged$Alias = gsub(".fastq","",merged$Alias)
    merged$Alias = gsub("unknown","",merged$Alias)
    p <- ggplot(merged,aes(x=homologyLengthAvg,y=ins1bp,label = Alias))+geom_point(size=4)+
      geom_text_repel()
    theme(axis.text.x = element_text(angle = 90, size = 10), axis.text.y = element_text(size=10), panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(), panel.background = element_blank(), axis.title=element_blank(), legend.title = element_text(size = 8),legend.text = element_text( size = 6)) + 
      #coord_flip() +
      #scale_fill_gradientn(colours=c("blue","lightblue","grey", "lightcoral", "red"), values = scales::rescale(c(min(testData$n),0-.Machine$double.eps,0,0+.Machine$double.eps,max(testData$n)))) +
      #scale_fill_gradientn(colours=c("blue4","lightblue","white", "lightcoral", "red4"), values = scales::rescale(c(min(testData$n),0-.Machine$double.eps,0,0+.Machine$double.eps,max(testData$n)))) +
      #scale_fill_gradientn(colours=c("white", "blue"))+
      theme_object() +
      ggtitle("homLength vs 1bp Insertions") +
      NULL
    #scale_y_continuous(limits = c(xmin,xmax))
    return(p)
  }
  
  
  ##tornado plot function
  tornadoplot <- function(newdata, sortType = "Start position", name = "", xmin=-Inf, xmax=Inf, Type = "Regular", ymax= 1)
  {
    if(!is.null(newdata)){
      newdata = newdata %>% filter(typeOrig != "Reference")
    }
    if(is.null(newdata) || nrow(newdata) == 0){
      return()
    }
    
    start_time = Sys.time()
    print("tornadoplot")
    
    ## the number of target sites in our data
    nrSubjects = length(unique(newdata$Subject))
    
    ##ensure we can order the way we want
    if(nrSubjects > 1){
      ##allow for sorting on either Target - Alias or vice versa
      if(input$tornadoSubjectAlias == "Target - Alias") {
        order = newdata %>% select(Subject, Alias) %>% 
          distinct() %>%
          arrange(Subject, Alias) %>%
          mutate(SubjectAlias = paste(Subject, Alias, sep = " - "))
      }
      else{
        order = newdata %>% select(Alias, Subject) %>% 
          distinct() %>%
          arrange(Alias, Subject) %>%
          mutate(SubjectAlias = paste(Subject, Alias, sep = " - "))
      }
      #put that order into a factor to ensure order is conserved in ggplot2
      newdata$SubjectAlias = factor(newdata$SubjectAlias, levels = order$SubjectAlias)
    }
    ##take the ordering from the sample list
    else{
      ##yes but take the correct list, depending on activated grouping
      if(is_grouped()){
        newdata$SubjectAlias = factor(newdata$SubjectAlias, levels = input$multiGroupReplicateOrder)
      } else{
        newdata$SubjectAlias = factor(newdata$SubjectAlias, levels = input$multiGroupOrder)
      }
    }
    
    end_time = Sys.time()-start_time
    print(paste("half: tornadoplot",end_time))
    
    ##pick up the Translocation color
    ##first count if translocation is used
    nrRowsWithTranslocation = newdata %>% filter(Translocation) %>% nrow()
    newdata = newdata %>%
      mutate(TranslocationColor = ifelse(Translocation, TranslocationColorReal, color))
    
    plot = ggplot(newdata)
    
    colourCode = hardcodedTypesDF()$Color
    colourCode = setNames(colourCode,hardcodedTypesDF()$Type)
    
    colourCode = colourCode[names(colourCode) %in% newdata$color | names(colourCode) %in% newdata$tdColor]
    
    ColorText = hardcodedTypesDF()
    ColorText = ColorText %>% filter(Type %in% names(colourCode))
    if(TranslocationColorReal %in% newdata$TranslocationColor){
      ColorText = rbind(ColorText, c(TranslocationColorReal,"translocation","#c994c7"))
      colourCode[[TranslocationColorReal]] = "#c994c7"
    }
    
    if(Type=="Regular"){
      ##new style, fewer objects
      if(nrRowsWithTranslocation == 0){
        plot = plot +
          geom_rect(aes(xmin=xmin, xmax=xmax, ymin=y.start, ymax=y.end, fill=color), alpha=1) + 
          ##WT data should only show a block
          geom_rect(data = newdata %>% filter(typeOrig != "WT"), aes(xmin=start.points, xmax=end.points, ymin=y.start, ymax=y.end, fill=tdColor), alpha=1)
      }
      ##old style
      else{
        plot = plot +
          geom_rect(aes(xmin=xmin, xmax=start.points+1, ymin=y.start, ymax=y.end, fill=color), alpha=1) + 
          geom_rect(aes(xmin=end.points, xmax=xmax, ymin=y.start, ymax=y.end, fill=TranslocationColor), alpha=1)+
          ##WT data should only show a block
          geom_rect(data = newdata %>% filter(typeOrig != "WT"), aes(xmin=start.points, xmax=end.points, ymin=y.start, ymax=y.end, fill=tdColor), alpha=1)
      }
    }else if (Type == "Inverted"){
      plot = plot +
        geom_rect(aes(xmin=start.points, xmax=end.points+1, ymin=y.start, ymax=y.end, fill = color), alpha=1)
    }else if (Type == "Inverted - show middle"){
      plot = plot +
        geom_rect(aes(xmin=((start.points+end.points)/2)-1, xmax=((start.points+end.points)/2)+1, ymin=y.start, ymax=y.end, fill = color), alpha=1)  
    }else{
      plot = plot +
        geom_rect(aes(xmin=closestto0-1, xmax=closestto0+1, ymin=y.start, ymax=y.end, fill = color), alpha=1)  
    }
    
    plot = plot + 
      scale_fill_manual(values = colourCode, breaks = names(colourCode), labels = ColorText$Text, na.value = "white") + #no guid is produced
      labs(x="Location", y="Fraction") + 
      #ggtitle(ggtitleLabel) + 
      scale_x_continuous(limits = c(xmin, xmax)) +
      theme_object() +
      NULL
    
    #create an scale_y_continous object to adjust
    scale_y_continuous = scale_y_continuous()
    if(is.numeric(ymax)){
      scale_y_continuous$limits = c(0, max(ymax,newdata$y.end)) 
    }
    
    if(!input$expandYaxis){
      scale_y_continuous$expand = c(0,0)
    }
    
    #get the labels
    if(input$YaxisValue == "#Reads"){
      ##reset this for reads
      scale_y_continuous$limits = NULL
    }
    plot = plot + scale_y_continuous
    
    if(input$YaxisValue == "Fraction"){
      aliases = newdata %>% group_by(Subject, SubjectAlias, Alias) %>% summarise(total = sum(countEvents)) 
      ##single target label
      if(nrSubjects == 1){
        aliases = aliases %>% mutate(Text = paste0(Alias," \n(n = ",total,")"))
      }
      ##multi target label
      else{
          aliases = aliases %>% mutate(Text = paste0(Alias," \n(n = ",total,")\n\n", Subject))
      }
      aliasesVec = aliases$Text
      names(aliasesVec) = aliases$SubjectAlias
    }
    
    ##perform facet_wrap and add custom labeller for 'Fraction'
    if(input$YaxisValue == "Fraction"){
      plot = plot + facet_wrap(SubjectAlias ~ . , ncol = input$nrCols, scales='free',
                               labeller = labeller(SubjectAlias = aliasesVec))
    } else{
      plot = plot + facet_wrap(SubjectAlias ~ ., ncol = input$nrCols, scales='free')
    }
    end_time = Sys.time()-start_time
    print(paste("half3: tornadoplot",end_time))
    
    ##add theme
    plot = plot + theme(strip.background = element_blank()) +
      theme_object()
    
    return(plot)
  }
  output$multi_list <- renderUI({
    req(input$Aliases)
    aliases = input$Aliases
    
    ##reading out this value should not trigger redrawing of this UI element, so isolate
    current_order <- restore_selection("multiGroupOrder", aliases, isolate(input$multiGroupOrder))
    
    # Preserve order from current input if available
    if (!is.null(current_order)) {
      # Keep only items still in aliases
      ordered <- current_order[current_order %in% aliases]
      # Add new items at the end
      new_items <- setdiff(aliases, ordered)
      aliases <- c(ordered, new_items)
    }
    
    dropdown(
      tags$h3("Sort Samples"),
      bucket_list(
        header = "This list determines the order in the graph",
        add_rank_list(
          input_id= "multiGroupOrder",
          text = "Re-order Samples here",
          labels = aliases
        ),
        group_name = "multiGroup",
        
      ),
      icon = icon("sort"),
      label = "Sort Samples"
    )
  })
  ##for sorting grouped samples
  output$multi_list_group <- renderUI({
    req(input$Aliases)
    
    if (!is_grouped()) {
      return(NULL)
    }
    
    allowedTabs <- c("Type","Homology","1bp insertion","Tornado",
                     "Efficiency","Target","Size","Alleles","Diversity","HeatmapEnds","HeatmapTwoEnds")
    
    if (!(input$tabs %in% allowedTabs)) {
      return(NULL)
    }
    
    req(filter_in_data())
    el <- filter_in_data()
    
    # current groups from data
    groups <- sort(unique(el[[input$GroupColumn]]))
    
    # get previous order WITHOUT triggering re-render
    current_order <- restore_selection("multiGroupReplicateOrder", groups, isolate(input$multiGroupReplicateOrder))
    
    # reconcile previous order with current data
    if (!is.null(current_order)) {
      current_order <- current_order[current_order %in% groups]
      groups <- c(current_order, setdiff(groups, current_order))
    }
    
    dropdown(
      tags$h3("Sort Grouped Samples"),
      bucket_list(
        header = "This list determines the order in the graph if grouping is possible",
        add_rank_list(
          input_id = "multiGroupReplicateOrder",
          text = "Re-order Grouped Samples here",
          labels = groups
        ),
        group_name = "multiGroupReplicate"
      ),
      icon = icon("sort"),
      label = "Sort Grouped Samples"
    )
  })
  
  output$type_list <- renderUI({
    req(input$Types)
    #print(input$Types)
    labels = hardcodedTypesDF()$Text[hardcodedTypesDF()$Type %in% input$Types]
    labels = restore_selection("order", labels, labels)
    dropdown(
      tags$h3("Sort Types"),
      bucket_list(
        header = "This list determines the order in the graph",
        add_rank_list(
          input_id= "order",
          text = "Re-order Types here",
          labels = labels
        ),
        group_name = "multiType",
        
      ),
      icon = icon("sort"),
      label = "Sort Type"
    )
  
    
    
  })
  
  ###### From: https://gitlab.com/snippets/16220 ########
  output$hover_info <- renderUI({
    req(tornadoPlotData())
    
    df = tornadoPlotData()
    
    hover <- input$plot_hover
    if(is.null(hover)){
      return()
    }
    #only on Alias
    if(is.null(hover$panelvar2)){
      point = df %>% filter(SubjectAlias == hover$panelvar1 & hover$y > y.start & hover$y < y.end)
    } else{
      point = df %>% filter(SubjectAlias == hover$panelvar1 & Subject == hover$panelvar2 & hover$y > y.start & hover$y < y.end)
    }
    
    if (nrow(point) == 0) return(NULL)
    
    left_px <- hover$coords_css$x
    top_px <- hover$coords_css$y
    
    style <- paste0("position:absolute;
                  padding: 5px;
                  z-index:100; background-color: rgba(200, 200, 245, 0.85); ",
                    "left:", left_px + 20, "px; top:", top_px + 20 , "px;")
    
    # actual tooltip created as wellPanel
    delSize = NULL
    if(point$size >0){
      if(point$size <10){
        delSize = paste0("<b> delSize: </b>", point$size, "<br/>","<b> del: </b>",point$del,"<br/>")
      } else{
        delSize = paste0("<b> delSize: </b>", point$size, "<br/>")
      }
      if(point$insSize == 0){
        delSize = paste0(delSize,"<b> homology: </b>", point$homology, " bp<br/>")
      }
    }
    insSize = NULL
    if(point$insSize >0){
      if(point$insSize <10){
        insSize = paste0("<b> insSize: </b>", point$insSize, "<br/>","<b> insert: </b>",point$insert,"<br/>")
      } else{
        insSize = paste0("<b> insSize: </b>", point$insSize, "<br/>")
      }
    }
    position = NULL
    if(point$typeOrig != "WT"){
      if(point$size>1){
        position = paste0("<b> position: </b>",point$start.points, " to ",point$end.points,"<br/>")
      } else{
        position = paste0("<b> position: </b>",point$start.points,"<br/>")
      }
      
    }
    #overwrite if SNV or DELINS of equal size
    if(point$size >0 & point$size == point$insSize){
      delSize = paste0("<b> mutation: </b>", point$del, " > ", point$insert, "<br/>")
      insSize = NULL
    }
    
    ##add HDR info
    if(point$typeOrig == "HDR" & point$SecondaryType != "HDR"){
      point$typeOrig = paste(point$typeOrig, point$SecondaryType)
    }
    
    wellPanel(
      style = style,
      p(HTML(paste0("<b> Type: </b>", point$typeOrig, "<br/>",
                    delSize,
                    insSize,
                    position,
                    "<b> Fraction: </b>", round(point$yheight,4), "<br/>",
                    NULL
      )
      ))
    )
  })
  
  ##function for aggregation
  combineOutcomes <- function(df){
    groupColumn = get_group_column()
    dfOut = df |> group_by(Subject, Outcome, !!sym(groupColumn), Alias) %>%
      summarise(fraction = sum(fraction))
    return(dfOut)
  }
  
  completeOutcomes <- function(df){
    ##perhaps add a dummy row to ensure always all samples are there?
    ##the nesting offers here only the combinations of Gene and Alias present in the data!!
    groupColumn = get_group_column()
    df_completed <- df %>% data.frame() %>% group_by(Subject) %>% 
      complete(Outcome, nesting(!!sym(groupColumn), Alias),fill = list(fraction = 0))
    return(df_completed)
  }
  
  calculateControls <- function(df, controls, sdValue = 3){
    dfTemp = df %>%
      group_by(Subject, Outcome) %>%
      mutate(meanControls = mean(fraction[Alias %in% controls]),
             sdMean = sd(fraction[Alias %in% controls])) %>%
      mutate(max = meanControls+sdValue*sdMean, min = meanControls-sdValue*sdMean)  
    return(dfTemp)
  }
  
  changeOutcome <- function(df, sigLevel){
    if(sigLevel == 0){
      dfOut = df %>% mutate(Outcome = paste(Type,delRelativeStart,delRelativeEnd,insSize,sep = "|"))
    }
    else if(sigLevel == 1){
      ##alter Outcome
      delSizeLabels = c(0,1,2,5,10,15,20,30,max(df$delSize))
      #homologySteps = c(0,0.9,2.1,5.1,100)
      
      dfOut = df %>%
        filter(deviant == FALSE) %>%
        mutate(Outcome = case_when(
          #Type == "DELETION" ~ paste(Type, "size:",cut(delSize, breaks = delSizeLabels),
          #                           "hom:",cut(homologyLength, breaks = homologySteps,include.lowest = T)),
          Type == "DELETION" ~ paste(Type, "size:",cut(delSize, breaks = delSizeLabels)),
          Type == "INSERTION" ~ paste(Type, "size:",cut(insSize, breaks = delSizeLabels)),
          Type == "DELINS" ~ paste(Type, "size:",cut(delSize, breaks = delSizeLabels)),
          Type == "TINS" ~ paste(Type, isFirstHit),
          Type == "INSERTION_1bp" ~ paste(Type),
          Type == "SNV" ~ paste(Type),
          ##TDs missing for now
          TRUE ~ Outcome
        ))
    } else if(sigLevel == 2){
      dfOut = df %>%
        filter(deviant == FALSE) %>%
        mutate(Outcome = case_when(
          Type == "DELETION" ~ paste(Type,"rest"),
          Type == "INSERTION" ~ paste(Type,"rest"),
          Type == "DELINS" ~ paste(Type,"rest"),
          Type == "TINS" ~ paste(Type),
          Type == "INSERTION_1bp" ~ paste(Type),
          Type == "SNV" ~ paste(Type),
          ##TDs missing for now
          TRUE ~ Outcome
        ))
    } else{
      stop("error")
    }
    dfDev = NULL
    if("deviant" %in% colnames(df)){
      dfDev = df %>% filter(deviant == TRUE)
    }
    dfOut = bind_rows(dfOut, dfDev)
    return(dfOut)
  }
  
  getDeviantOutcomes <- function(df, minValue = 2){
    groupColumn = get_group_column()
    dfOut = df %>%
      filter(fraction > max | fraction < min) %>%
      filter(!Alias %in% input$controls) %>%
      ##also group per Gene
      group_by(Subject, Outcome, !!sym(groupColumn)) %>%
      mutate(total = n()) %>%
      filter(total >= minValue) %>%
      ungroup() %>%
      select(Subject, Outcome) %>%
      distinct()
    return(dfOut)
  }
  
  markOutcomesAsDone <- function(df, deviant){
    ##add a deviant column
    if(!"deviant" %in% colnames(df)){
      df = df %>% mutate(deviant = F)
    }
    deviantDF = deviant %>% mutate(
      Subject_Outcome = paste(Subject, Outcome)
    )
    df = df %>% mutate(
      Subject_Outcome = paste(Subject, Outcome),
      deviant = (deviant == TRUE) | 
        (Subject_Outcome %in% deviantDF$Subject_Outcome)
    )
    return(df)
  }
  
  output$heatmapend_warning <- renderPrint({
    cat(messages$heatmapend_warning)
  })
  
  theme_object <- reactive({
    themeObj = theme()
    themeObj$text = element_text(size = input$theme_font)
    
    if(input$theme_background){
      themeObj$panel.background = element_blank()
    }
    if(input$theme_grid == FALSE){
      themeObj$panel.grid.major = element_blank()
      themeObj$panel.grid.minor = element_blank()
    }
    
    themeObj$axis.line = element_line(colour = 'black', linewidth = input$theme_line_thickness)
    themeObj$axis.ticks = element_line(colour = 'black', linewidth = input$theme_line_thickness)
    themeObj$axis.text = element_text(colour = "black")

    if(input$theme_text_vertical){
      themeObj$axis.text.x = element_text(angle = 90, hjust = 1, vjust=0.5, colour = "black")
    }
    themeObj
  })
  
}


# Run the application 
shinyApp(ui = ui, server = server)
