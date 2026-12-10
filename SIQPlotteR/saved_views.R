## Saved plots of SIQPlotteR ("Saved plots" tab), after the one in music_screens.
##
## Saving uses Shiny's server-side bookmarking: Shiny writes the input values to
## <state path>/<id>/input.rds (and our own values to values.rds), and we write a
## meta.json next to it with the name, owner, plot tab and data source. Restoring
## opens the app with ?_state_id_=<id>; Shiny then puts the saved values back into
## the inputs while the page is built.
##
## Only used when the SIQ database can be read and config.yml names a writable
## state_path (see config.example.yml).

## kept in an option rather than a global variable, so it can be reached from
## wherever these functions are called (also from the tests)
state_path <- function(){
  getOption("siqplotter.state_path", default = NULL)
}

set_state_path <- function(path){
  options(siqplotter.state_path = path)
  invisible(path)
}

## number of automatic saves (PDF exports) kept per user. Views saved with the
## "Save current view" button, and views that were renamed, are never pruned
SAVED_PLOTS_KEEP = 100

## inputs that must never end up in a saved view
BOOKMARK_EXCLUDE_PATTERNS = c(
  "^USERNAME$",       ## set from the proxy header, never restore another user's name
  "^saved_plot_",     ## the Saved plots tab itself
  "^siq_",            ## the Database tab: its choices come from the database at that moment
  "^login", "^logout",
  "^file1$",          ## the uploaded file is stored separately, once (see store_upload)
  "^plot_hover$",
  "_rows_selected$", "_rows_current$", "_rows_all$", "_row_last_clicked$",
  "_cell_clicked$", "_cells_selected$", "_columns_selected$",
  "_state$", "_search$", "_search_columns$"
)

## inputs whose choices are only known once the data is loaded: the browser cannot
## restore them by itself, the server applies them when their choices are known
BOOKMARK_MANUAL_RESTORE = c("AliasColumn", "GroupColumn", "Subject", "Types", "Aliases",
                            "controls", "controlsX", "controlsY", "genotype", "dose",
                            "alleleTopOutcomesSample", "tableColumn", "HeatmapEnds_controls",
                            "minEvents", "multiGroupOrder", "multiGroupReplicateOrder", "order",
                            "colorPalette")

## the sortable lists: for these the order is the value
BOOKMARK_ORDERED = c("multiGroupOrder", "multiGroupReplicateOrder", "order")

## state ids are alphanumeric (as Shiny's own); everything here builds paths that are
## passed to unlink(), so check them
valid_bookmark_id <- function(id){
  is.character(id) && length(id) == 1 && !is.na(id) && grepl("^[a-zA-Z0-9]+$", id)
}

## same format Shiny uses for its own state ids
new_bookmark_id <- function(bytes = 8){
  paste(format(as.hexmode(sample(256, bytes, replace = TRUE) - 1), width = 2), collapse = "")
}

bookmark_dir <- function(id, path = state_path()){
  if(!valid_bookmark_id(id)) stop("Invalid bookmark id: ", id)
  file.path(path, id)
}

bookmark_meta_file <- function(id, path = state_path()){
  file.path(bookmark_dir(id, path), "meta.json")
}

## TRUE when the state directory exists (or can be made) and can be written to
bookmark_state_ready <- function(path = state_path()){
  if(is.null(path) || !nzchar(path)) return(FALSE)
  if(!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if(!dir.exists(path)) return(FALSE)
  file.access(path, mode = 2) == 0
}

## ── meta.json ──────────────────────────────────────────────────────────────

## one value from a parsed meta.json
meta_value <- function(meta, field, default = ""){
  value = meta[[field]]
  if(is.null(value) || length(value) == 0 || is.na(value[1])) return(default)
  value[1]
}

write_bookmark_meta <- function(id, meta, path = state_path()){
  dir = bookmark_dir(id, path)
  if(!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  target = bookmark_meta_file(id, path)
  tmp    = paste0(target, ".tmp")
  writeLines(jsonlite::toJSON(meta, auto_unbox = TRUE, pretty = TRUE), tmp, useBytes = TRUE)
  ## write and rename in the same directory, so a dropped network share never leaves
  ## half a meta.json behind
  ok = suppressWarnings(file.rename(tmp, target))
  if(!ok){
    ok = file.copy(tmp, target, overwrite = TRUE)
    unlink(tmp)
  }
  if(!ok) warning("Could not write the saved plot details of ", id)
  invisible(ok)
}

read_bookmark_meta <- function(id, path = state_path()){
  if(!valid_bookmark_id(id)) return(NULL)
  f = bookmark_meta_file(id, path)
  if(!file.exists(f)) return(NULL)
  meta = tryCatch(jsonlite::fromJSON(f, simplifyVector = TRUE), error = function(e){
    message("[saved plots] unreadable meta.json in ", id, ": ", conditionMessage(e))
    NULL
  })
  if(is.null(meta)) return(NULL)
  ## the directory name is the truth, not what the file claims
  meta$id = id
  meta
}

## ── listing and editing ────────────────────────────────────────────────────

## all saved views as a data frame, newest first; NULL when there are none.
## Directories without a readable meta.json are skipped
list_bookmarks <- function(path = state_path()){
  if(!bookmark_state_ready(path)) return(NULL)
  ids = list.dirs(path, full.names = FALSE, recursive = FALSE)
  ids = ids[vapply(ids, valid_bookmark_id, logical(1))]
  if(length(ids) == 0) return(NULL)
  metas = lapply(ids, read_bookmark_meta, path = path)
  metas = metas[!vapply(metas, is.null, logical(1))]
  if(length(metas) == 0) return(NULL)
  df = do.call(rbind, lapply(metas, function(m){
    data.frame(
      id       = meta_value(m, "id"),
      name     = meta_value(m, "name", "(unnamed)"),
      user     = meta_value(m, "user", "unknown"),
      tab      = meta_value(m, "tab"),
      data     = meta_value(m, "data"),
      file     = meta_value(m, "file"),
      source   = meta_value(m, "source", "manual"),
      renamed  = isTRUE(as.logical(meta_value(m, "renamed", FALSE))),
      created  = meta_value(m, "created"),
      modified = meta_value(m, "modified"),
      stringsAsFactors = FALSE
    )
  }))
  df[order(df$created, decreasing = TRUE), , drop = FALSE]
}

delete_bookmark <- function(id, path = state_path()){
  dir = bookmark_dir(id, path)
  if(!dir.exists(dir)) return(invisible(FALSE))
  unlink(dir, recursive = TRUE)
  invisible(!dir.exists(dir))
}

rename_bookmark <- function(id, new_name, path = state_path()){
  meta = read_bookmark_meta(id, path)
  if(is.null(meta)) return(invisible(FALSE))
  meta$name     = new_name
  ## a renamed view is worth keeping: pruning skips it from now on
  meta$renamed  = TRUE
  meta$modified = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  write_bookmark_meta(id, meta, path)
}

## copy a view; the copy belongs to whoever made it
duplicate_bookmark <- function(id, new_name, user, path = state_path()){
  src = bookmark_dir(id, path)
  if(!dir.exists(src)) return(invisible(NULL))
  meta = read_bookmark_meta(id, path)
  if(is.null(meta)) return(invisible(NULL))
  new_id  = new_bookmark_id()
  new_dir = bookmark_dir(new_id, path)
  dir.create(new_dir, recursive = TRUE, showWarnings = FALSE)
  files = list.files(src, full.names = TRUE)
  files = files[basename(files) != "meta.json"]
  if(length(files) > 0) file.copy(files, new_dir, overwrite = TRUE)
  now = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  meta$id       = new_id
  meta$name     = new_name
  meta$user     = user
  ## a copy is made on purpose, never prune it
  meta$source   = "manual"
  meta$renamed  = TRUE
  meta$created  = now
  meta$modified = now
  write_bookmark_meta(new_id, meta, path)
  invisible(new_id)
}

## drop the oldest automatic saves of one user, keeping the newest `keep`
prune_bookmarks <- function(user, keep = SAVED_PLOTS_KEEP, path = state_path()){
  df = list_bookmarks(path)
  if(is.null(df) || nrow(df) == 0) return(invisible(0L))
  auto = df[df$user == user & df$source == "pdf_export" & !df$renamed, , drop = FALSE]
  if(nrow(auto) <= keep) return(invisible(0L))
  drop_ids = auto$id[seq.int(keep + 1L, nrow(auto))]
  for(id in drop_ids) delete_bookmark(id, path)
  message("[saved plots] pruned ", length(drop_ids), " automatic save(s) of ", user)
  invisible(length(drop_ids))
}

## ── used by the server ─────────────────────────────────────────────────────

## names of the inputs to leave out of a saved view
bookmark_exclude_names <- function(input_names){
  if(length(input_names) == 0) return(character(0))
  hits = Reduce(`|`, lapply(BOOKMARK_EXCLUDE_PATTERNS, grepl, x = input_names))
  input_names[hits]
}

## the saved value as far as it is one of the choices now, otherwise the default.
## A sortable list keeps the saved order and gets new choices added at the end
restore_choice <- function(value, choices, default, ordered = FALSE){
  if(is.null(value)) return(default)
  ## compared as text (a saved number can come back as text), returned as the choices are
  if(ordered){
    kept = choices[match(as.character(value), as.character(choices), 0L)]
    if(length(kept) == 0) return(default)
    return(c(kept, choices[!as.character(choices) %in% as.character(kept)]))
  }
  value = choices[as.character(choices) %in% as.character(value)]
  if(length(value) == 0) return(default)
  value
}

## TRUE once an input shows the saved value: then it no longer needs restoring
restore_done <- function(saved, current, ordered = FALSE){
  if(is.null(current)) return(FALSE)
  saved = as.character(saved)
  current = as.character(current)
  if(ordered) identical(saved, current) else setequal(saved, current)
}

## default name for a new save: the plot tab plus the time
default_bookmark_name <- function(tab){
  if(is.null(tab) || !nzchar(tab)) tab = "View"
  paste0(tab, " ", format(Sys.time(), "%Y-%m-%d %H:%M"))
}

## an uploaded data file is stored once in <state path>/uploads, named after its
## contents, so saving many views of the same upload costs no extra space.
## Returns the stored file name, or NULL when it could not be stored
store_upload <- function(datapath, name, path = state_path()){
  if(is.null(datapath) || !file.exists(datapath)) return(NULL)
  dir = file.path(path, "uploads")
  if(!dir.exists(dir)) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ext = tolower(tools::file_ext(name))
  stored = paste0(unname(tools::md5sum(datapath)), if(nzchar(ext)) paste0(".", ext))
  target = file.path(dir, stored)
  if(!file.exists(target) && !file.copy(datapath, target)) return(NULL)
  stored
}

## the path of a stored upload, NULL when it is gone
upload_path <- function(stored, path = state_path()){
  if(is.null(stored) || !grepl("^[a-f0-9]{32}(\\.[a-z0-9]+)?$", stored)) return(NULL)
  f = file.path(path, "uploads", stored)
  if(file.exists(f)) f else NULL
}
