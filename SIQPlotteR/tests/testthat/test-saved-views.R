source(file.path(dirname(app_path()), "saved_views.R"), local = TRUE)

tmp_state <- function(){
  dir <- tempfile("siq_state_")
  dir.create(dir)
  dir
}

save_meta <- function(path, id, user, source = "pdf_export", created = "2026-12-10 10:00:00", name = id){
  write_bookmark_meta(id, list(id = id, name = name, user = user, tab = "Tornado", data = "Example data",
                               file = "", source = source, renamed = FALSE,
                               created = created, modified = created), path)
}

test_that("only alphanumeric ids are accepted, as they become folder names", {
  expect_true(valid_bookmark_id("a1b2c3"))
  expect_false(valid_bookmark_id("../etc"))
  expect_false(valid_bookmark_id(""))
  expect_false(valid_bookmark_id(c("a", "b")))
  expect_true(valid_bookmark_id(new_bookmark_id()))
})

test_that("saved views are listed newest first, with their details", {
  path <- tmp_state()
  save_meta(path, "aaa1", "anna", created = "2026-12-10 09:00:00")
  save_meta(path, "bbb2", "bob",  created = "2026-12-10 11:00:00")
  dir.create(file.path(path, "uploads"))
  df <- list_bookmarks(path)
  expect_equal(df$id, c("bbb2", "aaa1"))
  expect_equal(df$user, c("bob", "anna"))
  expect_equal(df$data, c("Example data", "Example data"))
})

test_that("renaming marks a view as kept, duplicating gives a copy to the new user", {
  path <- tmp_state()
  save_meta(path, "aaa1", "anna")
  writeLines("x", file.path(path, "aaa1", "input.rds"))
  rename_bookmark("aaa1", "my figure", path)
  meta <- read_bookmark_meta("aaa1", path)
  expect_equal(meta$name, "my figure")
  expect_true(isTRUE(meta$renamed))
  new_id <- duplicate_bookmark("aaa1", "copy", "bob", path)
  copy <- read_bookmark_meta(new_id, path)
  expect_equal(copy$user, "bob")
  expect_equal(copy$source, "manual")
  expect_true(file.exists(file.path(path, new_id, "input.rds")))
  delete_bookmark("aaa1", path)
  expect_false(dir.exists(file.path(path, "aaa1")))
})

test_that("pruning drops only the oldest automatic saves of that user", {
  path <- tmp_state()
  for(i in 1:4) save_meta(path, paste0("auto", i), "anna", created = sprintf("2026-12-10 10:0%d:00", i))
  save_meta(path, "manual1", "anna", source = "manual", created = "2026-12-01 10:00:00")
  save_meta(path, "bob1", "bob", created = "2026-12-01 10:00:00")
  prune_bookmarks("anna", keep = 2, path = path)
  expect_equal(sort(list_bookmarks(path)$id), c("auto3", "auto4", "bob1", "manual1"))
})

test_that("inputs of the proxy, the database tab and table clicks are not saved", {
  ids <- c("USERNAME", "Aliases", "siq_filter_owner", "saved_plot_open", "file1",
           "datatable_rows_selected", "plot_hover", "login-button", "Types")
  expect_equal(bookmark_exclude_names(ids),
               c("USERNAME", "siq_filter_owner", "saved_plot_open", "file1",
                 "datatable_rows_selected", "plot_hover", "login-button"))
})

test_that("a saved selection is used as far as it is one of the choices", {
  expect_equal(restore_choice(c("a", "x"), c("a", "b"), "b"), "a")
  expect_equal(restore_choice("x", c("a", "b"), "b"), "b")
  expect_equal(restore_choice(NULL, c("a", "b"), "b"), "b")
  expect_equal(restore_choice("1000", c(0, 1, 1000), 1), 1000)
})

test_that("a saved order keeps its order and gets new choices at the end", {
  expect_equal(restore_choice(c("c", "a"), c("a", "b", "c"), NULL, ordered = TRUE), c("c", "a", "b"))
  expect_null(restore_choice("x", c("a", "b"), NULL, ordered = TRUE))
})

test_that("a value is restored once its input shows it", {
  expect_true(restore_done(c("a", "b"), c("b", "a")))
  expect_false(restore_done(c("a", "b"), c("a", "b"), ordered = FALSE) == FALSE)
  expect_false(restore_done(c("a", "b"), c("b", "a"), ordered = TRUE))
  expect_false(restore_done("a", NULL))
  expect_true(restore_done(1000, "1000"))
})

test_that("an upload is stored once, named after its contents", {
  path <- tmp_state()
  f <- tempfile(fileext = ".txt")
  writeLines("Alias\tcountEvents\na\t1", f)
  stored <- store_upload(f, "my data.TXT", path)
  expect_match(stored, "^[a-f0-9]{32}\\.txt$")
  expect_equal(store_upload(f, "again.txt", path), stored)
  expect_equal(length(list.files(file.path(path, "uploads"))), 1L)
  expect_true(file.exists(upload_path(stored, path)))
  expect_null(upload_path("../../secret.txt", path))
  expect_null(upload_path(paste0(strrep("0", 32), ".txt"), path))
})
