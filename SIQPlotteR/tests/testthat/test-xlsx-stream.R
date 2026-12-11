source(file.path(dirname(app_path()), "xlsx_stream.R"), local = TRUE)

test_that("column letters become column numbers", {
  expect_equal(xlsx_column_number(c("A", "Z", "AA", "AZ", "BR", "A")), c(1L, 26L, 27L, 52L, 70L, 1L))
})

test_that("XML entities are turned back into text", {
  expect_equal(xml_unescape(c("a &amp; b", "&lt;x&gt;", "&quot;&apos;", "&#65;&#x42;", NA, "plain")),
               c("a & b", "<x>", "\"'", "AB", NA, "plain"))
  ## &amp;lt; is the text "&lt;", not "<"
  expect_equal(xml_unescape("&amp;lt;"), "&lt;")
})

test_that("cells are read with inline text, numbers, shared strings and empty cells", {
  xml <- paste0(
    '<row r="1"><c r="A1" t="inlineStr"><is><t>countEvents</t></is></c><c r="B1" t="s"><v>0</v></c></row>',
    '<row r="2"><c r="A2" t="n"><v>88</v></c><c r="B2" t="s"><v>1</v></c><c r="C2" t="inlineStr" /></row>',
    '<row r="3"><c r="A3"><v>5.9e-05</v></c><c r="B3" t="inlineStr"><is><r><t>a &amp; </t></r><r><t>b</t></r></is></c>',
    '<c r="C3" t="b"><v>1</v></c></row>')
  cells <- xlsx_parse_cells(xml, shared = c("Alias", "sample 1"))
  expect_equal(cells$row, c(1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L))
  expect_equal(cells$col, c(1L, 2L, 1L, 2L, 3L, 1L, 2L, 3L))
  expect_equal(cells$value, c("countEvents", "Alias", "88", "sample 1", NA, "5.9e-05", "a & b", "1"))
  expect_equal(cells$type, c("inlineStr", "str", "n", "str", "inlineStr", "n", "inlineStr", "b"))
})

test_that("column numbers become column letters", {
  expect_equal(vapply(c(1, 26, 27, 52, 70, 703), xlsx_column_letters, character(1)),
               c("A", "Z", "AA", "AZ", "BR", "AAA"))
})

## rows as the SIQ export writes them: every cell written out, text inline
full_rows <- paste0(
  '<sheetData><row r="1"><c r="A1" t="inlineStr"><is><t>countEvents</t></is></c><c r="B1" t="inlineStr"><is><t>Alias</t></is></c>',
  '<c r="C1" t="inlineStr"><is><t>Split</t></is></c></row>',
  '<row r="2"><c r="A2" t="n"><v>88</v></c><c r="B2" t="inlineStr"><is><t>a &amp; b</t></is></c><c r="C2" t="inlineStr" /></row>',
  '<row r="3"><c r="A3" t="n"><v>5.9e-05</v></c><c r="B3" t="s"><v>1</v></c><c r="C3" t="b"><v>1</v></c></row>')

test_that("the fast way gives the same as cell by cell", {
  shared <- c("x", "sample 1")
  fast <- xlsx_rows_fast(full_rows, shared)
  expect_false(is.null(fast))
  expect_equal(unname(fast), xlsx_rows_by_cell(full_rows, shared))
  expect_equal(fast[[2]], c("\001Alias", "\001a & b", "\001sample 1"))
  expect_equal(fast[[3]], c("\001Split", NA, "\0021"))
})

test_that("the fast way gives up on rows it cannot read safely", {
  ## a missing cell (Excel leaves out empty cells)
  expect_null(xlsx_rows_fast(sub('<c r="B2" t="inlineStr"><is><t>a &amp; b</t></is></c>', "", full_rows, fixed = TRUE)))
  ## a short last row
  expect_null(xlsx_rows_fast(sub('<c r="C3" t="b"><v>1</v></c>', "", full_rows, fixed = TRUE)))
  ## rows of different lengths
  expect_null(xlsx_rows_fast(paste0('<row r="1"><c r="A1" t="inlineStr"><is><t>a</t></is></c><c r="B1" t="inlineStr"><is><t>b</t></is></c></row>',
                                    '<row r="2"><c r="A2"><v>1</v></c></row>')))
  ## a formula
  expect_null(xlsx_rows_fast(sub('<v>88</v>', '<f>1+1</f><v>2</v>', full_rows, fixed = TRUE)))
  ## a tab in a value
  expect_null(xlsx_rows_fast(sub("a &amp; b", "a\tb", full_rows, fixed = TRUE)))
  ## shared strings without the table
  expect_null(xlsx_rows_fast(full_rows, NULL))
})

test_that("a sheet read in pieces equals what readxl reads", {
  f <- file.path(dirname(app_path()), "data", "20220609_220725_SIQ.xlsx")
  skip_if_not(file.exists(f), "example data not found")
  for(sheet in c("rawData", "Information")){
    a <- readxl::read_excel(f, sheet = sheet, guess_max = 1e6)
    ## small pieces, so that many rows are split over two pieces
    b <- read_xlsx_streaming(f, sheet, chunk_bytes = 2e5)
    expect_equal(names(b), names(a))
    expect_equal(nrow(b), nrow(a))
    for(n in names(a)) expect_equal(b[[n]], a[[n]])
  }
})

test_that("only Excel files over 150 MB are read in pieces", {
  f <- file.path(dirname(app_path()), "data", "20220609_220725_SIQ.xlsx")
  skip_if_not(file.exists(f), "example data not found")
  expect_equal(xlsx_sheet_entry(f, "rawData"), "xl/worksheets/sheet1.xml")
  expect_true(xlsx_sheet_size(f, "rawData") > 0)
  expect_true(is.na(xlsx_sheet_size(f, "no such sheet")))
  expect_equal(XLSX_STREAMING_FROM, 150e6)
  expect_false(xlsx_read_in_pieces(f))
  expect_false(xlsx_read_in_pieces(tempfile()))
  expect_true(xlsx_read_in_pieces(f, from = file.size(f) - 1))
})
