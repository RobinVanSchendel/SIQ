## Reading a large Excel sheet with little memory.
##
## readxl reads a whole sheet into memory before it builds the table. A sheet is XML inside the
## .xlsx (a zip file), and it can be ten times larger than the .xlsx: the rawData sheet of a
## 106 MB export was 1 GB of XML, and readxl needed 11 GB to read it, which crashed the server.
## read_xlsx_streaming() reads the sheet in pieces straight from the zip file and keeps only
## the values. read_excel_sheet() uses it for large Excel files and readxl for all others.

## sheets of Excel files larger than this (in bytes) are read in pieces; smaller files are read
## with readxl, which is faster but needs about ten times the size of the sheet's XML in memory
## (that needs enough memory or swap on the server)
XLSX_STREAMING_FROM = 150e6

## whether the sheets of this Excel file are read in pieces
xlsx_read_in_pieces <- function(path, from = XLSX_STREAMING_FROM){
  size = file.size(path)
  !is.na(size) && size > from
}

## the file inside the .xlsx that holds the sheet with this name
xlsx_sheet_entry <- function(path, sheet){
  workbook = paste(readLines(unz(path, "xl/workbook.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  sheets = stringi::stri_match_all_regex(workbook, "<sheet\\b[^>]*>")[[1]][, 1]
  names = xml_unescape(stringi::stri_match_first_regex(sheets, "\\bname=\"([^\"]*)\"")[, 2])
  ids = stringi::stri_match_first_regex(sheets, "\\br:id=\"([^\"]*)\"")[, 2]
  id = ids[match(sheet, names)]
  if(is.na(id)) stop("Sheet '", sheet, "' not found")
  rels = paste(readLines(unz(path, "xl/_rels/workbook.xml.rels"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  relations = stringi::stri_match_all_regex(rels, "<Relationship\\b[^>]*>")[[1]][, 1]
  rel_ids = stringi::stri_match_first_regex(relations, "\\bId=\"([^\"]*)\"")[, 2]
  target = stringi::stri_match_first_regex(relations[match(id, rel_ids)], "\\bTarget=\"([^\"]*)\"")[, 2]
  ## the target is relative to xl/, or absolute from the root of the zip file
  if(startsWith(target, "/")) sub("^/", "", target) else paste0("xl/", target)
}

## size of the sheet's XML in bytes, NA when it cannot be told
xlsx_sheet_size <- function(path, sheet){
  tryCatch({
    entry = xlsx_sheet_entry(path, sheet)
    files = utils::unzip(path, list = TRUE)
    files$Length[files$Name == entry][1]
  }, error = function(e) NA_real_)
}

## readxl for normal Excel files, read_xlsx_streaming for very large ones. progress (optional) is
## called with the part read so far (0 to 1) while a sheet is read in pieces
read_excel_sheet <- function(path, sheet, guess_max = 100000, progress = NULL){
  if(xlsx_read_in_pieces(path)){
    size = xlsx_sheet_size(path, sheet)
    message("Excel file of ", round(file.size(path) / 1e6), " MB: reading sheet ", sheet, " (",
            round(size / 1e6), " MB of XML) in pieces")
    return(read_xlsx_streaming(path, sheet, progress = progress, size = size))
  }
  readxl::read_excel(path, sheet = sheet, guess_max = guess_max)
}

## the five XML entities, and numeric character references
xml_unescape <- function(x){
  if(!any(grepl("&", x, fixed = TRUE), na.rm = TRUE)) return(x)
  x = stringi::stri_replace_all_fixed(x, c("&lt;", "&gt;", "&quot;", "&apos;"), c("<", ">", "\"", "'"),
                                      vectorize_all = FALSE)
  numeric_ref = !is.na(x) & grepl("&#", x, fixed = TRUE)
  if(any(numeric_ref)){
    x[numeric_ref] = vapply(x[numeric_ref], function(s){
      refs = stringi::stri_match_all_regex(s, "&#(x?)([0-9A-Fa-f]+);")[[1]]
      for(k in seq_len(nrow(refs))){
        code = strtoi(refs[k, 3], base = if(refs[k, 2] == "x") 16L else 10L)
        s = stringi::stri_replace_first_fixed(s, refs[k, 1], intToUtf8(code))
      }
      s
    }, character(1), USE.NAMES = FALSE)
  }
  stringi::stri_replace_all_fixed(x, "&amp;", "&")
}

## column number from the letters of a cell reference: A = 1, Z = 26, AA = 27
xlsx_column_number <- function(letters){
  ## a sheet has few distinct columns: work them out once each
  distinct = unique(letters)
  numbers = vapply(distinct, function(l){
    n = 0L
    for(code in utf8ToInt(l)) n = n * 26L + (code - 64L)
    n
  }, integer(1), USE.NAMES = FALSE)
  numbers[match(letters, distinct)]
}

## the shared strings of the workbook (text that cells refer to by number), NULL when there are none
xlsx_shared_strings <- function(path){
  if(!"xl/sharedStrings.xml" %in% utils::unzip(path, list = TRUE)$Name) return(NULL)
  xml = paste(readLines(unz(path, "xl/sharedStrings.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  items = stringi::stri_match_all_regex(xml, "(?s)<si>(.*?)</si>|<si\\s*/>")[[1]][, 2]
  items[is.na(items)] = ""
  ## phonetic runs are not part of the text; the text is in the <t> elements
  items = stringi::stri_replace_all_regex(items, "(?s)<rPh\\b.*?</rPh>", "")
  xml_unescape(stringi::stri_replace_all_regex(items, "<[^>]*>", ""))
}

## the cells in a piece of sheet XML (whole rows only): row, column, type and text value
xlsx_parse_cells <- function(xml, shared = NULL){
  cells = stringi::stri_match_all_regex(xml, "(?s)<c\\b([^>]*?)(?:/>|>(.*?)</c>)")[[1]]
  if(nrow(cells) == 0 || is.na(cells[1, 1])) return(NULL)
  attrs = cells[, 2]
  inner = cells[, 3]
  ref = stringi::stri_match_first_regex(attrs, "\\br=\"([A-Z]+)([0-9]+)\"")
  type = stringi::stri_match_first_regex(attrs, "\\bt=\"([a-zA-Z]+)\"")[, 2]
  type[is.na(type)] = "n"
  value = rep(NA_character_, length(inner))
  inline = type == "inlineStr" & !is.na(inner)
  if(any(inline)){
    text = inner[inline]
    ## phonetic runs are not part of the text (rare, so only removed when there are any)
    if(any(grepl("<rPh", text, fixed = TRUE))) text = stringi::stri_replace_all_regex(text, "(?s)<rPh\\b.*?</rPh>", "")
    value[inline] = stringi::stri_replace_all_regex(text, "<[^>]*>", "")
  }
  other = !inline & !is.na(inner)
  if(any(other)) value[other] = stringi::stri_match_first_regex(inner[other], "(?s)<v>(.*?)</v>")[, 2]
  value = xml_unescape(value)
  shared_cell = type == "s" & !is.na(value)
  if(any(shared_cell)){
    if(is.null(shared)) stop("The sheet refers to shared strings, but the workbook has none")
    value[shared_cell] = shared[as.integer(value[shared_cell]) + 1L]
    type[shared_cell] = "str"
  }
  value[!is.na(value) & value == ""] = NA_character_
  data.frame(row = as.integer(ref[, 3]), col = xlsx_column_number(ref[, 2]),
             type = type, value = value, stringsAsFactors = FALSE)
}

## column letters from a column number: 1 = A, 27 = AA
xlsx_column_letters <- function(n){
  s = ""
  while(n > 0){
    s = paste0(LETTERS[(n - 1) %% 26 + 1], s)
    n = (n - 1) %/% 26
  }
  s
}

## Rows of sheet XML as columns of text. A text value starts with \001, a TRUE/FALSE value with
## \002; numbers have no mark. This is the fast way: the tags are removed in a few passes over
## the whole piece, and data.table::fread splits what is left (cells end with a tab, rows with a
## new line). It needs every cell of every row to be written out, which the SIQ export does.
## Returns NULL when the piece is not like that (formulas, missing cells, tabs in the values,
## ...); then xlsx_rows_by_cell is used.
xlsx_rows_fast <- function(xml, shared = NULL){
  start = stringi::stri_locate_first_fixed(xml, "<row")[1, 1]
  if(is.na(start)) return(list())
  if(start > 1) xml = stringi::stri_sub(xml, start)
  if(stringi::stri_detect_charclass(xml, "[\\t\\n\\r\\u0001-\\u0005]")) return(NULL)
  n_rows = stringi::stri_count_fixed(xml, "<row")
  ## one pass: each cell's start tag becomes \004 type \005 (with a / for an empty cell), and row
  ## start tags become \004\005; a start tag with other attributes stays, and the piece is then
  ## read cell by cell
  x = stringi::stri_replace_all_regex(xml, paste0("<c r=\"[A-Z]+[0-9]+\"(?: s=\"[0-9]+\")?(?: t=\"([a-zA-Z]+)\")?",
                                                  "(?: s=\"[0-9]+\")?( ?/)?>|<row\\b[^>]*>"), "\004$1$2\005")
  types = c("inlineStr", "str", "e", "d", "b", "n", "")
  marks = c("\001", "\001", "\001", "\001", "\002", "", "")
  if(!is.null(shared)){
    types = c(types, "s")
    marks = c(marks, "\003")
  }
  from = c(paste0("\004", types, " /\005"), paste0("\004", types, "/\005"), paste0("\004", types, "\005"),
           "</c>", "</row>", "<is>", "</is>", "<v>", "</v>", "<t>", "</t>", "\t\n")
  to = c(rep("\t", 2 * length(types)), marks, "\t", "\n", "", "", "", "", "", "", "\n")
  x = stringi::stri_replace_all_fixed(x, from, to, vectorize_all = FALSE)
  if(stringi::stri_detect_charclass(x, "[<\\u0004]")) return(NULL)
  n_tabs = stringi::stri_count_fixed(x, "\t")
  d = tryCatch(data.table::fread(text = x, sep = "\t", quote = "", header = FALSE, colClasses = "character",
                                 na.strings = "", strip.white = FALSE, fill = FALSE, blank.lines.skip = FALSE,
                                 encoding = "UTF-8", showProgress = FALSE, data.table = FALSE),
               warning = function(w) NULL, error = function(e) NULL)
  rm(x)
  ## every row must have been split into the same number of cells (fread reads rows of different
  ## lengths as one column), and each row must end in the last column
  if(is.null(d) || nrow(d) != n_rows || n_tabs != n_rows * (ncol(d) - 1)) return(NULL)
  if(stringi::stri_count_fixed(xml, paste0("<c r=\"", xlsx_column_letters(ncol(d)))) != n_rows) return(NULL)
  lapply(d, function(v){
    if(any(grepl("&", v, fixed = TRUE))) v = xml_unescape(v)
    s = which(stringi::stri_startswith_fixed(v, "\003"))
    if(length(s)) v[s] = paste0("\001", shared[as.integer(stringi::stri_sub(v[s], 2)) + 1L])
    v
  })
}

## the same as xlsx_rows_fast, cell by cell: slower, but for any sheet XML
xlsx_rows_by_cell <- function(xml, shared = NULL){
  cells = xlsx_parse_cells(xml, shared)
  if(is.null(cells)) return(list())
  marker = ifelse(cells$type == "n", "", ifelse(cells$type == "b", "\002", "\001"))
  value = ifelse(is.na(cells$value), NA_character_, paste0(marker, cells$value))
  rows = sort(unique(cells$row))
  i = match(cells$row, rows)
  lapply(seq_len(max(cells$col)), function(j){
    v = rep(NA_character_, length(rows))
    here = cells$col == j
    v[i[here]] = value[here]
    v
  })
}

## the sheet as a tibble: the first row gives the column names; a column is numeric when all its
## values are numbers, logical when all are TRUE/FALSE cells, and text otherwise (as readxl does)
read_xlsx_streaming <- function(path, sheet, chunk_bytes = 32e6, progress = NULL, size = NA){
  shared = xlsx_shared_strings(path)
  con = unz(path, xlsx_sheet_entry(path, sheet), open = "rb")
  on.exit(close(con))
  end_tag = charToRaw("</row>")
  pieces = list()          ## per piece: a list of column vectors (text)
  header = NULL
  not_number = logical(0)  ## per column: has a value that is not a number
  not_bool = logical(0)    ## per column: has a value that is not a TRUE/FALSE cell
  rest = raw(0)
  read_so_far = 0
  repeat {
    bytes = readBin(con, "raw", n = chunk_bytes)
    read_so_far = read_so_far + length(bytes)
    if(!is.null(progress) && !is.na(size) && size > 0) progress(min(1, read_so_far / size))
    ## what is left after the last row is the end of the sheet, without cells
    if(length(bytes) == 0) break
    bytes = c(rest, bytes)
    hits = grepRaw(end_tag, bytes, fixed = TRUE, all = TRUE)
    if(length(hits) == 0){
      rest = bytes
      next
    }
    end = max(hits) + length(end_tag) - 1L
    xml = rawToChar(bytes[seq_len(end)])
    Encoding(xml) = "UTF-8"
    rest = if(end < length(bytes)) bytes[(end + 1L):length(bytes)] else raw(0)
    rm(bytes)
    columns = xlsx_rows_fast(xml, shared)
    if(is.null(columns)) columns = xlsx_rows_by_cell(xml, shared)
    rm(xml)
    if(length(columns) == 0) next
    if(is.null(header)){
      header = vapply(columns, function(v) if(is.na(v[1])) "" else sub("^[\001\002]", "", v[1]), character(1))
      columns = lapply(columns, `[`, -1)
    }
    if(length(columns[[1]]) == 0) next
    ncols = max(length(not_number), length(columns))
    length(not_number) = ncols
    length(not_bool) = ncols
    not_number[is.na(not_number)] = FALSE
    not_bool[is.na(not_bool)] = FALSE
    for(j in seq_along(columns)){
      v = columns[[j]]
      text = which(stringi::stri_startswith_fixed(v, "\001"))
      bool = which(stringi::stri_startswith_fixed(v, "\002"))
      marked = c(text, bool)
      if(length(marked)) v[marked] = stringi::stri_sub(v[marked], 2)
      v[!is.na(v) & v == ""] = NA_character_
      has = !is.na(v)
      if(any(has[marked])) not_number[j] = TRUE
      has[bool] = FALSE
      if(any(has)) not_bool[j] = TRUE
      columns[[j]] = v
    }
    pieces[[length(pieces) + 1L]] = columns
    rm(columns)
  }
  if(is.null(header)) return(tibble::tibble())
  ncols = max(length(not_number), length(header))
  length(header) = ncols
  header[is.na(header) | header == ""] = paste0("...", which(is.na(header) | header == ""))
  header = make.unique(header, sep = "...")
  out = lapply(seq_len(ncols), function(j){
    v = unlist(lapply(pieces, function(p) if(j <= length(p)) p[[j]] else rep(NA_character_, length(p[[1]]))))
    if(is.null(v)) v = character(0)
    if(all(is.na(v))) return(rep(NA, length(v)))
    if(!isTRUE(not_number[j])) return(as.numeric(v))
    if(!isTRUE(not_bool[j])) return(ifelse(is.na(v), NA, v %in% c("1", "true", "TRUE")))
    v
  })
  names(out) = header
  tibble::as_tibble(out, .name_repair = "minimal")
}
