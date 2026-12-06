# gct.R -- write and read GenePattern GCT v1.2 files.
#
# A GCT is four things stacked:
#
#   #1.2
#   <n_genes>\t<n_samples>
#   NAME\tDescription\t<sample_1>\t...\t<sample_n>
#   <gene>\t<desc>\t<value>\t...
#
# The second line is a DECLARATION, not a derived value. Tools trust it. A
# file whose declared dimensions disagree with its rows is accepted by some
# readers, silently truncated by others, and rejected by GSEA with an error
# that names neither cause. write_gct() derives it; read_gct() checks it.

# Write a numeric matrix to GCT v1.2.
#
#   mat       numeric matrix or data.frame, genes in rows, samples in columns.
#             Rownames and colnames are REQUIRED -- see below.
#   out_path  output path, must end in .gct
#   row_desc  per-gene description column, length nrow(mat). Default "na".
#   digits    significant digits written. Default 6. R's default
#             as.character() on a double emits up to 15 digits and switches
#             to scientific notation per value, which makes a 20k x 40 GCT
#             several times larger than it needs to be for no added
#             information.
write_gct <- function(mat, out_path, row_desc = NULL, digits = 6L,
                      label = basename(out_path)) {
  if (!is.matrix(mat) && !is.data.frame(mat)) {
    stop("[", label, "] expression must be a matrix or data.frame, not ",
         class(mat)[1], ".", call. = FALSE)
  }
  mat <- as.matrix(mat)

  if (!grepl("\\.gct$", out_path, ignore.case = TRUE)) {
    stop("[", label, "] output path must end in .gct: ", out_path,
         call. = FALSE)
  }

  # Dimension names are not optional and their absence is not an error in R.
  # as.matrix() on an unnamed data.frame gives NULL rownames; the row-writing
  # loop then emits rownames(mat)[i], which is NULL, so paste() drops it and
  # every data row is one field SHORT. The file still parses: the header's
  # Description column swallows the first sample and the last sample column
  # is empty. Nothing downstream can detect this, so it is refused here.
  if (is.null(rownames(mat))) {
    stop("[", label, "] the matrix has no rownames.\n",
         "  GCT row 1 of each data line is the gene identifier. Without ",
         "rownames every data row is written one field short, which still ",
         "parses -- the Description column absorbs the first sample.\n",
         "  Set rownames(mat) to the gene identifiers.", call. = FALSE)
  }
  if (is.null(colnames(mat))) {
    stop("[", label, "] the matrix has no colnames.\n",
         "  GCT needs a sample name per column, and the CLS that pairs with ",
         "it is matched to the GCT by COLUMN ORDER -- unnamed columns cannot ",
         "be checked against a metadata table.", call. = FALSE)
  }

  if (!is.numeric(mat)) {
    stop("[", label, "] the matrix is ", typeof(mat), ", not numeric.\n",
         "  A character matrix usually means a gene-identifier column was ",
         "left in the data instead of being moved to rownames.",
         call. = FALSE)
  }

  n_rows <- nrow(mat)
  n_cols <- ncol(mat)
  if (n_rows == 0L || n_cols == 0L) {
    stop("[", label, "] matrix is ", n_rows, " x ", n_cols,
         "; nothing to write.", call. = FALSE)
  }

  bad <- !is.finite(mat)
  if (any(bad)) {
    stop("[", label, "] ", sum(bad), " of ", length(mat),
         " value(s) are NA, NaN or infinite.\n",
         "  GCT has no missing-value encoding. Written out they become the ",
         "literal text \"NA\" or \"Inf\" in a numeric column, which GSEA ",
         "reads as zero or refuses outright depending on version.\n",
         "  Impute or drop the affected genes first. Rows affected: ",
         paste(utils::head(rownames(mat)[apply(bad, 1L, any)], 5L),
               collapse = ", "),
         if (sum(apply(bad, 1L, any)) > 5L) ", ..." else "",
         call. = FALSE)
  }

  if (is.null(row_desc)) {
    row_desc <- rep("na", n_rows)
  }
  row_desc <- as.character(row_desc)
  if (length(row_desc) != n_rows) {
    stop("[", label, "] row_desc has ", length(row_desc), " entries for ",
         n_rows, " genes.", call. = FALSE)
  }
  row_desc[is.na(row_desc) | !nzchar(row_desc)] <- "na"

  # Tabs inside a field would silently add columns.
  for (nm in list(c("gene identifier", rownames(mat)),
                  c("sample name", colnames(mat)),
                  c("row description", row_desc))) {
    vals <- nm[-1L]
    if (any(grepl("[\t\r\n]", vals))) {
      stop("[", label, "] a ", nm[1L], " contains a tab or newline, which ",
           "would shift every field after it: ",
           paste(utils::head(vals[grepl("[\t\r\n]", vals)], 3L),
                 collapse = " | "), call. = FALSE)
    }
  }

  out_dir <- dirname(out_path)
  if (nzchar(out_dir) && !dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  # width = 1 stops formatC padding every value to a common width with
  # leading spaces. Leading whitespace inside a tab-delimited numeric field
  # is accepted by R's own reader and rejected by some GSEA builds, so the
  # padding is a portability bug rather than a cosmetic one.
  num <- formatC(mat, digits = digits, format = "g", width = 1L)
  dim(num) <- dim(mat)

  lines <- character(3L + n_rows)
  lines[1L] <- "#1.2"
  lines[2L] <- paste(n_rows, n_cols, sep = "\t")
  lines[3L] <- paste(c("NAME", "Description", colnames(mat)), collapse = "\t")
  body <- paste(rownames(mat), row_desc,
                apply(num, 1L, paste, collapse = "\t"), sep = "\t")
  lines[4L:(3L + n_rows)] <- body

  con <- file(out_path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(lines, con)

  invisible(structure(out_path, n_genes = n_rows, n_samples = n_cols))
}

# Read a GCT back, checking the declared dimensions against the content.
read_gct <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop("[", label, "] no such file: ", path, call. = FALSE)
  }
  lines <- readLines(path, warn = FALSE)
  if (length(lines) < 4L) {
    stop("[", label, "] a GCT needs at least 4 lines; found ", length(lines),
         ".", call. = FALSE)
  }
  if (!grepl("^#1\\.[23]", lines[1L])) {
    stop("[", label, "] line 1 is not a GCT version marker: ",
         substr(lines[1L], 1L, 40L), call. = FALSE)
  }

  dims <- suppressWarnings(as.integer(strsplit(lines[2L], "\t")[[1]]))
  if (length(dims) < 2L || anyNA(dims[1:2])) {
    stop("[", label, "] line 2 is not a tab-separated gene/sample count: ",
         substr(lines[2L], 1L, 40L), call. = FALSE)
  }

  header <- strsplit(lines[3L], "\t")[[1]]
  samples <- header[-(1:2)]
  n_rows_actual <- length(lines) - 3L

  if (dims[1L] != n_rows_actual) {
    stop("[", label, "] the header DECLARES ", dims[1L], " genes but the ",
         "file has ", n_rows_actual, " data rows.\n",
         "  Readers trust line 2. A declaration that is too small truncates ",
         "the matrix silently; too large and the reader runs off the end.",
         call. = FALSE)
  }
  if (dims[2L] != length(samples)) {
    stop("[", label, "] the header DECLARES ", dims[2L], " samples but the ",
         "column row names ", length(samples), ".", call. = FALSE)
  }

  parts <- strsplit(lines[-(1:3)], "\t", fixed = TRUE)
  widths <- lengths(parts)
  if (any(widths != length(samples) + 2L)) {
    i <- which(widths != length(samples) + 2L)
    stop("[", label, "] ", length(i), " data row(s) do not have ",
         length(samples) + 2L, " fields (first at line ", i[1L] + 3L,
         ", which has ", widths[i[1L]], ").", call. = FALSE)
  }

  genes <- vapply(parts, `[`, character(1), 1L)
  descs <- vapply(parts, `[`, character(1), 2L)
  vals <- suppressWarnings(
    matrix(as.numeric(unlist(lapply(parts, function(x) x[-(1:2)]))),
           nrow = n_rows_actual, ncol = length(samples), byrow = TRUE)
  )
  dimnames(vals) <- list(genes, samples)

  list(expr = vals, description = descs,
       n_genes = dims[1L], n_samples = dims[2L])
}
