# cls.R -- write and read GenePattern CLS phenotype files.
#
# A CLS is three lines:
#
#   <n_samples> <n_classes> 1
#   # <class_1> <class_2> ...
#   <idx> <idx> <idx> ...          0-based, one per sample, IN COLUMN ORDER
#
# The third line is POSITIONAL. It carries no sample names. Nothing in the
# file ties index i to a sample; the pairing is "the i-th column of the GCT".
# That is the whole hazard of this format: a CLS built from a metadata table
# in the table's own row order, rather than the matrix's column order, is a
# syntactically perfect file that labels every sample wrongly, and no tool
# downstream can detect it.
#
# So this file offers two ways in:
#
#   phenotype_labels(mat, metadata, id_col, phenotype_col)
#       joins metadata onto the matrix BY NAME and returns labels in column
#       order. Refuses on any unmatched or duplicated column. Use this.
#
#   write_cls(labels, path)
#       takes a bare positional vector. Correct only if you built it in
#       column order yourself.

# Phenotype labels for a matrix's columns, in the matrix's column order.
#
#   mat            the matrix the GCT will be written from (or its colnames)
#   metadata       data.frame with one row per sample
#   id_col         column of `metadata` holding the sample identifiers that
#                  correspond to colnames(mat)
#   phenotype_col  column of `metadata` holding the GROUPING variable --
#                  cell type, treatment, cluster. Not the sample name.
phenotype_labels <- function(mat, metadata, id_col, phenotype_col,
                             label = "phenotype_labels") {
  cols <- if (is.character(mat) && is.null(dim(mat))) mat else colnames(mat)
  if (is.null(cols) || !length(cols)) {
    stop("[", label, "] the matrix has no colnames, so metadata cannot be ",
         "matched to its columns.", call. = FALSE)
  }
  if (!is.data.frame(metadata)) {
    stop("[", label, "] metadata must be a data.frame, not ",
         class(metadata)[1], ".", call. = FALSE)
  }
  for (nm in c(id_col, phenotype_col)) {
    if (!nm %in% names(metadata)) {
      stop("[", label, "] metadata has no column \"", nm, "\".\n",
           "  Columns present: ", paste(names(metadata), collapse = ", "),
           call. = FALSE)
    }
  }

  ids <- trimws(as.character(metadata[[id_col]]))
  dup <- unique(ids[duplicated(ids)])
  if (length(dup)) {
    stop("[", label, "] metadata column \"", id_col, "\" has repeated ",
         "identifier(s): ", paste(utils::head(dup, 5L), collapse = ", "),
         if (length(dup) > 5L) ", ..." else "",
         "\n  match() would take the first row for each and discard the ",
         "rest without a word.", call. = FALSE)
  }

  i <- match(trimws(cols), ids)
  if (anyNA(i)) {
    miss <- cols[is.na(i)]
    stop("[", label, "] ", length(miss), " of ", length(cols),
         " matrix column(s) have no row in metadata: ",
         paste(utils::head(miss, 5L), collapse = ", "),
         if (length(miss) > 5L) ", ..." else "",
         "\n  Unmatched columns would become NA phenotypes. A CLS cannot ",
         "express a missing class, so there is no safe way to continue.",
         call. = FALSE)
  }

  labels <- trimws(as.character(metadata[[phenotype_col]][i]))
  if (anyNA(labels) || !all(nzchar(labels))) {
    bad <- cols[is.na(labels) | !nzchar(labels)]
    stop("[", label, "] metadata column \"", phenotype_col, "\" is blank or ",
         "NA for ", length(bad), " column(s): ",
         paste(utils::head(bad, 5L), collapse = ", "), call. = FALSE)
  }

  structure(labels, sample = cols, phenotype_col = phenotype_col)
}

# Write a CLS. `labels` must already be in GCT column order; build it with
# phenotype_labels() unless you are certain of the order.
write_cls <- function(labels, out_path, label = basename(out_path)) {
  if (!grepl("\\.cls$", out_path, ignore.case = TRUE)) {
    stop("[", label, "] output path must end in .cls: ", out_path,
         call. = FALSE)
  }

  labels <- trimws(as.character(labels))
  if (!length(labels)) {
    stop("[", label, "] no labels given.", call. = FALSE)
  }
  if (anyNA(labels) || !all(nzchar(labels))) {
    stop("[", label, "] ", sum(is.na(labels) | !nzchar(labels)),
         " phenotype label(s) are blank or NA.\n",
         "  A CLS needs a phenotype for every column of the GCT.",
         call. = FALSE)
  }

  n_samples <- length(labels)
  classes <- unique(labels)
  n_classes <- length(classes)

  # Fail closed on the two degenerate shapes. Both produce a file GSEA loads
  # without complaint and that cannot express any comparison, so a silent
  # write is worse than no file: nothing downstream reads the CLS back, which
  # means nothing else can catch it either.
  if (n_classes < 2L) {
    stop("[", label, "] every column has the same phenotype (\"", classes[1L],
         "\"), so there is no contrast to test.\n",
         "  Either this dataset has no phenotype -- do not write a CLS for ",
         "it -- or the wrong column was passed.", call. = FALSE)
  }
  if (n_classes == n_samples) {
    stop("[", label, "] ", n_samples, " column(s) and ", n_classes,
         " class(es): every column is its own phenotype class.\n",
         "  The resulting CLS is syntactically valid and carries no ",
         "grouping, so GSEA has nothing to compare.\n",
         "  This is what happens when colnames() is passed instead of a ",
         "phenotype column. Pass the grouping variable -- cell type, ",
         "treatment, cluster -- from the sample metadata.", call. = FALSE)
  }

  if (any(grepl("[[:space:]]", classes))) {
    stop("[", label, "] class name(s) contain whitespace, which is the CLS ",
         "field separator: ",
         paste(classes[grepl("[[:space:]]", classes)], collapse = " | "),
         "\n  Replace spaces with underscores.", call. = FALSE)
  }

  out_dir <- dirname(out_path)
  if (nzchar(out_dir) && !dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  class_idx <- match(labels, classes) - 1L

  con <- file(out_path, open = "wt")
  on.exit(close(con), add = TRUE)
  writeLines(paste(n_samples, n_classes, 1L), con)
  writeLines(paste0("# ", paste(classes, collapse = " ")), con)
  writeLines(paste(class_idx, collapse = " "), con)

  invisible(structure(out_path, n_samples = n_samples, classes = classes))
}

read_cls <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop("[", label, "] no such file: ", path, call. = FALSE)
  }
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) < 3L) {
    stop("[", label, "] a CLS needs 3 non-blank lines; found ", length(lines),
         ".", call. = FALSE)
  }

  hdr <- suppressWarnings(as.integer(strsplit(trimws(lines[1L]),
                                              "[[:space:]]+")[[1]]))
  if (length(hdr) < 2L || anyNA(hdr[1:2])) {
    stop("[", label, "] line 1 is not '<n_samples> <n_classes> 1': ",
         substr(lines[1L], 1L, 40L), call. = FALSE)
  }
  if (!startsWith(trimws(lines[2L]), "#")) {
    stop("[", label, "] line 2 must begin with '#' and name the classes.",
         call. = FALSE)
  }

  classes <- strsplit(trimws(sub("^#", "", lines[2L])),
                      "[[:space:]]+")[[1]]
  classes <- classes[nzchar(classes)]
  idx <- suppressWarnings(as.integer(strsplit(trimws(lines[3L]),
                                              "[[:space:]]+")[[1]]))

  if (anyNA(idx)) {
    stop("[", label, "] line 3 contains a non-integer class index.",
         call. = FALSE)
  }
  if (length(idx) != hdr[1L]) {
    stop("[", label, "] line 1 DECLARES ", hdr[1L], " samples but line 3 ",
         "has ", length(idx), " indices.", call. = FALSE)
  }
  if (length(classes) != hdr[2L]) {
    stop("[", label, "] line 1 DECLARES ", hdr[2L], " classes but line 2 ",
         "names ", length(classes), ".", call. = FALSE)
  }
  if (min(idx) < 0L || max(idx) > length(classes) - 1L) {
    stop("[", label, "] a class index is outside 0..", length(classes) - 1L,
         " (range seen: ", min(idx), "..", max(idx), ").\n",
         "  CLS indices are 0-based; a 1-based file reads one class short.",
         call. = FALSE)
  }

  list(labels = classes[idx + 1L], classes = classes,
       n_samples = hdr[1L], n_classes = hdr[2L])
}

# Read a written pair back and assert they can actually be used together.
# The checks a GSEA run would otherwise fail on, run at build time where the
# message can still name the cause.
check_gct_cls_pair <- function(gct_path, cls_path) {
  g <- read_gct(gct_path)
  c_ <- read_cls(cls_path)
  pair <- paste0(basename(gct_path), " + ", basename(cls_path))

  if (g$n_samples != c_$n_samples) {
    stop("[", pair, "] the GCT has ", g$n_samples, " samples and the CLS ",
         c_$n_samples, ".\n",
         "  The CLS is positional: it cannot be reconciled with a GCT of a ",
         "different width.", call. = FALSE)
  }
  if (c_$n_classes < 2L) {
    stop("[", pair, "] the CLS has one class; nothing to contrast.",
         call. = FALSE)
  }
  if (c_$n_classes == c_$n_samples) {
    stop("[", pair, "] the CLS has one class per sample; it encodes no ",
         "grouping.", call. = FALSE)
  }

  tab <- table(c_$labels)
  message("[", pair, "] OK -- ", g$n_genes, " genes, ", g$n_samples,
          " samples, ", c_$n_classes, " classes (",
          paste(names(tab), tab, sep = "=", collapse = ", "), ")")
  invisible(list(gct = g, cls = c_, class_sizes = tab))
}
