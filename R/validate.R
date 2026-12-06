# validate.R -- pre-flight checks and gene-set filtering.

# Collect every structural problem with a matrix and report them together,
# rather than stopping at the first. A caller fixing a 20k x 40 matrix wants
# the whole list.
validate_expression <- function(mat, label = "matrix", min_cols = 2L) {
  issues <- character(0)

  if (!is.matrix(mat) && !is.data.frame(mat)) {
    stop("[", label, "] input is ", class(mat)[1],
         ", not a matrix or data.frame.", call. = FALSE)
  }
  if (nrow(mat) == 0L) issues <- c(issues, "zero rows")
  if (ncol(mat) < min_cols) {
    issues <- c(issues, paste0("fewer than ", min_cols, " columns (",
                               ncol(mat), ")"))
  }
  if (is.null(rownames(mat))) {
    issues <- c(issues, "no rownames (gene identifiers)")
  } else {
    if (anyNA(rownames(mat))) issues <- c(issues, "NA in rownames")
    d <- unique(rownames(mat)[duplicated(rownames(mat))])
    if (length(d)) {
      issues <- c(issues, paste0(length(d), " duplicated gene id(s): ",
                                 paste(utils::head(d, 3L), collapse = ", ")))
    }
    if (any(!nzchar(trimws(rownames(mat))))) {
      issues <- c(issues, "blank rowname(s)")
    }
  }
  if (is.null(colnames(mat))) {
    issues <- c(issues, "no colnames (sample identifiers)")
  } else {
    if (anyNA(colnames(mat))) issues <- c(issues, "NA in colnames")
    d <- unique(colnames(mat)[duplicated(colnames(mat))])
    if (length(d)) {
      issues <- c(issues, paste0(length(d), " duplicated sample id(s): ",
                                 paste(utils::head(d, 3L), collapse = ", "),
                                 " -- a CLS is matched by column position, ",
                                 "so duplicates cannot be resolved"))
    }
  }

  if (length(issues)) {
    stop("[", label, "] cannot be written as a GCT:\n",
         paste0("  - ", issues, collapse = "\n"), call. = FALSE)
  }
  invisible(TRUE)
}

# Restrict a matrix to genes that appear in at least one gene set.
#
# The point of the coverage number is to catch an identifier-namespace
# mismatch -- symbols in the matrix against Ensembl IDs in the sets, or the
# reverse -- which otherwise yields a small, plausible-looking matrix.
#
#   min_set_coverage   minimum fraction of GENE SETS that retain at least one
#                      gene. This is the number that detects a namespace
#                      mismatch. The fraction of pathway genes found is
#                      reported too but is a poor test: a broad collection
#                      legitimately covers only part of any one matrix.
filter_to_gene_sets <- function(mat, gene_sets, min_set_coverage = 0.5,
                                label = "filter_to_gene_sets") {
  if (!length(gene_sets)) {
    stop("[", label, "] no gene sets given.", call. = FALSE)
  }
  if (is.null(rownames(mat))) {
    stop("[", label, "] the matrix has no rownames to match against.",
         call. = FALSE)
  }

  genes <- rownames(mat)
  set_genes <- unique(unlist(gene_sets, use.names = FALSE))
  keep <- intersect(genes, set_genes)

  n_per_set <- vapply(gene_sets, function(s) length(intersect(s, genes)),
                      integer(1))
  set_cov <- mean(n_per_set > 0L)
  gene_cov <- length(keep) / length(set_genes)

  if (!length(keep)) {
    stop("[", label, "] no gene in the matrix appears in any gene set.\n",
         "  Matrix ids look like: ",
         paste(utils::head(genes, 3L), collapse = ", "), "\n",
         "  Gene-set ids look like: ",
         paste(utils::head(set_genes, 3L), collapse = ", "), "\n",
         "  These are almost certainly different identifier namespaces ",
         "(symbol vs Ensembl vs Entrez). Convert one side first.",
         call. = FALSE)
  }

  if (set_cov < min_set_coverage) {
    stop("[", label, "] only ", round(100 * set_cov, 1), "% of gene sets (",
         sum(n_per_set > 0L), " of ", length(gene_sets),
         ") retain any gene, below the ", round(100 * min_set_coverage, 1),
         "% floor.\n",
         "  Matrix ids look like: ",
         paste(utils::head(genes, 3L), collapse = ", "), "\n",
         "  Gene-set ids look like: ",
         paste(utils::head(set_genes, 3L), collapse = ", "), "\n",
         "  Filtering anyway would produce a smaller matrix that looks ",
         "fine. Lower min_set_coverage only if you know why the overlap ",
         "is low.", call. = FALSE)
  }

  out <- mat[keep, , drop = FALSE]
  structure(out, set_coverage = set_cov, gene_coverage = gene_cov,
            n_sets_covered = sum(n_per_set > 0L))
}

# Minimal GMT reader, so gene sets can come from a file without a dependency.
read_gmt <- function(path, label = basename(path)) {
  if (!file.exists(path)) {
    stop("[", label, "] no such file: ", path, call. = FALSE)
  }
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) {
    stop("[", label, "] the GMT is empty.", call. = FALSE)
  }
  parts <- strsplit(lines, "\t", fixed = TRUE)
  short <- lengths(parts) < 3L
  if (any(short)) {
    stop("[", label, "] ", sum(short), " line(s) have fewer than 3 fields ",
         "(name, description, >=1 gene); first at line ", which(short)[1L],
         ".", call. = FALSE)
  }
  sets <- lapply(parts, function(x) unique(x[-(1:2)][nzchar(x[-(1:2)])]))
  names(sets) <- vapply(parts, `[`, character(1), 1L)
  dup <- unique(names(sets)[duplicated(names(sets))])
  if (length(dup)) {
    stop("[", label, "] duplicated gene-set name(s): ",
         paste(utils::head(dup, 3L), collapse = ", "), call. = FALSE)
  }
  sets
}
