# run_tests.R -- self-contained test suite for GCT_CLS_Builder.
#
#   Rscript tests/run_tests.R
#
# Exits non-zero on any failure, and on a mismatch between the number of
# tests that ran and the number declared, because a suite that silently runs
# nothing is indistinguishable from one that passes.

EXPECTED <- 48L

.filearg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
HERE <- if (length(.filearg)) {
  dirname(normalizePath(sub("^--file=", "", .filearg[1])))
} else getwd()
ROOT <- normalizePath(file.path(HERE, ".."))

for (f in c("gct.R", "cls.R", "validate.R")) {
  source(file.path(ROOT, "R", f))
}

EX <- file.path(ROOT, "example")
for (f in c("expression.tsv", "sample_metadata.csv", "gene_sets.gmt")) {
  if (!file.exists(file.path(EX, f))) {
    cat("BROKEN: example input missing:", f, "\n"); quit(status = 1L)
  }
}

n_run <- 0L; n_fail <- 0L
check <- function(label, ok, detail = "") {
  n_run <<- n_run + 1L
  v <- if (isTRUE(ok)) "PASS" else if (isFALSE(ok)) "FAIL" else "BROKEN"
  if (!identical(v, "PASS")) n_fail <<- n_fail + 1L
  cat(sprintf("%-7s %s%s\n", v, label,
              if (nzchar(detail)) paste0("  [", detail, "]") else ""))
}
errs <- function(expr) tryCatch({ force(expr); NULL },
                                error = function(e) conditionMessage(e))
refuses <- function(expr, pattern) {
  m <- errs(expr)
  if (is.null(m)) return(FALSE)
  grepl(pattern, m, ignore.case = TRUE)
}

TMP <- file.path(tempdir(), "gct_cls_tests")
dir.create(TMP, showWarnings = FALSE, recursive = TRUE)
on.exit(unlink(TMP, recursive = TRUE), add = TRUE)
tf <- function(x) file.path(TMP, x)

# --- fixture -----------------------------------------------------------
df <- read.delim(file.path(EX, "expression.tsv"), check.names = FALSE,
                 stringsAsFactors = FALSE)
mat <- as.matrix(df[-1L]); rownames(mat) <- df[[1L]]
meta <- read.csv(file.path(EX, "sample_metadata.csv"),
                 stringsAsFactors = FALSE)

# The whole point of the example: the matrix's column order is NOT the
# metadata's row order. Assert that, or every ordering test below is vacuous.
if (identical(colnames(mat), meta$sample_id)) {
  cat("BROKEN: the example's column order matches the metadata row order,\n",
      "        so the ordering tests cannot distinguish right from wrong.\n")
  quit(status = 1L)
}

cat("== write_gct ==\n")

p <- tf("a.gct")
write_gct(mat, p)
g <- read_gct(p)

check("round-trips gene and sample names",
      identical(rownames(g$expr), rownames(mat)) &&
      identical(colnames(g$expr), colnames(mat)))
check("round-trips values to the written precision",
      max(abs(g$expr - mat)) < 1e-3, paste("max diff",
                                           signif(max(abs(g$expr - mat)), 3)))
check("declares the dimensions it actually wrote",
      g$n_genes == nrow(mat) && g$n_samples == ncol(mat))
check("header line is the GCT v1.2 marker",
      identical(readLines(p, n = 1L), "#1.2"))
check("Description defaults to na",
      all(g$description == "na"))
check("no value is written with leading whitespace",
      {
        fields <- unlist(strsplit(readLines(p)[-(1:3)], "\t", fixed = TRUE))
        !any(grepl("^[[:space:]]", fields))
      })

check("a matrix with no rownames is REFUSED, not written short",
      refuses(write_gct(unname(mat), tf("x.gct")), "rowname"),
      "an unnamed matrix writes every row one field short and still parses")
check("a matrix with no colnames is refused",
      {
        m <- mat; colnames(m) <- NULL
        refuses(write_gct(m, tf("x.gct")), "colname")
      })
check("NA in the matrix is refused",
      { m <- mat; m[2, 3] <- NA; refuses(write_gct(m, tf("x.gct")), "NA") })
check("Inf in the matrix is refused",
      { m <- mat; m[1, 1] <- Inf; refuses(write_gct(m, tf("x.gct")),
                                          "infinite|NA") })
check("a character matrix is refused",
      refuses(write_gct(matrix("a", 2, 2, dimnames = list(c("g1","g2"),
                                                          c("s1","s2"))),
                        tf("x.gct")), "not numeric"))
check("a tab inside a gene id is refused",
      { m <- mat; rownames(m)[1] <- "BAD\tID"
        refuses(write_gct(m, tf("x.gct")), "tab or newline") })
check("an output path not ending in .gct is refused",
      refuses(write_gct(mat, tf("a.txt")), "\\.gct"))
check("row_desc of the wrong length is refused",
      refuses(write_gct(mat, tf("x.gct"), row_desc = c("a","b")), "entries"))
check("row_desc is written when given",
      { write_gct(mat, tf("d.gct"), row_desc = paste0("D", seq_len(nrow(mat))))
        identical(read_gct(tf("d.gct"))$description[1], "D1") })

cat("\n== read_gct ==\n")

check("a declared gene count larger than the file is refused",
      { l <- readLines(p); l[2] <- paste(nrow(mat) + 5L, ncol(mat), sep = "\t")
        writeLines(l, tf("bad1.gct"))
        refuses(read_gct(tf("bad1.gct")), "DECLARES") },
      "a wrong declaration truncates the matrix silently in other readers")
check("a declared sample count that disagrees with the header is refused",
      { l <- readLines(p); l[2] <- paste(nrow(mat), ncol(mat) + 1L, sep = "\t")
        writeLines(l, tf("bad2.gct"))
        refuses(read_gct(tf("bad2.gct")), "DECLARES") })
check("a ragged data row is refused with its line number",
      { l <- readLines(p); l[5] <- sub("\t[^\t]*$", "", l[5])
        writeLines(l, tf("bad3.gct"))
        refuses(read_gct(tf("bad3.gct")), "fields") })
check("a missing version marker is refused",
      { l <- readLines(p); l[1] <- "not a gct"
        writeLines(l, tf("bad4.gct"))
        refuses(read_gct(tf("bad4.gct")), "version marker") })

cat("\n== phenotype_labels: the ordering hazard ==\n")

lab <- phenotype_labels(mat, meta, "sample_id", "phenotype")
truth <- meta$phenotype[match(colnames(mat), meta$sample_id)]

check("labels come back in the MATRIX's column order",
      identical(as.character(lab), truth),
      paste(lab, collapse = ","))
check("and that order differs from the metadata's row order",
      !identical(as.character(lab), meta$phenotype),
      paste("metadata order:", paste(meta$phenotype, collapse = ",")))

# Build the naive CLS -- metadata order, straight off the column -- and show
# it is accepted by every structural check while labelling every sample
# wrongly. This is the failure the join exists to prevent.
write_cls(meta$phenotype, tf("naive.cls"))
write_cls(lab, tf("joined.cls"))
check("the NAIVE positional CLS is structurally valid",
      is.null(errs(read_cls(tf("naive.cls")))),
      "which is why nothing downstream can catch it")
check("and disagrees with the joined CLS on which samples are which",
      !identical(read_cls(tf("naive.cls"))$labels,
                 read_cls(tf("joined.cls"))$labels),
      paste("naive:", paste(read_cls(tf("naive.cls"))$labels, collapse = ","),
            "/ joined:", paste(read_cls(tf("joined.cls"))$labels,
                               collapse = ",")))
check("the joined CLS matches the ground truth",
      identical(read_cls(tf("joined.cls"))$labels, truth))

check("a column absent from metadata is refused",
      { m <- mat; colnames(m)[1] <- "SMP_99"
        refuses(phenotype_labels(m, meta, "sample_id", "phenotype"),
                "no row in metadata") })
check("a repeated metadata identifier is refused",
      { md <- rbind(meta, meta[1, ])
        refuses(phenotype_labels(mat, md, "sample_id", "phenotype"),
                "repeated") },
      "match() would take the first row and drop the rest silently")
check("a misnamed metadata column is refused by name",
      refuses(phenotype_labels(mat, meta, "sample_id", "group"), "group"))
check("a blank phenotype value is refused",
      { md <- meta; md$phenotype[2] <- ""
        refuses(phenotype_labels(mat, md, "sample_id", "phenotype"),
                "blank or NA") })

cat("\n== write_cls / read_cls ==\n")

cl <- read_cls(tf("joined.cls"))
check("class indices are 0-based", min(
  as.integer(strsplit(trimws(readLines(tf("joined.cls"))[3]), " ")[[1]])) == 0L)
check("declares the sample and class counts it wrote",
      cl$n_samples == ncol(mat) && cl$n_classes == 2L)

check("ONE class for every column is refused",
      refuses(write_cls(rep("X", 6L), tf("x.cls")), "no contrast"),
      "a valid CLS that encodes nothing")
check("one class PER column is refused",
      refuses(write_cls(colnames(mat), tf("x.cls")), "own phenotype class"),
      "this is what passing colnames() does")
check("a class name containing a space is refused",
      refuses(write_cls(c("a b","a b","c","c"), tf("x.cls")), "whitespace"),
      "space is the CLS field separator")
check("a path not ending in .cls is refused",
      refuses(write_cls(lab, tf("x.txt")), "\\.cls"))
check("a 1-based index file is refused on read",
      { writeLines(c("4 2 1", "# A B", "1 1 2 2"), tf("one.cls"))
        refuses(read_cls(tf("one.cls")), "0-based|outside") })
check("a declared sample count that disagrees with line 3 is refused",
      { writeLines(c("9 2 1", "# A B", "0 0 1 1"), tf("mm.cls"))
        refuses(read_cls(tf("mm.cls")), "DECLARES") })

cat("\n== check_gct_cls_pair ==\n")

check("a matching pair passes",
      is.null(errs(suppressMessages(
        check_gct_cls_pair(p, tf("joined.cls"))))))
check("a width mismatch between GCT and CLS is refused",
      { write_gct(mat[, 1:4], tf("narrow.gct"))
        refuses(check_gct_cls_pair(tf("narrow.gct"), tf("joined.cls")),
                "positional|samples and the CLS") })

cat("\n== gene sets ==\n")

sets <- read_gmt(file.path(EX, "gene_sets.gmt"))
check("GMT reads one entry per line, name-keyed",
      length(sets) == 3L && "SET_EARLY" %in% names(sets))
check("GMT drops the name and description fields from the gene list",
      !("synthetic" %in% unlist(sets)))
check("a GMT line with no genes is refused",
      { writeLines("S1\tdesc", tf("bad.gmt"))
        refuses(read_gmt(tf("bad.gmt")), "fewer than 3") })
check("filtering keeps only genes in a set",
      { f <- filter_to_gene_sets(mat, sets)
        all(rownames(f) %in% unlist(sets)) })
check("a namespace mismatch is REFUSED, not quietly filtered to nothing",
      { alien <- list(S1 = c("ENSG00000000001", "ENSG00000000002"))
        refuses(filter_to_gene_sets(mat, alien), "namespace") },
      "symbol vs Ensembl yields a small, plausible-looking matrix")
check("low set coverage is refused",
      { mostly <- c(sets, setNames(
          lapply(1:10, function(i) paste0("NOPE", i)), paste0("S", 1:10)))
        refuses(filter_to_gene_sets(mat, mostly, min_set_coverage = 0.9),
                "floor") })

cat("\n== validate_expression ==\n")

check("a duplicated gene id is refused",
      { m <- mat; rownames(m)[2] <- rownames(m)[1]
        refuses(validate_expression(m), "duplicated gene") })
check("a duplicated sample id is refused",
      { m <- mat; colnames(m)[2] <- colnames(m)[1]
        refuses(validate_expression(m), "duplicated sample") })
check("a single-column matrix is refused",
      refuses(validate_expression(mat[, 1, drop = FALSE]), "columns"))
check("every problem is reported together, not one at a time",
      { m <- mat; rownames(m)[2] <- rownames(m)[1]
        colnames(m)[2] <- colnames(m)[1]
        msg <- errs(validate_expression(m))
        grepl("duplicated gene", msg) && grepl("duplicated sample", msg) })

cat("\n")
cat("tests run: ", n_run, " (expected ", EXPECTED, ")\n", sep = "")
cat("failures : ", n_fail, "\n", sep = "")
if (n_run != EXPECTED) {
  cat("BROKEN: the suite did not run the number of tests it declares.\n")
  quit(status = 1L)
}
if (n_fail > 0L) quit(status = 1L)
cat("ALL PASS\n")
