# run_build.R -- build a GCT/CLS pair from an expression matrix and a sample
# metadata table.
#
#   Rscript R/run_build.R --expr <file> --metadata <file> \
#     --id-col sample_id --phenotype-col phenotype \
#     --out-gct <file> --out-cls <file> [--gmt <file>]
#
# Options:
#   --expr <file>          genes x samples, header, first column = gene id.
#                          Tab- or comma-separated.
#   --metadata <file>      one row per sample. Tab- or comma-separated.
#   --id-col <name>        metadata column matching the expression colnames.
#   --phenotype-col <name> metadata column holding the GROUPING variable.
#   --out-gct <file>       output .gct
#   --out-cls <file>       output .cls. Omit to write the GCT only.
#   --gmt <file>           restrict to genes in these sets before writing.
#   --min-set-coverage <f> fraction of gene sets that must retain a gene.
#                          Default 0.5.
#   --digits <n>           significant digits in the GCT. Default 6.
#   --row-desc-col <name>  expression column to use as the GCT Description
#                          field. Default: the literal "na".

suppressWarnings({
  .args_raw <- commandArgs(trailingOnly = FALSE)
  .filearg <- grep("^--file=", .args_raw, value = TRUE)
  .here <- if (length(.filearg)) {
    dirname(normalizePath(sub("^--file=", "", .filearg[1])))
  } else {
    getwd()
  }
})

source(file.path(.here, "gct.R"))
source(file.path(.here, "cls.R"))
source(file.path(.here, "validate.R"))

arg_value <- function(args, flag, default = NULL) {
  i <- which(args == flag)
  if (!length(i)) return(default)
  if (length(i) > 1L) {
    stop("[run_build] ", flag, " given more than once.", call. = FALSE)
  }
  if (i == length(args)) {
    stop("[run_build] ", flag, " needs a value.", call. = FALSE)
  }
  args[i + 1L]
}

read_table_any <- function(path, what) {
  if (!file.exists(path)) {
    stop("[run_build] ", what, " not found: ", path, call. = FALSE)
  }
  sep <- if (grepl("\\.(csv)$", path, ignore.case = TRUE)) "," else "\t"
  df <- utils::read.delim(path, sep = sep, header = TRUE, check.names = FALSE,
                          stringsAsFactors = FALSE, comment.char = "")
  if (!nrow(df)) {
    stop("[run_build] ", what, " has no rows: ", path, call. = FALSE)
  }
  df
}

main <- function(args = commandArgs(trailingOnly = TRUE)) {
  known <- c("--expr", "--metadata", "--id-col", "--phenotype-col",
             "--out-gct", "--out-cls", "--gmt", "--min-set-coverage",
             "--digits", "--row-desc-col", "--help", "-h")
  unknown <- setdiff(grep("^--", args, value = TRUE), known)
  if (length(unknown)) {
    stop("[run_build] unknown option(s): ",
         paste(unknown, collapse = ", "),
         "\n  Known: ", paste(known, collapse = " "), call. = FALSE)
  }
  if (!length(args) || any(c("--help", "-h") %in% args)) {
    cat("Usage: Rscript R/run_build.R --expr <f> --metadata <f>",
        "--id-col <n> --phenotype-col <n>\n",
        "       --out-gct <f> [--out-cls <f>] [--gmt <f>]",
        "[--min-set-coverage <0..1>]\n",
        "       [--digits <n>] [--row-desc-col <n>]\n")
    return(invisible(NULL))
  }

  expr_path <- arg_value(args, "--expr")
  out_gct <- arg_value(args, "--out-gct")
  for (nm in c("--expr", "--out-gct")) {
    if (is.null(arg_value(args, nm))) {
      stop("[run_build] ", nm, " is required.", call. = FALSE)
    }
  }
  out_cls <- arg_value(args, "--out-cls")
  meta_path <- arg_value(args, "--metadata")
  id_col <- arg_value(args, "--id-col")
  pheno_col <- arg_value(args, "--phenotype-col")

  if (!is.null(out_cls)) {
    for (nm in c("--metadata", "--id-col", "--phenotype-col")) {
      if (is.null(arg_value(args, nm))) {
        stop("[run_build] --out-cls needs ", nm, " as well.\n",
             "  A CLS is matched to the GCT by column POSITION and carries ",
             "no sample names, so it can only be built safely by joining a ",
             "metadata table onto the matrix colnames by identifier.",
             call. = FALSE)
      }
    }
  }

  digits <- suppressWarnings(as.integer(arg_value(args, "--digits", "6")))
  if (is.na(digits) || digits < 1L) {
    stop("[run_build] --digits must be a positive integer.", call. = FALSE)
  }
  min_cov <- suppressWarnings(
    as.numeric(arg_value(args, "--min-set-coverage", "0.5")))
  if (is.na(min_cov) || min_cov < 0 || min_cov > 1) {
    stop("[run_build] --min-set-coverage must be between 0 and 1.",
         call. = FALSE)
  }

  df <- read_table_any(expr_path, "expression matrix")
  gene_col <- names(df)[1L]
  row_desc_col <- arg_value(args, "--row-desc-col")
  desc <- NULL
  if (!is.null(row_desc_col)) {
    if (!row_desc_col %in% names(df)) {
      stop("[run_build] --row-desc-col \"", row_desc_col,
           "\" is not a column of the expression file.", call. = FALSE)
    }
    desc <- as.character(df[[row_desc_col]])
  }

  drop <- unique(c(gene_col, row_desc_col))
  value_cols <- setdiff(names(df), drop)
  non_num <- value_cols[!vapply(df[value_cols], is.numeric, logical(1))]
  if (length(non_num)) {
    stop("[run_build] these column(s) are not numeric and are not the gene ",
         "id or --row-desc-col: ", paste(non_num, collapse = ", "),
         "\n  Name one with --row-desc-col, or remove it. Writing it as a ",
         "sample would put text in a numeric GCT column.", call. = FALSE)
  }

  mat <- as.matrix(df[value_cols])
  rownames(mat) <- as.character(df[[gene_col]])

  validate_expression(mat, label = basename(expr_path))

  if (!is.null(arg_value(args, "--gmt"))) {
    sets <- read_gmt(arg_value(args, "--gmt"))
    before <- nrow(mat)
    filt <- filter_to_gene_sets(mat, sets, min_set_coverage = min_cov)
    cat("[run_build] gene sets: ", attr(filt, "n_sets_covered"), " of ",
        length(sets), " retain a gene; matrix ", before, " -> ", nrow(filt),
        " genes\n", sep = "")
    # Subset the description vector by the same rows, by name rather than by
    # position: filter_to_gene_sets() returns the intersect() order, which is
    # not the matrix's original row order.
    if (!is.null(desc)) {
      names(desc) <- rownames(mat)
      desc <- unname(desc[rownames(filt)])
    }
    mat <- filt
    attributes(mat) <- attributes(mat)[c("dim", "dimnames")]
  }

  write_gct(mat, out_gct, row_desc = desc, digits = digits)
  cat("[run_build] wrote ", out_gct, " (", nrow(mat), " genes, ", ncol(mat),
      " samples)\n", sep = "")

  if (!is.null(out_cls)) {
    meta <- read_table_any(meta_path, "sample metadata")
    labels <- phenotype_labels(mat, meta, id_col, pheno_col,
                               label = basename(out_cls))
    write_cls(labels, out_cls)
    cat("[run_build] wrote ", out_cls, "\n", sep = "")
    check_gct_cls_pair(out_gct, out_cls)
  } else {
    cat("[run_build] no --out-cls given; GCT written without a phenotype ",
        "file.\n", sep = "")
  }

  invisible(TRUE)
}

if (!interactive()) main()
