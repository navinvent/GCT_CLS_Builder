# GCT_CLS_Builder

Writes GenePattern/GSEA `.gct` and `.cls` files from an expression matrix and
a sample metadata table, and **refuses to write a pair that cannot express a
comparison** — because every such pair is a syntactically perfect file that
no downstream tool will complain about.

Base R only. No Bioconductor.

## The failure this exists to prevent

A CLS is three lines:

```
6 2 1
# Control Treated
0 1 0 1 0 1
```

Line 3 is **positional**. It carries no sample names. Nothing in the file
ties index *i* to a sample — the pairing is "the *i*-th column of the GCT".

So a CLS built from a metadata table **in the table's own row order** is
valid, loads without warning, and labels every sample wrongly. Nothing
downstream reads the CLS back, so nothing else can catch it either.

`example/` is built to show this rather than describe it. The matrix columns
are in one order and the metadata rows in another:

```
matrix columns : SMP_04 SMP_01 SMP_06 SMP_02 SMP_05 SMP_03
                 Control Treated Control Treated Control Treated   <- truth

metadata rows  : SMP_01 SMP_02 SMP_03 SMP_04 SMP_05 SMP_06
                 Treated Treated Treated Control Control Control   <- naive CLS
```

Both CLS files pass every structural check. One of them is right.

`phenotype_labels(mat, metadata, id_col, phenotype_col)` joins metadata onto
the matrix **by identifier** and returns labels in column order, refusing on
any unmatched or duplicated column. `write_cls()` still accepts a bare
positional vector, for callers who built it in column order themselves —
but the CLI will not write a CLS without a metadata join, and says why.

## The other refusals

### CLS

| Shape | Why it is refused |
|---|---|
| one class for all columns | there is no contrast to test |
| one class per column | this is what passing `colnames()` does: valid, and encodes no grouping |
| a class name containing a space | space is the CLS field separator |
| 1-based indices on read | reads one class short |
| declared counts disagreeing with lines 2 or 3 | readers trust line 1 |

### GCT

| Shape | Why it is refused |
|---|---|
| **no rownames** | `rownames(mat)[i]` is `NULL`, so `paste()` drops it and every data row is written **one field short** — the file still parses, with the `Description` column absorbing the first sample |
| no colnames | the CLS is matched by column position and cannot be checked against metadata |
| `NA`, `NaN` or `Inf` | GCT has no missing-value encoding; these become the literal text `NA` in a numeric column, read as zero or refused depending on GSEA version |
| a non-numeric matrix | usually a gene-id column left in the data instead of moved to rownames |
| a tab or newline inside any name | shifts every field after it |
| declared dimensions ≠ content (on read) | a declaration that is too small truncates the matrix silently |

Values are written with `formatC(..., width = 1)`. R's default
`as.character()` on a double emits up to 15 digits and switches to
scientific notation per value; `formatC` without `width = 1` left-pads every
field with spaces, which R's own reader accepts and some GSEA builds reject.

### Gene-set filtering

`filter_to_gene_sets()` keys its coverage check on the **fraction of gene
sets that retain at least one gene**, not the fraction of pathway genes
found. The first detects an identifier-namespace mismatch — symbols against
Ensembl IDs — which otherwise yields a smaller, entirely plausible-looking
matrix. The second is a poor test, because a broad collection legitimately
covers only part of any one matrix. Zero overlap is refused outright, with a
sample of ids from each side so the mismatch is visible.

## Use

```sh
Rscript R/run_build.R \
  --expr           expression.tsv \
  --metadata       sample_metadata.csv \
  --id-col         sample_id \
  --phenotype-col  phenotype \
  --gmt            gene_sets.gmt \
  --out-gct        out/dataset.gct \
  --out-cls        out/dataset.cls
```

```
--expr <file>           genes x samples, header, first column = gene id
--metadata <file>       one row per sample
--id-col <name>         metadata column matching the expression colnames
--phenotype-col <name>  metadata column holding the GROUPING variable
--out-gct <file>        output .gct
--out-cls <file>        output .cls; omit to write the GCT only
--gmt <file>            restrict to genes in these sets first
--min-set-coverage <f>  fraction of gene sets that must retain a gene (0.5)
--digits <n>            significant digits in the GCT (6)
--row-desc-col <name>   expression column to use as the GCT Description field
```

Or from R:

```r
source("R/gct.R"); source("R/cls.R"); source("R/validate.R")

validate_expression(mat)
write_gct(mat, "out/dataset.gct")

labels <- phenotype_labels(mat, meta, "sample_id", "phenotype")
write_cls(labels, "out/dataset.cls")

check_gct_cls_pair("out/dataset.gct", "out/dataset.cls")
```

`check_gct_cls_pair()` reads both files back and asserts they can be used
together — the checks a GSEA run would otherwise fail on, moved to build
time where the message can still name the cause.

## Worked example

```sh
Rscript R/run_build.R --expr example/expression.tsv \
  --metadata example/sample_metadata.csv --id-col sample_id \
  --phenotype-col phenotype --gmt example/gene_sets.gmt \
  --out-gct out/example.gct --out-cls out/example.cls

Rscript tests/run_tests.R   # 48 tests
```

The suite asserts the number of tests that ran against a declared
`EXPECTED`, and it refuses to start if the example's column order happens to
match its metadata row order — otherwise every ordering test would pass
vacuously.

`example/` is synthetic: 8 genes named `GENE_A`–`GENE_H`, 6 samples named
`SMP_01`–`SMP_06`, values generated from a seeded RNG. No real data.

## Where to get real inputs

- **Expression matrices** — GEO (https://www.ncbi.nlm.nih.gov/geo/),
  recount3 (https://rna.recount.bio/), GTEx
  (https://gtexportal.org/home/downloads/adult-gtex)
- **Gene sets (GMT)** — MSigDB (https://www.gsea-msigdb.org/gsea/msigdb/),
  which also documents the GCT and CLS formats
- **GSEA itself** — https://www.gsea-msigdb.org/gsea/

The phenotype column has to come from your own sample annotation. That is
the one input nobody can supply for you, and the one this tool is most
concerned with you getting right.

## What this does not do

- It does not run GSEA. It builds the two input files GSEA asks for.
- It does not normalise, transform or filter by expression level. Hand it the
  matrix you intend to analyse.
- It does not produce continuous-phenotype CLS files (the `#numeric`
  variant). Categorical only.
- It does not write GCT v1.3 / GCTx. v1.2 only, which is what GSEA desktop
  reads.

## Files

```
R/gct.R           write_gct, read_gct
R/cls.R           phenotype_labels, write_cls, read_cls, check_gct_cls_pair
R/validate.R      validate_expression, filter_to_gene_sets, read_gmt
R/run_build.R     command-line entry point
example/          synthetic matrix, metadata and GMT
tests/run_tests.R 48 tests
```

MIT licensed. No data of any kind is included or expected to be committed.
