# rnaseq-differential-expression

Differential expression from an RNA-seq count matrix, in Python: fit the
DESeq2 model, get a ranked gene list, a volcano plot, and a short written
report.

Ships with a real public dataset (pasilla knockdown in Drosophila S2 cells), so
it runs end to end in about ten seconds.

## What it does

1. **Reads** a gene x sample count table and a sample sheet that says which
   column is which condition.
2. **Filters** genes with too few reads to say anything about (default: at
   least 10 reads in at least 3 samples).
3. **Fits** the model with [pydeseq2](https://github.com/owkin/PyDESeq2), a
   Python implementation of DESeq2: negative binomial GLM per gene, dispersion
   estimates shrunk towards a trend, Wald test, Benjamini-Hochberg correction.
4. **Writes** three things:
   - `*_results.tsv` - every tested gene with baseMean, log2FoldChange, lfcSE,
     stat, pvalue, padj
   - `*_volcano.png` - log2 fold change against -log10 adjusted p
   - `*_report.md` - a short report: method, counts, up/down totals, the top
     genes in a table

## Why pydeseq2 and not R

DESeq2 in R is the canonical route, and this tool would happily shell out to
it, but R and Bioconductor are not installable in the environment this was
built in (no R, no root, no system packages). pydeseq2 implements the same
model in Python, so the statistics are the same family: negative binomial GLM,
shrunken dispersions, Wald test, BH correction. If you want the R package, the
same count table and sample sheet work with `DESeqDataSetFromMatrix` unchanged.

## Install and run

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

python -m rnaseq_de \
    --counts data/pasilla_gene_counts.tsv \
    --samples data/pasilla_sample_annotation.csv \
    --test treated --reference untreated \
    --dataset "pasilla knockdown in Drosophila S2 cells" \
    --out-prefix out/pasilla
```

To adjust for a covariate (for example sequencing library `type`, which mixes
`single-read` and `paired-end` libraries in the bundled pasilla dataset), add
`--covariate type` to fit `~ type + condition` while still testing
`treated vs untreated`. In CI on the bundled `pasilla` data (8,148 filtered
genes), `~ type + condition` detects **1,128** genes at `padj < 0.05` versus
**851** genes with `~condition`:

```bash
python -m rnaseq_de \
    --counts data/pasilla_gene_counts.tsv \
    --samples data/pasilla_sample_annotation.csv \
    --test treated --reference untreated \
    --covariate type \
    --dataset "pasilla knockdown (adjusted for library type)" \
    --out-prefix out/pasilla_type
```

Confounded or rank-deficient designs (for example, a batch column that maps
one-to-one onto `condition`) and designs with zero residual degrees of freedom
are rejected with a clear error message before fitting.

Example output, exactly as printed for the bundled dataset:

```
$ python -m rnaseq_de --counts data/pasilla_gene_counts.tsv \
      --samples data/pasilla_sample_annotation.csv \
      --test treated --reference untreated \
      --dataset "pasilla knockdown in Drosophila S2 cells" --out-prefix out/pasilla
counts: 14599 genes x 7 samples from pasilla_gene_counts.tsv
conditions: untreated (4), treated (3)
  untreated1: 13972512 reads in the filtered matrix
  untreated2: 21911438 reads in the filtered matrix
  untreated3: 8358426 reads in the filtered matrix
  untreated4: 9841335 reads in the filtered matrix
  treated1: 18670279 reads in the filtered matrix
  treated2: 9571826 reads in the filtered matrix
  treated3: 10343856 reads in the filtered matrix
after filtering: 8148 genes kept of 14599
contrast: treated vs untreated
significant genes: 218 (115 up, 103 down) at padj < 0.05 and |log2FC| >= 1.0
top genes by adjusted p-value:
  FBgn0039155    log2FC -4.62   padj 8.83e-164
  FBgn0025111    log2FC +2.90   padj 2.98e-112
  FBgn0029167    log2FC -2.19   padj 2.84e-111
  FBgn0003360    log2FC -3.18   padj 6.30e-107
  FBgn0035085    log2FC -2.56   padj 3.05e-75
  FBgn0039827    log2FC -4.16   padj 8.42e-68
  FBgn0034736    log2FC -3.51   padj 2.11e-56
  FBgn0029896    log2FC -2.44   padj 3.33e-54
  FBgn0000071    log2FC +2.68   padj 8.31e-45
  FBgn0051092    log2FC +2.33   padj 2.28e-37
wrote out/pasilla_results.tsv
wrote out/pasilla_volcano.png
wrote out/pasilla_report.md
```

## The sanity check that matters

The experiment knocks down the **pasilla** gene, so pasilla's own transcript
should drop in the treated samples. It does: `FBgn0261552` (pasilla) comes out
at log2 fold change -1.89 with adjusted p = 5e-20. That is the test that the
sample matching and the contrast are the right way round, and it is in the test
suite (`tests/test_pipeline.py::test_the_knocked_down_gene_comes_out_down`).

## What the output means

- **baseMean**: mean normalised count across all samples. A gene with baseMean
  3 is barely expressed; a change there is hard to trust even with a small
  p-value.
- **log2FoldChange**: treated relative to untreated, in log2. +1 means twice as
  much, -1 means half as much.
- **padj**: p-value after Benjamini-Hochberg correction for testing thousands
  of genes at once. Use this one, not `pvalue`.
- **Volcano plot**: x is effect size, y is confidence. The dashed lines are the
  cutoffs. Points top-left and top-right are the genes worth following up.
- Genes are reported by FlyBase ID in this dataset. `--gene-names` takes a two
  column file (ID, name) if you want symbols in the report.

## Options

| Option | Meaning |
| --- | --- |
| `--counts FILE` | gene x sample count table (TSV) |
| `--samples FILE` | sample sheet with `file` and `condition` columns |
| `--test NAME` | condition compared against the reference (default: second level) |
| `--reference NAME` | baseline condition (default: first level) |
| `--covariate COL` | optional sample-sheet column to adjust for (`~ covariate + condition`) |
| `--min-count N` | minimum count to keep a gene (default 10) |
| `--min-samples N` | in how many samples that count is needed (default 3) |
| `--padj X` | adjusted p cutoff (default 0.05) |
| `--lfc X` | absolute log2 fold change cutoff (default 1.0) |
| `--top N` | how many genes the report lists (default 20) |
| `--gene-names FILE` | optional ID to name map |
| `--out-prefix PATH` | prefix for the `.tsv`, `.png` and `.md` outputs |

## Tests

```bash
python -m pytest -q
```

The test suite runs on the bundled data with no network needed: count loading,
sample-sheet matching (`treated1fb -> treated1`), filter counts, optional
covariate metadata validation, confounded and rank-deficient design rejection,
the fitted model's columns and p-value ranges, significance flags, summary
totals, report text (including the design formula), a 400-gene quick fit, full
CLI runs (with and without `--covariate type`), and the pasilla-knockdown
sanity check.

## Data provenance

The counts are the pasilla Bioconductor data package (1.42.0) version of
Brooks et al. 2011, *Conservation of an RNA regulatory map between Drosophila
and mammals* (Genome Research 21:193-202, PMID 20921232), GEO series GSE18508.
14,599 genes x 7 libraries: 4 untreated, 3 treated with pasilla dsRNA in
Drosophila S2 cells. Details and the download URL are in `data/SOURCE.md`.

## Caveat

This is a learning tool, not a validated analysis pipeline. It runs a two-group
comparison with at most one optional covariate (`~ covariate + condition`), no
general batch-effect modeling, no independent filtering beyond the count filter,
no shrinkage of fold changes for plotting, and no experimental validation of the
gene list. For real work use DESeq2, edgeR or limma-voom with a design that
matches your experiment, and confirm your hits at the bench.


## Pathway-enrichment handoff

The CLI also writes four files alongside the standard results and report:

- *_pathway_results.tsv: canonical gene-level result fields plus explicit organism, genome assembly and ID namespace metadata.
- *_gsea_ranked.tsv: tested genes with a finite signed Wald statistic, ready for preranked GSEA.
- *_ora_background.txt: genes with a non-missing test p-value (the tested universe).
- *_ora_significant.txt: genes passing the configured adjusted-p-value and absolute log2-fold-change cut-offs.

Set --organism, --genome-assembly and --id-type to the actual experiment metadata before sharing the files. These values default to unspecified; they are never inferred from file names. For ORA, the background is the tested-gene universe, not the whole genome.
