# Where this data comes from

`pasilla_counts.tsv` and `pasilla_sample_annotation.csv` are the per-gene read
counts and the sample sheet of the **pasilla** Bioconductor data package
(version 1.42.0), which repackages the RNA-seq experiment from:

> Brooks AN, Yang L, Duff MO, Hansen KD, Park JW, Dudoit S, Brenner SE,
> Graveley BR. *Conservation of an RNA regulatory map between Drosophila and
> mammals.* Genome Research, 2011 Feb;21(2):193-202. PMID: 20921232.

The experiment is an RNAi knockdown of **pasilla** (the Drosophila ortholog of
mammalian NOVA1/NOVA2) in Drosophila melanogaster S2 cells, with untreated
samples and samples treated with pasilla dsRNA.

- GEO series: GSE18508, samples GSM461176 to GSM461181.
- Counts: 14,599 genes x 7 samples (4 untreated libraries, 3 treated).
- Downloaded 2026-12-13 from
  `https://bioconductor.org/packages/release/data/experiment/src/contrib/pasilla_1.42.0.tar.gz`
  (`inst/extdata/pasilla_gene_counts.tsv` and `pasilla_sample_annotation.csv`).

Gene identifiers are FlyBase gene IDs (FBgn...). FlyBase gene reports
(`https://flybase.org/reports/<ID>.html`) show the symbol and the curated name,
and the tool accepts a two-column ID-to-name file with `--gene-names`.
