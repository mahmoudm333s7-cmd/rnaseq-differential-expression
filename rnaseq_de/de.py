"""The differential expression model itself, using pydeseq2.

pydeseq2 is a Python re-implementation of DESeq2: a negative binomial
generalised linear model per gene, with the dispersion shrunken towards a
trend, then a Wald test and Benjamini-Hochberg correction. That is the same
statistical method as the R package, which is why it is used here.
"""

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def run_deseq(counts, metadata, factor="condition", test_level=None, reference_level=None, n_cpus=1):
    """Fit the model and return one row per gene.

    counts:   genes x samples
    metadata: samples x columns, including the factor column
    """
    levels = sorted(metadata[factor].unique())
    if len(levels) != 2:
        raise ValueError(f"{factor} needs exactly two levels, found {levels}")
    reference_level = reference_level or levels[0]
    test_level = test_level or levels[1]
    for level in (reference_level, test_level):
        if level not in levels:
            raise ValueError(f"{level!r} is not a level of {factor}; choose from {levels}")

    dds = DeseqDataSet(
        counts=counts.T,  # pydeseq2 wants samples x genes
        metadata=metadata,
        design=f"~{factor}",
        refit_cooks=True,
        n_cpus=n_cpus,
        quiet=True,
    )
    dds.deseq2()

    stats = DeseqStats(
        dds,
        contrast=[factor, test_level, reference_level],
        n_cpus=n_cpus,
        quiet=True,
    )
    stats.summary()

    results = stats.results_df.copy()
    results.index.name = "gene_id"
    results = results.sort_values("padj", na_position="last")
    return results


def add_significance(results, padj_cutoff=0.05, lfc_cutoff=1.0):
    """Mark the genes that are both statistically and biologically convincing."""
    results = results.copy()
    results["significant"] = (results["padj"] < padj_cutoff) & (
        results["log2FoldChange"].abs() >= lfc_cutoff
    )
    return results


def summarise(results, padj_cutoff=0.05, lfc_cutoff=1.0):
    """How many genes were tested, and how many went up or down."""
    tested = int(results["padj"].notna().sum())
    significant = results[(results["padj"] < padj_cutoff) & (results["log2FoldChange"].abs() >= lfc_cutoff)]
    return {
        "genes_tested": tested,
        "significant": int(len(significant)),
        "up": int((significant["log2FoldChange"] > 0).sum()),
        "down": int((significant["log2FoldChange"] < 0).sum()),
        "padj_cutoff": padj_cutoff,
        "lfc_cutoff": lfc_cutoff,
    }


def top_genes(results, count=20, padj_cutoff=0.05, lfc_cutoff=1.0):
    """The most convincing genes: significant, then smallest adjusted p-value."""
    significant = results[(results["padj"] < padj_cutoff) & (results["log2FoldChange"].abs() >= lfc_cutoff)]
    return significant.head(count)


def annotate_names(results, name_map):
    """Attach a readable name from a {gene_id: name} mapping when one is given."""
    results = results.copy()
    results["name"] = [name_map.get(gene_id, "") for gene_id in results.index]
    return results
