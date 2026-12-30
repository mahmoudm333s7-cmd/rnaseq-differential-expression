"""The differential expression model itself, using pydeseq2.

pydeseq2 is a Python re-implementation of DESeq2: a negative binomial
generalised linear model per gene, with the dispersion shrunken towards a
trend, then a Wald test and Benjamini-Hochberg correction. That is the same
statistical method as the R package, which is why it is used here.
"""

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def design_formula(factor="condition", covariate=None):
    """Return the model design formula string."""
    return f"~ {covariate} + {factor}" if covariate else f"~{factor}"


def run_deseq(
    counts,
    metadata,
    factor="condition",
    test_level=None,
    reference_level=None,
    covariate=None,
    n_cpus=1,
):
    """Fit the model and return one row per gene.

    counts:    genes x samples
    metadata:  samples x columns, including the factor column (and optional covariate)
    covariate: optional metadata column to control for (~ covariate + factor)
    """
    metadata = metadata.copy()
    if factor not in metadata.columns:
        raise ValueError(f"factor column {factor!r} is missing from metadata")
    metadata[factor] = metadata[factor].astype(str)
    levels = sorted(metadata[factor].unique())
    if len(levels) != 2:
        raise ValueError(f"{factor} needs exactly two levels, found {levels}")
    reference_level = reference_level or levels[0]
    test_level = test_level or levels[1]
    for level in (reference_level, test_level):
        if level not in levels:
            raise ValueError(f"{level!r} is not a level of {factor}; choose from {levels}")

    formula = design_formula(factor, covariate)
    if covariate is not None:
        if covariate not in metadata.columns:
            raise ValueError(f"covariate column {covariate!r} is missing from metadata")
        if covariate == factor:
            raise ValueError(f"covariate column must differ from {factor!r}")
        if metadata[covariate].isna().any() or (metadata[covariate].astype(str).str.strip() == "").any():
            raise ValueError(f"covariate column {covariate!r} contains missing or empty values")
        metadata[covariate] = metadata[covariate].astype(str).str.strip()
        cov_levels = sorted(metadata[covariate].unique())
        if len(cov_levels) < 2:
            raise ValueError(f"covariate {covariate!r} needs at least two levels, found {cov_levels}")

        dummies_cov = pd.get_dummies(metadata[covariate], drop_first=True, dtype=float)
        dummies_fac = pd.get_dummies(metadata[factor], drop_first=True, dtype=float)
        intercept = pd.DataFrame({"intercept": 1.0}, index=metadata.index)
        design_matrix = pd.concat([intercept, dummies_cov, dummies_fac], axis=1).to_numpy(dtype=float)
        if int(np.linalg.matrix_rank(design_matrix)) < design_matrix.shape[1]:
            raise ValueError(
                f"design '{formula}' is not full rank: {covariate!r} and {factor!r} are confounded"
            )
        if design_matrix.shape[0] <= design_matrix.shape[1]:
            raise ValueError(
                f"design '{formula}' leaves no residual degrees of freedom "
                f"({design_matrix.shape[0]} samples, {design_matrix.shape[1]} parameters)"
            )

    dds = DeseqDataSet(
        counts=counts.T,  # pydeseq2 wants samples x genes
        metadata=metadata,
        design=formula,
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
