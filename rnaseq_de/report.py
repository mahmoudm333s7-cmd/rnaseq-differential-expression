"""The short written report that goes with the results."""

from .de import summarise, top_genes


def build_report(
    results,
    dataset,
    contrast,
    counts_before,
    counts_after,
    padj_cutoff=0.05,
    lfc_cutoff=1.0,
    top=20,
    design="~condition",
):
    """Markdown text: what was run, what came out, and the top genes."""
    summary = summarise(results, padj_cutoff, lfc_cutoff)
    lines = []
    lines.append(f"# Differential expression: {dataset}")
    lines.append("")
    lines.append(f"Contrast: **{contrast}**")
    lines.append("")
    lines.append("## What was run")
    lines.append("")
    lines.append("- Method: pydeseq2 (Python port of DESeq2): negative binomial GLM per gene,")
    lines.append("  shrunken dispersion estimates, Wald test, Benjamini-Hochberg correction.")
    lines.append(f"- Design formula: `{design}`")
    lines.append(f"- Genes in the count table: {counts_before}")
    lines.append(f"- Genes tested after filtering low counts: {counts_after}")
    lines.append(f"- Cutoffs: adjusted p < {padj_cutoff} and |log2 fold change| >= {lfc_cutoff}")
    lines.append("")
    lines.append("## Result")
    lines.append("")
    lines.append(f"- Significant genes: **{summary['significant']}**")
    lines.append(f"- Up in the treated samples: {summary['up']}")
    lines.append(f"- Down in the treated samples: {summary['down']}")
    lines.append(f"- Genes with a usable adjusted p-value: {summary['genes_tested']}")
    lines.append("")
    lines.append(f"## Top {min(top, summary['significant'])} genes")
    lines.append("")
    lines.append("| gene | base mean | log2 fold change | adjusted p | direction |")
    lines.append("| --- | --- | --- | --- | --- |")
    for gene_id, row in top_genes(results, top, padj_cutoff, lfc_cutoff).iterrows():
        direction = "up" if row["log2FoldChange"] > 0 else "down"
        name = row.get("name", "") or ""
        label = f"{gene_id} ({name})" if name else gene_id
        lines.append(
            f"| {label} | {row['baseMean']:.0f} | {row['log2FoldChange']:.2f} | "
            f"{row['padj']:.2e} | {direction} |"
        )
    lines.append("")
    lines.append("## Files")
    lines.append("")
    lines.append("- `*_results.tsv`: every tested gene with baseMean, log2FoldChange, pvalue, padj")
    lines.append("- `*_volcano.png`: volcano plot of the same results")
    lines.append("")
    lines.append("## Caveat")
    lines.append("")
    lines.append("This is a learning tool, not a validated pipeline. It runs a two-group")
    lines.append("comparison with at most one optional covariate, no general batch-effect")
    lines.append("modeling, no independent filtering beyond the count filter, and no")
    lines.append("validation of the top genes at the bench. Treat the gene list as a starting")
    lines.append("point, not a biological conclusion.")
    return "\n".join(lines) + "\n"
