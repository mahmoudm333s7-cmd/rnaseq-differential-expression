"""The volcano plot: effect size against statistical confidence."""

import matplotlib

matplotlib.use("Agg")  # draw to a file, never open a window

import matplotlib.pyplot as plt
import numpy as np


def volcano_plot(results, path, padj_cutoff=0.05, lfc_cutoff=1.0, labels=10, title=None):
    """Scatter log2 fold change against -log10(adjusted p), one point per gene.

    Genes that pass both cutoffs are coloured by direction; the rest are grey.
    The `labels` most significant genes get their ID printed next to the point.
    """
    plot_data = results.dropna(subset=["padj", "log2FoldChange"]).copy()
    plot_data["neg_log10_padj"] = -np.log10(plot_data["padj"].clip(lower=1e-300))

    up = (plot_data["padj"] < padj_cutoff) & (plot_data["log2FoldChange"] >= lfc_cutoff)
    down = (plot_data["padj"] < padj_cutoff) & (plot_data["log2FoldChange"] <= -lfc_cutoff)
    neutral = ~(up | down)

    figure, axes = plt.subplots(figsize=(7.5, 6))
    axes.scatter(
        plot_data.loc[neutral, "log2FoldChange"],
        plot_data.loc[neutral, "neg_log10_padj"],
        s=6,
        color="0.75",
        alpha=0.6,
        linewidths=0,
        label="not significant",
    )
    axes.scatter(
        plot_data.loc[up, "log2FoldChange"],
        plot_data.loc[up, "neg_log10_padj"],
        s=10,
        color="#c0392b",
        alpha=0.8,
        linewidths=0,
        label=f"up ({int(up.sum())})",
    )
    axes.scatter(
        plot_data.loc[down, "log2FoldChange"],
        plot_data.loc[down, "neg_log10_padj"],
        s=10,
        color="#2c6fb5",
        alpha=0.8,
        linewidths=0,
        label=f"down ({int(down.sum())})",
    )

    axes.axhline(-np.log10(padj_cutoff), color="0.4", linestyle="--", linewidth=0.8)
    axes.axvline(lfc_cutoff, color="0.4", linestyle="--", linewidth=0.8)
    axes.axvline(-lfc_cutoff, color="0.4", linestyle="--", linewidth=0.8)

    for gene_id in plot_data.loc[up | down].head(labels).index:
        row = plot_data.loc[gene_id]
        axes.annotate(
            gene_id,
            (row["log2FoldChange"], row["neg_log10_padj"]),
            fontsize=6,
            xytext=(3, 3),
            textcoords="offset points",
        )

    axes.set_xlabel("log2 fold change (treated / untreated)")
    axes.set_ylabel("-log10 adjusted p-value")
    axes.set_title(title or f"Volcano plot, {len(plot_data)} genes tested")
    # the legend sits under everything, so it cannot cover a gene label or the axis title
    handles, labels = axes.get_legend_handles_labels()
    figure.legend(
        handles,
        labels,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.0),
        ncol=3,
        fontsize=8,
        frameon=False,
    )
    figure.tight_layout(rect=(0, 0.06, 1, 1))
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path
