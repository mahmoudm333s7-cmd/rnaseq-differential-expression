"""Command line interface.

Example:

    python -m rnaseq_de --counts data/pasilla_counts.tsv \
        --samples data/pasilla_sample_annotation.csv \
        --test treated --reference untreated --out-prefix out/pasilla
"""

import argparse
import os
import sys

from .counts import build_metadata, describe, filter_counts, load_counts, load_samples
from .de import add_significance, annotate_names, run_deseq, summarise
from .plots import volcano_plot
from .report import build_report


def build_parser():
    parser = argparse.ArgumentParser(
        prog="rnaseq_de",
        description="Differential expression on a count matrix, with a volcano plot and a short report.",
    )
    parser.add_argument("--counts", required=True, help="gene x sample count table (TSV)")
    parser.add_argument("--samples", required=True, help="sample sheet with 'file' and 'condition' columns")
    parser.add_argument("--test", help="condition compared against the reference (default: the second level)")
    parser.add_argument("--reference", help="baseline condition (default: the first level)")
    parser.add_argument("--min-count", type=int, default=10, help="minimum count for a gene to be kept")
    parser.add_argument("--min-samples", type=int, default=3, help="in how many samples that count is needed")
    parser.add_argument("--padj", type=float, default=0.05, help="adjusted p-value cutoff")
    parser.add_argument("--lfc", type=float, default=1.0, help="absolute log2 fold change cutoff")
    parser.add_argument("--top", type=int, default=20, help="how many genes the report lists")
    parser.add_argument("--gene-names", help="optional two column file: gene id, readable name")
    parser.add_argument("--dataset", default="RNA-seq experiment", help="name used in the report title")
    parser.add_argument("--out-prefix", default="out/de", help="prefix for the output files")
    return parser


def read_name_map(path):
    names = {}
    with open(path) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                names[parts[0].strip()] = parts[1].strip()
    return names


def main(argv=None):
    args = build_parser().parse_args(argv)

    counts = load_counts(args.counts)
    samples = load_samples(args.samples)
    metadata = build_metadata(counts, samples)
    before = int(counts.shape[0])

    print(f"counts: {counts.shape[0]} genes x {counts.shape[1]} samples from {os.path.basename(args.counts)}")
    info = describe(counts, metadata)
    print("conditions: " + ", ".join(f"{name} ({count})" for name, count in info["conditions"].items()))
    for column, size in info["library_sizes"].items():
        print(f"  {column}: {size} reads in the filtered matrix")

    counts = filter_counts(counts, args.min_count, args.min_samples)
    metadata = metadata.loc[list(counts.columns)]
    print(f"after filtering: {counts.shape[0]} genes kept of {before}")

    reference = args.reference
    test = args.test
    results = run_deseq(
        counts,
        metadata,
        test_level=test,
        reference_level=reference,
        n_cpus=1,
    )
    results = add_significance(results, args.padj, args.lfc)

    if args.gene_names:
        results = annotate_names(results, read_name_map(args.gene_names))

    if test is None or reference is None:
        levels = sorted(metadata["condition"].unique())
        reference = reference or levels[0]
        test = test or levels[1]
    contrast = f"{test} vs {reference}"

    summary = summarise(results, args.padj, args.lfc)
    print(f"contrast: {contrast}")
    print(
        f"significant genes: {summary['significant']} "
        f"({summary['up']} up, {summary['down']} down) at padj < {args.padj} and |log2FC| >= {args.lfc}"
    )
    print("top genes by adjusted p-value:")
    for gene_id, row in results.head(10).iterrows():
        print(f"  {gene_id:<14} log2FC {row['log2FoldChange']:+.2f}   padj {row['padj']:.2e}")

    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)

    results_path = args.out_prefix + "_results.tsv"
    results.to_csv(results_path, sep="\t")
    plot_path = volcano_plot(
        results,
        args.out_prefix + "_volcano.png",
        padj_cutoff=args.padj,
        lfc_cutoff=args.lfc,
        title=f"{args.dataset}: {contrast}",
    )
    report_path = args.out_prefix + "_report.md"
    with open(report_path, "w") as handle:
        handle.write(
            build_report(
                results,
                dataset=args.dataset,
                contrast=contrast,
                counts_before=before,
                counts_after=int(counts.shape[0]),
                padj_cutoff=args.padj,
                lfc_cutoff=args.lfc,
                top=args.top,
            )
        )

    print(f"wrote {results_path}")
    print(f"wrote {plot_path}")
    print(f"wrote {report_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
