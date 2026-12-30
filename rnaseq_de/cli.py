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
from .de import add_significance, annotate_names, design_formula, run_deseq, summarise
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
    parser.add_argument(
        "--covariate",
        help="optional sample-sheet column to adjust for (design becomes '~ covariate + condition')",
    )
    parser.add_argument("--min-count", type=int, default=10, help="minimum count for a gene to be kept")
    parser.add_argument("--min-samples", type=int, default=3, help="in how many samples that count is needed")
    parser.add_argument("--padj", type=float, default=0.05, help="adjusted p-value cutoff")
    parser.add_argument("--lfc", type=float, default=1.0, help="absolute log2 fold change cutoff")
    parser.add_argument("--top", type=int, default=20, help="how many genes the report lists")
    parser.add_argument("--gene-names", help="optional two column file: gene id, readable name")
    parser.add_argument("--dataset", default="RNA-seq experiment", help="name used in the report title")
    parser.add_argument("--organism", default="unspecified", help="scientific organism name for downstream enrichment")
    parser.add_argument("--genome-assembly", default="unspecified", help="genome assembly/version used for quantification")
    parser.add_argument("--id-type", default="unspecified", help="gene identifier namespace, e.g. Ensembl or Entrez")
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



def write_pathway_handoff(results, prefix, organism, genome_assembly, id_type):
    """Write canonical DE results plus ORA and preranked-GSEA input files."""
    tested = results.loc[results["pvalue"].notna()].copy()
    if "gene_id" in tested.columns:
        export = tested.copy()
        tested = tested.set_index("gene_id", drop=False)
    else:
        tested.index.name = "gene_id"
        export = tested.reset_index()
    if "name" in export.columns:
        export = export.rename(columns={"name": "gene_symbol"})
    elif "gene_symbol" not in export.columns:
        export["gene_symbol"] = ""
    export["organism"] = organism
    export["genome_assembly"] = genome_assembly
    export["id_type"] = id_type
    columns = ["gene_id", "gene_symbol", "baseMean", "log2FoldChange", "stat", "pvalue", "padj",
               "organism", "genome_assembly", "id_type"]
    export[[column for column in columns if column in export.columns]].to_csv(
        prefix + "_pathway_results.tsv", sep="\t", index=False
    )
    export.loc[export["stat"].notna(), ["gene_id", "stat"]].to_csv(
        prefix + "_gsea_ranked.tsv", sep="\t", index=False
    )
    with open(prefix + "_ora_background.txt", "w", encoding="utf-8") as handle:
        handle.write("\n".join(map(str, tested.index)) + "\n")
    significant = tested.loc[tested["significant"].fillna(False)].index
    with open(prefix + "_ora_significant.txt", "w", encoding="utf-8") as handle:
        handle.write("\n".join(map(str, significant)) + ("\n" if len(significant) else ""))


def main(argv=None):
    args = build_parser().parse_args(argv)

    cov_col = args.covariate.strip().lower().replace(" ", "_") if args.covariate else None
    try:
        counts = load_counts(args.counts)
        samples = load_samples(args.samples)
        metadata = build_metadata(counts, samples, covariate=cov_col)
    except ValueError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    before = int(counts.shape[0])
    formula = design_formula("condition", cov_col)

    print(f"counts: {counts.shape[0]} genes x {counts.shape[1]} samples from {os.path.basename(args.counts)}")
    info = describe(counts, metadata)
    print("conditions: " + ", ".join(f"{name} ({count})" for name, count in info["conditions"].items()))
    print(f"design: {formula}")
    for column, size in info["library_sizes"].items():
        print(f"  {column}: {size} reads in the filtered matrix")

    counts = filter_counts(counts, args.min_count, args.min_samples)
    metadata = metadata.loc[list(counts.columns)]
    print(f"after filtering: {counts.shape[0]} genes kept of {before}")

    reference = args.reference
    test = args.test
    try:
        results = run_deseq(
            counts,
            metadata,
            test_level=test,
            reference_level=reference,
            covariate=cov_col,
            n_cpus=1,
        )
    except ValueError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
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
    write_pathway_handoff(results, args.out_prefix, args.organism, args.genome_assembly, args.id_type)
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
                design=formula,
            )
        )

    print(f"wrote {results_path}")
    print(f"wrote {plot_path}")
    print(f"wrote {args.out_prefix}_pathway_results.tsv, _gsea_ranked.tsv, _ora_background.txt, _ora_significant.txt")
    print(f"wrote {report_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
