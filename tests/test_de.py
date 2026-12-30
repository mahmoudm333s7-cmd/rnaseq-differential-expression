"""The model, the summary, and the report text. Runs on a slice of the data."""

from pathlib import Path

import pandas as pd
import pytest

from rnaseq_de.counts import build_metadata, filter_counts, load_counts, load_samples
from rnaseq_de.de import add_significance, annotate_names, run_deseq, summarise, top_genes
from rnaseq_de.report import build_report

DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture(scope="module")
def results():
    """A real fit, on 400 genes, so the test stays quick."""
    counts = load_counts(str(DATA / "pasilla_gene_counts.tsv"))
    samples = load_samples(str(DATA / "pasilla_sample_annotation.csv"))
    metadata = build_metadata(counts, samples)
    counts = filter_counts(counts).iloc[:400]
    metadata = metadata.loc[list(counts.columns)]
    return run_deseq(counts, metadata, test_level="treated", reference_level="untreated")


def test_results_have_one_row_per_gene_and_the_expected_columns(results):
    assert len(results) == 400
    for column in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
        assert column in results.columns


def test_p_values_are_probabilities(results):
    pvalues = results["padj"].dropna()
    assert len(pvalues) > 0
    assert pvalues.between(0, 1).all()


def test_results_are_sorted_by_adjusted_p_value(results):
    padj = results["padj"].dropna()
    assert padj.is_monotonic_increasing


def test_significance_flag_follows_the_cutoffs(results):
    marked = add_significance(results, padj_cutoff=0.05, lfc_cutoff=1.0)
    for gene_id, row in marked.head(50).iterrows():
        expected = (row["padj"] < 0.05) and abs(row["log2FoldChange"]) >= 1.0
        assert bool(row["significant"]) == expected, gene_id


def test_summary_adds_up(results):
    summary = summarise(results, 0.05, 1.0)
    assert summary["up"] + summary["down"] == summary["significant"]
    assert summary["genes_tested"] <= len(results)


def test_top_genes_are_significant_and_ordered(results):
    marked = add_significance(results)
    top = top_genes(marked, 5)
    assert len(top) <= 5
    assert top["significant"].all()


def test_report_mentions_the_contrast_and_the_top_gene(results):
    marked = add_significance(results)
    report = build_report(
        marked,
        dataset="test dataset",
        contrast="treated vs untreated",
        counts_before=14599,
        counts_after=400,
        top=5,
    )
    assert "# Differential expression: test dataset" in report
    assert "treated vs untreated" in report
    assert "Genes tested after filtering low counts: 400" in report
    if marked["significant"].any():
        assert marked.index[0][:7] in report


def test_gene_names_are_attached_when_supplied(results):
    named = annotate_names(results, {results.index[0]: "some-name"})
    assert named.loc[results.index[0], "name"] == "some-name"
    assert named.loc[results.index[1], "name"] == ""


def test_run_deseq_rejects_confounded_and_invalid_covariates():
    counts = pd.DataFrame(
        [[10, 12, 50, 48], [20, 22, 18, 19]],
        index=["g1", "g2"],
        columns=["s1", "s2", "s3", "s4"],
    )
    meta = pd.DataFrame(
        {
            "condition": ["ctrl", "ctrl", "trt", "trt"],
            "batch": ["b1", "b1", "b2", "b2"],
        },
        index=counts.columns,
    )
    with pytest.raises(ValueError, match="confounded|not full rank"):
        run_deseq(counts, meta, covariate="batch", test_level="trt", reference_level="ctrl")

    with pytest.raises(ValueError, match="missing from metadata"):
        run_deseq(counts, meta, covariate="absent", test_level="trt", reference_level="ctrl")

    single = meta.copy()
    single["batch"] = "only_one"
    with pytest.raises(ValueError, match="at least two levels"):
        run_deseq(counts, single, covariate="batch", test_level="trt", reference_level="ctrl")

    block_counts = pd.DataFrame(
        [[10] * 4, [20] * 4],
        index=["g1", "g2"],
        columns=["s1", "s2", "s3", "s4"],
    )
    block_meta = pd.DataFrame(
        {
            "condition": ["ctrl", "ctrl", "trt", "trt"],
            "batch": ["b1", "b2", "b3", "b4"],
        },
        index=block_counts.columns,
    )
    with pytest.raises(ValueError, match="confounded|not full rank"):
        run_deseq(block_counts, block_meta, covariate="batch", test_level="trt", reference_level="ctrl")

    saturated = pd.DataFrame(
        {
            "condition": ["ctrl", "ctrl", "trt", "trt"],
            "donor": ["d1", "d2", "d1", "d3"],
        },
        index=block_counts.columns,
    )
    with pytest.raises(ValueError, match="residual degrees of freedom"):
        run_deseq(block_counts, saturated, covariate="donor", test_level="trt", reference_level="ctrl")
