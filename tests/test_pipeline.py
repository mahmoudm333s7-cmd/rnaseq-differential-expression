"""Full run on the bundled data, plus the biological sanity check.

The experiment knocks down the pasilla gene, so that gene's own transcript
should come out down in the treated samples. If it does not, something in the
sample matching or the contrast is wrong.
"""

from pathlib import Path

import pytest

from rnaseq_de.cli import main
from rnaseq_de.counts import build_metadata, filter_counts, load_counts, load_samples
from rnaseq_de.de import add_significance, run_deseq

DATA = Path(__file__).resolve().parents[1] / "data"
PASILLA = "FBgn0261552"


@pytest.fixture(scope="module")
def full_results():
    counts = filter_counts(load_counts(str(DATA / "pasilla_gene_counts.tsv")))
    samples = load_samples(str(DATA / "pasilla_sample_annotation.csv"))
    metadata = build_metadata(counts, samples)
    return add_significance(
        run_deseq(counts, metadata, test_level="treated", reference_level="untreated")
    )


def test_the_knocked_down_gene_comes_out_down(full_results):
    assert PASILLA in full_results.index
    row = full_results.loc[PASILLA]
    assert row["log2FoldChange"] < 0
    assert row["padj"] < 0.05


def test_a_reasonable_number_of_genes_change(full_results):
    significant = full_results["significant"].sum()
    assert 50 < significant < 2000


def test_cli_writes_all_three_outputs(tmp_path, capsys):
    prefix = str(tmp_path / "de")
    exit_code = main(
        [
            "--counts", str(DATA / "pasilla_gene_counts.tsv"),
            "--samples", str(DATA / "pasilla_sample_annotation.csv"),
            "--test", "treated",
            "--reference", "untreated",
            "--dataset", "pasilla knockdown in Drosophila S2 cells",
            "--out-prefix", prefix,
        ]
    )
    assert exit_code == 0

    printed = capsys.readouterr().out
    assert "after filtering: 8148 genes kept of 14599" in printed
    assert "contrast: treated vs untreated" in printed

    results = Path(prefix + "_results.tsv")
    assert results.exists()
    assert Path(prefix + "_volcano.png").stat().st_size > 10000
    handoff = Path(prefix + "_pathway_results.tsv")
    ranked = Path(prefix + "_gsea_ranked.tsv")
    background = Path(prefix + "_ora_background.txt")
    significant = Path(prefix + "_ora_significant.txt")
    assert handoff.exists() and ranked.exists()
    assert background.exists() and significant.exists()
    assert "gene_id" in handoff.read_text().splitlines()[0].split("\t")
    assert "stat" in ranked.read_text().splitlines()[0].split("\t")
    background_ids = set(background.read_text().splitlines())
    significant_ids = set(significant.read_text().splitlines())
    assert background_ids
    assert significant_ids <= background_ids
    report = Path(prefix + "_report.md").read_text()
    assert "pasilla knockdown" in report
    assert "Design formula: `~condition`" in report
    assert "Caveat" in report


def test_covariate_type_improves_pasilla_sensitivity(full_results):
    counts = filter_counts(load_counts(str(DATA / "pasilla_gene_counts.tsv")))
    samples = load_samples(str(DATA / "pasilla_sample_annotation.csv"))
    metadata = build_metadata(counts, samples, covariate="type")
    cov_results = add_significance(
        run_deseq(
            counts,
            metadata,
            test_level="treated",
            reference_level="untreated",
            covariate="type",
        )
    )
    assert PASILLA in cov_results.index
    assert cov_results.loc[PASILLA, "log2FoldChange"] < 0
    assert cov_results.loc[PASILLA, "padj"] < 0.05

    sig_default = int((full_results["padj"] < 0.05).sum())
    sig_cov = int((cov_results["padj"] < 0.05).sum())
    assert 500 < sig_default < 1300
    assert sig_cov > sig_default


def test_cli_supports_covariate_and_reports_design(tmp_path, capsys):
    prefix = str(tmp_path / "de_cov")
    exit_code = main(
        [
            "--counts", str(DATA / "pasilla_gene_counts.tsv"),
            "--samples", str(DATA / "pasilla_sample_annotation.csv"),
            "--test", "treated",
            "--reference", "untreated",
            "--covariate", "type",
            "--dataset", "pasilla knockdown with library type covariate",
            "--out-prefix", prefix,
        ]
    )
    assert exit_code == 0
    printed = capsys.readouterr().out
    assert "design: ~ type + condition" in printed
    report = Path(prefix + "_report.md").read_text()
    assert "Design formula: `~ type + condition`" in report


def test_cli_fails_clearly_on_confounded_covariate(tmp_path, capsys):
    counts_path = tmp_path / "counts.tsv"
    samples_path = tmp_path / "samples.csv"
    counts_path.write_text("gene_id\ts1\ts2\ts3\ts4\ng1\t10\t12\t50\t48\ng2\t20\t21\t19\t18\n")
    samples_path.write_text(
        "file,condition,batch\n"
        "s1,untreated,b1\n"
        "s2,untreated,b1\n"
        "s3,treated,b2\n"
        "s4,treated,b2\n"
    )
    exit_code = main(
        [
            "--counts", str(counts_path),
            "--samples", str(samples_path),
            "--covariate", "batch",
            "--min-count", "1",
            "--min-samples", "1",
            "--out-prefix", str(tmp_path / "confounded"),
        ]
    )
    assert exit_code == 2
    stderr = capsys.readouterr().err
    assert "confounded" in stderr.lower() or "not full rank" in stderr.lower()
