"""Loading the count matrix, matching samples, and filtering."""

from pathlib import Path

import pandas as pd
import pytest

from rnaseq_de.counts import (
    build_metadata,
    describe,
    filter_counts,
    load_counts,
    load_samples,
    match_samples,
)

DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture(scope="module")
def counts():
    return load_counts(str(DATA / "pasilla_gene_counts.tsv"))


@pytest.fixture(scope="module")
def samples():
    return load_samples(str(DATA / "pasilla_sample_annotation.csv"))


def test_counts_have_the_expected_shape(counts):
    assert counts.shape == (14599, 7)
    assert list(counts.columns) == [
        "untreated1", "untreated2", "untreated3", "untreated4",
        "treated1", "treated2", "treated3",
    ]


def test_sample_sheet_names_are_normalised(samples):
    assert "number_of_lanes" in samples.columns
    assert set(samples["condition"]) == {"treated", "untreated"}
    assert len(samples) == 7


def test_libraries_are_matched_to_count_columns(counts, samples):
    mapping = match_samples(counts, samples)
    assert mapping["treated1fb"] == "treated1"
    assert mapping["untreated4fb"] == "untreated4"
    assert len(set(mapping.values())) == 7


def test_metadata_has_one_row_per_count_column(counts, samples):
    metadata = build_metadata(counts, samples)
    assert list(metadata.index) == list(counts.columns)
    assert metadata.loc["treated1", "condition"] == "treated"
    assert metadata.loc["untreated1", "condition"] == "untreated"


def test_filtering_drops_low_counts(counts):
    filtered = filter_counts(counts, min_count=10, min_samples=3)
    assert 0 < filtered.shape[0] < counts.shape[0]
    assert filtered.shape[0] == 8148
    assert (filtered >= 10).sum(axis=1).min() >= 3


def test_a_looser_filter_keeps_more_genes(counts):
    assert filter_counts(counts, 5, 2).shape[0] > filter_counts(counts, 10, 3).shape[0]


def test_describe_counts_samples_and_conditions(counts, samples):
    info = describe(counts, build_metadata(counts, samples))
    assert info["genes"] == 14599
    assert info["samples"] == 7
    assert info["conditions"] == {"untreated": 4, "treated": 3}
