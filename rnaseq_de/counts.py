"""Loading the count matrix and the sample sheet, and trimming low counts."""

import re

import numpy as np
import pandas as pd


def load_counts(path):
    """Read a gene x sample table of raw, non-negative integer read counts."""
    counts = pd.read_csv(path, sep="\t", index_col=0)
    counts.index.name = "gene_id"
    try:
        counts = counts.apply(pd.to_numeric, errors="raise")
    except (TypeError, ValueError) as error:
        raise ValueError(
            "count matrix must contain numeric raw integer counts; do not use TPM/FPKM"
        ) from error

    values = counts.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("count matrix contains missing or non-finite values")
    if (values < 0).any():
        raise ValueError("raw counts cannot be negative")
    if not np.equal(values, np.floor(values)).all():
        raise ValueError(
            "count matrix contains non-integer values; DESeq2 requires raw integer counts, "
            "not TPM/FPKM or other normalized expression values"
        )
    return counts.astype("int64")


def load_samples(path):
    """Read the sample sheet that says which column is which condition."""
    samples = pd.read_csv(path)
    samples.columns = [column.strip().lower().replace(" ", "_") for column in samples.columns]
    if "file" not in samples.columns or "condition" not in samples.columns:
        raise ValueError("the sample sheet needs a 'file' column and a 'condition' column")
    return samples


def match_samples(counts, samples):
    """Match sample-sheet libraries to count columns, preferring exact IDs.

    Prefix matching remains available for legacy library names such as
    treated1fb -> treated1, but ambiguous prefix matches are rejected.
    """
    mapping = {}
    for library in samples["file"]:
        if library in counts.columns:
            mapping[library] = library
            continue

        candidates = [
            column for column in counts.columns
            if column.startswith(library) or library.startswith(column)
        ]
        if not candidates:
            raise ValueError(f"no count column matches the sample sheet entry {library!r}")
        if len(candidates) > 1:
            raise ValueError(
                f"sample sheet entry {library!r} ambiguously matches count columns: "
                f"{', '.join(map(str, candidates))}; use exact sample IDs"
            )
        mapping[library] = candidates[0]

    if len(set(mapping.values())) != len(mapping):
        raise ValueError("two samples map to the same count column")
    return mapping


def build_metadata(counts, samples, covariate=None):
    """A sample metadata table indexed by count column name, for pydeseq2."""
    mapping = match_samples(counts, samples)
    conditions = dict(zip(samples["file"], samples["condition"]))
    rows = {column: {"condition": conditions[library]} for library, column in mapping.items()}
    if covariate is not None:
        cov_col = covariate.strip().lower().replace(" ", "_")
        if cov_col not in samples.columns:
            available = ", ".join(c for c in samples.columns if c not in ("file", "condition"))
            raise ValueError(
                f"covariate column {covariate!r} not found in sample sheet; "
                f"available columns: {available or 'none'}"
            )
        if cov_col in ("condition", "file"):
            raise ValueError(f"covariate column must differ from {cov_col!r}")
        if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", cov_col):
            raise ValueError(
                f"covariate column {cov_col!r} must use letters, numbers, and underscores only"
            )
        cov_values = dict(zip(samples["file"], samples[cov_col]))
        for library, column in mapping.items():
            value = cov_values[library]
            if pd.isna(value) or not str(value).strip():
                raise ValueError(
                    f"covariate column {cov_col!r} has a missing or empty value for sample {library!r}"
                )
            rows[column][cov_col] = str(value).strip()
    metadata = pd.DataFrame.from_dict(rows, orient="index")
    return metadata.loc[list(counts.columns)]


def filter_counts(counts, min_count=10, min_samples=3):
    """Keep genes with at least `min_count` reads in at least `min_samples` samples.

    Low counts carry almost no information and make the dispersion estimates
    noisy, so they are dropped before the model is fitted. This is the
    pre-filter the DESeq2 vignette recommends.
    """
    keep = (counts >= min_count).sum(axis=1) >= min_samples
    return counts.loc[keep]


def describe(counts, metadata):
    """A few numbers worth printing before the model runs."""
    return {
        "genes": int(counts.shape[0]),
        "samples": int(counts.shape[1]),
        "conditions": metadata["condition"].value_counts().to_dict(),
        "library_sizes": {column: int(counts[column].sum()) for column in counts.columns},
    }
