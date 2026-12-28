"""Loading the count matrix and the sample sheet, and trimming low counts."""

import numpy as np\nimport pandas as pd


def load_counts(path):
    """Read a gene x sample count table (first column = gene id)."""
    counts = pd.read_csv(path, sep="\t", index_col=0)
    counts.index.name = "gene_id"
    return counts.astype(int)


def load_samples(path):
    """Read the sample sheet that says which column is which condition."""
    samples = pd.read_csv(path)
    samples.columns = [column.strip().lower().replace(" ", "_") for column in samples.columns]
    if "file" not in samples.columns or "condition" not in samples.columns:
        raise ValueError("the sample sheet needs a 'file' column and a 'condition' column")
    return samples


def match_samples(counts, samples):
    """Line the sample sheet up with the count columns.

    The sample sheet names libraries (treated1fb) and the count table names
    columns (treated1), so the match is made on the shared prefix.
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


def build_metadata(counts, samples):
    """A sample x condition table indexed by count column name, for pydeseq2."""
    mapping = match_samples(counts, samples)
    conditions = dict(zip(samples["file"], samples["condition"]))
    rows = {column: {"condition": conditions[library]} for library, column in mapping.items()}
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
