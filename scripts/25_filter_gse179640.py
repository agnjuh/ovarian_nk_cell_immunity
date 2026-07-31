#!/usr/bin/env python3

from pathlib import Path

import pandas as pd
import scanpy as sc
from scipy import sparse


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_qc_metrics.h5ad"
)

OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_qc.h5ad"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

FILTER_SUMMARY = (
    METADATA_DIR
    / "gse179640_filtering_summary.csv"
)

SAMPLE_RETENTION = (
    METADATA_DIR
    / "gse179640_qc_retention_by_sample.csv"
)

MIN_GENES = 300
MAX_GENES = 8000
MAX_PCT_MT = 30.0
MIN_CELLS_PER_GENE = 3


def main() -> None:
    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    print("Loading QC-annotated dataset ...", flush=True)
    adata = sc.read_h5ad(INPUT)

    print(
        f"Input object: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} genes"
    )

    required_columns = [
        "sample_id",
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
    ]

    missing = [
        column
        for column in required_columns
        if column not in adata.obs.columns
    ]

    if missing:
        raise KeyError(
            f"Required QC columns are missing: {missing}"
        )


    # Record individual QC failure criteria

    adata.obs["qc_fail_low_genes"] = (
        adata.obs["n_genes_by_counts"] < MIN_GENES
    )

    adata.obs["qc_fail_high_genes"] = (
        adata.obs["n_genes_by_counts"] > MAX_GENES
    )

    adata.obs["qc_fail_high_mt"] = (
        adata.obs["pct_counts_mt"] > MAX_PCT_MT
    )

    adata.obs["qc_pass"] = ~(
        adata.obs["qc_fail_low_genes"]
        | adata.obs["qc_fail_high_genes"]
        | adata.obs["qc_fail_high_mt"]
    )

    n_before = adata.n_obs
    n_low_genes = int(adata.obs["qc_fail_low_genes"].sum())
    n_high_genes = int(adata.obs["qc_fail_high_genes"].sum())
    n_high_mt = int(adata.obs["qc_fail_high_mt"].sum())
    n_pass = int(adata.obs["qc_pass"].sum())

    print("\nCell-level QC")
    print(f"Minimum genes: {MIN_GENES}")
    print(f"Maximum genes: {MAX_GENES}")
    print(f"Maximum mitochondrial percentage: {MAX_PCT_MT}")
    print(f"Cells failing low-gene threshold: {n_low_genes:,}")
    print(f"Cells failing high-gene threshold: {n_high_genes:,}")
    print(f"Cells failing mitochondrial threshold: {n_high_mt:,}")
    print(f"Cells retained: {n_pass:,}")
    print(f"Retention: {100 * n_pass / n_before:.2f}%")

    # Failure categories overlap, so their sum may exceed total removed.
    filter_summary = pd.DataFrame(
        [
            {
                "dataset": "GSE179640",
                "n_cells_before": n_before,
                "n_cells_retained": n_pass,
                "n_cells_removed": n_before - n_pass,
                "retained_percent": 100 * n_pass / n_before,
                "min_genes": MIN_GENES,
                "max_genes": MAX_GENES,
                "max_pct_mt": MAX_PCT_MT,
                "n_fail_low_genes": n_low_genes,
                "n_fail_high_genes": n_high_genes,
                "n_fail_high_mt": n_high_mt,
            }
        ]
    )

    filter_summary.to_csv(
        FILTER_SUMMARY,
        index=False,
    )


    # Sample-level retention

    sample_retention = (
        adata.obs
        .groupby(
            ["sample_id", "donor_id", "tissue_code"],
            observed=True,
        )
        .agg(
            n_cells_before=("qc_pass", "size"),
            n_cells_retained=("qc_pass", "sum"),
        )
        .reset_index()
    )

    sample_retention["n_cells_removed"] = (
        sample_retention["n_cells_before"]
        - sample_retention["n_cells_retained"]
    )

    sample_retention["retained_percent"] = (
        100
        * sample_retention["n_cells_retained"]
        / sample_retention["n_cells_before"]
    )

    sample_retention = sample_retention.sort_values(
        "retained_percent"
    )

    sample_retention.to_csv(
        SAMPLE_RETENTION,
        index=False,
    )


    # Apply cell filtering

    adata = adata[adata.obs["qc_pass"]].copy()

    # Remove genes absent from almost all retained cells.
    genes_before = adata.n_vars

    sc.pp.filter_genes(
        adata,
        min_cells=MIN_CELLS_PER_GENE,
    )

    genes_after = adata.n_vars

    if sparse.issparse(adata.X):
        adata.X = adata.X.tocsr()


    # Record provenance

    adata.uns["qc_filtering"] = {
        "min_genes": MIN_GENES,
        "max_genes": MAX_GENES,
        "max_pct_counts_mt": MAX_PCT_MT,
        "min_cells_per_gene": MIN_CELLS_PER_GENE,
        "n_cells_before": n_before,
        "n_cells_after": adata.n_obs,
        "n_genes_before_gene_filter": genes_before,
        "n_genes_after_gene_filter": genes_after,
    }

    adata.uns["data_level"] = (
        "raw_counts_after_cell_and_gene_qc"
    )

    print("\nFiltered object")
    print(
        f"{adata.n_obs:,} cells x "
        f"{adata.n_vars:,} genes"
    )

    print(f"Saving to: {OUTPUT}", flush=True)

    adata.write_h5ad(
        OUTPUT,
        compression="gzip",
    )

    print("\nSamples with lowest retention")
    print(
        sample_retention[
            [
                "sample_id",
                "tissue_code",
                "n_cells_before",
                "n_cells_retained",
                "retained_percent",
            ]
        ]
        .head(10)
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    print("\nCompleted successfully.")
    print(f"Saved filtered AnnData: {OUTPUT}")
    print(f"Saved filtering summary: {FILTER_SUMMARY}")
    print(f"Saved sample retention: {SAMPLE_RETENTION}")


if __name__ == "__main__":
    main()
