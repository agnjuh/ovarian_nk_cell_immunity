#!/usr/bin/env python3

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scrublet as scr
from scipy import sparse


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_qc.h5ad"
)

OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_doublet_scores.h5ad"
)

SUMMARY_OUTPUT = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
    / "gse179640_doublet_summary_by_sample.csv"
)

EXPECTED_DOUBLET_RATE = 0.06
RANDOM_STATE = 42


def run_scrublet_for_sample(
    sample_adata: ad.AnnData,
    sample_id: str,
) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Run Scrublet independently for one sample.

    Doublet detection is performed per sample because doublets arise during
    individual droplet-loading experiments and should not be modelled across
    biologically distinct libraries.
    """

    counts = sample_adata.X

    if not sparse.issparse(counts):
        counts = sparse.csr_matrix(counts)
    else:
        counts = counts.tocsr()

    scrublet = scr.Scrublet(
        counts_matrix=counts,
        expected_doublet_rate=EXPECTED_DOUBLET_RATE,
        random_state=RANDOM_STATE,
    )

    scores, predicted = scrublet.scrub_doublets(
        min_counts=2,
        min_cells=3,
        min_gene_variability_pctl=85,
        n_prin_comps=30,
    )

    threshold = float(scrublet.threshold_)

    print(
        f"{sample_id}: "
        f"{sample_adata.n_obs:,} cells, "
        f"{int(predicted.sum()):,} predicted doublets "
        f"({100 * predicted.mean():.2f}%), "
        f"threshold={threshold:.4f}",
        flush=True,
    )

    return (
        scores.astype(np.float32),
        predicted.astype(bool),
        threshold,
    )


def main() -> None:
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    print("Loading QC-filtered dataset ...", flush=True)

    adata = ad.read_h5ad(INPUT)

    print(
        f"Input object: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} genes"
    )

    if "sample_id" not in adata.obs.columns:
        raise KeyError("sample_id is missing from adata.obs")

    adata.obs["doublet_score"] = np.nan
    adata.obs["predicted_doublet"] = False
    adata.obs["scrublet_threshold"] = np.nan

    sample_ids = sorted(
        adata.obs["sample_id"]
        .astype(str)
        .unique()
        .tolist()
    )

    summary_rows = []

    print(
        f"Running Scrublet independently for "
        f"{len(sample_ids)} samples ...\n"
    )

    for sample_id in sample_ids:
        sample_mask = (
            adata.obs["sample_id"].astype(str).to_numpy()
            == sample_id
        )

        sample_indices = np.flatnonzero(sample_mask)

        sample_adata = adata[sample_indices].copy()

        scores, predicted, threshold = run_scrublet_for_sample(
            sample_adata=sample_adata,
            sample_id=sample_id,
        )

        adata.obs.iloc[
            sample_indices,
            adata.obs.columns.get_loc("doublet_score"),
        ] = scores

        adata.obs.iloc[
            sample_indices,
            adata.obs.columns.get_loc("predicted_doublet"),
        ] = predicted

        adata.obs.iloc[
            sample_indices,
            adata.obs.columns.get_loc("scrublet_threshold"),
        ] = threshold

        donor_values = (
            sample_adata.obs["donor_id"]
            .astype(str)
            .unique()
            .tolist()
        )

        tissue_values = (
            sample_adata.obs["tissue_code"]
            .astype(str)
            .unique()
            .tolist()
        )

        summary_rows.append(
            {
                "sample_id": sample_id,
                "donor_id": ";".join(donor_values),
                "tissue_code": ";".join(tissue_values),
                "n_cells": sample_adata.n_obs,
                "n_predicted_doublets": int(predicted.sum()),
                "predicted_doublet_percent": (
                    100 * float(predicted.mean())
                ),
                "median_doublet_score": float(
                    np.median(scores)
                ),
                "maximum_doublet_score": float(
                    np.max(scores)
                ),
                "scrublet_threshold": threshold,
                "expected_doublet_rate": (
                    EXPECTED_DOUBLET_RATE
                ),
            }
        )

        del sample_adata

    if adata.obs["doublet_score"].isna().any():
        raise RuntimeError(
            "Some cells did not receive a Scrublet score."
        )

    adata.obs["predicted_doublet"] = (
        adata.obs["predicted_doublet"].astype(bool)
    )

    summary = pd.DataFrame(summary_rows).sort_values(
        "predicted_doublet_percent",
        ascending=False,
    )

    summary.to_csv(
        SUMMARY_OUTPUT,
        index=False,
    )

    total_doublets = int(
        adata.obs["predicted_doublet"].sum()
    )

    total_cells = adata.n_obs

    adata.uns["doublet_detection"] = {
        "method": "Scrublet",
        "performed_per_sample": True,
        "expected_doublet_rate": EXPECTED_DOUBLET_RATE,
        "random_state": RANDOM_STATE,
        "n_cells_tested": total_cells,
        "n_predicted_doublets": total_doublets,
        "predicted_doublet_percent": (
            100 * total_doublets / total_cells
        ),
        "doublets_removed": False,
    }

    print("\nOverall doublet detection summary")
    print(f"Cells tested: {total_cells:,}")
    print(f"Predicted doublets: {total_doublets:,}")
    print(
        "Predicted doublet percentage: "
        f"{100 * total_doublets / total_cells:.2f}%"
    )

    print("\nSamples with the highest predicted doublet rates")
    print(
        summary[
            [
                "sample_id",
                "tissue_code",
                "n_cells",
                "n_predicted_doublets",
                "predicted_doublet_percent",
                "scrublet_threshold",
            ]
        ]
        .head(10)
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.3f}",
        )
    )

    print(f"\nSaving annotated object to: {OUTPUT}")

    adata.write_h5ad(
        OUTPUT,
        compression="gzip",
    )

    print("\nCompleted successfully.")
    print(f"Saved AnnData: {OUTPUT}")
    print(f"Saved doublet summary: {SUMMARY_OUTPUT}")


if __name__ == "__main__":
    main()
