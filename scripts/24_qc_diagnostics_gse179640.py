#!/usr/bin/env python3

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_qc_metrics.h5ad"
)

OUTDIR = PROJECT / "results" / "qc" / "GSE179640"
METADATA_DIR = PROJECT / "data" / "metadata" / "GSE179640"

OUTDIR.mkdir(parents=True, exist_ok=True)
METADATA_DIR.mkdir(parents=True, exist_ok=True)

SAMPLE_SUMMARY = (
    METADATA_DIR
    / "gse179640_qc_summary_by_sample.csv"
)

CANDIDATE_SUMMARY = (
    METADATA_DIR
    / "gse179640_candidate_qc_thresholds.csv"
)

RETENTION_BY_SAMPLE = (
    METADATA_DIR
    / "gse179640_candidate_retention_by_sample.csv"
)


def quantile_10(series: pd.Series) -> float:
    return float(series.quantile(0.10))


def quantile_25(series: pd.Series) -> float:
    return float(series.quantile(0.25))


def quantile_75(series: pd.Series) -> float:
    return float(series.quantile(0.75))


def quantile_90(series: pd.Series) -> float:
    return float(series.quantile(0.90))


def quantile_95(series: pd.Series) -> float:
    return float(series.quantile(0.95))


def create_scatter(
    frame: pd.DataFrame,
    x: str,
    y: str,
    filename: str,
    max_points: int = 50000,
) -> None:
    """
    Create a reproducible scatter plot.

    A random subset is used only for visualisation when the dataset contains
    more than max_points cells. All summary statistics use the full dataset.
    """
    if len(frame) > max_points:
        plot_frame = frame.sample(
            n=max_points,
            random_state=42,
        )
    else:
        plot_frame = frame

    fig, ax = plt.subplots(figsize=(7, 5))

    ax.scatter(
        plot_frame[x],
        plot_frame[y],
        s=3,
        alpha=0.25,
        rasterized=True,
    )

    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_title(f"{y} versus {x}")

    fig.tight_layout()
    fig.savefig(
        OUTDIR / filename,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)


def create_sample_boxplot(
    frame: pd.DataFrame,
    metric: str,
    filename: str,
) -> None:
    sample_order = (
        frame.groupby("sample_id", observed=True)[metric]
        .median()
        .sort_values()
        .index
        .tolist()
    )

    values = [
        frame.loc[
            frame["sample_id"].astype(str) == str(sample),
            metric,
        ].to_numpy()
        for sample in sample_order
    ]

    fig, ax = plt.subplots(figsize=(14, 6))

    ax.boxplot(
        values,
        showfliers=False,
    )

    ax.set_xticks(range(1, len(sample_order) + 1))
    ax.set_xticklabels(
        sample_order,
        rotation=90,
        fontsize=7,
    )

    ax.set_ylabel(metric)
    ax.set_title(f"{metric} by sample")

    fig.tight_layout()
    fig.savefig(
        OUTDIR / filename,
        dpi=300,
        bbox_inches="tight",
    )
    plt.close(fig)


def main() -> None:
    print("Loading QC metrics in backed mode ...")

    adata = sc.read_h5ad(
        INPUT,
        backed="r",
    )

    required_columns = [
        "sample_id",
        "donor_id",
        "tissue_code",
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt",
    ]

    missing = [
        column
        for column in required_columns
        if column not in adata.obs.columns
    ]

    if missing:
        raise KeyError(
            f"Required columns are missing from adata.obs: {missing}"
        )

    obs = adata.obs[required_columns].copy()

    for column in ["sample_id", "donor_id", "tissue_code"]:
        obs[column] = obs[column].astype(str)

    print(f"Cells represented in QC table: {len(obs):,}")
    print(f"Samples represented: {obs['sample_id'].nunique()}")


    # Per-sample descriptive statistics

    grouped = obs.groupby(
        ["sample_id", "donor_id", "tissue_code"],
        observed=True,
        sort=True,
    )

    sample_summary = grouped.agg(
        n_cells=("sample_id", "size"),

        total_counts_median=("total_counts", "median"),
        total_counts_q10=("total_counts", quantile_10),
        total_counts_q90=("total_counts", quantile_90),

        n_genes_median=("n_genes_by_counts", "median"),
        n_genes_q10=("n_genes_by_counts", quantile_10),
        n_genes_q90=("n_genes_by_counts", quantile_90),

        pct_counts_mt_median=("pct_counts_mt", "median"),
        pct_counts_mt_q25=("pct_counts_mt", quantile_25),
        pct_counts_mt_q75=("pct_counts_mt", quantile_75),
        pct_counts_mt_q90=("pct_counts_mt", quantile_90),
        pct_counts_mt_q95=("pct_counts_mt", quantile_95),
    ).reset_index()

    sample_summary.to_csv(
        SAMPLE_SUMMARY,
        index=False,
    )


    # Diagnostic plots

    create_scatter(
        obs,
        x="total_counts",
        y="n_genes_by_counts",
        filename="n_genes_vs_total_counts.png",
    )

    create_scatter(
        obs,
        x="total_counts",
        y="pct_counts_mt",
        filename="pct_mt_vs_total_counts.png",
    )

    create_scatter(
        obs,
        x="n_genes_by_counts",
        y="pct_counts_mt",
        filename="pct_mt_vs_n_genes.png",
    )

    create_sample_boxplot(
        obs,
        metric="n_genes_by_counts",
        filename="n_genes_by_sample_boxplot.png",
    )

    create_sample_boxplot(
        obs,
        metric="total_counts",
        filename="total_counts_by_sample_boxplot.png",
    )

    create_sample_boxplot(
        obs,
        metric="pct_counts_mt",
        filename="pct_mt_by_sample_boxplot.png",
    )


    # Candidate threshold comparison

    candidate_thresholds = [
        {
            "setting": "lenient",
            "min_genes": 200,
            "max_genes": 10000,
            "max_pct_mt": 40,
        },
        {
            "setting": "moderate",
            "min_genes": 300,
            "max_genes": 8000,
            "max_pct_mt": 30,
        },
        {
            "setting": "strict",
            "min_genes": 500,
            "max_genes": 7000,
            "max_pct_mt": 20,
        },
    ]

    candidate_rows = []
    retention_rows = []

    for threshold in candidate_thresholds:
        keep = (
            (obs["n_genes_by_counts"] >= threshold["min_genes"])
            & (obs["n_genes_by_counts"] <= threshold["max_genes"])
            & (obs["pct_counts_mt"] <= threshold["max_pct_mt"])
        )

        n_retained = int(keep.sum())
        n_removed = int((~keep).sum())

        candidate_rows.append(
            {
                **threshold,
                "n_cells_before": len(obs),
                "n_cells_retained": n_retained,
                "n_cells_removed": n_removed,
                "retained_percent": 100 * n_retained / len(obs),
            }
        )

        working = obs[
            ["sample_id", "donor_id", "tissue_code"]
        ].copy()

        working["retained"] = keep.to_numpy()

        per_sample = (
            working.groupby(
                ["sample_id", "donor_id", "tissue_code"],
                observed=True,
            )["retained"]
            .agg(
                n_cells_before="size",
                n_cells_retained="sum",
            )
            .reset_index()
        )

        per_sample["n_cells_removed"] = (
            per_sample["n_cells_before"]
            - per_sample["n_cells_retained"]
        )

        per_sample["retained_percent"] = (
            100
            * per_sample["n_cells_retained"]
            / per_sample["n_cells_before"]
        )

        per_sample.insert(
            0,
            "setting",
            threshold["setting"],
        )

        retention_rows.append(per_sample)

    candidate_summary = pd.DataFrame(candidate_rows)
    candidate_summary.to_csv(
        CANDIDATE_SUMMARY,
        index=False,
    )

    retention_by_sample = pd.concat(
        retention_rows,
        ignore_index=True,
    )

    retention_by_sample.to_csv(
        RETENTION_BY_SAMPLE,
        index=False,
    )

    print("\nCandidate QC thresholds")
    print(
        candidate_summary.to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    print("\nSamples with the lowest retention under the moderate setting")

    moderate = (
        retention_by_sample[
            retention_by_sample["setting"] == "moderate"
        ]
        .sort_values("retained_percent")
        .head(10)
    )

    print(
        moderate[
            [
                "sample_id",
                "tissue_code",
                "n_cells_before",
                "n_cells_retained",
                "retained_percent",
            ]
        ].to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    print("\nCompleted successfully.")
    print(f"Saved sample QC summary: {SAMPLE_SUMMARY}")
    print(f"Saved candidate threshold summary: {CANDIDATE_SUMMARY}")
    print(f"Saved per-sample retention table: {RETENTION_BY_SAMPLE}")
    print(f"Saved diagnostic plots under: {OUTDIR}")


if __name__ == "__main__":
    main()
