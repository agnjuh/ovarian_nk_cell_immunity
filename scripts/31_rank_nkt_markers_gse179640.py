#!/usr/bin/env python3

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_nkt_reclustered.h5ad"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "nkt"
    / "GSE179640"
)

MARKER_DIR = (
    PROJECT
    / "results"
    / "markers"
    / "GSE179640"
    / "nkt"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

ALL_MARKERS_OUTPUT = (
    MARKER_DIR
    / "gse179640_nkt_markers_wilcoxon.csv"
)

TOP20_OUTPUT = (
    MARKER_DIR
    / "gse179640_nkt_top20_markers.csv"
)

TOP10_OUTPUT = (
    MARKER_DIR
    / "gse179640_nkt_top10_markers.csv"
)

COMPOSITION_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_composition.csv"
)

COMPOSITION_BY_DONOR_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_by_donor.csv"
)

COMPOSITION_BY_TISSUE_PROP_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_by_tissue_proportions.csv"
)


def numeric_cluster_order(values) -> list[str]:
    return sorted(
        [str(value) for value in values],
        key=lambda value: int(value),
    )


def main() -> None:
    MARKER_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading NK/T-reclustered object ...", flush=True)

    adata = sc.read_h5ad(INPUT)

    print(
        f"Input: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} HVGs"
    )

    if "leiden_nkt" not in adata.obs.columns:
        raise KeyError("leiden_nkt is missing from adata.obs.")

    if adata.raw is None:
        raise RuntimeError(
            "adata.raw is missing; full-gene normalised "
            "expression is required."
        )

    print(
        f"Raw matrix: {adata.raw.n_obs:,} cells x "
        f"{adata.raw.n_vars:,} genes"
    )

    cluster_order = numeric_cluster_order(
        adata.obs["leiden_nkt"].unique()
    )

    adata.obs["leiden_nkt"] = pd.Categorical(
        adata.obs["leiden_nkt"].astype(str),
        categories=cluster_order,
        ordered=True,
    )

    print("Ranking NK/T markers with Wilcoxon test ...")

    sc.tl.rank_genes_groups(
        adata,
        groupby="leiden_nkt",
        method="wilcoxon",
        use_raw=True,
        pts=True,
        key_added="rank_genes_nkt",
    )

    markers = sc.get.rank_genes_groups_df(
        adata,
        group=None,
        key="rank_genes_nkt",
    )

    markers["group"] = markers["group"].astype(str)

    markers.to_csv(
        ALL_MARKERS_OUTPUT,
        index=False,
    )

    filtered = markers[
        (markers["pvals_adj"] < 0.05)
        & (markers["logfoldchanges"] > 0.25)
    ].copy()

    filtered["group_order"] = pd.to_numeric(
        filtered["group"],
        errors="coerce",
    )

    filtered = filtered.sort_values(
        ["group_order", "scores"],
        ascending=[True, False],
    )

    top20 = (
        filtered
        .groupby(
            "group",
            observed=True,
            sort=False,
        )
        .head(20)
        .drop(columns="group_order")
        .reset_index(drop=True)
    )

    top10 = (
        filtered
        .groupby(
            "group",
            observed=True,
            sort=False,
        )
        .head(10)
        .drop(columns="group_order")
        .reset_index(drop=True)
    )

    top20.to_csv(
        TOP20_OUTPUT,
        index=False,
    )

    top10.to_csv(
        TOP10_OUTPUT,
        index=False,
    )

    print("\nTop ten markers per NK/T cluster")

    print(
        top10[
            [
                "group",
                "names",
                "scores",
                "logfoldchanges",
                "pvals_adj",
                "pct_nz_group",
                "pct_nz_reference",
            ]
        ].to_string(
            index=False,
            float_format=lambda value: f"{value:.3g}",
        )
    )

    # ------------------------------------------------------------
    # Cluster composition summaries
    # ------------------------------------------------------------

    composition = (
        adata.obs
        .groupby(
            "leiden_nkt",
            observed=True,
        )
        .agg(
            n_cells=("leiden_nkt", "size"),
            n_samples=("sample_id", "nunique"),
            n_donors=("donor_id", "nunique"),
            median_n_genes=(
                "n_genes_by_counts",
                "median",
            ),
            median_total_counts=(
                "total_counts",
                "median",
            ),
            median_pct_mt=(
                "pct_counts_mt",
                "median",
            ),
            median_doublet_score=(
                "doublet_score",
                "median",
            ),
        )
        .reset_index()
    )

    composition["cell_percent"] = (
        100
        * composition["n_cells"]
        / adata.n_obs
    )

    composition.to_csv(
        COMPOSITION_OUTPUT,
        index=False,
    )

    cluster_by_donor = pd.crosstab(
        adata.obs["leiden_nkt"],
        adata.obs["donor_id"],
    )

    cluster_by_donor.to_csv(
        COMPOSITION_BY_DONOR_OUTPUT,
    )

    tissue_counts = pd.crosstab(
        adata.obs["leiden_nkt"],
        adata.obs["tissue_code"],
    )

    tissue_proportions = tissue_counts.div(
        tissue_counts.sum(axis=1),
        axis=0,
    )

    tissue_proportions.to_csv(
        COMPOSITION_BY_TISSUE_PROP_OUTPUT,
    )

    # ------------------------------------------------------------
    # Rank-gene plots
    # ------------------------------------------------------------

    sc.pl.rank_genes_groups_dotplot(
        adata,
        key="rank_genes_nkt",
        groupby="leiden_nkt",
        n_genes=5,
        use_raw=True,
        standard_scale="var",
        show=False,
    )

    dotplot_output = (
        RESULTS_DIR
        / "gse179640_nkt_top5_marker_dotplot.png"
    )

    plt.savefig(
        dotplot_output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close("all")

    print(f"Saved: {dotplot_output}")

    sc.pl.rank_genes_groups_matrixplot(
        adata,
        key="rank_genes_nkt",
        groupby="leiden_nkt",
        n_genes=5,
        use_raw=True,
        standard_scale="var",
        show=False,
    )

    matrixplot_output = (
        RESULTS_DIR
        / "gse179640_nkt_top5_marker_matrixplot.png"
    )

    plt.savefig(
        matrixplot_output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close("all")

    print(f"Saved: {matrixplot_output}")

    print("\nCompleted successfully.")
    print(f"Saved complete markers: {ALL_MARKERS_OUTPUT}")
    print(f"Saved top-20 markers: {TOP20_OUTPUT}")
    print(f"Saved top-10 markers: {TOP10_OUTPUT}")
    print(f"Saved composition summary: {COMPOSITION_OUTPUT}")
    print(
        f"Saved cluster-by-donor table: "
        f"{COMPOSITION_BY_DONOR_OUTPUT}"
    )
    print(
        "Saved cluster-by-tissue proportions: "
        f"{COMPOSITION_BY_TISSUE_PROP_OUTPUT}"
    )


if __name__ == "__main__":
    main()
