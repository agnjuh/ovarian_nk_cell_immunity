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
    / "gse179640_preprocessed.h5ad"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "clustering"
    / "GSE179640"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

MARKER_DIR = (
    PROJECT
    / "results"
    / "markers"
    / "GSE179640"
)

CLUSTER_COUNTS = (
    METADATA_DIR
    / "gse179640_leiden_cluster_counts.csv"
)

CLUSTER_BY_TISSUE = (
    METADATA_DIR
    / "gse179640_cluster_by_tissue_counts.csv"
)

CLUSTER_BY_SAMPLE = (
    METADATA_DIR
    / "gse179640_cluster_by_sample_counts.csv"
)

CLUSTER_BY_DONOR = (
    METADATA_DIR
    / "gse179640_cluster_by_donor_counts.csv"
)

MARKERS_OUTPUT = (
    MARKER_DIR
    / "gse179640_leiden_markers_wilcoxon.csv"
)

TOP_MARKERS_OUTPUT = (
    MARKER_DIR
    / "gse179640_leiden_top20_markers.csv"
)

RANDOM_STATE = 42


def save_umap(
    adata,
    color,
    filename,
    legend_loc="right margin",
    size=None,
    palette=None,
):
    sc.pl.umap(
        adata,
        color=color,
        legend_loc=legend_loc,
        size=size,
        palette=palette,
        frameon=False,
        show=False,
    )

    output = RESULTS_DIR / filename

    plt.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close()

    print(f"Saved: {output}")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    MARKER_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading preprocessed dataset ...", flush=True)

    adata = sc.read_h5ad(INPUT)

    print(
        f"Input object: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} HVGs"
    )

    required_obs = [
        "leiden",
        "sample_id",
        "donor_id",
        "tissue_code",
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt",
        "doublet_score",
        "predicted_doublet",
    ]

    missing = [
        column
        for column in required_obs
        if column not in adata.obs.columns
    ]

    if missing:
        raise KeyError(
            f"Missing required obs columns: {missing}"
        )

    if adata.raw is None:
        raise RuntimeError(
            "adata.raw is missing. Full-gene normalised expression "
            "is required for marker analysis."
        )

    print(
        f"Raw expression matrix: "
        f"{adata.raw.n_obs:,} cells x "
        f"{adata.raw.n_vars:,} genes"
    )


    # Cluster summaries

    cluster_counts = (
        adata.obs["leiden"]
        .value_counts()
        .rename_axis("leiden")
        .reset_index(name="n_cells")
    )

    cluster_counts["cell_percent"] = (
        100
        * cluster_counts["n_cells"]
        / adata.n_obs
    )

    cluster_counts["leiden_numeric"] = pd.to_numeric(
        cluster_counts["leiden"],
        errors="coerce",
    )

    cluster_counts = (
        cluster_counts
        .sort_values("leiden_numeric")
        .drop(columns="leiden_numeric")
    )

    cluster_counts.to_csv(
        CLUSTER_COUNTS,
        index=False,
    )

    cluster_by_tissue = pd.crosstab(
        adata.obs["leiden"],
        adata.obs["tissue_code"],
    )

    cluster_by_tissue.to_csv(CLUSTER_BY_TISSUE)

    cluster_by_sample = pd.crosstab(
        adata.obs["leiden"],
        adata.obs["sample_id"],
    )

    cluster_by_sample.to_csv(CLUSTER_BY_SAMPLE)

    cluster_by_donor = pd.crosstab(
        adata.obs["leiden"],
        adata.obs["donor_id"],
    )

    cluster_by_donor.to_csv(CLUSTER_BY_DONOR)

    print("\nCluster sizes")
    print(
        cluster_counts.to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )


    # UMAP diagnostics

    save_umap(
        adata,
        color="leiden",
        filename="gse179640_umap_leiden.png",
        legend_loc="on data",
        size=2,
    )

    save_umap(
        adata,
        color="tissue_code",
        filename="gse179640_umap_tissue_code.png",
        size=2,
    )

    save_umap(
        adata,
        color="sample_id",
        filename="gse179640_umap_sample_id.png",
        size=2,
    )

    save_umap(
        adata,
        color="donor_id",
        filename="gse179640_umap_donor_id.png",
        size=2,
    )

    save_umap(
        adata,
        color="predicted_doublet",
        filename="gse179640_umap_predicted_doublet.png",
        size=2,
    )

    save_umap(
        adata,
        color="doublet_score",
        filename="gse179640_umap_doublet_score.png",
        size=2,
    )

    save_umap(
        adata,
        color="n_genes_by_counts",
        filename="gse179640_umap_n_genes.png",
        size=2,
    )

    save_umap(
        adata,
        color="total_counts",
        filename="gse179640_umap_total_counts.png",
        size=2,
    )

    save_umap(
        adata,
        color="pct_counts_mt",
        filename="gse179640_umap_pct_counts_mt.png",
        size=2,
    )


    # Marker analysis

    print("\nRanking cluster markers with Wilcoxon test ...")

    sc.tl.rank_genes_groups(
        adata,
        groupby="leiden",
        method="wilcoxon",
        use_raw=True,
        pts=True,
        key_added="rank_genes_leiden",
    )

    markers = sc.get.rank_genes_groups_df(
        adata,
        group=None,
        key="rank_genes_leiden",
    )

    markers.to_csv(
        MARKERS_OUTPUT,
        index=False,
    )

    top_markers = (
        markers
        .sort_values(
            ["group", "scores"],
            ascending=[True, False],
        )
        .groupby(
            "group",
            observed=True,
            sort=False,
        )
        .head(20)
        .reset_index(drop=True)
    )

    top_markers.to_csv(
        TOP_MARKERS_OUTPUT,
        index=False,
    )

    print("\nTop five markers per cluster")

    display_columns = [
        "group",
        "names",
        "scores",
        "logfoldchanges",
        "pvals_adj",
    ]

    print(
        markers[
            display_columns
        ]
        .sort_values(
            ["group", "scores"],
            ascending=[True, False],
        )
        .groupby(
            "group",
            observed=True,
            sort=False,
        )
        .head(5)
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.3g}",
        )
    )

    # Standard marker overview.
    marker_panel = {
        "Epithelial": [
            "EPCAM",
            "KRT8",
            "KRT18",
            "KRT19",
            "MUC1",
        ],
        "Stromal": [
            "COL1A1",
            "COL1A2",
            "DCN",
            "COL3A1",
            "VIM",
        ],
        "Endothelial": [
            "PECAM1",
            "VWF",
            "KDR",
            "EMCN",
            "CLDN5",
        ],
        "Smooth_muscle_pericyte": [
            "ACTA2",
            "TAGLN",
            "RGS5",
            "MCAM",
            "CSPG4",
        ],
        "T_cell": [
            "CD3D",
            "CD3E",
            "TRAC",
            "IL7R",
            "CD8A",
        ],
        "NK_cell": [
            "NKG7",
            "GNLY",
            "KLRD1",
            "PRF1",
            "GZMB",
        ],
        "B_cell": [
            "MS4A1",
            "CD79A",
            "CD37",
            "CD74",
            "HLA-DRA",
        ],
        "Myeloid": [
            "LYZ",
            "TYROBP",
            "FCER1G",
            "CTSS",
            "LST1",
        ],
        "Mast_cell": [
            "TPSAB1",
            "TPSB2",
            "KIT",
            "CPA3",
            "MS4A2",
        ],
    }

    available_marker_panel = {
        group: [
            gene
            for gene in genes
            if gene in adata.raw.var_names
        ]
        for group, genes in marker_panel.items()
    }

    available_marker_panel = {
        group: genes
        for group, genes in available_marker_panel.items()
        if genes
    }

    sc.pl.dotplot(
        adata,
        var_names=available_marker_panel,
        groupby="leiden",
        use_raw=True,
        standard_scale="var",
        dendrogram=False,
        show=False,
    )

    marker_plot = (
        RESULTS_DIR
        / "gse179640_leiden_canonical_marker_dotplot.png"
    )

    plt.savefig(
        marker_plot,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close()

    print(f"Saved: {marker_plot}")

    print("\nCompleted successfully.")
    print(f"Saved cluster counts: {CLUSTER_COUNTS}")
    print(f"Saved cluster-by-tissue table: {CLUSTER_BY_TISSUE}")
    print(f"Saved cluster-by-sample table: {CLUSTER_BY_SAMPLE}")
    print(f"Saved cluster-by-donor table: {CLUSTER_BY_DONOR}")
    print(f"Saved complete marker table: {MARKERS_OUTPUT}")
    print(f"Saved top-20 marker table: {TOP_MARKERS_OUTPUT}")
    print(f"Saved diagnostic plots under: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
