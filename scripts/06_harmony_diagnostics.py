from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_harmony.h5ad"
)

FIGURES_DIR = PROJECT_DIR / "figures" / "harmony_diagnostics"
RESULTS_DIR = PROJECT_DIR / "results" / "harmony_diagnostics"


def save_umap(adata, color, filename, title):
    sc.pl.embedding(
        adata,
        basis="umap_harmony",
        color=color,
        title=title,
        frameon=False,
        legend_loc="right margin",
        show=False,
    )

    figure = plt.gcf()
    figure.savefig(
        FIGURES_DIR / f"{filename}.png",
        dpi=300,
        bbox_inches="tight",
    )
    figure.savefig(
        FIGURES_DIR / f"{filename}.pdf",
        bbox_inches="tight",
    )
    plt.close(figure)


def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    required_obs = {
        "sample_id",
        "leiden_harmony_0_8",
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
    }

    missing_obs = required_obs.difference(adata.obs.columns)

    if missing_obs:
        raise KeyError(
            f"Missing required adata.obs columns: {sorted(missing_obs)}"
        )

    if "X_umap_harmony" not in adata.obsm:
        raise KeyError(
            "Harmony UMAP embedding 'X_umap_harmony' is missing."
        )

    print("Saving Harmony UMAP coloured by sample.")

    save_umap(
        adata,
        color="sample_id",
        filename="umap_harmony_by_sample",
        title="Harmony UMAP by sample",
    )

    print("Saving Harmony UMAP coloured by Leiden cluster.")

    save_umap(
        adata,
        color="leiden_harmony_0_8",
        filename="umap_harmony_by_cluster",
        title="Harmony UMAP by Leiden cluster",
    )

    print("Saving QC metric UMAPs.")

    for metric in [
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
    ]:
        save_umap(
            adata,
            color=metric,
            filename=f"umap_harmony_{metric}",
            title=f"Harmony UMAP: {metric}",
        )

    print("Creating sample summary.")

    sample_summary = (
        adata.obs
        .groupby("sample_id", observed=True)
        .agg(
            n_cells=("sample_id", "size"),
            median_genes=("n_genes_by_counts", "median"),
            median_counts=("total_counts", "median"),
            median_mito_percent=("pct_counts_mt", "median"),
        )
        .reset_index()
        .sort_values("sample_id")
    )

    sample_summary.to_csv(
        RESULTS_DIR / "sample_qc_summary.csv",
        index=False,
    )

    print("Creating cluster summary.")

    cluster_summary = (
        adata.obs
        .groupby("leiden_harmony_0_8", observed=True)
        .agg(
            n_cells=("leiden_harmony_0_8", "size"),
            median_genes=("n_genes_by_counts", "median"),
            median_counts=("total_counts", "median"),
            median_mito_percent=("pct_counts_mt", "median"),
        )
        .reset_index()
        .sort_values(
            "leiden_harmony_0_8",
            key=lambda series: series.astype(int),
        )
    )

    cluster_summary.to_csv(
        RESULTS_DIR / "cluster_qc_summary.csv",
        index=False,
    )

    print("Creating sample-by-cluster cell-count matrix.")

    sample_cluster_counts = pd.crosstab(
        adata.obs["sample_id"],
        adata.obs["leiden_harmony_0_8"],
    )

    sample_cluster_counts.to_csv(
        RESULTS_DIR / "sample_cluster_counts.csv"
    )

    sample_cluster_proportions = sample_cluster_counts.div(
        sample_cluster_counts.sum(axis=1),
        axis=0,
    )

    sample_cluster_proportions.to_csv(
        RESULTS_DIR / "sample_cluster_proportions.csv"
    )

    print()
    print(sample_summary)
    print()
    print(f"Figures saved to: {FIGURES_DIR}")
    print(f"Tables saved to: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
