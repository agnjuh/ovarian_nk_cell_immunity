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
    / "gse318490_markers.h5ad"
)

ANNOTATION_FILE = (
    PROJECT_DIR
    / "config"
    / "annotations"
    / "gse318490_manual_annotation.csv"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_annotated.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results" / "annotation"
FIGURES_DIR = PROJECT_DIR / "figures" / "annotation"

CLUSTER_KEY = "leiden_harmony_0_8"


def save_embedding(
    adata,
    color: str,
    filename: str,
    title: str,
) -> None:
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


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Reading AnnData: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    print(f"Reading annotation table: {ANNOTATION_FILE}")
    annotation = pd.read_csv(
        ANNOTATION_FILE,
        dtype={"cluster": str},
    )

    if CLUSTER_KEY not in adata.obs.columns:
        raise KeyError(
            f"Required cluster column '{CLUSTER_KEY}' is missing."
        )

    observed_clusters = set(
        adata.obs[CLUSTER_KEY].astype(str).unique()
    )

    annotated_clusters = set(
        annotation["cluster"].astype(str)
    )

    missing_annotations = observed_clusters - annotated_clusters
    unused_annotations = annotated_clusters - observed_clusters

    if missing_annotations:
        raise ValueError(
            "Missing annotations for clusters: "
            f"{sorted(missing_annotations, key=int)}"
        )

    if unused_annotations:
        raise ValueError(
            "Annotation table contains clusters absent from AnnData: "
            f"{sorted(unused_annotations, key=int)}"
        )

    annotation = annotation.set_index("cluster")

    for column in [
        "cell_type_broad",
        "cell_type_provisional",
        "annotation_confidence",
        "annotation_note",
    ]:
        mapping = annotation[column].to_dict()

        adata.obs[column] = (
            adata.obs[CLUSTER_KEY]
            .astype(str)
            .map(mapping)
            .astype("category")
        )

    cell_type_summary = (
        adata.obs
        .groupby(
            [
                "cell_type_broad",
                "cell_type_provisional",
                "annotation_confidence",
            ],
            observed=True,
        )
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(
            ["cell_type_broad", "n_cells"],
            ascending=[True, False],
        )
    )

    cell_type_summary["fraction_of_all_cells"] = (
        cell_type_summary["n_cells"] / adata.n_obs
    )

    cell_type_summary.to_csv(
        RESULTS_DIR / "manual_annotation_summary.csv",
        index=False,
    )

    sample_cell_type_counts = pd.crosstab(
        adata.obs["sample_id"],
        adata.obs["cell_type_provisional"],
    )

    sample_cell_type_counts.to_csv(
        RESULTS_DIR / "sample_cell_type_counts.csv"
    )

    sample_cell_type_proportions = sample_cell_type_counts.div(
        sample_cell_type_counts.sum(axis=1),
        axis=0,
    )

    sample_cell_type_proportions.to_csv(
        RESULTS_DIR / "sample_cell_type_proportions.csv"
    )

    print("Saving annotated UMAPs.")

    save_embedding(
        adata,
        color="cell_type_broad",
        filename="umap_manual_annotation_broad",
        title="Broad cell compartments",
    )

    save_embedding(
        adata,
        color="cell_type_provisional",
        filename="umap_manual_annotation_provisional",
        title="Provisional cell-type annotation",
    )

    save_embedding(
        adata,
        color="annotation_confidence",
        filename="umap_annotation_confidence",
        title="Annotation confidence",
    )

    adata.uns["manual_annotation_source"] = str(
        ANNOTATION_FILE.relative_to(PROJECT_DIR)
    )

    print(f"Writing annotated object: {OUTPUT_FILE}")

    adata.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print(cell_type_summary.to_string(index=False))
    print()
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
