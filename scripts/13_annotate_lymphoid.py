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
    / "gse318490_lymphoid_markers.h5ad"
)

ANNOTATION_FILE = (
    PROJECT_DIR
    / "config"
    / "annotations"
    / "gse318490_lymphoid_annotation.csv"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_annotated.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results" / "lymphoid_annotation"
FIGURES_DIR = PROJECT_DIR / "figures" / "lymphoid_annotation"

CLUSTER_KEY = "leiden_lymphoid_0_8"


def save_embedding(adata, color, filename, title):
    sc.pl.embedding(
        adata,
        basis="umap_lymphoid",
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
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    annotation = pd.read_csv(
        ANNOTATION_FILE,
        dtype={"cluster": str},
    )

    observed = set(
        adata.obs[CLUSTER_KEY].astype(str).unique()
    )

    provided = set(
        annotation["cluster"].astype(str)
    )

    if observed != provided:
        raise ValueError(
            f"Cluster mismatch. Missing: {sorted(observed - provided)}; "
            f"unused: {sorted(provided - observed)}"
        )

    annotation = annotation.set_index("cluster")

    columns = [
        "lymphoid_cell_type",
        "lymphoid_compartment",
        "annotation_confidence",
        "exclude_from_downstream",
        "annotation_note",
    ]

    for column in columns:
        mapping = annotation[column].to_dict()

        adata.obs[column] = (
            adata.obs[CLUSTER_KEY]
            .astype(str)
            .map(mapping)
        )

    adata.obs["exclude_from_downstream"] = (
        adata.obs["exclude_from_downstream"]
        .astype(str)
        .str.lower()
        .map({"true": True, "false": False})
    )

    for column in [
        "lymphoid_cell_type",
        "lymphoid_compartment",
        "annotation_confidence",
        "annotation_note",
    ]:
        adata.obs[column] = adata.obs[column].astype("category")

    summary = (
        adata.obs
        .groupby(
            [
                "lymphoid_cell_type",
                "lymphoid_compartment",
                "annotation_confidence",
                "exclude_from_downstream",
            ],
            observed=True,
        )
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values("n_cells", ascending=False)
    )

    summary["fraction_of_lymphoid_subset"] = (
        summary["n_cells"] / adata.n_obs
    )

    summary.to_csv(
        RESULTS_DIR / "lymphoid_annotation_summary.csv",
        index=False,
    )

    sample_counts = pd.crosstab(
        adata.obs["sample_id"],
        adata.obs["lymphoid_cell_type"],
    )

    sample_counts.to_csv(
        RESULTS_DIR / "sample_lymphoid_cell_type_counts.csv"
    )

    sample_proportions = sample_counts.div(
        sample_counts.sum(axis=1),
        axis=0,
    )

    sample_proportions.to_csv(
        RESULTS_DIR / "sample_lymphoid_cell_type_proportions.csv"
    )

    save_embedding(
        adata,
        "lymphoid_cell_type",
        "umap_lymphoid_cell_types",
        "Lymphoid cell states",
    )

    save_embedding(
        adata,
        "lymphoid_compartment",
        "umap_lymphoid_compartments",
        "Lymphoid compartments",
    )

    save_embedding(
        adata,
        "annotation_confidence",
        "umap_lymphoid_annotation_confidence",
        "Lymphoid annotation confidence",
    )

    save_embedding(
        adata,
        "exclude_from_downstream",
        "umap_lymphoid_exclusion_status",
        "Downstream exclusion status",
    )

    adata.uns["lymphoid_annotation_source"] = str(
        ANNOTATION_FILE.relative_to(PROJECT_DIR)
    )

    adata.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print(summary.to_string(index=False))
    print()
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
