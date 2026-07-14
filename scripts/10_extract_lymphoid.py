from pathlib import Path

import pandas as pd
import scanpy as sc
import yaml


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_annotated.h5ad"
)

CONFIG_FILE = (
    PROJECT_DIR
    / "config"
    / "lymphoid"
    / "gse318490_lymphoid_subset.yaml"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_raw.h5ad"
)

SUMMARY_FILE = (
    PROJECT_DIR
    / "results"
    / "lymphoid"
    / "lymphoid_subset_summary.csv"
)

SAMPLE_SUMMARY_FILE = (
    PROJECT_DIR
    / "results"
    / "lymphoid"
    / "lymphoid_cells_by_sample.csv"
)

CLUSTER_KEY = "leiden_harmony_0_8"
CELL_TYPE_KEY = "cell_type_provisional"


def main() -> None:
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_FILE.parent.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    with open(CONFIG_FILE, "r") as handle:
        config = yaml.safe_load(handle)

    included_cell_types = set(
        config["included_cell_types"]
    )

    included_clusters = set(
        str(cluster)
        for cluster in config["included_clusters"]
    )

    if CELL_TYPE_KEY not in adata.obs.columns:
        raise KeyError(
            f"Missing observation column: {CELL_TYPE_KEY}"
        )

    if CLUSTER_KEY not in adata.obs.columns:
        raise KeyError(
            f"Missing observation column: {CLUSTER_KEY}"
        )

    cell_type_mask = (
        adata.obs[CELL_TYPE_KEY]
        .astype(str)
        .isin(included_cell_types)
    )

    cluster_mask = (
        adata.obs[CLUSTER_KEY]
        .astype(str)
        .isin(included_clusters)
    )

    subset_mask = cell_type_mask | cluster_mask

    lymphoid = adata[subset_mask].copy()

    lymphoid.obs["lymphoid_selection_reason"] = "cell_type"

    cluster_only_mask = (
        lymphoid.obs[CLUSTER_KEY]
        .astype(str)
        .isin(included_clusters)
        & ~lymphoid.obs[CELL_TYPE_KEY]
        .astype(str)
        .isin(included_cell_types)
    )

    lymphoid.obs.loc[
        cluster_only_mask,
        "lymphoid_selection_reason",
    ] = "cycling_cluster"

    lymphoid.obs["lymphoid_selection_reason"] = (
        lymphoid.obs["lymphoid_selection_reason"]
        .astype("category")
    )

    subset_summary = (
        lymphoid.obs
        .groupby(
            [
                CELL_TYPE_KEY,
                CLUSTER_KEY,
                "lymphoid_selection_reason",
            ],
            observed=True,
        )
        .size()
        .rename("n_cells")
        .reset_index()
        .sort_values(
            "n_cells",
            ascending=False,
        )
    )

    subset_summary.to_csv(
        SUMMARY_FILE,
        index=False,
    )

    sample_summary = (
        lymphoid.obs
        .groupby("sample_id", observed=True)
        .size()
        .rename("n_lymphoid_cells")
        .reset_index()
        .sort_values("sample_id")
    )

    sample_summary.to_csv(
        SAMPLE_SUMMARY_FILE,
        index=False,
    )

    minimum_cells = int(
        config["subset"]["minimum_cells_per_sample"]
    )

    low_count_samples = sample_summary.loc[
        sample_summary["n_lymphoid_cells"] < minimum_cells,
        "sample_id",
    ].tolist()

    if low_count_samples:
        raise ValueError(
            "Samples below minimum lymphoid cell threshold: "
            f"{low_count_samples}"
        )

    print(
        f"Selected {lymphoid.n_obs:,} lymphoid cells "
        f"from {adata.n_obs:,} total cells."
    )

    print()
    print(subset_summary.to_string(index=False))
    print()
    print(sample_summary.to_string(index=False))

    lymphoid.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
