from pathlib import Path

import harmonypy as hm
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
import yaml


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_raw.h5ad"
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
    / "gse318490_lymphoid_reclustered.h5ad"
)

FIGURES_DIR = (
    PROJECT_DIR
    / "figures"
    / "lymphoid"
)

CLUSTER_KEY = "leiden_lymphoid_0_8"


def save_embedding(
    adata,
    color: str,
    filename: str,
    title: str,
) -> None:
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


def main() -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    with open(CONFIG_FILE, "r") as handle:
        config = yaml.safe_load(handle)

    preprocessing = config["preprocessing"]

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    if "counts" not in adata.layers:
        raise KeyError(
            "Raw count layer 'counts' is missing."
        )

    if "sample_id" not in adata.obs.columns:
        raise KeyError(
            "Observation column 'sample_id' is missing."
        )

    adata.X = adata.layers["counts"].copy()

    print("Filtering genes detected in fewer than 10 lymphoid cells.")

    sc.pp.filter_genes(
        adata,
        min_cells=10,
    )

    print(
        f"Retained {adata.n_vars:,} genes after expression filtering."
    )

    print("Normalising full lymphoid expression matrix.")

    sc.pp.normalize_total(
        adata,
        target_sum=1e4,
    )

    sc.pp.log1p(adata)

    print(
        "Selecting highly variable genes from log-normalised "
        "lymphoid expression."
    )

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=int(
            preprocessing["n_top_genes"]
        ),
        batch_key="sample_id",
        flavor="seurat",
    )

    print(
        f"Selected "
        f"{int(adata.var['highly_variable'].sum()):,} "
        f"highly variable genes."
    )

    adata_hvg = adata[
        :,
        adata.var["highly_variable"],
    ].copy()

    sc.pp.scale(
        adata_hvg,
        max_value=10,
    )

    n_pcs = int(preprocessing["n_pcs"])

    sc.tl.pca(
        adata_hvg,
        n_comps=n_pcs,
        svd_solver="arpack",
        random_state=0,
    )

    adata.obsm["X_pca_lymphoid"] = np.asarray(
        adata_hvg.obsm["X_pca"],
        dtype=np.float32,
    )

    print("Running Harmony on lymphoid PCA.")

    harmony_output = hm.run_harmony(
        adata.obsm["X_pca_lymphoid"],
        adata.obs,
        vars_use=["sample_id"],
        max_iter_harmony=int(
            preprocessing["harmony_iterations"]
        ),
        random_state=0,
    )

    corrected = np.asarray(
        harmony_output.Z_corr
    )

    expected_shape = (
        adata.n_obs,
        n_pcs,
    )

    if corrected.shape == expected_shape:
        harmony_pca = corrected
    elif corrected.shape == expected_shape[::-1]:
        harmony_pca = corrected.T
    else:
        raise ValueError(
            "Unexpected Harmony output shape: "
            f"{corrected.shape}"
        )

    adata.obsm["X_pca_lymphoid_harmony"] = (
        harmony_pca.astype(
            np.float32,
            copy=False,
        )
    )

    sc.pp.neighbors(
        adata,
        use_rep="X_pca_lymphoid_harmony",
        n_neighbors=int(
            preprocessing["n_neighbors"]
        ),
        key_added="lymphoid",
        random_state=0,
    )

    sc.tl.umap(
        adata,
        neighbors_key="lymphoid",
        random_state=0,
    )

    adata.obsm["X_umap_lymphoid"] = (
        adata.obsm["X_umap"].copy()
    )

    sc.tl.leiden(
        adata,
        resolution=float(
            preprocessing["leiden_resolution"]
        ),
        key_added=CLUSTER_KEY,
        neighbors_key="lymphoid",
        flavor="igraph",
        n_iterations=2,
        directed=False,
        random_state=0,
    )

    print(
        adata.obs[CLUSTER_KEY]
        .value_counts()
        .sort_index()
    )

    save_embedding(
        adata,
        color=CLUSTER_KEY,
        filename="umap_lymphoid_clusters",
        title="Lymphoid reclustering",
    )

    save_embedding(
        adata,
        color="sample_id",
        filename="umap_lymphoid_by_sample",
        title="Lymphoid UMAP by sample",
    )

    save_embedding(
        adata,
        color="cell_type_provisional",
        filename="umap_lymphoid_parent_annotation",
        title="Parent cell-type annotation",
    )

    adata.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print(adata)
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
