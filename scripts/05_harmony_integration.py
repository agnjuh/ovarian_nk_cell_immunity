from pathlib import Path

import harmonypy as hm
import numpy as np
import scanpy as sc


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_preprocessed.h5ad"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_harmony.h5ad"
)


def main():
    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    if "sample_id" not in adata.obs.columns:
        raise KeyError("Required column 'sample_id' is missing from adata.obs.")

    if "X_pca" not in adata.obsm:
        raise KeyError("PCA embedding 'X_pca' is missing from adata.obsm.")

    # Preserve the uncorrected embedding for later comparison.
    if "X_umap" in adata.obsm:
        adata.obsm["X_umap_uncorrected"] = adata.obsm["X_umap"].copy()

    pca = np.asarray(adata.obsm["X_pca"])

    print(f"Input PCA shape: {pca.shape}")
    print("Running Harmony using sample_id as the batch variable.")

    harmony_output = hm.run_harmony(
        pca,
        adata.obs,
        vars_use=["sample_id"],
        max_iter_harmony=20,
        random_state=0,
    )

    corrected = np.asarray(harmony_output.Z_corr)

    print(f"Raw Harmony output shape: {corrected.shape}")

    n_cells = adata.n_obs
    n_pcs = pca.shape[1]

    if corrected.shape == (n_cells, n_pcs):
        harmony_pca = corrected
    elif corrected.shape == (n_pcs, n_cells):
        harmony_pca = corrected.T
    else:
        raise ValueError(
            "Unexpected Harmony output shape: "
            f"{corrected.shape}. Expected either "
            f"({n_cells}, {n_pcs}) or ({n_pcs}, {n_cells})."
        )

    adata.obsm["X_pca_harmony"] = harmony_pca.astype(
        np.float32,
        copy=False,
    )

    print(
        "Stored Harmony representation: "
        f"{adata.obsm['X_pca_harmony'].shape}"
    )

    print("Building Harmony-corrected neighbour graph.")

    sc.pp.neighbors(
        adata,
        use_rep="X_pca_harmony",
        n_neighbors=15,
        key_added="harmony",
        random_state=0,
    )

    print("Calculating Harmony-corrected UMAP.")

    sc.tl.umap(
        adata,
        neighbors_key="harmony",
        random_state=0,
    )

    adata.obsm["X_umap_harmony"] = adata.obsm["X_umap"].copy()

    print("Running Leiden clustering.")

    sc.tl.leiden(
        adata,
        resolution=0.8,
        key_added="leiden_harmony_0_8",
        neighbors_key="harmony",
        flavor="igraph",
        n_iterations=2,
        directed=False,
        random_state=0,
    )

    print(f"Writing: {OUTPUT_FILE}")
    adata.write_h5ad(OUTPUT_FILE, compression="gzip")

    print()
    print(adata)
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
