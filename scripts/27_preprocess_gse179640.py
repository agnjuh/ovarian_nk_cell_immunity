#!/usr/bin/env python3

from pathlib import Path

import harmonypy as hm
import numpy as np
import scanpy as sc


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_doublet_scores.h5ad"
)

OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_preprocessed.h5ad"
)

N_HVG = 3000
N_PCS = 50
LEIDEN_RESOLUTION = 0.8
RANDOM_STATE = 42


def main():

    print("Loading dataset...")
    adata = sc.read_h5ad(INPUT)

    print(
        f"{adata.n_obs:,} cells x {adata.n_vars:,} genes"
    )

    # keep raw counts
    adata.layers["counts"] = adata.X.copy()

    print("Normalising counts...")
    sc.pp.normalize_total(
        adata,
        target_sum=1e4,
    )

    sc.pp.log1p(adata)

    adata.raw = adata

    print("Selecting highly variable genes...")
    sc.pp.highly_variable_genes(
        adata,
        flavor="seurat_v3",
        n_top_genes=N_HVG,
        layer="counts",
    )

    print(
        f"HVGs: {int(adata.var['highly_variable'].sum())}"
    )

    adata = adata[
        :,
        adata.var["highly_variable"],
    ].copy()

    print("Scaling...")
    sc.pp.scale(
        adata,
        max_value=10,
    )

    print("Running PCA...")
    sc.tl.pca(
        adata,
        n_comps=N_PCS,
        svd_solver="arpack",
        random_state=RANDOM_STATE,
    )

    print("Running Harmony...")

    ho = hm.run_harmony(
        adata.obsm["X_pca"],
        adata.obs,
        vars_use=["sample_id"],
        random_state=RANDOM_STATE,
    )

    harmony_embedding = np.asarray(ho.Z_corr)

    expected_shape = adata.obsm["X_pca"].shape

    if harmony_embedding.shape == expected_shape:
        adata.obsm["X_pca_harmony"] = harmony_embedding
    elif harmony_embedding.T.shape == expected_shape:
        adata.obsm["X_pca_harmony"] = harmony_embedding.T
    else:
        raise ValueError(
            "Unexpected Harmony output shape: "
            f"{harmony_embedding.shape}; "
            f"expected {expected_shape} or "
            f"{expected_shape[::-1]}"
        )

    print(
        "Harmony embedding shape:",
        adata.obsm["X_pca_harmony"].shape,
    )

    print("Computing neighbours...")
    sc.pp.neighbors(
        adata,
        use_rep="X_pca_harmony",
        n_neighbors=15,
        random_state=RANDOM_STATE,
    )

    print("Running UMAP...")
    sc.tl.umap(
        adata,
        random_state=RANDOM_STATE,
    )

    print("Running Leiden...")
    sc.tl.leiden(
        adata,
        resolution=LEIDEN_RESOLUTION,
        key_added="leiden",
        random_state=RANDOM_STATE,
    )

    adata.uns["preprocessing"] = {
        "normalization": "normalize_total_1e4",
        "log1p": True,
        "n_hvg": N_HVG,
        "n_pcs": N_PCS,
        "batch_correction": "Harmony(sample_id)",
        "resolution": LEIDEN_RESOLUTION,
    }

    print("Saving...")

    adata.write_h5ad(
        OUTPUT,
        compression="gzip",
    )

    print("\nFinished.")
    print(
        f"Final object: "
        f"{adata.n_obs:,} cells x {adata.n_vars:,} HVGs"
    )

    print(
        "Leiden clusters:",
        adata.obs["leiden"].nunique(),
    )

    print(
        f"Saved: {OUTPUT}"
    )


if __name__ == "__main__":
    main()
