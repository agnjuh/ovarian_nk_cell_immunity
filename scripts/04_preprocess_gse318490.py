from pathlib import Path

import numpy as np
import scanpy as sc


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_qc.h5ad"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_preprocessed.h5ad"
)


def main():
    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    print(
        f"Input dimensions: "
        f"{adata.n_obs:,} cells × {adata.n_vars:,} genes"
    )

    # Preserve raw UMI counts.
    adata.layers["counts"] = adata.X.copy()

    print("Selecting highly variable genes from raw counts.")

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=3000,
        batch_key="sample_id",
        flavor="seurat_v3",
        layer="counts",
    )

    n_hvg = int(adata.var["highly_variable"].sum())
    print(f"Selected {n_hvg:,} highly variable genes.")

    print("Normalising the complete gene-expression matrix.")

    sc.pp.normalize_total(
        adata,
        target_sum=1e4,
    )

    sc.pp.log1p(adata)

    # Build a temporary HVG-only object for scaling and PCA.
    # The complete AnnData object retains every gene.
    adata_hvg = adata[:, adata.var["highly_variable"]].copy()

    print("Scaling the HVG matrix.")

    sc.pp.scale(
        adata_hvg,
        max_value=10,
    )

    print("Calculating PCA from HVGs.")

    sc.tl.pca(
        adata_hvg,
        n_comps=50,
        svd_solver="arpack",
        random_state=0,
    )

    adata.obsm["X_pca"] = np.asarray(
        adata_hvg.obsm["X_pca"],
        dtype=np.float32,
    )

    adata.uns["pca"] = adata_hvg.uns["pca"]

    print(
        f"PCA dimensions: "
        f"{adata.obsm['X_pca'].shape}"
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
