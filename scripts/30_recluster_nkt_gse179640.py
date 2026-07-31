#!/usr/bin/env python3

from pathlib import Path

import harmonypy as hm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


PROJECT = Path(__file__).resolve().parents[1]

FULL_COUNTS_INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_doublet_scores.h5ad"
)

ANNOTATED_INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_broad_annotated.h5ad"
)

OUTPUT = (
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

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

SUBSET_SUMMARY_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_subset_summary.csv"
)

CLUSTER_COUNTS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_counts.csv"
)

CLUSTER_BY_TISSUE_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_by_tissue.csv"
)

CLUSTER_BY_SAMPLE_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_by_sample.csv"
)

SOURCE_CLUSTERS = {"4", "5", "7"}

N_HVG = 2500
N_PCS = 40
N_NEIGHBORS = 15
LEIDEN_RESOLUTION = 0.6
RANDOM_STATE = 42


def predicted_doublet_to_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)

    if pd.api.types.is_numeric_dtype(series):
        return series.fillna(0).astype(float).ne(0)

    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin({"true", "1", "yes", "doublet"})
    )


def save_umap(
    adata,
    color,
    filename,
    legend_loc="right margin",
    size=5,
) -> None:
    sc.pl.umap(
        adata,
        color=color,
        frameon=False,
        size=size,
        legend_loc=legend_loc,
        show=False,
    )

    output = RESULTS_DIR / filename

    plt.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close("all")

    print(f"Saved: {output}")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    print("Loading full QC-filtered count matrix ...", flush=True)
    counts = sc.read_h5ad(FULL_COUNTS_INPUT)

    print(
        f"Full count object: "
        f"{counts.n_obs:,} cells x {counts.n_vars:,} genes"
    )

    print("Loading broad annotated object ...", flush=True)
    annotated = sc.read_h5ad(ANNOTATED_INPUT)

    print(
        f"Annotated object: "
        f"{annotated.n_obs:,} cells x "
        f"{annotated.n_vars:,} HVGs"
    )

    if not counts.obs_names.is_unique:
        raise ValueError(
            "Cell identifiers are not unique in count object."
        )

    if not annotated.obs_names.is_unique:
        raise ValueError(
            "Cell identifiers are not unique in annotated object."
        )

    common_cells = counts.obs_names.intersection(
        annotated.obs_names
    )

    if len(common_cells) != counts.n_obs:
        raise ValueError(
            "Cell identifiers do not match between objects. "
            f"Count cells: {counts.n_obs:,}; "
            f"common cells: {len(common_cells):,}"
        )

    annotation_columns = [
        "leiden",
        "broad_lineage",
        "cell_type_broad",
        "annotation_confidence",
    ]

    for column in annotation_columns:
        if column not in annotated.obs.columns:
            raise KeyError(
                f"Missing annotation column: {column}"
            )

        counts.obs[column] = (
            annotated.obs[column]
            .reindex(counts.obs_names)
            .astype(str)
            .values
        )

    if "predicted_doublet" not in counts.obs.columns:
        raise KeyError(
            "predicted_doublet is missing from the count object."
        )

    counts.obs["predicted_doublet_bool"] = (
        predicted_doublet_to_bool(
            counts.obs["predicted_doublet"]
        )
    )

    source_cluster_mask = (
        counts.obs["leiden"]
        .astype(str)
        .isin(SOURCE_CLUSTERS)
    )

    n_before_doublet_filter = int(
        source_cluster_mask.sum()
    )

    n_doublets_in_subset = int(
        (
            source_cluster_mask
            & counts.obs["predicted_doublet_bool"]
        ).sum()
    )

    singlet_mask = (
        source_cluster_mask
        & ~counts.obs["predicted_doublet_bool"]
    )

    n_after_doublet_filter = int(
        singlet_mask.sum()
    )

    print("\nNK/T subset construction")
    print(
        "Source Leiden clusters:",
        ", ".join(sorted(SOURCE_CLUSTERS)),
    )
    print(
        f"Cells before doublet removal: "
        f"{n_before_doublet_filter:,}"
    )
    print(
        f"Predicted doublets removed: "
        f"{n_doublets_in_subset:,}"
    )
    print(
        f"Cells retained: "
        f"{n_after_doublet_filter:,}"
    )

    if n_after_doublet_filter < 1000:
        raise RuntimeError(
            "Unexpectedly few cells remained in the NK/T subset."
        )

    adata = counts[singlet_mask].copy()

    sc.pp.filter_genes(
        adata,
        min_cells=3,
    )

    print(
        f"Subset after gene filtering: "
        f"{adata.n_obs:,} cells x "
        f"{adata.n_vars:,} genes"
    )

    subset_summary = pd.DataFrame(
        {
            "metric": [
                "source_clusters",
                "cells_before_doublet_removal",
                "predicted_doublets_removed",
                "cells_after_doublet_removal",
                "genes_after_subset_filtering",
            ],
            "value": [
                ",".join(sorted(SOURCE_CLUSTERS)),
                n_before_doublet_filter,
                n_doublets_in_subset,
                adata.n_obs,
                adata.n_vars,
            ],
        }
    )

    subset_summary.to_csv(
        SUBSET_SUMMARY_OUTPUT,
        index=False,
    )

    adata.layers["counts"] = adata.X.copy()

    print("Normalising NK/T subset ...")
    sc.pp.normalize_total(
        adata,
        target_sum=1e4,
    )

    sc.pp.log1p(adata)

    adata.raw = adata

    print("Selecting NK/T-specific highly variable genes ...")
    try:
        sc.pp.highly_variable_genes(
            adata,
            flavor="seurat_v3",
            n_top_genes=N_HVG,
            layer="counts",
        )
    except ValueError as error:
        print(
            "Seurat v3 HVG selection failed; "
            "falling back to cell_ranger."
        )
        print(f"Original error: {error}")

        sc.pp.highly_variable_genes(
            adata,
            flavor="cell_ranger",
            n_top_genes=N_HVG,
        )

    n_hvg_detected = int(
        adata.var["highly_variable"].sum()
    )

    print(f"Selected HVGs: {n_hvg_detected:,}")

    if n_hvg_detected == 0:
        raise RuntimeError(
            "No highly variable genes were selected."
        )

    adata = adata[
        :,
        adata.var["highly_variable"],
    ].copy()

    print("Scaling HVGs ...")
    sc.pp.scale(
        adata,
        max_value=10,
    )

    n_pcs = min(
        N_PCS,
        adata.n_vars - 1,
        adata.n_obs - 1,
    )

    print(f"Running PCA with {n_pcs} components ...")
    sc.tl.pca(
        adata,
        n_comps=n_pcs,
        svd_solver="arpack",
        random_state=RANDOM_STATE,
    )

    print("Running Harmony by sample_id ...")

    harmony = hm.run_harmony(
        adata.obsm["X_pca"],
        adata.obs,
        vars_use=["sample_id"],
        random_state=RANDOM_STATE,
    )

    harmony_embedding = np.asarray(
        harmony.Z_corr
    )

    expected_shape = adata.obsm["X_pca"].shape

    if harmony_embedding.shape == expected_shape:
        adata.obsm["X_pca_harmony"] = (
            harmony_embedding
        )
    elif harmony_embedding.T.shape == expected_shape:
        adata.obsm["X_pca_harmony"] = (
            harmony_embedding.T
        )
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

    print("Computing neighbourhood graph ...")
    sc.pp.neighbors(
        adata,
        n_neighbors=N_NEIGHBORS,
        use_rep="X_pca_harmony",
        random_state=RANDOM_STATE,
    )

    print("Running UMAP ...")
    sc.tl.umap(
        adata,
        random_state=RANDOM_STATE,
    )

    print("Running Leiden clustering ...")
    sc.tl.leiden(
        adata,
        resolution=LEIDEN_RESOLUTION,
        key_added="leiden_nkt",
        random_state=RANDOM_STATE,
    )

    cluster_counts = (
        adata.obs["leiden_nkt"]
        .value_counts()
        .rename_axis("leiden_nkt")
        .reset_index(name="n_cells")
    )

    cluster_counts["cell_percent"] = (
        100
        * cluster_counts["n_cells"]
        / adata.n_obs
    )

    cluster_counts["cluster_numeric"] = pd.to_numeric(
        cluster_counts["leiden_nkt"],
        errors="coerce",
    )

    cluster_counts = (
        cluster_counts
        .sort_values("cluster_numeric")
        .drop(columns="cluster_numeric")
    )

    cluster_counts.to_csv(
        CLUSTER_COUNTS_OUTPUT,
        index=False,
    )

    pd.crosstab(
        adata.obs["leiden_nkt"],
        adata.obs["tissue_code"],
    ).to_csv(
        CLUSTER_BY_TISSUE_OUTPUT
    )

    pd.crosstab(
        adata.obs["leiden_nkt"],
        adata.obs["sample_id"],
    ).to_csv(
        CLUSTER_BY_SAMPLE_OUTPUT
    )

    save_umap(
        adata,
        color="leiden_nkt",
        filename="gse179640_nkt_umap_leiden.png",
        legend_loc="on data",
    )

    save_umap(
        adata,
        color="leiden",
        filename="gse179640_nkt_umap_source_cluster.png",
    )

    save_umap(
        adata,
        color="tissue_code",
        filename="gse179640_nkt_umap_tissue_code.png",
    )

    save_umap(
        adata,
        color="sample_id",
        filename="gse179640_nkt_umap_sample_id.png",
    )

    save_umap(
        adata,
        color="donor_id",
        filename="gse179640_nkt_umap_donor_id.png",
    )

    marker_panel = {
        "T_cell": [
            "CD3D",
            "CD3E",
            "TRAC",
            "CD4",
            "IL7R",
            "CCR7",
            "LTB",
        ],
        "Cytotoxic_T": [
            "CD8A",
            "CD8B",
            "CCL5",
            "GZMK",
            "CTSW",
        ],
        "NK": [
            "NKG7",
            "KLRD1",
            "FCGR3A",
            "GNLY",
            "PRF1",
            "GZMB",
            "XCL1",
            "XCL2",
        ],
        "Gamma_delta_T": [
            "TRDC",
            "TRGC1",
            "TRGC2",
        ],
        "Innate_like": [
            "KLRB1",
            "TYROBP",
            "FCER1G",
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
        groupby="leiden_nkt",
        use_raw=True,
        standard_scale="var",
        dendrogram=False,
        show=False,
    )

    dotplot_output = (
        RESULTS_DIR
        / "gse179640_nkt_canonical_marker_dotplot.png"
    )

    plt.savefig(
        dotplot_output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close("all")

    print(f"Saved: {dotplot_output}")

    marker_umap_genes = [
        "CD3D",
        "IL7R",
        "CD8A",
        "CCL5",
        "NKG7",
        "KLRD1",
        "FCGR3A",
        "GNLY",
        "PRF1",
        "GZMB",
        "XCL1",
        "TRDC",
    ]

    marker_umap_genes = [
        gene
        for gene in marker_umap_genes
        if gene in adata.raw.var_names
    ]

    sc.pl.umap(
        adata,
        color=marker_umap_genes,
        use_raw=True,
        frameon=False,
        size=4,
        ncols=4,
        show=False,
    )

    marker_umap_output = (
        RESULTS_DIR
        / "gse179640_nkt_canonical_marker_umaps.png"
    )

    plt.savefig(
        marker_umap_output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close("all")

    print(f"Saved: {marker_umap_output}")

    adata.uns["nkt_reclustering"] = {
        "source_leiden_clusters": sorted(
            SOURCE_CLUSTERS
        ),
        "predicted_doublets_removed": True,
        "n_hvg": N_HVG,
        "n_pcs": n_pcs,
        "n_neighbors": N_NEIGHBORS,
        "harmony_batch_key": "sample_id",
        "leiden_resolution": LEIDEN_RESOLUTION,
    }

    print("\nNK/T cluster sizes")
    print(
        cluster_counts.to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    print(f"\nSaving NK/T object: {OUTPUT}")

    adata.write_h5ad(
        OUTPUT,
        compression="gzip",
    )

    print("\nCompleted successfully.")
    print(f"Saved NK/T AnnData: {OUTPUT}")
    print(f"Saved subset summary: {SUBSET_SUMMARY_OUTPUT}")
    print(f"Saved cluster counts: {CLUSTER_COUNTS_OUTPUT}")
    print(
        f"Saved cluster-by-tissue table: "
        f"{CLUSTER_BY_TISSUE_OUTPUT}"
    )
    print(
        f"Saved cluster-by-sample table: "
        f"{CLUSTER_BY_SAMPLE_OUTPUT}"
    )
    print(f"Saved figures under: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
