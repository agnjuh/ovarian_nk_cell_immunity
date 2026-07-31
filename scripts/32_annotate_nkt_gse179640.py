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
    / "gse179640_nkt_reclustered.h5ad"
)

ANNOTATED_OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_nkt_annotated.h5ad"
)

CLEAN_OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_nkt_clean.h5ad"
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

ANNOTATION_TABLE_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_cluster_annotations.csv"
)

STATE_COUNTS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_counts.csv"
)

STATE_BY_TISSUE_COUNTS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_by_tissue_counts.csv"
)

STATE_BY_TISSUE_PROPORTIONS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_by_tissue_proportions.csv"
)

STATE_BY_DONOR_COUNTS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_by_donor_counts.csv"
)

STATE_BY_DONOR_PROPORTIONS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_by_donor_proportions.csv"
)

EXCLUDED_CLUSTERS = {"14"}


ANNOTATIONS = {
    "0": {
        "nkt_lineage": "NK",
        "nkt_state": "NCAM1+ KLRC1+ NK",
        "annotation_confidence": "high",
        "marker_basis": "GNLY; NCAM1; KLRC1; IL2RB; ITGAX",
    },
    "1": {
        "nkt_lineage": "T",
        "nkt_state": "GZMK+ activated CD8 T",
        "annotation_confidence": "high",
        "marker_basis": "GZMK; CD8A; CD3D; CD27; HLA-DPB1",
    },
    "2": {
        "nkt_lineage": "T",
        "nkt_state": "IL7R+ helper-memory T",
        "annotation_confidence": "high",
        "marker_basis": "IL7R; CD40LG; S100A4; CD3D",
    },
    "3": {
        "nkt_lineage": "T",
        "nkt_state": "Ribosomal-high T",
        "annotation_confidence": "low",
        "marker_basis": "RPL32; RPL11; RPL34; RPS12",
    },
    "4": {
        "nkt_lineage": "Innate-like T",
        "nkt_state": "TRDC+ XCL1+ innate-like T",
        "annotation_confidence": "high",
        "marker_basis": "TRDC; XCL1; XCL2; KLRB1; FCER1G",
    },
    "5": {
        "nkt_lineage": "T",
        "nkt_state": "CCL5+ CD8 T",
        "annotation_confidence": "high",
        "marker_basis": "CD8A; CD8B; CD3D; CCL5",
    },
    "6": {
        "nkt_lineage": "NK",
        "nkt_state": "FCGR3A+ FGFBP2+ NK",
        "annotation_confidence": "high",
        "marker_basis": "FCGR3A; FGFBP2; KLRF1; PRF1; NKG7",
    },
    "7": {
        "nkt_lineage": "T",
        "nkt_state": "Mitochondrial-high lymphocyte",
        "annotation_confidence": "low",
        "marker_basis": "MT-ND3; MT-ND1; MT-ATP6; MT-CO3",
    },
    "8": {
        "nkt_lineage": "Unresolved lymphocyte",
        "nkt_state": "KLRG1+ FGFBP2+ cytotoxic lymphocyte",
        "annotation_confidence": "moderate",
        "marker_basis": "KLRG1; GZMH; FGFBP2; ZEB2; KLF2",
    },
    "9": {
        "nkt_lineage": "T",
        "nkt_state": "FOXP3+ regulatory T",
        "annotation_confidence": "high",
        "marker_basis": "FOXP3; CTLA4; TIGIT; TNFRSF4",
    },
    "10": {
        "nkt_lineage": "NK",
        "nkt_state": "Mitochondrial-high NK",
        "annotation_confidence": "moderate",
        "marker_basis": "KLRD1; GNLY; mitochondrial genes",
    },
    "11": {
        "nkt_lineage": "Innate-like lymphocyte",
        "nkt_state": "KIT+ IL7R+ innate-like lymphocyte",
        "annotation_confidence": "low",
        "marker_basis": "KIT; IL7R; KLRB1; IL4I1; TMIGD2",
    },
    "12": {
        "nkt_lineage": "Unresolved lymphocyte",
        "nkt_state": "Cycling lymphocyte",
        "annotation_confidence": "high",
        "marker_basis": "STMN1; TYMS; MCM5; PCNA; MCM3",
    },
    "13": {
        "nkt_lineage": "Unresolved lymphocyte",
        "nkt_state": "Interferon-responsive lymphocyte",
        "annotation_confidence": "high",
        "marker_basis": "ISG15; MX1; IFI6; OAS3; RSAD2",
    },
    "14": {
        "nkt_lineage": "Contaminant",
        "nkt_state": "Stromal contaminant",
        "annotation_confidence": "high",
        "marker_basis": "CALD1; COL6A2; DCN; IGFBP5",
    },
}


def save_umap(
    adata,
    color,
    filename,
    legend_loc="right margin",
) -> None:
    sc.pl.umap(
        adata,
        color=color,
        frameon=False,
        size=6,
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


def make_annotation_table(
    adata,
) -> pd.DataFrame:
    table = (
        pd.DataFrame
        .from_dict(
            ANNOTATIONS,
            orient="index",
        )
        .rename_axis("leiden_nkt")
        .reset_index()
    )

    counts = (
        adata.obs["leiden_nkt"]
        .astype(str)
        .value_counts()
    )

    table["n_cells"] = (
        table["leiden_nkt"]
        .map(counts)
        .fillna(0)
        .astype(int)
    )

    table["cell_percent"] = (
        100
        * table["n_cells"]
        / adata.n_obs
    )

    table["excluded_from_clean_object"] = (
        table["leiden_nkt"]
        .isin(EXCLUDED_CLUSTERS)
    )

    table["cluster_numeric"] = pd.to_numeric(
        table["leiden_nkt"],
        errors="coerce",
    )

    table = (
        table
        .sort_values("cluster_numeric")
        .drop(columns="cluster_numeric")
    )

    return table


def add_annotations(
    adata,
    table,
) -> None:
    mapping = table.set_index("leiden_nkt")

    cluster = adata.obs["leiden_nkt"].astype(str)

    for column in [
        "nkt_lineage",
        "nkt_state",
        "annotation_confidence",
    ]:
        adata.obs[column] = (
            cluster
            .map(mapping[column])
            .astype("category")
        )

    adata.obs["excluded_from_clean_object"] = (
        cluster.isin(EXCLUDED_CLUSTERS)
    )


def save_state_summaries(
    adata,
) -> None:
    state_counts = (
        adata.obs["nkt_state"]
        .value_counts()
        .rename_axis("nkt_state")
        .reset_index(name="n_cells")
    )

    state_counts["cell_percent"] = (
        100
        * state_counts["n_cells"]
        / adata.n_obs
    )

    state_counts.to_csv(
        STATE_COUNTS_OUTPUT,
        index=False,
    )

    tissue_counts = pd.crosstab(
        adata.obs["nkt_state"],
        adata.obs["tissue_code"],
    )

    tissue_counts.to_csv(
        STATE_BY_TISSUE_COUNTS_OUTPUT,
    )

    tissue_proportions = tissue_counts.div(
        tissue_counts.sum(axis=0),
        axis=1,
    )

    tissue_proportions.to_csv(
        STATE_BY_TISSUE_PROPORTIONS_OUTPUT,
    )

    donor_counts = pd.crosstab(
        adata.obs["nkt_state"],
        adata.obs["donor_id"],
    )

    donor_counts.to_csv(
        STATE_BY_DONOR_COUNTS_OUTPUT,
    )

    donor_proportions = donor_counts.div(
        donor_counts.sum(axis=0),
        axis=1,
    )

    donor_proportions.to_csv(
        STATE_BY_DONOR_PROPORTIONS_OUTPUT,
    )

    print("\nNK/T state counts")
    print(
        state_counts.to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)

    print("Loading NK/T-reclustered object ...", flush=True)

    adata = sc.read_h5ad(INPUT)

    print(
        f"Input object: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} HVGs"
    )

    if "leiden_nkt" not in adata.obs.columns:
        raise KeyError(
            "leiden_nkt is missing from adata.obs."
        )

    clusters_present = set(
        adata.obs["leiden_nkt"]
        .astype(str)
        .unique()
    )

    missing = (
        clusters_present
        - set(ANNOTATIONS)
    )

    if missing:
        raise KeyError(
            "Missing annotations for clusters: "
            f"{sorted(missing)}"
        )

    annotation_table = make_annotation_table(
        adata
    )

    annotation_table.to_csv(
        ANNOTATION_TABLE_OUTPUT,
        index=False,
    )

    add_annotations(
        adata,
        annotation_table,
    )

    save_umap(
        adata,
        color="nkt_lineage",
        filename="gse179640_nkt_umap_lineage.png",
    )

    save_umap(
        adata,
        color="nkt_state",
        filename="gse179640_nkt_umap_state.png",
    )

    save_umap(
        adata,
        color="annotation_confidence",
        filename="gse179640_nkt_umap_annotation_confidence.png",
    )

    save_state_summaries(
        adata
    )

    adata.uns["nkt_annotation"] = {
        "annotation_basis": (
            "cluster-specific Wilcoxon markers and "
            "canonical NK/T lineage markers"
        ),
        "excluded_clusters": sorted(
            EXCLUDED_CLUSTERS
        ),
        "n_clusters": len(ANNOTATIONS),
    }

    print(
        f"\nSaving complete annotated object: "
        f"{ANNOTATED_OUTPUT}"
    )

    adata.write_h5ad(
        ANNOTATED_OUTPUT,
        compression="gzip",
    )

    clean_mask = (
        ~adata.obs["leiden_nkt"]
        .astype(str)
        .isin(EXCLUDED_CLUSTERS)
    )

    clean = adata[clean_mask].copy()

    clean.uns["nkt_cleaning"] = {
        "excluded_clusters": sorted(
            EXCLUDED_CLUSTERS
        ),
        "exclusion_reason": (
            "stromal marker expression incompatible "
            "with lymphoid identity"
        ),
        "cells_before_cleaning": adata.n_obs,
        "cells_after_cleaning": clean.n_obs,
    }

    print(
        f"Cells removed as contaminants: "
        f"{adata.n_obs - clean.n_obs:,}"
    )

    print(
        f"Clean NK/T cells retained: "
        f"{clean.n_obs:,}"
    )

    print(
        f"Saving clean NK/T object: "
        f"{CLEAN_OUTPUT}"
    )

    clean.write_h5ad(
        CLEAN_OUTPUT,
        compression="gzip",
    )

    print("\nCompleted successfully.")
    print(
        f"Saved annotated object: "
        f"{ANNOTATED_OUTPUT}"
    )
    print(
        f"Saved clean object: "
        f"{CLEAN_OUTPUT}"
    )
    print(
        f"Saved annotation table: "
        f"{ANNOTATION_TABLE_OUTPUT}"
    )
    print(
        f"Saved state counts: "
        f"{STATE_COUNTS_OUTPUT}"
    )
    print(
        f"Saved tissue proportions: "
        f"{STATE_BY_TISSUE_PROPORTIONS_OUTPUT}"
    )
    print(
        f"Saved donor proportions: "
        f"{STATE_BY_DONOR_PROPORTIONS_OUTPUT}"
    )
    print(
        f"Saved figures under: "
        f"{RESULTS_DIR}"
    )


if __name__ == "__main__":
    main()
