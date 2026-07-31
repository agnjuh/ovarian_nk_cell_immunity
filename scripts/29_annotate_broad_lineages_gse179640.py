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
    / "gse179640_preprocessed.h5ad"
)

OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_broad_annotated.h5ad"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "annotation"
    / "GSE179640"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

ANNOTATION_TABLE = (
    METADATA_DIR
    / "gse179640_broad_cluster_annotations.csv"
)

CLUSTER_QC_TABLE = (
    METADATA_DIR
    / "gse179640_cluster_qc_summary.csv"
)

LINEAGE_COUNTS = (
    METADATA_DIR
    / "gse179640_broad_lineage_counts.csv"
)

LINEAGE_BY_TISSUE = (
    METADATA_DIR
    / "gse179640_broad_lineage_by_tissue.csv"
)


# Conservative broad annotations based on canonical markers and
# cluster-specific differential expression.
CLUSTER_ANNOTATIONS = {
    "0": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Fibroblast",
        "annotation_confidence": "high",
        "marker_basis": "DCN; CALD1; C1S; VIM",
    },
    "1": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Epithelial",
        "annotation_confidence": "high",
        "marker_basis": "EPCAM; CLDN3; WFDC2; KRT18",
    },
    "2": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Collagen-rich fibroblast",
        "annotation_confidence": "high",
        "marker_basis": "COL3A1; COL1A1; PCOLCE",
    },
    "3": {
        "broad_lineage": "Endothelial",
        "cell_type_broad": "Blood endothelial",
        "annotation_confidence": "high",
        "marker_basis": "VWF; EMCN; ADGRL4; SPARCL1",
    },
    "4": {
        "broad_lineage": "Immune",
        "cell_type_broad": "NK cell",
        "annotation_confidence": "high",
        "marker_basis": "NKG7; KLRD1; CTSW; PRF1",
    },
    "5": {
        "broad_lineage": "Immune",
        "cell_type_broad": "IL7R-positive T cell",
        "annotation_confidence": "high",
        "marker_basis": "IL7R; TRAC; CD3D; LTB",
    },
    "6": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Smooth muscle or pericyte",
        "annotation_confidence": "high",
        "marker_basis": "ACTA2; TAGLN; MYL9; CALD1",
    },
    "7": {
        "broad_lineage": "Immune",
        "cell_type_broad": "Cytotoxic T cell",
        "annotation_confidence": "high",
        "marker_basis": "CCL5; CD3D; CD3G; IL32",
    },
    "8": {
        "broad_lineage": "Immune",
        "cell_type_broad": "Macrophage",
        "annotation_confidence": "high",
        "marker_basis": "CD68; CTSB; CD14; PSAP",
    },
    "9": {
        "broad_lineage": "Immune",
        "cell_type_broad": "FCN1-positive monocyte",
        "annotation_confidence": "high",
        "marker_basis": "S100A9; FCN1; LYZ; MNDA",
    },
    "10": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Secretory epithelial",
        "annotation_confidence": "moderate",
        "marker_basis": "FDCSP; CSN3; PAEP",
    },
    "11": {
        "broad_lineage": "Cycling",
        "cell_type_broad": "Cycling cell",
        "annotation_confidence": "high",
        "marker_basis": "TOP2A; PCLAF; STMN1; TUBA1B",
    },
    "12": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Hormone-responsive epithelial",
        "annotation_confidence": "moderate",
        "marker_basis": "SCGB2A1; KIAA1324; MSX1; DLX5",
    },
    "13": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Fibroblast",
        "annotation_confidence": "high",
        "marker_basis": "MMP2; LUM; RBP1; PLAT",
    },
    "14": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Ciliated epithelial",
        "annotation_confidence": "high",
        "marker_basis": "CAPS; RSPH1; FAM183A; PIFO",
    },
    "15": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Secretory epithelial",
        "annotation_confidence": "high",
        "marker_basis": "SCGB1D2; SLPI; KRT19; MUC1",
    },
    "16": {
        "broad_lineage": "Immune",
        "cell_type_broad": "Antigen-presenting cell",
        "annotation_confidence": "moderate",
        "marker_basis": "HLA-DPA1; HLA-DPB1; HLA-DRA; CD74",
    },
    "17": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Mucinous secretory epithelial",
        "annotation_confidence": "high",
        "marker_basis": "MUC5B; PIGR; SLPI; WFDC2",
    },
    "18": {
        "broad_lineage": "Immune",
        "cell_type_broad": "B cell",
        "annotation_confidence": "high",
        "marker_basis": "MS4A1; CD79A; CD37; BANK1",
    },
    "19": {
        "broad_lineage": "Mesothelial",
        "cell_type_broad": "Mesothelial",
        "annotation_confidence": "high",
        "marker_basis": "CALB2; UPK3B; C3; CLDN15",
    },
    "20": {
        "broad_lineage": "Endothelial",
        "cell_type_broad": "Blood endothelial",
        "annotation_confidence": "high",
        "marker_basis": "CLDN5; CLEC14A; CAV1; RAMP2",
    },
    "21": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Interferon-responsive stromal",
        "annotation_confidence": "moderate",
        "marker_basis": "IFI6; BST2; IFITM3; TCEAL4",
    },
    "22": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "WNT5A-positive stromal",
        "annotation_confidence": "moderate",
        "marker_basis": "WNT5A; LOXL2; SLC5A3",
    },
    "23": {
        "broad_lineage": "Immune",
        "cell_type_broad": "Plasma cell",
        "annotation_confidence": "high",
        "marker_basis": "MZB1; JCHAIN; DERL3; IGKC",
    },
    "24": {
        "broad_lineage": "Unresolved",
        "cell_type_broad": "Unresolved",
        "annotation_confidence": "low",
        "marker_basis": "PRKAR2B; GATM; WIPF3; MIR202HG",
    },
    "25": {
        "broad_lineage": "Immune",
        "cell_type_broad": "Mast cell",
        "annotation_confidence": "high",
        "marker_basis": "MS4A2; CPA3; TPSB2; TPSAB1",
    },
    "26": {
        "broad_lineage": "Endothelial",
        "cell_type_broad": "Lymphatic endothelial",
        "annotation_confidence": "high",
        "marker_basis": "CCL21; MMRN1; CLDN5; TFPI",
    },
    "27": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Collagen-rich fibroblast",
        "annotation_confidence": "high",
        "marker_basis": "COL1A1; COL1A2; COL3A1; LUM",
    },
    "28": {
        "broad_lineage": "Cycling",
        "cell_type_broad": "Cycling cell",
        "annotation_confidence": "high",
        "marker_basis": "MKI67; CENPF; TUBA1B; H2AFZ",
    },
    "29": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "HAND2-positive stromal",
        "annotation_confidence": "high",
        "marker_basis": "HAND2; LUM; CRISPLD2; TGM2",
    },
    "30": {
        "broad_lineage": "Unresolved",
        "cell_type_broad": "Stress-response cell",
        "annotation_confidence": "low",
        "marker_basis": "TIMP1; MT2A; IGFBP6; LGALS1",
    },
    "31": {
        "broad_lineage": "Immune",
        "cell_type_broad": "Myeloid cell",
        "annotation_confidence": "high",
        "marker_basis": "LYZ; CTSS; AIF1; CYBB",
    },
    "32": {
        "broad_lineage": "Stromal",
        "cell_type_broad": "Fibroblast",
        "annotation_confidence": "high",
        "marker_basis": "DCN; OGN; TCF21; AEBP1",
    },
    "33": {
        "broad_lineage": "Epithelial",
        "cell_type_broad": "Rare epithelial",
        "annotation_confidence": "low",
        "marker_basis": "FOLR1; WFDC2; CILP",
    },
    "34": {
        "broad_lineage": "Unresolved",
        "cell_type_broad": "Rare unresolved cell",
        "annotation_confidence": "low",
        "marker_basis": "ANXA4; IRX3; PLA2G16",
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
        legend_loc=legend_loc,
        frameon=False,
        size=2,
        show=False,
    )

    output = RESULTS_DIR / filename

    plt.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close()

    print(f"Saved: {output}")


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    print("Loading preprocessed dataset ...", flush=True)

    adata = sc.read_h5ad(INPUT)

    print(
        f"Input object: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} HVGs"
    )

    clusters_present = set(
        adata.obs["leiden"].astype(str).unique()
    )

    missing_annotations = (
        clusters_present - set(CLUSTER_ANNOTATIONS)
    )

    if missing_annotations:
        raise KeyError(
            "Missing annotations for Leiden clusters: "
            f"{sorted(missing_annotations)}"
        )

    annotation_df = (
        pd.DataFrame
        .from_dict(
            CLUSTER_ANNOTATIONS,
            orient="index",
        )
        .rename_axis("leiden")
        .reset_index()
    )

    annotation_df["n_cells"] = (
        annotation_df["leiden"]
        .map(
            adata.obs["leiden"]
            .astype(str)
            .value_counts()
        )
        .fillna(0)
        .astype(int)
    )

    annotation_df["cell_percent"] = (
        100
        * annotation_df["n_cells"]
        / adata.n_obs
    )

    annotation_df["leiden_numeric"] = pd.to_numeric(
        annotation_df["leiden"]
    )

    annotation_df = (
        annotation_df
        .sort_values("leiden_numeric")
        .drop(columns="leiden_numeric")
    )

    annotation_df.to_csv(
        ANNOTATION_TABLE,
        index=False,
    )

    mapping = annotation_df.set_index("leiden")

    leiden_as_string = adata.obs["leiden"].astype(str)

    adata.obs["broad_lineage"] = (
        leiden_as_string
        .map(mapping["broad_lineage"])
        .astype("category")
    )

    adata.obs["cell_type_broad"] = (
        leiden_as_string
        .map(mapping["cell_type_broad"])
        .astype("category")
    )

    adata.obs["annotation_confidence"] = (
        leiden_as_string
        .map(mapping["annotation_confidence"])
        .astype("category")
    )


    # Cluster-level QC and doublet summary

    cluster_qc = (
        adata.obs
        .assign(
            predicted_doublet_numeric=(
                adata.obs["predicted_doublet"]
                .astype(bool)
                .astype(int)
            )
        )
        .groupby(
            "leiden",
            observed=True,
        )
        .agg(
            n_cells=("leiden", "size"),
            n_predicted_doublets=(
                "predicted_doublet_numeric",
                "sum",
            ),
            median_doublet_score=(
                "doublet_score",
                "median",
            ),
            median_n_genes=(
                "n_genes_by_counts",
                "median",
            ),
            median_total_counts=(
                "total_counts",
                "median",
            ),
            median_pct_mt=(
                "pct_counts_mt",
                "median",
            ),
        )
        .reset_index()
    )

    cluster_qc["predicted_doublet_percent"] = (
        100
        * cluster_qc["n_predicted_doublets"]
        / cluster_qc["n_cells"]
    )

    cluster_qc["leiden_numeric"] = pd.to_numeric(
        cluster_qc["leiden"].astype(str)
    )

    cluster_qc = (
        cluster_qc
        .sort_values("leiden_numeric")
        .drop(columns="leiden_numeric")
    )

    cluster_qc.to_csv(
        CLUSTER_QC_TABLE,
        index=False,
    )


    # Lineage summaries

    lineage_counts = (
        adata.obs["broad_lineage"]
        .value_counts()
        .rename_axis("broad_lineage")
        .reset_index(name="n_cells")
    )

    lineage_counts["cell_percent"] = (
        100
        * lineage_counts["n_cells"]
        / adata.n_obs
    )

    lineage_counts.to_csv(
        LINEAGE_COUNTS,
        index=False,
    )

    lineage_by_tissue = pd.crosstab(
        adata.obs["broad_lineage"],
        adata.obs["tissue_code"],
    )

    lineage_by_tissue.to_csv(
        LINEAGE_BY_TISSUE,
    )


    # Diagnostic plots

    save_umap(
        adata,
        color="broad_lineage",
        filename="gse179640_umap_broad_lineage.png",
    )

    save_umap(
        adata,
        color="cell_type_broad",
        filename="gse179640_umap_cell_type_broad.png",
    )

    save_umap(
        adata,
        color="annotation_confidence",
        filename="gse179640_umap_annotation_confidence.png",
    )

    print("\nBroad lineage counts")
    print(
        lineage_counts.to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    print("\nClusters with the highest predicted doublet rates")
    print(
        cluster_qc
        .sort_values(
            "predicted_doublet_percent",
            ascending=False,
        )
        .head(10)
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    adata.uns["broad_annotation"] = {
        "annotation_level": "conservative broad lineage",
        "annotation_source": (
            "canonical marker expression and "
            "cluster-specific Wilcoxon markers"
        ),
        "n_leiden_clusters": len(CLUSTER_ANNOTATIONS),
        "uncertain_clusters": ["24", "30", "33", "34"],
        "doublets_removed": False,
    }

    print(f"\nSaving annotated object: {OUTPUT}")

    adata.write_h5ad(
        OUTPUT,
        compression="gzip",
    )

    print("\nCompleted successfully.")
    print(f"Saved annotated AnnData: {OUTPUT}")
    print(f"Saved annotation table: {ANNOTATION_TABLE}")
    print(f"Saved cluster QC table: {CLUSTER_QC_TABLE}")
    print(f"Saved lineage counts: {LINEAGE_COUNTS}")
    print(f"Saved lineage-by-tissue table: {LINEAGE_BY_TISSUE}")
    print(f"Saved figures under: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
