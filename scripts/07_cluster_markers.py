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
    / "gse318490_harmony.h5ad"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_markers.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results" / "cluster_markers"
FIGURES_DIR = PROJECT_DIR / "figures" / "cluster_markers"

CLUSTER_KEY = "leiden_harmony_0_8"
RANKING_KEY = "rank_genes_leiden_harmony_0_8"


BROAD_MARKER_PANEL = {
    "T cells": [
        "CD3D",
        "CD3E",
        "TRAC",
        "IL7R",
        "CD8A",
    ],
    "NK cells": [
        "NKG7",
        "GNLY",
        "KLRD1",
        "PRF1",
        "FCGR3A",
    ],
    "B cells": [
        "MS4A1",
        "CD79A",
        "CD74",
        "CD37",
        "CD22",
    ],
    "Plasma cells": [
        "MZB1",
        "JCHAIN",
        "SDC1",
        "IGHG1",
        "XBP1",
    ],
    "Myeloid cells": [
        "LYZ",
        "LST1",
        "FCER1G",
        "CTSS",
        "TYROBP",
    ],
    "Monocytes": [
        "S100A8",
        "S100A9",
        "CTSD",
        "FCN1",
        "VCAN",
    ],
    "Macrophages": [
        "C1QA",
        "C1QB",
        "C1QC",
        "APOE",
        "CD68",
    ],
    "Dendritic cells": [
        "FCER1A",
        "CD1C",
        "CLEC10A",
        "CLEC9A",
        "XCR1",
    ],
    "Mast cells": [
        "TPSAB1",
        "TPSB2",
        "KIT",
        "CPA3",
        "MS4A2",
    ],
    "Fibroblasts": [
        "COL1A1",
        "COL1A2",
        "DCN",
        "COL3A1",
        "PDGFRA",
    ],
    "Endothelial cells": [
        "PECAM1",
        "VWF",
        "EMCN",
        "KDR",
        "ENG",
    ],
    "Epithelial tumour cells": [
        "EPCAM",
        "KRT8",
        "KRT18",
        "KRT19",
        "MUC16",
    ],
    "Cycling cells": [
        "MKI67",
        "TOP2A",
        "UBE2C",
        "STMN1",
        "TUBB",
    ],
}


def save_current_figure(filename: str) -> None:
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

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    if CLUSTER_KEY not in adata.obs.columns:
        raise KeyError(
            f"Required clustering column '{CLUSTER_KEY}' is missing."
        )

    print(
        f"Running exploratory marker ranking for "
        f"{adata.obs[CLUSTER_KEY].nunique()} clusters."
    )

    sc.tl.rank_genes_groups(
        adata,
        groupby=CLUSTER_KEY,
        method="t-test_overestim_var",
        n_genes=100,
        pts=True,
        use_raw=False,
        key_added=RANKING_KEY,
    )

    cluster_order = sorted(
        adata.obs[CLUSTER_KEY].astype(str).unique(),
        key=int,
    )

    all_marker_tables = []

    for cluster in cluster_order:
        marker_table = sc.get.rank_genes_groups_df(
            adata,
            group=cluster,
            key=RANKING_KEY,
        )

        marker_table.insert(0, "cluster", cluster)

        marker_table.to_csv(
            RESULTS_DIR / f"cluster_{cluster}_top_markers.csv",
            index=False,
        )

        all_marker_tables.append(marker_table)

    combined_markers = pd.concat(
        all_marker_tables,
        ignore_index=True,
    )

    combined_markers.to_csv(
        RESULTS_DIR / "all_cluster_markers.csv",
        index=False,
    )

    top_markers = (
        combined_markers
        .sort_values(
            ["cluster", "scores"],
            ascending=[True, False],
        )
        .groupby("cluster", observed=True)
        .head(20)
    )

    top_markers.to_csv(
        RESULTS_DIR / "top20_markers_per_cluster.csv",
        index=False,
    )

    available_panel = {
        compartment: [
            gene
            for gene in genes
            if gene in adata.var_names
        ]
        for compartment, genes in BROAD_MARKER_PANEL.items()
    }

    available_panel = {
        compartment: genes
        for compartment, genes in available_panel.items()
        if genes
    }

    print("Creating broad cell-type marker dotplot.")

    sc.pl.dotplot(
        adata,
        var_names=available_panel,
        groupby=CLUSTER_KEY,
        standard_scale="var",
        dendrogram=False,
        swap_axes=True,
        show=False,
    )

    save_current_figure("broad_cell_type_marker_dotplot")

    print("Creating broad cell-type marker matrix plot.")

    sc.pl.matrixplot(
        adata,
        var_names=available_panel,
        groupby=CLUSTER_KEY,
        standard_scale="var",
        dendrogram=False,
        swap_axes=True,
        show=False,
    )

    save_current_figure("broad_cell_type_marker_matrixplot")

    print(f"Writing marker-enriched AnnData object: {OUTPUT_FILE}")

    adata.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print(f"Combined marker table: {RESULTS_DIR / 'all_cluster_markers.csv'}")
    print(f"Dotplot: {FIGURES_DIR / 'broad_cell_type_marker_dotplot.png'}")
    print(f"Matrix plot: {FIGURES_DIR / 'broad_cell_type_marker_matrixplot.png'}")
    print(f"Saved AnnData: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
