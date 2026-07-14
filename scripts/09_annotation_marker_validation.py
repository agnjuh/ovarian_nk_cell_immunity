from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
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

MARKER_FILE = (
    PROJECT_DIR
    / "config"
    / "markers"
    / "gse318490_marker_panels.yaml"
)

RESULTS_DIR = PROJECT_DIR / "results" / "annotation_validation"
FIGURES_DIR = PROJECT_DIR / "figures" / "annotation_validation"

CLUSTER_KEY = "leiden_harmony_0_8"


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

    print(f"Reading AnnData: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    print(f"Reading marker panels: {MARKER_FILE}")

    with open(MARKER_FILE, "r") as handle:
        marker_panels = yaml.safe_load(handle)

    if CLUSTER_KEY not in adata.obs.columns:
        raise KeyError(
            f"Required cluster column '{CLUSTER_KEY}' is missing."
        )

    marker_records = []
    available_panels = {}

    for panel_name, genes in marker_panels.items():
        available_genes = [
            gene for gene in genes if gene in adata.var_names
        ]

        missing_genes = [
            gene for gene in genes if gene not in adata.var_names
        ]

        available_panels[panel_name] = available_genes

        for gene in genes:
            marker_records.append(
                {
                    "panel": panel_name,
                    "gene": gene,
                    "available": gene in adata.var_names,
                }
            )

        print(
            f"{panel_name}: "
            f"{len(available_genes)} available, "
            f"{len(missing_genes)} missing"
        )

    marker_availability = pd.DataFrame(marker_records)

    marker_availability.to_csv(
        RESULTS_DIR / "marker_gene_availability.csv",
        index=False,
    )

    panel_summary = (
        marker_availability
        .groupby("panel", observed=True)
        .agg(
            n_requested=("gene", "size"),
            n_available=("available", "sum"),
        )
        .reset_index()
    )

    panel_summary["fraction_available"] = (
        panel_summary["n_available"]
        / panel_summary["n_requested"]
    )

    panel_summary.to_csv(
        RESULTS_DIR / "marker_panel_summary.csv",
        index=False,
    )

    for panel_name, genes in available_panels.items():
        if not genes:
            continue

        print(f"Creating dotplot for {panel_name}.")

        sc.pl.dotplot(
            adata,
            var_names=genes,
            groupby=CLUSTER_KEY,
            standard_scale="var",
            dendrogram=False,
            swap_axes=True,
            show=False,
        )

        save_current_figure(
            f"dotplot_{panel_name.lower()}"
        )

    feature_panels = {
        "T_NK": [
            "CD3D",
            "CD8A",
            "NKG7",
            "GNLY",
            "KLRD1",
            "PRF1",
            "IL7R",
            "KIT",
        ],
        "Myeloid": [
            "LYZ",
            "S100A8",
            "C1QA",
            "GPNMB",
            "SPP1",
            "HLA-DRA",
        ],
        "Stromal_epithelial": [
            "COL1A1",
            "RGS5",
            "ACTA2",
            "CTHRC1",
            "EPCAM",
            "WFDC2",
            "MSLN",
            "PECAM1",
        ],
    }

    for panel_name, genes in feature_panels.items():
        available_genes = [
            gene for gene in genes if gene in adata.var_names
        ]

        if not available_genes:
            continue

        print(f"Creating feature plots for {panel_name}.")

        sc.pl.embedding(
            adata,
            basis="umap_harmony",
            color=available_genes,
            ncols=4,
            frameon=False,
            show=False,
        )

        save_current_figure(
            f"featureplot_{panel_name.lower()}"
        )

    print()
    print(panel_summary.to_string(index=False))
    print()
    print(f"Figures saved to: {FIGURES_DIR}")
    print(f"Tables saved to: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
