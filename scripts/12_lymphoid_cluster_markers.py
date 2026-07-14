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
    / "gse318490_lymphoid_reclustered.h5ad"
)

MARKER_FILE = (
    PROJECT_DIR
    / "config"
    / "lymphoid"
    / "gse318490_lymphoid_markers.yaml"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_markers.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results" / "lymphoid_markers"
FIGURES_DIR = PROJECT_DIR / "figures" / "lymphoid_markers"

CLUSTER_KEY = "leiden_lymphoid_0_8"
RANKING_KEY = "rank_genes_lymphoid"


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
            f"Missing cluster column: {CLUSTER_KEY}"
        )

    with open(MARKER_FILE, "r") as handle:
        marker_panels = yaml.safe_load(handle)

    print("Ranking genes for lymphoid clusters.")

    sc.tl.rank_genes_groups(
        adata,
        groupby=CLUSTER_KEY,
        method="t-test_overestim_var",
        n_genes=150,
        pts=True,
        use_raw=False,
        key_added=RANKING_KEY,
    )

    cluster_order = sorted(
        adata.obs[CLUSTER_KEY].astype(str).unique(),
        key=int,
    )

    all_tables = []

    for cluster in cluster_order:
        table = sc.get.rank_genes_groups_df(
            adata,
            group=cluster,
            key=RANKING_KEY,
        )

        table.insert(0, "cluster", cluster)

        table.to_csv(
            RESULTS_DIR / f"cluster_{cluster}_markers.csv",
            index=False,
        )

        all_tables.append(table)

    combined = pd.concat(
        all_tables,
        ignore_index=True,
    )

    combined.to_csv(
        RESULTS_DIR / "all_lymphoid_cluster_markers.csv",
        index=False,
    )

    top25 = (
        combined
        .sort_values(
            ["cluster", "scores"],
            ascending=[True, False],
        )
        .groupby("cluster", observed=True)
        .head(25)
    )

    top25.to_csv(
        RESULTS_DIR / "top25_markers_per_lymphoid_cluster.csv",
        index=False,
    )

    available_panels = {
        panel: [
            gene
            for gene in genes
            if gene in adata.var_names
        ]
        for panel, genes in marker_panels.items()
    }

    availability_records = []

    for panel, genes in marker_panels.items():
        for gene in genes:
            availability_records.append(
                {
                    "panel": panel,
                    "gene": gene,
                    "available": gene in adata.var_names,
                }
            )

    pd.DataFrame(
        availability_records
    ).to_csv(
        RESULTS_DIR / "lymphoid_marker_availability.csv",
        index=False,
    )

    available_panels = {
        panel: genes
        for panel, genes in available_panels.items()
        if genes
    }

    print("Creating combined lymphoid marker dotplot.")

    sc.pl.dotplot(
        adata,
        var_names=available_panels,
        groupby=CLUSTER_KEY,
        standard_scale="var",
        dendrogram=False,
        swap_axes=True,
        show=False,
    )

    save_current_figure(
        "lymphoid_marker_dotplot"
    )

    focused_panels = {
        "T_NK_lineage": [
            "CD3D",
            "CD3E",
            "TRAC",
            "TRDC",
            "CD8A",
            "NKG7",
            "GNLY",
            "KLRD1",
            "NCR1",
            "FCGR3A",
            "PRF1",
            "XCL1",
            "XCL2",
        ],
        "CD4_ILC_Treg": [
            "CD4",
            "IL7R",
            "CCR7",
            "KLRB1",
            "KIT",
            "RORA",
            "GATA3",
            "AREG",
            "FOXP3",
            "IL2RA",
            "CTLA4",
            "TIGIT",
        ],
        "Activation_cycling": [
            "PDCD1",
            "LAG3",
            "HAVCR2",
            "TOX",
            "ENTPD1",
            "CXCL13",
            "HLA-DRA",
            "MKI67",
            "TOP2A",
            "TYMS",
            "UBE2C",
            "STMN1",
        ],
    }

    for panel_name, genes in focused_panels.items():
        available = [
            gene
            for gene in genes
            if gene in adata.var_names
        ]

        if not available:
            continue

        sc.pl.dotplot(
            adata,
            var_names=available,
            groupby=CLUSTER_KEY,
            standard_scale="var",
            dendrogram=False,
            swap_axes=True,
            show=False,
        )

        save_current_figure(
            f"dotplot_{panel_name.lower()}"
        )

    print("Creating sample-by-cluster tables.")

    sample_cluster_counts = pd.crosstab(
        adata.obs["sample_id"],
        adata.obs[CLUSTER_KEY],
    )

    sample_cluster_counts.to_csv(
        RESULTS_DIR / "sample_lymphoid_cluster_counts.csv"
    )

    sample_cluster_proportions = sample_cluster_counts.div(
        sample_cluster_counts.sum(axis=1),
        axis=0,
    )

    sample_cluster_proportions.to_csv(
        RESULTS_DIR / "sample_lymphoid_cluster_proportions.csv"
    )

    print(f"Writing: {OUTPUT_FILE}")

    adata.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print(f"Saved marker object: {OUTPUT_FILE}")
    print(f"Tables: {RESULTS_DIR}")
    print(f"Figures: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
