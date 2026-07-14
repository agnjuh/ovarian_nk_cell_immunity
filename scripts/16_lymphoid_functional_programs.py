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
    / "gse318490_lymphoid_annotated.h5ad"
)

CONFIG_FILE = (
    PROJECT_DIR
    / "config"
    / "lymphoid"
    / "gse318490_lymphoid_programs.yaml"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_programs.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results" / "lymphoid_programs"
FIGURES_DIR = PROJECT_DIR / "figures" / "lymphoid_programs"


def save_figure(filename: str) -> None:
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


def summarise(
    obs: pd.DataFrame,
    group_column: str,
    score_columns: list[str],
) -> pd.DataFrame:
    grouped = obs.groupby(
        group_column,
        observed=True,
    )

    counts = grouped.size().rename("n_cells")

    medians = grouped[score_columns].median()
    medians.columns = [
        f"{column}_median"
        for column in medians.columns
    ]

    means = grouped[score_columns].mean()
    means.columns = [
        f"{column}_mean"
        for column in means.columns
    ]

    return pd.concat(
        [counts, medians, means],
        axis=1,
    ).reset_index()


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    with open(CONFIG_FILE, "r") as handle:
        config = yaml.safe_load(handle)

    programs = config["programs"]
    analysis = config["analysis"]

    state_column = analysis["state_column"]
    compartment_column = analysis["compartment_column"]
    exclude_column = analysis["exclude_column"]
    minimum_genes = int(
        analysis["minimum_genes_per_program"]
    )
    random_seed = int(
        analysis["random_seed"]
    )

    required_columns = [
        state_column,
        compartment_column,
        exclude_column,
    ]

    for column in required_columns:
        if column not in adata.obs.columns:
            raise KeyError(
                f"Missing observation column: {column}"
            )

    keep_mask = ~adata.obs[exclude_column].astype(bool)
    lymphoid = adata[keep_mask].copy()

    print(
        f"Retained {lymphoid.n_obs:,} cells after "
        "excluding annotated contaminants."
    )

    availability_records = []
    score_columns = []

    for program_name, genes in programs.items():
        available = [
            gene
            for gene in genes
            if gene in lymphoid.var_names
        ]

        for gene in genes:
            availability_records.append(
                {
                    "program": program_name,
                    "gene": gene,
                    "available": gene in lymphoid.var_names,
                }
            )

        print(
            f"{program_name}: "
            f"{len(available)}/{len(genes)} genes available"
        )

        if len(available) < minimum_genes:
            print(
                f"Skipping {program_name}: insufficient genes."
            )
            continue

        score_column = f"{program_name}_score"

        sc.tl.score_genes(
            lymphoid,
            gene_list=available,
            score_name=score_column,
            random_state=random_seed,
            use_raw=False,
        )

        score_columns.append(score_column)

    if not score_columns:
        raise ValueError(
            "No lymphoid functional programmes were scored."
        )

    availability = pd.DataFrame(
        availability_records
    )

    availability.to_csv(
        RESULTS_DIR
        / "lymphoid_program_gene_availability.csv",
        index=False,
    )

    availability_summary = (
        availability
        .groupby("program", observed=True)
        .agg(
            n_requested=("gene", "size"),
            n_available=("available", "sum"),
        )
        .reset_index()
    )

    availability_summary["fraction_available"] = (
        availability_summary["n_available"]
        / availability_summary["n_requested"]
    )

    availability_summary.to_csv(
        RESULTS_DIR
        / "lymphoid_program_availability_summary.csv",
        index=False,
    )

    cell_columns = [
        "sample_id",
        state_column,
        compartment_column,
    ] + score_columns

    lymphoid.obs[cell_columns].to_csv(
        RESULTS_DIR / "lymphoid_cell_program_scores.csv",
        index=True,
        index_label="cell_id",
    )

    state_summary = summarise(
        lymphoid.obs,
        state_column,
        score_columns,
    )

    state_summary.to_csv(
        RESULTS_DIR
        / "lymphoid_program_scores_by_state.csv",
        index=False,
    )

    compartment_summary = summarise(
        lymphoid.obs,
        compartment_column,
        score_columns,
    )

    compartment_summary.to_csv(
        RESULTS_DIR
        / "lymphoid_program_scores_by_compartment.csv",
        index=False,
    )

    print("Creating programme matrixplot by cell state.")

    sc.pl.matrixplot(
        lymphoid,
        var_names=score_columns,
        groupby=state_column,
        standard_scale="var",
        cmap="viridis",
        dendrogram=False,
        show=False,
    )

    save_figure(
        "lymphoid_program_matrixplot_by_state"
    )

    print("Creating programme matrixplot by compartment.")

    sc.pl.matrixplot(
        lymphoid,
        var_names=score_columns,
        groupby=compartment_column,
        standard_scale="var",
        cmap="viridis",
        dendrogram=False,
        show=False,
    )

    save_figure(
        "lymphoid_program_matrixplot_by_compartment"
    )

    print("Creating programme UMAPs.")

    sc.pl.embedding(
        lymphoid,
        basis="umap_lymphoid",
        color=score_columns,
        ncols=3,
        frameon=False,
        show=False,
    )

    save_figure(
        "lymphoid_program_scores_umap"
    )

    sc.pl.embedding(
        lymphoid,
        basis="umap_lymphoid",
        color=[
            state_column,
            compartment_column,
        ],
        ncols=2,
        frameon=False,
        show=False,
    )

    save_figure(
        "lymphoid_states_and_compartments_umap"
    )

    lymphoid.uns["lymphoid_program_configuration"] = str(
        CONFIG_FILE.relative_to(PROJECT_DIR)
    )

    lymphoid.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print("Programme availability:")
    print(
        availability_summary.to_string(
            index=False
        )
    )

    print()
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
