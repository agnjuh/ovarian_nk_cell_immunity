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
    / "nk"
    / "gse318490_nk_programs.yaml"
)

OUTPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_nk_programs.h5ad"
)

RESULTS_DIR = PROJECT_DIR / "results" / "nk_programs"
FIGURES_DIR = PROJECT_DIR / "figures" / "nk_programs"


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


def summarise_scores(
    obs: pd.DataFrame,
    group_column: str,
    score_columns: list[str],
) -> pd.DataFrame:
    grouped = obs.groupby(
        group_column,
        observed=True,
    )

    median_table = grouped[score_columns].median()
    median_table.columns = [
        f"{column}_median"
        for column in median_table.columns
    ]

    mean_table = grouped[score_columns].mean()
    mean_table.columns = [
        f"{column}_mean"
        for column in mean_table.columns
    ]

    cell_counts = grouped.size().rename("n_cells")

    summary = pd.concat(
        [
            cell_counts,
            median_table,
            mean_table,
        ],
        axis=1,
    )

    return summary.reset_index()


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    with open(CONFIG_FILE, "r") as handle:
        config = yaml.safe_load(handle)

    programs = config["programs"]
    analysis = config["analysis"]

    compartment_column = analysis["compartment_column"]
    compartment_value = analysis["compartment_value"]
    state_column = analysis["state_column"]
    sample_column = analysis["sample_column"]

    for column in [
        compartment_column,
        state_column,
        sample_column,
    ]:
        if column not in adata.obs.columns:
            raise KeyError(
                f"Required observation column is missing: {column}"
            )

    mask = (
        adata.obs[compartment_column]
        .astype(str)
        .eq(str(compartment_value))
    )

    nk = adata[mask].copy()

    if nk.n_obs == 0:
        raise ValueError(
            "No NK cells were selected."
        )

    print(
        f"Selected {nk.n_obs:,} NK cells "
        f"from {adata.n_obs:,} lymphoid cells."
    )

    availability_records = []
    score_columns = []

    minimum_genes = int(
        analysis["minimum_genes_per_program"]
    )

    random_seed = int(
        analysis["random_seed"]
    )

    for program_name, genes in programs.items():
        available = [
            gene
            for gene in genes
            if gene in nk.var_names
        ]

        missing = [
            gene
            for gene in genes
            if gene not in nk.var_names
        ]

        for gene in genes:
            availability_records.append(
                {
                    "program": program_name,
                    "gene": gene,
                    "available": gene in nk.var_names,
                }
            )

        print(
            f"{program_name}: "
            f"{len(available)} available, "
            f"{len(missing)} missing"
        )

        if len(available) < minimum_genes:
            print(
                f"Skipping {program_name}: fewer than "
                f"{minimum_genes} available genes."
            )
            continue

        score_column = f"{program_name}_score"

        sc.tl.score_genes(
            nk,
            gene_list=available,
            score_name=score_column,
            random_state=random_seed,
            use_raw=False,
        )

        score_columns.append(score_column)

    if not score_columns:
        raise ValueError(
            "No NK programs could be scored."
        )

    availability = pd.DataFrame(
        availability_records
    )

    availability.to_csv(
        RESULTS_DIR / "nk_program_gene_availability.csv",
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
        RESULTS_DIR / "nk_program_availability_summary.csv",
        index=False,
    )

    cell_columns = [
        sample_column,
        state_column,
        "n_genes_by_counts",
        "total_counts",
        "pct_counts_mt",
    ] + score_columns

    nk.obs[cell_columns].to_csv(
        RESULTS_DIR / "nk_cell_program_scores.csv",
        index=True,
        index_label="cell_id",
    )

    sample_summary = summarise_scores(
        nk.obs,
        sample_column,
        score_columns,
    )

    sample_summary.to_csv(
        RESULTS_DIR / "nk_program_scores_by_sample.csv",
        index=False,
    )

    state_summary = summarise_scores(
        nk.obs,
        state_column,
        score_columns,
    )

    state_summary.to_csv(
        RESULTS_DIR / "nk_program_scores_by_state.csv",
        index=False,
    )

    sample_state_counts = pd.crosstab(
        nk.obs[sample_column],
        nk.obs[state_column],
    )

    sample_state_counts.to_csv(
        RESULTS_DIR / "nk_state_counts_by_sample.csv"
    )

    sample_state_proportions = sample_state_counts.div(
        sample_state_counts.sum(axis=1),
        axis=0,
    )

    sample_state_proportions.to_csv(
        RESULTS_DIR / "nk_state_proportions_by_sample.csv"
    )

    print("Creating NK program violin plot.")

    sc.pl.violin(
        nk,
        keys=score_columns,
        groupby=state_column,
        rotation=90,
        stripplot=False,
        multi_panel=True,
        show=False,
    )

    save_current_figure(
        "nk_program_scores_by_state_violin"
    )

    print("Creating NK program matrix plot.")

    sc.pl.matrixplot(
        nk,
        var_names=score_columns,
        groupby=state_column,
        standard_scale="var",
        cmap="viridis",
        show=False,
    )

    save_current_figure(
        "nk_program_scores_by_state_matrixplot"
    )

    print("Creating NK program UMAPs.")

    sc.pl.embedding(
        nk,
        basis="umap_lymphoid",
        color=score_columns,
        ncols=3,
        frameon=False,
        show=False,
    )

    save_current_figure(
        "nk_program_scores_umap"
    )

    sc.pl.embedding(
        nk,
        basis="umap_lymphoid",
        color=[
            state_column,
            sample_column,
        ],
        ncols=2,
        frameon=False,
        show=False,
    )

    save_current_figure(
        "nk_states_and_samples_umap"
    )

    nk.uns["nk_program_configuration"] = str(
        CONFIG_FILE.relative_to(PROJECT_DIR)
    )

    nk.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print()
    print("Program availability:")
    print(
        availability_summary.to_string(
            index=False
        )
    )

    print()
    print("Program scores by NK state:")
    print(
        state_summary.to_string(
            index=False
        )
    )

    print()
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
