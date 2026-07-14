from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scipy.cluster.hierarchy import (
    dendrogram,
    leaves_list,
    linkage,
)
from scipy.spatial.distance import squareform


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_programs.h5ad"
)

RESULTS_DIR = (
    PROJECT_DIR
    / "results"
    / "lymphoid_state_similarity"
)

FIGURES_DIR = (
    PROJECT_DIR
    / "figures"
    / "lymphoid_state_similarity"
)

STATE_COLUMN = "lymphoid_cell_type"
COMPARTMENT_COLUMN = "lymphoid_compartment"

MINIMUM_STATE_CELLS = 20

PROGRAM_COLUMNS = [
    "cytotoxicity_score",
    "interferon_response_score",
    "antigen_presentation_score",
    "inhibitory_activation_score",
    "treg_identity_score",
    "cd4_memory_helper_score",
    "tissue_residency_score",
    "gamma_delta_innate_like_score",
    "ilc_like_score",
    "proliferation_score",
    "immediate_early_activation_score",
]


def clean_program_name(column: str) -> str:
    return column.replace("_score", "")


def zscore_columns(table: pd.DataFrame) -> pd.DataFrame:
    means = table.mean(axis=0)
    standard_deviations = table.std(axis=0, ddof=0)

    standard_deviations = standard_deviations.replace(
        0,
        np.nan,
    )

    zscores = (
        table - means
    ).div(
        standard_deviations,
        axis=1,
    )

    return zscores.fillna(0.0)


def save_figure(
    figure: plt.Figure,
    filename: str,
) -> None:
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
    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    FIGURES_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE)

    required_obs_columns = [
        STATE_COLUMN,
        COMPARTMENT_COLUMN,
    ]

    for column in required_obs_columns:
        if column not in adata.obs.columns:
            raise KeyError(
                f"Missing observation column: {column}"
            )

    missing_programs = [
        column
        for column in PROGRAM_COLUMNS
        if column not in adata.obs.columns
    ]

    if missing_programs:
        raise KeyError(
            "Missing programme-score columns: "
            f"{missing_programs}"
        )

    state_counts = (
        adata.obs[STATE_COLUMN]
        .astype(str)
        .value_counts()
        .sort_index()
        .rename("n_cells")
    )

    eligible_states = (
        state_counts[
            state_counts >= MINIMUM_STATE_CELLS
        ]
        .index
        .tolist()
    )

    excluded_states = (
        state_counts[
            state_counts < MINIMUM_STATE_CELLS
        ]
        .index
        .tolist()
    )

    if len(eligible_states) < 2:
        raise ValueError(
            "Fewer than two states satisfy the minimum "
            "cell-count threshold."
        )

    print(
        f"Eligible states: {len(eligible_states)}"
    )

    if excluded_states:
        print(
            "Excluded low-count states: "
            + ", ".join(excluded_states)
        )

    selected = adata[
        adata.obs[STATE_COLUMN]
        .astype(str)
        .isin(eligible_states)
    ].copy()

    state_metadata = (
        selected.obs[
            [
                STATE_COLUMN,
                COMPARTMENT_COLUMN,
            ]
        ]
        .assign(
            **{
                STATE_COLUMN: lambda table: (
                    table[STATE_COLUMN].astype(str)
                ),
                COMPARTMENT_COLUMN: lambda table: (
                    table[COMPARTMENT_COLUMN].astype(str)
                ),
            }
        )
        .groupby(
            STATE_COLUMN,
            observed=True,
        )
        .agg(
            lymphoid_compartment=(
                COMPARTMENT_COLUMN,
                lambda values: (
                    values.value_counts().index[0]
                ),
            ),
            n_cells=(
                STATE_COLUMN,
                "size",
            ),
        )
    )

    median_matrix = (
        selected.obs
        .assign(
            **{
                STATE_COLUMN: (
                    selected.obs[STATE_COLUMN]
                    .astype(str)
                    .to_numpy()
                )
            }
        )
        .groupby(
            STATE_COLUMN,
            observed=True,
        )[PROGRAM_COLUMNS]
        .median()
    )

    mean_matrix = (
        selected.obs
        .assign(
            **{
                STATE_COLUMN: (
                    selected.obs[STATE_COLUMN]
                    .astype(str)
                    .to_numpy()
                )
            }
        )
        .groupby(
            STATE_COLUMN,
            observed=True,
        )[PROGRAM_COLUMNS]
        .mean()
    )

    median_matrix.to_csv(
        RESULTS_DIR
        / "state_program_median_matrix.csv"
    )

    mean_matrix.to_csv(
        RESULTS_DIR
        / "state_program_mean_matrix.csv"
    )

    zscore_matrix = zscore_columns(
        median_matrix
    )

    zscore_matrix.to_csv(
        RESULTS_DIR
        / "state_program_median_zscores.csv"
    )

    state_similarity = (
        zscore_matrix.T
        .corr(
            method="spearman"
        )
    )

    state_similarity.to_csv(
        RESULTS_DIR
        / "state_functional_similarity_spearman.csv"
    )

    distance_matrix = (
        1.0 - state_similarity
    ).clip(
        lower=0.0,
        upper=2.0,
    )

    np.fill_diagonal(
        distance_matrix.values,
        0.0,
    )

    condensed_distance = squareform(
        distance_matrix.to_numpy(),
        checks=False,
    )

    hierarchy = linkage(
        condensed_distance,
        method="average",
    )

    order_indices = leaves_list(
        hierarchy
    )

    ordered_states = (
        state_similarity.index[
            order_indices
        ]
        .tolist()
    )

    ordering_table = pd.DataFrame(
        {
            "display_order": range(
                1,
                len(ordered_states) + 1,
            ),
            STATE_COLUMN: ordered_states,
        }
    )

    ordering_table = ordering_table.merge(
        state_metadata.reset_index(),
        on=STATE_COLUMN,
        how="left",
    )

    ordering_table.to_csv(
        RESULTS_DIR
        / "state_hierarchical_order.csv",
        index=False,
    )

    ordered_similarity = state_similarity.loc[
        ordered_states,
        ordered_states,
    ]

    ordered_similarity.to_csv(
        RESULTS_DIR
        / "state_functional_similarity_spearman_ordered.csv"
    )

    ordered_programmes = zscore_matrix.loc[
        ordered_states
    ]

    ordered_programmes.to_csv(
        RESULTS_DIR
        / "state_program_median_zscores_ordered.csv"
    )

    figure_width = max(
        10,
        len(ordered_states) * 0.72,
    )

    figure_height = max(
        9,
        len(ordered_states) * 0.66,
    )

    fig, ax = plt.subplots(
        figsize=(
            figure_width,
            figure_height,
        )
    )

    image = ax.imshow(
        ordered_similarity.to_numpy(),
        aspect="equal",
        cmap="coolwarm",
        vmin=-1,
        vmax=1,
    )

    ax.set_xticks(
        range(len(ordered_states))
    )

    ax.set_xticklabels(
        ordered_states,
        rotation=90,
    )

    ax.set_yticks(
        range(len(ordered_states))
    )

    ax.set_yticklabels(
        ordered_states
    )

    ax.set_title(
        "Functional similarity between lymphoid states"
    )

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.046,
        pad=0.04,
    )

    colorbar.set_label(
        "Spearman correlation of programme profiles"
    )

    fig.tight_layout()

    save_figure(
        fig,
        "lymphoid_state_functional_similarity"
    )

    fig, ax = plt.subplots(
        figsize=(
            max(9, len(PROGRAM_COLUMNS) * 0.9),
            max(7, len(ordered_states) * 0.55),
        )
    )

    image = ax.imshow(
        ordered_programmes.to_numpy(),
        aspect="auto",
        cmap="coolwarm",
        vmin=-2,
        vmax=2,
    )

    display_programmes = [
        clean_program_name(column)
        for column in PROGRAM_COLUMNS
    ]

    ax.set_xticks(
        range(len(display_programmes))
    )

    ax.set_xticklabels(
        display_programmes,
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        range(len(ordered_states))
    )

    ax.set_yticklabels(
        ordered_states
    )

    ax.set_title(
        "Lymphoid functional programme profiles"
    )

    ax.set_xlabel(
        "Functional programme"
    )

    ax.set_ylabel(
        "Lymphoid state"
    )

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.04,
    )

    colorbar.set_label(
        "State median z-score"
    )

    fig.tight_layout()

    save_figure(
        fig,
        "lymphoid_state_programme_heatmap"
    )

    fig, ax = plt.subplots(
        figsize=(
            max(9, len(ordered_states) * 0.65),
            6,
        )
    )

    dendrogram(
        hierarchy,
        labels=state_similarity.index.tolist(),
        leaf_rotation=90,
        leaf_font_size=9,
        ax=ax,
    )

    ax.set_title(
        "Hierarchical organization of lymphoid states"
    )

    ax.set_ylabel(
        "Functional distance: 1 − Spearman correlation"
    )

    fig.tight_layout()

    save_figure(
        fig,
        "lymphoid_state_functional_dendrogram"
    )

    state_summary = (
        state_metadata
        .join(
            median_matrix.add_suffix("_median")
        )
        .join(
            mean_matrix.add_suffix("_mean")
        )
        .reset_index()
    )

    state_summary.to_csv(
        RESULTS_DIR
        / "lymphoid_state_functional_summary.csv",
        index=False,
    )

    print()
    print("Hierarchical state order:")
    print(
        ordering_table.to_string(
            index=False
        )
    )

    print()
    print(
        f"Saved results to: {RESULTS_DIR}"
    )

    print(
        f"Saved figures to: {FIGURES_DIR}"
    )


if __name__ == "__main__":
    main()
