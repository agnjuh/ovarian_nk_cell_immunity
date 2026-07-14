from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


PROJECT_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    PROJECT_DIR
    / "data"
    / "processed"
    / "gse318490_lymphoid_annotated.h5ad"
)

RESULTS_DIR = (
    PROJECT_DIR
    / "results"
    / "lymphoid_state_robustness"
)

FIGURES_DIR = (
    PROJECT_DIR
    / "figures"
    / "lymphoid_state_robustness"
)

STATE_COLUMN = "lymphoid_cell_type"
COMPARTMENT_COLUMN = "lymphoid_compartment"
SAMPLE_COLUMN = "sample_id"

MINIMUM_CELLS_FOR_PRESENCE = 20


def classify_robustness(n_samples_present: int) -> str:
    if n_samples_present >= 6:
        return "Highly_reproducible"
    if n_samples_present >= 4:
        return "Reproducible"
    if n_samples_present >= 2:
        return "Limited"
    if n_samples_present == 1:
        return "Sample_specific"
    return "Not_detected"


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
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {INPUT_FILE}")
    adata = sc.read_h5ad(INPUT_FILE, backed="r")

    required_columns = [
        STATE_COLUMN,
        COMPARTMENT_COLUMN,
        SAMPLE_COLUMN,
    ]

    for column in required_columns:
        if column not in adata.obs.columns:
            raise KeyError(
                f"Missing observation column: {column}"
            )

    obs = adata.obs[
        [
            STATE_COLUMN,
            COMPARTMENT_COLUMN,
            SAMPLE_COLUMN,
        ]
    ].copy()

    for column in required_columns:
        obs[column] = obs[column].astype(str)

    counts = pd.crosstab(
        obs[STATE_COLUMN],
        obs[SAMPLE_COLUMN],
    )

    counts = counts.sort_index(axis=0)
    counts = counts.sort_index(axis=1)

    counts.to_csv(
        RESULTS_DIR / "state_sample_counts.csv"
    )

    presence = (
        counts >= MINIMUM_CELLS_FOR_PRESENCE
    ).astype(int)

    presence.to_csv(
        RESULTS_DIR / "state_sample_presence.csv"
    )

    state_compartment = (
        obs
        .groupby(
            STATE_COLUMN,
            observed=True,
        )[COMPARTMENT_COLUMN]
        .agg(
            lambda values: (
                values.value_counts().index[0]
            )
        )
        .rename("lymphoid_compartment")
    )

    total_cells = (
        counts.sum(axis=1)
        .rename("total_cells")
    )

    samples_with_any_cells = (
        counts.gt(0)
        .sum(axis=1)
        .rename("n_samples_with_any_cells")
    )

    samples_present = (
        presence.sum(axis=1)
        .rename("n_samples_present")
    )

    median_cells_all_samples = (
        counts.median(axis=1)
        .rename("median_cells_all_samples")
    )

    median_cells_detected_samples = (
        counts.replace(0, np.nan)
        .median(axis=1)
        .fillna(0)
        .rename("median_cells_detected_samples")
    )

    minimum_cells = (
        counts.min(axis=1)
        .rename("minimum_cells")
    )

    maximum_cells = (
        counts.max(axis=1)
        .rename("maximum_cells")
    )

    robustness = (
        samples_present
        .apply(classify_robustness)
        .rename("robustness_category")
    )

    summary = pd.concat(
        [
            state_compartment,
            total_cells,
            samples_with_any_cells,
            samples_present,
            median_cells_all_samples,
            median_cells_detected_samples,
            minimum_cells,
            maximum_cells,
            robustness,
        ],
        axis=1,
    ).reset_index()

    category_order = {
        "Highly_reproducible": 1,
        "Reproducible": 2,
        "Limited": 3,
        "Sample_specific": 4,
        "Not_detected": 5,
    }

    summary["robustness_rank"] = (
        summary["robustness_category"]
        .map(category_order)
    )

    summary = summary.sort_values(
        [
            "robustness_rank",
            "n_samples_present",
            "total_cells",
        ],
        ascending=[
            True,
            False,
            False,
        ],
    )

    summary.drop(
        columns="robustness_rank"
    ).to_csv(
        RESULTS_DIR / "state_robustness_summary.csv",
        index=False,
    )

    state_summary = summary[
        [
            STATE_COLUMN,
            "lymphoid_compartment",
            "total_cells",
            "n_samples_with_any_cells",
            "n_samples_present",
            "robustness_category",
        ]
    ].copy()

    state_summary.to_csv(
        RESULTS_DIR / "state_summary.csv",
        index=False,
    )

    ordered_states = summary[
        STATE_COLUMN
    ].tolist()

    ordered_counts = counts.loc[
        ordered_states
    ]

    ordered_presence = presence.loc[
        ordered_states
    ]

    log_counts = np.log1p(
        ordered_counts.to_numpy()
    )

    figure_height = max(
        7,
        len(ordered_states) * 0.5,
    )

    figure_width = max(
        9,
        len(ordered_counts.columns) * 0.8,
    )

    fig, ax = plt.subplots(
        figsize=(
            figure_width,
            figure_height,
        )
    )

    image = ax.imshow(
        log_counts,
        aspect="auto",
        cmap="viridis",
    )

    ax.set_xticks(
        range(len(ordered_counts.columns))
    )

    ax.set_xticklabels(
        ordered_counts.columns,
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
        "Lymphoid state abundance across samples"
    )

    ax.set_xlabel("Sample")
    ax.set_ylabel("Lymphoid state")

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.04,
    )

    colorbar.set_label(
        "log1p cell count"
    )

    fig.tight_layout()

    save_figure(
        fig,
        "state_counts_heatmap",
    )

    fig, ax = plt.subplots(
        figsize=(
            figure_width,
            figure_height,
        )
    )

    image = ax.imshow(
        ordered_presence.to_numpy(),
        aspect="auto",
        cmap="Greys",
        vmin=0,
        vmax=1,
    )

    ax.set_xticks(
        range(len(ordered_presence.columns))
    )

    ax.set_xticklabels(
        ordered_presence.columns,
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
        "Reproducibility of lymphoid states across samples"
    )

    ax.set_xlabel("Sample")
    ax.set_ylabel("Lymphoid state")

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.04,
        ticks=[0, 1],
    )

    colorbar.ax.set_yticklabels(
        [
            f"<{MINIMUM_CELLS_FOR_PRESENCE} cells",
            f"≥{MINIMUM_CELLS_FOR_PRESENCE} cells",
        ]
    )

    fig.tight_layout()

    save_figure(
        fig,
        "state_presence_heatmap",
    )

    print()
    print(
        f"Presence threshold: "
        f"{MINIMUM_CELLS_FOR_PRESENCE} cells per state × sample"
    )

    print()
    print("State robustness summary:")
    print(
        summary.drop(
            columns="robustness_rank"
        ).to_string(
            index=False
        )
    )

    print()

    for category in [
        "Highly_reproducible",
        "Reproducible",
        "Limited",
        "Sample_specific",
    ]:
        states = summary.loc[
            summary["robustness_category"].eq(category),
            STATE_COLUMN,
        ].tolist()

        print(f"{category}:")
        if states:
            print("  " + ", ".join(states))
        else:
            print("  none")

    print()
    print(f"Saved results to: {RESULTS_DIR}")
    print(f"Saved figures to: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
