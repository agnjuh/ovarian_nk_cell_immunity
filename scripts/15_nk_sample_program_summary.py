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
    / "gse318490_nk_programs.h5ad"
)

QC_FILE = (
    PROJECT_DIR
    / "results"
    / "nk_programs"
    / "nk_program_scores_by_sample_qc.csv"
)

RESULTS_DIR = (
    PROJECT_DIR
    / "results"
    / "nk_sample_summary"
)

FIGURES_DIR = (
    PROJECT_DIR
    / "figures"
    / "nk_sample_summary"
)

MAIN_STATE = "FCGR3A_FGFBP2_NK"

PROGRAM_COLUMNS = [
    "cytotoxicity_score",
    "interferon_response_score",
    "antigen_presentation_score",
    "inhibitory_activation_score",
    "kir_maturation_score",
    "tissue_residency_score",
    "chemotaxis_score",
    "activation_score",
]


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

    missing_columns = [
        column
        for column in PROGRAM_COLUMNS
        if column not in adata.obs.columns
    ]

    if missing_columns:
        raise KeyError(
            "Missing NK program score columns: "
            f"{missing_columns}"
        )

    qc = pd.read_csv(QC_FILE)

    adequate_samples = qc.loc[
        qc["include_in_descriptive_heatmap"]
        .astype(str)
        .str.lower()
        .eq("true"),
        "sample_id",
    ].astype(str).tolist()

    print(
        "Adequate samples: "
        + ", ".join(adequate_samples)
    )

    state_mask = (
        adata.obs["lymphoid_cell_type"]
        .astype(str)
        .eq(MAIN_STATE)
    )

    sample_mask = (
        adata.obs["sample_id"]
        .astype(str)
        .isin(adequate_samples)
    )

    main_nk = adata[
        state_mask & sample_mask
    ].copy()

    if main_nk.n_obs == 0:
        raise ValueError(
            "No FCGR3A_FGFBP2_NK cells were selected."
        )

    grouped = main_nk.obs.groupby(
        "sample_id",
        observed=True,
    )

    sample_counts = (
        grouped
        .size()
        .rename("n_cells")
    )

    sample_medians = grouped[
        PROGRAM_COLUMNS
    ].median()

    sample_means = grouped[
        PROGRAM_COLUMNS
    ].mean()

    sample_summary = pd.concat(
        [
            sample_counts,
            sample_medians.add_suffix("_median"),
            sample_means.add_suffix("_mean"),
        ],
        axis=1,
    ).reset_index()

    sample_summary.to_csv(
        RESULTS_DIR
        / "fcgr3a_fgfbp2_nk_program_scores_by_sample.csv",
        index=False,
    )

    median_matrix = sample_medians.copy()

    median_matrix.to_csv(
        RESULTS_DIR
        / "fcgr3a_fgfbp2_nk_program_median_matrix.csv"
    )

    zscore_matrix = zscore_columns(
        median_matrix
    )

    zscore_matrix.to_csv(
        RESULTS_DIR
        / "fcgr3a_fgfbp2_nk_program_median_zscores.csv"
    )

    ordered_samples = (
        sample_counts
        .sort_values(
            ascending=False
        )
        .index
        .tolist()
    )

    zscore_matrix = zscore_matrix.loc[
        ordered_samples
    ]

    display_columns = [
        column.replace("_score", "")
        for column in PROGRAM_COLUMNS
    ]

    figure_width = max(
        9,
        len(PROGRAM_COLUMNS) * 1.25,
    )

    figure_height = max(
        5,
        len(ordered_samples) * 0.65,
    )

    fig, ax = plt.subplots(
        figsize=(
            figure_width,
            figure_height,
        )
    )

    image = ax.imshow(
        zscore_matrix.to_numpy(),
        aspect="auto",
        cmap="coolwarm",
        vmin=-2,
        vmax=2,
    )

    ax.set_xticks(
        range(len(display_columns))
    )

    ax.set_xticklabels(
        display_columns,
        rotation=45,
        ha="right",
    )

    y_labels = [
        f"{sample} (n={int(sample_counts.loc[sample])})"
        for sample in ordered_samples
    ]

    ax.set_yticks(
        range(len(y_labels))
    )

    ax.set_yticklabels(
        y_labels
    )

    ax.set_title(
        "FCGR3A+ FGFBP2+ NK programme scores by sample"
    )

    ax.set_xlabel(
        "NK functional programme"
    )

    ax.set_ylabel(
        "Sample"
    )

    colorbar = fig.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.04,
    )

    colorbar.set_label(
        "Programme median z-score"
    )

    fig.tight_layout()

    fig.savefig(
        FIGURES_DIR
        / "fcgr3a_fgfbp2_nk_program_heatmap.png",
        dpi=300,
        bbox_inches="tight",
    )

    fig.savefig(
        FIGURES_DIR
        / "fcgr3a_fgfbp2_nk_program_heatmap.pdf",
        bbox_inches="tight",
    )

    plt.close(fig)

    kir = adata[
        adata.obs["lymphoid_cell_type"]
        .astype(str)
        .eq("KIR_NK")
    ].copy()

    kir_summary = (
        kir.obs
        .groupby(
            "sample_id",
            observed=True,
        )
        .agg(
            n_cells=(
                "sample_id",
                "size",
            ),
            **{
                f"{column}_median": (
                    column,
                    "median",
                )
                for column in PROGRAM_COLUMNS
            },
        )
        .reset_index()
    )

    kir_summary.to_csv(
        RESULTS_DIR
        / "kir_nk_descriptive_summary.csv",
        index=False,
    )

    comparison = (
        adata.obs
        .groupby(
            "lymphoid_cell_type",
            observed=True,
        )[PROGRAM_COLUMNS]
        .median()
    )

    comparison.to_csv(
        RESULTS_DIR
        / "nk_state_program_median_comparison.csv"
    )

    print()
    print(
        sample_summary.to_string(
            index=False
        )
    )

    print()
    print(f"Saved results to: {RESULTS_DIR}")
    print(f"Saved figures to: {FIGURES_DIR}")


if __name__ == "__main__":
    main()
