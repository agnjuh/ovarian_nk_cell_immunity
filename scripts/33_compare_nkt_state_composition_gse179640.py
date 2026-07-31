#!/usr/bin/env python3

from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import kruskal, wilcoxon
from statsmodels.stats.multitest import multipletests


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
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
    / "composition"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

SAMPLE_PROPORTIONS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_proportions_by_sample.csv"
)

DONOR_TISSUE_PROPORTIONS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_proportions_by_donor_tissue.csv"
)

TISSUE_SUMMARY_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_tissue_summary.csv"
)

OMNIBUS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_kruskal_wallis.csv"
)

PAIRED_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_state_paired_wilcoxon.csv"
)

SAMPLE_DESIGN_OUTPUT = (
    METADATA_DIR
    / "gse179640_nkt_sample_design.csv"
)

TISSUE_ORDER = [
    "Ctrl",
    "EuE",
    "EcO",
    "EcP",
    "EcPA",
    "EcPA2",
]

# These states are biologically interpretable enough for the primary
# composition analysis.
PRIMARY_STATES = [
    "NCAM1+ KLRC1+ NK",
    "FCGR3A+ FGFBP2+ NK",
    "GZMK+ activated CD8 T",
    "CCL5+ CD8 T",
    "IL7R+ helper-memory T",
    "FOXP3+ regulatory T",
    "TRDC+ XCL1+ innate-like T",
    "KLRG1+ FGFBP2+ cytotoxic lymphocyte",
    "KIT+ IL7R+ innate-like lymphocyte",
    "Cycling lymphocyte",
    "Interferon-responsive lymphocyte",
]

EXPLORATORY_STATES = [
    "Ribosomal-high T",
    "Mitochondrial-high lymphocyte",
    "Mitochondrial-high NK",
]


def safe_kruskal(groups: list[np.ndarray]) -> tuple[float, float]:
    valid = [
        values
        for values in groups
        if len(values) > 0
    ]

    if len(valid) < 2:
        return np.nan, np.nan

    combined = np.concatenate(valid)

    if len(combined) == 0 or np.allclose(
        combined,
        combined[0],
    ):
        return np.nan, np.nan

    try:
        result = kruskal(*valid)
        return float(result.statistic), float(result.pvalue)
    except ValueError:
        return np.nan, np.nan


def safe_paired_wilcoxon(
    x: np.ndarray,
    y: np.ndarray,
) -> tuple[float, float]:
    differences = x - y

    if len(differences) < 3:
        return np.nan, np.nan

    if np.allclose(differences, 0):
        return 0.0, 1.0

    try:
        result = wilcoxon(
            x,
            y,
            zero_method="wilcox",
            alternative="two-sided",
        )
        return float(result.statistic), float(result.pvalue)
    except ValueError:
        return np.nan, np.nan


def bh_adjust(
    dataframe: pd.DataFrame,
    pvalue_column: str,
) -> pd.DataFrame:
    dataframe = dataframe.copy()
    dataframe["p_adj_bh"] = np.nan

    valid = dataframe[pvalue_column].notna()

    if valid.any():
        dataframe.loc[valid, "p_adj_bh"] = multipletests(
            dataframe.loc[valid, pvalue_column],
            method="fdr_bh",
        )[1]

    return dataframe


def make_sample_proportions(
    adata,
) -> pd.DataFrame:
    required = [
        "sample_id",
        "donor_id",
        "tissue_code",
        "nkt_state",
    ]

    missing = [
        column
        for column in required
        if column not in adata.obs.columns
    ]

    if missing:
        raise KeyError(
            f"Missing required metadata columns: {missing}"
        )

    metadata = (
        adata.obs[
            [
                "sample_id",
                "donor_id",
                "tissue_code",
            ]
        ]
        .drop_duplicates()
    )

    duplicate_design = (
        metadata
        .groupby("sample_id")
        .size()
    )

    if (duplicate_design > 1).any():
        raise ValueError(
            "At least one sample_id maps to multiple "
            "donor/tissue combinations."
        )

    counts = (
        adata.obs
        .groupby(
            [
                "sample_id",
                "donor_id",
                "tissue_code",
                "nkt_state",
            ],
            observed=True,
        )
        .size()
        .rename("n_state_cells")
        .reset_index()
    )

    totals = (
        adata.obs
        .groupby(
            [
                "sample_id",
                "donor_id",
                "tissue_code",
            ],
            observed=True,
        )
        .size()
        .rename("n_nkt_cells")
        .reset_index()
    )

    complete_index = pd.MultiIndex.from_product(
        [
            sorted(
                adata.obs["sample_id"]
                .astype(str)
                .unique()
            ),
            sorted(
                adata.obs["nkt_state"]
                .astype(str)
                .unique()
            ),
        ],
        names=[
            "sample_id",
            "nkt_state",
        ],
    )

    complete = (
        complete_index
        .to_frame(index=False)
        .merge(
            metadata,
            on="sample_id",
            how="left",
        )
        .merge(
            counts,
            on=[
                "sample_id",
                "donor_id",
                "tissue_code",
                "nkt_state",
            ],
            how="left",
        )
        .merge(
            totals,
            on=[
                "sample_id",
                "donor_id",
                "tissue_code",
            ],
            how="left",
        )
    )

    complete["n_state_cells"] = (
        complete["n_state_cells"]
        .fillna(0)
        .astype(int)
    )

    complete["state_fraction"] = (
        complete["n_state_cells"]
        / complete["n_nkt_cells"]
    )

    complete["state_percent"] = (
        100
        * complete["state_fraction"]
    )

    complete["analysis_tier"] = np.where(
        complete["nkt_state"].isin(PRIMARY_STATES),
        "primary",
        np.where(
            complete["nkt_state"].isin(EXPLORATORY_STATES),
            "exploratory",
            "other",
        ),
    )

    return complete


def make_tissue_summary(
    sample_proportions: pd.DataFrame,
) -> pd.DataFrame:
    summary = (
        sample_proportions
        .groupby(
            [
                "nkt_state",
                "analysis_tier",
                "tissue_code",
            ],
            observed=True,
        )
        .agg(
            n_samples=("sample_id", "nunique"),
            n_donors=("donor_id", "nunique"),
            mean_percent=("state_percent", "mean"),
            median_percent=("state_percent", "median"),
            sd_percent=("state_percent", "std"),
            min_percent=("state_percent", "min"),
            max_percent=("state_percent", "max"),
        )
        .reset_index()
    )

    return summary


def run_omnibus_tests(
    sample_proportions: pd.DataFrame,
) -> pd.DataFrame:
    records = []

    for state in PRIMARY_STATES:
        subset = sample_proportions[
            sample_proportions["nkt_state"] == state
        ]

        tissue_groups = []

        tissues_present = [
            tissue
            for tissue in TISSUE_ORDER
            if tissue in subset["tissue_code"].unique()
        ]

        for tissue in tissues_present:
            values = (
                subset.loc[
                    subset["tissue_code"] == tissue,
                    "state_percent",
                ]
                .dropna()
                .to_numpy()
            )

            if len(values) > 0:
                tissue_groups.append(values)

        statistic, pvalue = safe_kruskal(
            tissue_groups
        )

        records.append(
            {
                "nkt_state": state,
                "n_tissues": len(tissue_groups),
                "n_samples": subset["sample_id"].nunique(),
                "n_donors": subset["donor_id"].nunique(),
                "kruskal_statistic": statistic,
                "p_value": pvalue,
            }
        )

    result = pd.DataFrame(records)

    return bh_adjust(
        result,
        "p_value",
    )


def run_paired_tests(
    sample_proportions: pd.DataFrame,
) -> pd.DataFrame:
    donor_tissue = (
        sample_proportions
        .groupby(
            [
                "donor_id",
                "tissue_code",
                "nkt_state",
            ],
            observed=True,
        )
        .agg(
            state_percent=("state_percent", "mean"),
            n_samples=("sample_id", "nunique"),
        )
        .reset_index()
    )

    records = []

    tissues_present = [
        tissue
        for tissue in TISSUE_ORDER
        if tissue in donor_tissue["tissue_code"].unique()
    ]

    for state in PRIMARY_STATES:
        state_data = donor_tissue[
            donor_tissue["nkt_state"] == state
        ]

        for tissue_a, tissue_b in combinations(
            tissues_present,
            2,
        ):
            a = (
                state_data[
                    state_data["tissue_code"] == tissue_a
                ][
                    [
                        "donor_id",
                        "state_percent",
                    ]
                ]
                .rename(
                    columns={
                        "state_percent": "percent_a"
                    }
                )
            )

            b = (
                state_data[
                    state_data["tissue_code"] == tissue_b
                ][
                    [
                        "donor_id",
                        "state_percent",
                    ]
                ]
                .rename(
                    columns={
                        "state_percent": "percent_b"
                    }
                )
            )

            paired = a.merge(
                b,
                on="donor_id",
                how="inner",
            )

            statistic, pvalue = safe_paired_wilcoxon(
                paired["percent_a"].to_numpy(),
                paired["percent_b"].to_numpy(),
            )

            records.append(
                {
                    "nkt_state": state,
                    "tissue_a": tissue_a,
                    "tissue_b": tissue_b,
                    "n_paired_donors": len(paired),
                    "median_percent_a": (
                        paired["percent_a"].median()
                        if len(paired)
                        else np.nan
                    ),
                    "median_percent_b": (
                        paired["percent_b"].median()
                        if len(paired)
                        else np.nan
                    ),
                    "median_paired_difference": (
                        (
                            paired["percent_a"]
                            - paired["percent_b"]
                        ).median()
                        if len(paired)
                        else np.nan
                    ),
                    "wilcoxon_statistic": statistic,
                    "p_value": pvalue,
                }
            )

    result = pd.DataFrame(records)

    return bh_adjust(
        result,
        "p_value",
    )


def save_heatmap(
    tissue_summary: pd.DataFrame,
) -> None:
    plot_data = (
        tissue_summary[
            tissue_summary["nkt_state"].isin(PRIMARY_STATES)
        ]
        .pivot(
            index="nkt_state",
            columns="tissue_code",
            values="mean_percent",
        )
        .reindex(
            index=PRIMARY_STATES,
            columns=[
                tissue
                for tissue in TISSUE_ORDER
                if tissue in tissue_summary[
                    "tissue_code"
                ].unique()
            ],
        )
    )

    figure_height = max(
        6,
        0.55 * len(plot_data.index),
    )

    fig, ax = plt.subplots(
        figsize=(9, figure_height)
    )

    image = ax.imshow(
        plot_data.to_numpy(),
        aspect="auto",
    )

    ax.set_xticks(
        np.arange(len(plot_data.columns))
    )
    ax.set_xticklabels(
        plot_data.columns,
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(len(plot_data.index))
    )
    ax.set_yticklabels(
        plot_data.index,
    )

    ax.set_xlabel("Tissue category")
    ax.set_ylabel("NK/T state")
    ax.set_title(
        "Mean sample-level NK/T state abundance (%)"
    )

    colorbar = fig.colorbar(
        image,
        ax=ax,
    )
    colorbar.set_label(
        "Mean percentage of NK/T cells"
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "gse179640_nkt_state_mean_proportion_heatmap.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_sample_boxplots(
    sample_proportions: pd.DataFrame,
) -> None:
    selected_states = [
        "NCAM1+ KLRC1+ NK",
        "FCGR3A+ FGFBP2+ NK",
        "TRDC+ XCL1+ innate-like T",
        "Interferon-responsive lymphocyte",
    ]

    tissues_present = [
        tissue
        for tissue in TISSUE_ORDER
        if tissue
        in sample_proportions["tissue_code"].unique()
    ]

    fig, axes = plt.subplots(
        nrows=2,
        ncols=2,
        figsize=(14, 10),
    )

    axes = axes.ravel()

    for ax, state in zip(
        axes,
        selected_states,
    ):
        subset = sample_proportions[
            sample_proportions["nkt_state"] == state
        ]

        data = [
            subset.loc[
                subset["tissue_code"] == tissue,
                "state_percent",
            ].to_numpy()
            for tissue in tissues_present
        ]

        ax.boxplot(
            data,
            tick_labels=tissues_present,
            showfliers=False,
        )

        for position, values in enumerate(
            data,
            start=1,
        ):
            jitter = np.linspace(
                -0.08,
                0.08,
                num=max(len(values), 1),
            )

            ax.scatter(
                np.full(len(values), position) + jitter,
                values,
                s=22,
            )

        ax.set_title(state)
        ax.set_ylabel("% of NK/T cells")
        ax.tick_params(
            axis="x",
            rotation=45,
        )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "gse179640_selected_nkt_state_sample_boxplots.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def main() -> None:
    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )
    METADATA_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("Loading clean NK/T object ...", flush=True)

    adata = sc.read_h5ad(INPUT)

    print(
        f"Input: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} HVGs"
    )

    sample_design = (
        adata.obs[
            [
                "sample_id",
                "donor_id",
                "tissue_code",
            ]
        ]
        .drop_duplicates()
        .sort_values(
            [
                "donor_id",
                "tissue_code",
                "sample_id",
            ]
        )
    )

    sample_design.to_csv(
        SAMPLE_DESIGN_OUTPUT,
        index=False,
    )

    print("\nSample design")
    print(
        sample_design
        .groupby(
            "tissue_code",
            observed=True,
        )
        .agg(
            n_samples=("sample_id", "nunique"),
            n_donors=("donor_id", "nunique"),
        )
        .reset_index()
        .to_string(index=False)
    )

    sample_proportions = make_sample_proportions(
        adata
    )

    sample_proportions.to_csv(
        SAMPLE_PROPORTIONS_OUTPUT,
        index=False,
    )

    donor_tissue_proportions = (
        sample_proportions
        .groupby(
            [
                "donor_id",
                "tissue_code",
                "nkt_state",
                "analysis_tier",
            ],
            observed=True,
        )
        .agg(
            state_percent=("state_percent", "mean"),
            n_samples=("sample_id", "nunique"),
        )
        .reset_index()
    )

    donor_tissue_proportions.to_csv(
        DONOR_TISSUE_PROPORTIONS_OUTPUT,
        index=False,
    )

    tissue_summary = make_tissue_summary(
        sample_proportions
    )

    tissue_summary.to_csv(
        TISSUE_SUMMARY_OUTPUT,
        index=False,
    )

    omnibus = run_omnibus_tests(
        sample_proportions
    )

    omnibus.to_csv(
        OMNIBUS_OUTPUT,
        index=False,
    )

    paired = run_paired_tests(
        sample_proportions
    )

    paired.to_csv(
        PAIRED_OUTPUT,
        index=False,
    )

    save_heatmap(
        tissue_summary
    )

    save_sample_boxplots(
        sample_proportions
    )

    print("\nOmnibus results sorted by adjusted p-value")
    print(
        omnibus
        .sort_values(
            "p_adj_bh",
            na_position="last",
        )
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.4g}",
        )
    )

    valid_paired = paired[
        paired["n_paired_donors"] >= 3
    ]

    print("\nPaired comparisons with at least three donors")
    print(
        valid_paired
        .sort_values(
            "p_adj_bh",
            na_position="last",
        )
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.4g}",
        )
    )

    print("\nCompleted successfully.")
    print(
        f"Saved sample-level proportions: "
        f"{SAMPLE_PROPORTIONS_OUTPUT}"
    )
    print(
        f"Saved donor-tissue proportions: "
        f"{DONOR_TISSUE_PROPORTIONS_OUTPUT}"
    )
    print(
        f"Saved tissue summaries: "
        f"{TISSUE_SUMMARY_OUTPUT}"
    )
    print(
        f"Saved omnibus tests: "
        f"{OMNIBUS_OUTPUT}"
    )
    print(
        f"Saved paired tests: "
        f"{PAIRED_OUTPUT}"
    )
    print(
        f"Saved figures under: "
        f"{RESULTS_DIR}"
    )


if __name__ == "__main__":
    main()
