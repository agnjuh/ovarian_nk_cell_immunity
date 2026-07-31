#!/usr/bin/env python3

from itertools import combinations
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import (
    kruskal,
    mannwhitneyu,
    wilcoxon,
)
from statsmodels.stats.multitest import multipletests


PROJECT = Path(__file__).resolve().parents[1]

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "nk"
    / "GSE179640"
    / "statistics"
)

RATIO_INPUT = (
    METADATA_DIR
    / "gse179640_nk_maturation_ratio_by_sample.csv"
)

SCORE_INPUT = (
    METADATA_DIR
    / "gse179640_nk_signature_scores_by_sample.csv"
)

FILTERED_SAMPLE_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_sample_level_filtered.csv"
)

OMNIBUS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_sample_level_kruskal_wallis.csv"
)

PAIRWISE_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_sample_level_pairwise_mannwhitney.csv"
)

PAIRED_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_sample_level_paired_wilcoxon.csv"
)

GROUP_SUMMARY_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_sample_level_group_summary.csv"
)

MIN_NK_CELLS = 50

TISSUE_ORDER = [
    "Ctrl",
    "EuE",
    "EcO",
    "EcP",
    "EcPA",
    "EcPA2",
]

ANALYSIS_TISSUES = [
    "Ctrl",
    "EuE",
    "EcO",
    "EcP",
    "EcPA",
]

METRICS = {
    "log2_mature_to_resident_ratio":
        "NK maturation balance",
    "resident_like_percent":
        "Resident-like NK percentage",
    "mature_cytotoxic_percent":
        "Mature cytotoxic NK percentage",
    "nk_cytotoxicity_score":
        "NK cytotoxicity score",
    "nk_maturation_score":
        "NK maturation score",
    "nk_residency_score":
        "NK residency score",
    "nk_interferon_score":
        "NK interferon score",
}


def bh_adjust(
    dataframe: pd.DataFrame,
    pvalue_column: str,
) -> pd.DataFrame:
    result = dataframe.copy()
    result["p_adj_bh"] = np.nan

    valid = result[pvalue_column].notna()

    if valid.any():
        result.loc[valid, "p_adj_bh"] = multipletests(
            result.loc[valid, pvalue_column],
            method="fdr_bh",
        )[1]

    return result


def safe_kruskal(
    groups: list[np.ndarray],
) -> tuple[float, float]:
    valid = [
        values
        for values in groups
        if len(values) >= 2
    ]

    if len(valid) < 2:
        return np.nan, np.nan

    combined = np.concatenate(valid)

    if np.allclose(combined, combined[0]):
        return np.nan, np.nan

    try:
        result = kruskal(*valid)
        return (
            float(result.statistic),
            float(result.pvalue),
        )
    except ValueError:
        return np.nan, np.nan


def safe_mannwhitney(
    x: np.ndarray,
    y: np.ndarray,
) -> tuple[float, float]:
    if len(x) < 2 or len(y) < 2:
        return np.nan, np.nan

    try:
        result = mannwhitneyu(
            x,
            y,
            alternative="two-sided",
        )
        return (
            float(result.statistic),
            float(result.pvalue),
        )
    except ValueError:
        return np.nan, np.nan


def safe_wilcoxon(
    x: np.ndarray,
    y: np.ndarray,
) -> tuple[float, float]:
    if len(x) < 3:
        return np.nan, np.nan

    difference = x - y

    if np.allclose(difference, 0):
        return 0.0, 1.0

    try:
        result = wilcoxon(
            x,
            y,
            alternative="two-sided",
            zero_method="wilcox",
        )
        return (
            float(result.statistic),
            float(result.pvalue),
        )
    except ValueError:
        return np.nan, np.nan


def load_and_merge() -> pd.DataFrame:
    ratio = pd.read_csv(RATIO_INPUT)
    scores = pd.read_csv(SCORE_INPUT)

    required_keys = [
        "sample_id",
        "donor_id",
        "tissue_code",
    ]

    merged = ratio.merge(
        scores,
        on=required_keys,
        how="inner",
        suffixes=(
            "_ratio",
            "_score",
        ),
        validate="one_to_one",
    )

    if "n_nk_cells_ratio" in merged.columns:
        merged["n_nk_cells"] = merged[
            "n_nk_cells_ratio"
        ]
    elif "n_nk_cells" not in merged.columns:
        raise KeyError(
            "No n_nk_cells column found after merging."
        )

    for metric in METRICS:
        if metric not in merged.columns:
            raise KeyError(
                f"Missing metric: {metric}"
            )

    return merged


def make_group_summary(
    filtered: pd.DataFrame,
) -> pd.DataFrame:
    records = []

    for metric in METRICS:
        for tissue in TISSUE_ORDER:
            values = (
                filtered.loc[
                    filtered["tissue_code"] == tissue,
                    metric,
                ]
                .dropna()
            )

            if len(values) == 0:
                continue

            records.append(
                {
                    "metric": metric,
                    "metric_label": METRICS[metric],
                    "tissue_code": tissue,
                    "n_samples": len(values),
                    "mean": values.mean(),
                    "median": values.median(),
                    "sd": values.std(),
                    "minimum": values.min(),
                    "maximum": values.max(),
                }
            )

    return pd.DataFrame(records)


def run_omnibus_tests(
    filtered: pd.DataFrame,
) -> pd.DataFrame:
    records = []

    for metric in METRICS:
        groups = []
        tissues_used = []

        for tissue in ANALYSIS_TISSUES:
            values = (
                filtered.loc[
                    filtered["tissue_code"] == tissue,
                    metric,
                ]
                .dropna()
                .to_numpy()
            )

            if len(values) >= 2:
                groups.append(values)
                tissues_used.append(tissue)

        statistic, pvalue = safe_kruskal(
            groups
        )

        records.append(
            {
                "metric": metric,
                "metric_label": METRICS[metric],
                "n_tissues": len(groups),
                "tissues_used": ";".join(tissues_used),
                "n_samples": sum(
                    len(group)
                    for group in groups
                ),
                "kruskal_statistic": statistic,
                "p_value": pvalue,
            }
        )

    return bh_adjust(
        pd.DataFrame(records),
        "p_value",
    )


def run_pairwise_tests(
    filtered: pd.DataFrame,
) -> pd.DataFrame:
    records = []

    tissues_present = [
        tissue
        for tissue in ANALYSIS_TISSUES
        if tissue in filtered["tissue_code"].unique()
    ]

    for metric in METRICS:
        for tissue_a, tissue_b in combinations(
            tissues_present,
            2,
        ):
            x = (
                filtered.loc[
                    filtered["tissue_code"] == tissue_a,
                    metric,
                ]
                .dropna()
                .to_numpy()
            )

            y = (
                filtered.loc[
                    filtered["tissue_code"] == tissue_b,
                    metric,
                ]
                .dropna()
                .to_numpy()
            )

            statistic, pvalue = safe_mannwhitney(
                x,
                y,
            )

            records.append(
                {
                    "metric": metric,
                    "metric_label": METRICS[metric],
                    "tissue_a": tissue_a,
                    "tissue_b": tissue_b,
                    "n_a": len(x),
                    "n_b": len(y),
                    "median_a": (
                        np.median(x)
                        if len(x)
                        else np.nan
                    ),
                    "median_b": (
                        np.median(y)
                        if len(y)
                        else np.nan
                    ),
                    "median_difference_a_minus_b": (
                        np.median(x) - np.median(y)
                        if len(x) and len(y)
                        else np.nan
                    ),
                    "mannwhitney_statistic": statistic,
                    "p_value": pvalue,
                }
            )

    result = pd.DataFrame(records)

    return bh_adjust(
        result,
        "p_value",
    )


def run_paired_tests(
    filtered: pd.DataFrame,
) -> pd.DataFrame:
    comparisons = [
        ("EuE", "EcP"),
        ("EuE", "EcPA"),
        ("EcP", "EcPA"),
    ]

    records = []

    for metric in METRICS:
        for tissue_a, tissue_b in comparisons:
            a = (
                filtered.loc[
                    filtered["tissue_code"] == tissue_a,
                    [
                        "donor_id",
                        metric,
                    ],
                ]
                .rename(
                    columns={
                        metric: "value_a",
                    }
                )
            )

            b = (
                filtered.loc[
                    filtered["tissue_code"] == tissue_b,
                    [
                        "donor_id",
                        metric,
                    ],
                ]
                .rename(
                    columns={
                        metric: "value_b",
                    }
                )
            )

            paired = a.merge(
                b,
                on="donor_id",
                how="inner",
            )

            statistic, pvalue = safe_wilcoxon(
                paired["value_a"].to_numpy(),
                paired["value_b"].to_numpy(),
            )

            records.append(
                {
                    "metric": metric,
                    "metric_label": METRICS[metric],
                    "tissue_a": tissue_a,
                    "tissue_b": tissue_b,
                    "n_paired_donors": len(paired),
                    "median_a": (
                        paired["value_a"].median()
                        if len(paired)
                        else np.nan
                    ),
                    "median_b": (
                        paired["value_b"].median()
                        if len(paired)
                        else np.nan
                    ),
                    "median_paired_difference_a_minus_b": (
                        (
                            paired["value_a"]
                            - paired["value_b"]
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


def save_filtered_ratio_plot(
    filtered: pd.DataFrame,
) -> None:
    tissues_present = [
        tissue
        for tissue in TISSUE_ORDER
        if tissue in filtered["tissue_code"].unique()
    ]

    data = [
        filtered.loc[
            filtered["tissue_code"] == tissue,
            "log2_mature_to_resident_ratio",
        ].to_numpy()
        for tissue in tissues_present
    ]

    fig, ax = plt.subplots(
        figsize=(10, 6)
    )

    ax.boxplot(
        data,
        tick_labels=tissues_present,
        showfliers=False,
    )

    for position, values in enumerate(
        data,
        start=1,
    ):
        if len(values) == 0:
            continue

        jitter = np.linspace(
            -0.08,
            0.08,
            num=len(values),
        )

        ax.scatter(
            np.full(len(values), position)
            + jitter,
            values,
            s=38,
        )

    ax.axhline(
        0,
        linestyle="--",
        linewidth=1,
    )

    ax.set_xlabel("Tissue category")
    ax.set_ylabel(
        "log2(mature cytotoxic NK / resident-like NK)"
    )

    ax.set_title(
        f"NK maturation balance "
        f"(samples with ≥{MIN_NK_CELLS} NK cells)"
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "gse179640_nk_maturation_balance_filtered.png"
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

    print("Loading NK sample-level tables ...")

    merged = load_and_merge()

    print(
        f"All samples: {len(merged)}"
    )

    filtered = merged[
        merged["n_nk_cells"] >= MIN_NK_CELLS
    ].copy()

    print(
        f"Samples retained with ≥{MIN_NK_CELLS} "
        f"NK cells: {len(filtered)}"
    )

    print(
        f"Samples excluded: "
        f"{len(merged) - len(filtered)}"
    )

    filtered.to_csv(
        FILTERED_SAMPLE_OUTPUT,
        index=False,
    )

    print("\nRetained sample design")
    print(
        filtered
        .groupby(
            "tissue_code",
            observed=True,
        )
        .agg(
            n_samples=("sample_id", "nunique"),
            n_donors=("donor_id", "nunique"),
            median_nk_cells=("n_nk_cells", "median"),
            minimum_nk_cells=("n_nk_cells", "min"),
        )
        .reset_index()
        .to_string(index=False)
    )

    group_summary = make_group_summary(
        filtered
    )

    group_summary.to_csv(
        GROUP_SUMMARY_OUTPUT,
        index=False,
    )

    omnibus = run_omnibus_tests(
        filtered
    )

    omnibus.to_csv(
        OMNIBUS_OUTPUT,
        index=False,
    )

    pairwise = run_pairwise_tests(
        filtered
    )

    pairwise.to_csv(
        PAIRWISE_OUTPUT,
        index=False,
    )

    paired = run_paired_tests(
        filtered
    )

    paired.to_csv(
        PAIRED_OUTPUT,
        index=False,
    )

    save_filtered_ratio_plot(
        filtered
    )

    print("\nOmnibus tests")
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

    print("\nPairwise tests with raw p < 0.10")
    print(
        pairwise[
            pairwise["p_value"] < 0.10
        ]
        .sort_values("p_value")
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.4g}",
        )
    )

    print(
        "\nPaired tests with at least three donors"
    )

    print(
        paired[
            paired["n_paired_donors"] >= 3
        ]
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
        f"Saved filtered samples: "
        f"{FILTERED_SAMPLE_OUTPUT}"
    )
    print(
        f"Saved group summary: "
        f"{GROUP_SUMMARY_OUTPUT}"
    )
    print(
        f"Saved omnibus tests: "
        f"{OMNIBUS_OUTPUT}"
    )
    print(
        f"Saved pairwise tests: "
        f"{PAIRWISE_OUTPUT}"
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
