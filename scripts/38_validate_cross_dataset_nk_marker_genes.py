#!/usr/bin/env python3

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scipy import sparse
from scipy.stats import mannwhitneyu
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "cross_dataset"
    / "hgsoc_endometriosis_nk_common_scored.h5ad"
)

OUTPUT_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "marker_validation"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "cross_dataset"
    / "marker_validation"
)

SAMPLE_OUTPUT = (
    OUTPUT_DIR
    / "nk_marker_expression_by_sample.csv"
)

GROUP_OUTPUT = (
    OUTPUT_DIR
    / "nk_marker_expression_by_group.csv"
)

PAIRWISE_OUTPUT = (
    OUTPUT_DIR
    / "nk_marker_pairwise_mannwhitney.csv"
)

EFFECT_OUTPUT = (
    OUTPUT_DIR
    / "nk_marker_effect_sizes.csv"
)

MIN_NK_CELLS = 50


GENE_PROGRAMMES = {
    "Cytotoxicity": [
        "NKG7",
        "GNLY",
        "PRF1",
        "GZMB",
        "GZMH",
        "CTSW",
        "FGFBP2",
    ],
    "Maturation": [
        "FCGR3A",
        "FGFBP2",
        "KLRF1",
        "KLRG1",
        "SPON2",
        "ZEB2",
        "PRF1",
    ],
    "Residency": [
        "ITGA1",
        "CD69",
        "CXCR6",
        "ZNF683",
        "KLRC1",
        "NCAM1",
        "XCL1",
        "XCL2",
    ],
}

GENE_ORDER = []
GENE_TO_PROGRAMME = {}

for programme, genes in GENE_PROGRAMMES.items():
    for gene in genes:
        if gene not in GENE_ORDER:
            GENE_ORDER.append(gene)

        GENE_TO_PROGRAMME.setdefault(
            gene,
            [],
        ).append(programme)


GROUP_ORDER = [
    "Endometriosis_Ctrl",
    "Endometriosis_EuE",
    "Endometriosis_EcO",
    "Endometriosis_EcP",
    "Endometriosis_EcPA",
    "HGSOC",
]


PRIMARY_COMPARISONS = [
    (
        "Endometriosis_EuE",
        "Endometriosis_EcP",
    ),
    (
        "Endometriosis_EuE",
        "HGSOC",
    ),
    (
        "Endometriosis_EcP",
        "HGSOC",
    ),
]


def prepare_directories() -> None:
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )


def load_data():
    print("Loading common-background NK object ...")

    adata = sc.read_h5ad(
        INPUT
    )

    missing = [
        gene
        for gene in GENE_ORDER
        if gene not in adata.var_names
    ]

    if missing:
        raise RuntimeError(
            "Marker genes missing: "
            + ", ".join(missing)
        )

    print(
        f"Input: {adata.n_obs:,} cells x "
        f"{adata.n_vars:,} genes"
    )

    print(
        f"Marker genes available: "
        f"{len(GENE_ORDER)} / {len(GENE_ORDER)}"
    )

    return adata


def extract_marker_matrix(
    adata,
) -> np.ndarray:
    matrix = adata[
        :,
        GENE_ORDER,
    ].X

    if sparse.issparse(matrix):
        matrix = matrix.toarray()

    return np.asarray(
        matrix,
        dtype=np.float32,
    )


def build_sample_table(
    adata,
    matrix,
) -> pd.DataFrame:
    obs = adata.obs.copy()

    required = [
        "sample_id",
        "donor_id",
        "dataset",
        "analysis_group",
        "tissue_code",
    ]

    for column in required:
        if column not in obs.columns:
            raise KeyError(
                f"Missing obs column: {column}"
            )

    sample_counts = (
        obs.groupby(
            [
                "dataset",
                "analysis_group",
                "sample_id",
                "donor_id",
                "tissue_code",
            ],
            observed=True,
        )
        .size()
        .rename("n_nk_cells")
        .reset_index()
    )

    records = []

    for row in sample_counts.itertuples():
        mask = (
            obs["sample_id"]
            .astype(str)
            .to_numpy()
            == str(row.sample_id)
        )

        subset = matrix[mask, :]

        if subset.shape[0] == 0:
            continue

        mean_expression = subset.mean(
            axis=0
        )

        fraction_expressing = (
            subset > 0
        ).mean(
            axis=0
        ) * 100

        for gene_index, gene in enumerate(
            GENE_ORDER
        ):
            records.append(
                {
                    "dataset":
                        row.dataset,
                    "analysis_group":
                        row.analysis_group,
                    "sample_id":
                        row.sample_id,
                    "donor_id":
                        row.donor_id,
                    "tissue_code":
                        row.tissue_code,
                    "n_nk_cells":
                        row.n_nk_cells,
                    "included_primary_analysis":
                        (
                            row.n_nk_cells
                            >= MIN_NK_CELLS
                            and row.analysis_group
                            != "Endometriosis_EcPA2"
                        ),
                    "gene":
                        gene,
                    "programme":
                        ";".join(
                            GENE_TO_PROGRAMME[
                                gene
                            ]
                        ),
                    "mean_log_expression":
                        float(
                            mean_expression[
                                gene_index
                            ]
                        ),
                    "fraction_expressing_percent":
                        float(
                            fraction_expressing[
                                gene_index
                            ]
                        ),
                }
            )

    return pd.DataFrame(records)


def build_group_summary(
    sample_table,
) -> pd.DataFrame:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    summary = (
        filtered.groupby(
            [
                "analysis_group",
                "gene",
                "programme",
            ],
            observed=True,
        )
        .agg(
            n_samples=(
                "sample_id",
                "nunique",
            ),
            median_mean_log_expression=(
                "mean_log_expression",
                "median",
            ),
            mean_mean_log_expression=(
                "mean_log_expression",
                "mean",
            ),
            sd_mean_log_expression=(
                "mean_log_expression",
                "std",
            ),
            median_fraction_expressing_percent=(
                "fraction_expressing_percent",
                "median",
            ),
            mean_fraction_expressing_percent=(
                "fraction_expressing_percent",
                "mean",
            ),
        )
        .reset_index()
    )

    return summary


def cliffs_delta(
    x,
    y,
) -> float:
    if len(x) == 0 or len(y) == 0:
        return np.nan

    greater = 0
    lower = 0

    for value in x:
        greater += np.sum(
            value > y
        )

        lower += np.sum(
            value < y
        )

    return (
        greater - lower
    ) / (
        len(x) * len(y)
    )


def adjust_bh(
    dataframe,
) -> pd.DataFrame:
    result = dataframe.copy()

    result["p_adj_bh"] = np.nan

    valid = result["p_value"].notna()

    if valid.any():
        result.loc[
            valid,
            "p_adj_bh",
        ] = multipletests(
            result.loc[
                valid,
                "p_value",
            ],
            method="fdr_bh",
        )[1]

    return result


def run_pairwise_tests(
    sample_table,
):
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    test_records = []
    effect_records = []

    for group_a, group_b in PRIMARY_COMPARISONS:
        for gene in GENE_ORDER:
            x = (
                filtered.loc[
                    (
                        filtered[
                            "analysis_group"
                        ]
                        == group_a
                    )
                    & (
                        filtered["gene"]
                        == gene
                    ),
                    "mean_log_expression",
                ]
                .dropna()
                .to_numpy()
            )

            y = (
                filtered.loc[
                    (
                        filtered[
                            "analysis_group"
                        ]
                        == group_b
                    )
                    & (
                        filtered["gene"]
                        == gene
                    ),
                    "mean_log_expression",
                ]
                .dropna()
                .to_numpy()
            )

            if (
                len(x) >= 2
                and len(y) >= 2
            ):
                test = mannwhitneyu(
                    x,
                    y,
                    alternative="two-sided",
                )

                statistic = float(
                    test.statistic
                )

                p_value = float(
                    test.pvalue
                )
            else:
                statistic = np.nan
                p_value = np.nan

            delta = cliffs_delta(
                x,
                y,
            )

            test_records.append(
                {
                    "group_a":
                        group_a,
                    "group_b":
                        group_b,
                    "gene":
                        gene,
                    "programme":
                        ";".join(
                            GENE_TO_PROGRAMME[
                                gene
                            ]
                        ),
                    "n_a":
                        len(x),
                    "n_b":
                        len(y),
                    "median_a":
                        np.median(x)
                        if len(x)
                        else np.nan,
                    "median_b":
                        np.median(y)
                        if len(y)
                        else np.nan,
                    "median_difference_a_minus_b":
                        (
                            np.median(x)
                            - np.median(y)
                        )
                        if len(x) and len(y)
                        else np.nan,
                    "mannwhitney_statistic":
                        statistic,
                    "p_value":
                        p_value,
                }
            )

            effect_records.append(
                {
                    "group_a":
                        group_a,
                    "group_b":
                        group_b,
                    "gene":
                        gene,
                    "programme":
                        ";".join(
                            GENE_TO_PROGRAMME[
                                gene
                            ]
                        ),
                    "cliffs_delta_a_vs_b":
                        delta,
                }
            )

    tests = pd.DataFrame(
        test_records
    )

    tests["p_adj_bh"] = np.nan

    for _, indices in tests.groupby(
        [
            "group_a",
            "group_b",
        ],
        observed=True,
    ).groups.items():
        indices = list(indices)

        valid_indices = [
            index
            for index in indices
            if pd.notna(
                tests.loc[index, "p_value"]
            )
        ]

        if valid_indices:
            tests.loc[
                valid_indices,
                "p_adj_bh",
            ] = multipletests(
                tests.loc[
                    valid_indices,
                    "p_value",
                ],
                method="fdr_bh",
            )[1]

    effects = pd.DataFrame(
        effect_records
    )

    return tests, effects


def save_group_expression_heatmap(
    group_summary,
) -> None:
    groups_present = [
        group
        for group in GROUP_ORDER
        if group
        in group_summary[
            "analysis_group"
        ].unique()
    ]

    matrix = np.full(
        (
            len(GENE_ORDER),
            len(groups_present),
        ),
        np.nan,
    )

    for i, gene in enumerate(
        GENE_ORDER
    ):
        for j, group in enumerate(
            groups_present
        ):
            values = group_summary.loc[
                (
                    group_summary["gene"]
                    == gene
                )
                & (
                    group_summary[
                        "analysis_group"
                    ]
                    == group
                ),
                "median_mean_log_expression",
            ]

            if len(values):
                matrix[i, j] = (
                    values.iloc[0]
                )

    matrix_z = (
        StandardScaler()
        .fit_transform(
            matrix.T
        )
        .T
    )

    fig, ax = plt.subplots(
        figsize=(11, 9)
    )

    image = ax.imshow(
        matrix_z,
        aspect="auto",
        vmin=-2.5,
        vmax=2.5,
    )

    ax.set_xticks(
        np.arange(
            len(groups_present)
        )
    )

    ax.set_xticklabels(
        [
            group.replace(
                "Endometriosis_",
                "",
            )
            for group in groups_present
        ],
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(
            len(GENE_ORDER)
        )
    )

    ax.set_yticklabels(
        GENE_ORDER
    )

    ax.set_title(
        "Sample-level NK marker expression"
    )

    fig.colorbar(
        image,
        ax=ax,
        label=(
            "Gene-wise standardised "
            "group median expression"
        ),
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "nk_marker_group_expression_heatmap.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_dotplot(
    group_summary,
) -> None:
    groups_present = [
        group
        for group in GROUP_ORDER
        if group
        in group_summary[
            "analysis_group"
        ].unique()
    ]

    expression_values = (
        group_summary[
            "median_mean_log_expression"
        ]
        .to_numpy()
    )

    expression_min = np.nanmin(
        expression_values
    )

    expression_max = np.nanmax(
        expression_values
    )

    fig, ax = plt.subplots(
        figsize=(11, 10)
    )

    for gene_index, gene in enumerate(
        GENE_ORDER
    ):
        for group_index, group in enumerate(
            groups_present
        ):
            row = group_summary[
                (
                    group_summary["gene"]
                    == gene
                )
                & (
                    group_summary[
                        "analysis_group"
                    ]
                    == group
                )
            ]

            if row.empty:
                continue

            expression = float(
                row[
                    "median_mean_log_expression"
                ].iloc[0]
            )

            fraction = float(
                row[
                    "median_fraction_expressing_percent"
                ].iloc[0]
            )

            if expression_max > expression_min:
                normalised_expression = (
                    expression
                    - expression_min
                ) / (
                    expression_max
                    - expression_min
                )
            else:
                normalised_expression = 0.5

            ax.scatter(
                group_index,
                gene_index,
                s=max(
                    8,
                    fraction * 3,
                ),
                c=[
                    normalised_expression
                ],
                vmin=0,
                vmax=1,
            )

    ax.set_xticks(
        np.arange(
            len(groups_present)
        )
    )

    ax.set_xticklabels(
        [
            group.replace(
                "Endometriosis_",
                "",
            )
            for group in groups_present
        ],
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(
            len(GENE_ORDER)
        )
    )

    ax.set_yticklabels(
        GENE_ORDER
    )

    ax.invert_yaxis()

    ax.set_title(
        "NK marker expression and prevalence"
    )

    ax.set_xlabel(
        "Tissue or disease context"
    )

    ax.set_ylabel(
        "Marker gene"
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "nk_marker_group_dotplot.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_effect_size_heatmap(
    effects,
) -> None:
    comparisons = [
        (
            "Endometriosis_EuE",
            "Endometriosis_EcP",
            "EuE vs EcP",
        ),
        (
            "Endometriosis_EuE",
            "HGSOC",
            "EuE vs HGSOC",
        ),
        (
            "Endometriosis_EcP",
            "HGSOC",
            "EcP vs HGSOC",
        ),
    ]

    matrix = np.full(
        (
            len(GENE_ORDER),
            len(comparisons),
        ),
        np.nan,
    )

    for gene_index, gene in enumerate(
        GENE_ORDER
    ):
        for comparison_index, (
            group_a,
            group_b,
            _,
        ) in enumerate(comparisons):
            values = effects.loc[
                (
                    effects["group_a"]
                    == group_a
                )
                & (
                    effects["group_b"]
                    == group_b
                )
                & (
                    effects["gene"]
                    == gene
                ),
                "cliffs_delta_a_vs_b",
            ]

            if len(values):
                matrix[
                    gene_index,
                    comparison_index,
                ] = values.iloc[0]

    fig, ax = plt.subplots(
        figsize=(8, 10)
    )

    image = ax.imshow(
        matrix,
        aspect="auto",
        vmin=-1,
        vmax=1,
    )

    ax.set_xticks(
        np.arange(
            len(comparisons)
        )
    )

    ax.set_xticklabels(
        [
            label
            for _, _, label
            in comparisons
        ],
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(
            len(GENE_ORDER)
        )
    )

    ax.set_yticklabels(
        GENE_ORDER
    )

    ax.set_title(
        "Gene-level effect sizes"
    )

    fig.colorbar(
        image,
        ax=ax,
        label=(
            "Cliff's delta\n"
            "positive = higher in first group"
        ),
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "nk_marker_effect_size_heatmap.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def main() -> None:
    prepare_directories()

    adata = load_data()

    matrix = extract_marker_matrix(
        adata
    )

    sample_table = build_sample_table(
        adata,
        matrix,
    )

    sample_table.to_csv(
        SAMPLE_OUTPUT,
        index=False,
    )

    group_summary = build_group_summary(
        sample_table
    )

    group_summary.to_csv(
        GROUP_OUTPUT,
        index=False,
    )

    pairwise, effects = (
        run_pairwise_tests(
            sample_table
        )
    )

    pairwise.to_csv(
        PAIRWISE_OUTPUT,
        index=False,
    )

    effects.to_csv(
        EFFECT_OUTPUT,
        index=False,
    )

    save_group_expression_heatmap(
        group_summary
    )

    save_dotplot(
        group_summary
    )

    save_effect_size_heatmap(
        effects
    )

    print("\nIncluded sample design")

    print(
        sample_table[
            sample_table[
                "included_primary_analysis"
            ]
        ]
        .drop_duplicates(
            [
                "analysis_group",
                "sample_id",
            ]
        )
        .groupby(
            "analysis_group",
            observed=True,
        )
        .agg(
            n_samples=(
                "sample_id",
                "nunique",
            ),
            median_nk_cells=(
                "n_nk_cells",
                "median",
            ),
        )
        .reset_index()
        .to_string(
            index=False
        )
    )

    print(
        "\nGene-level comparisons "
        "with raw p < 0.05"
    )

    significant_raw = (
        pairwise[
            pairwise["p_value"]
            < 0.05
        ]
        .sort_values(
            [
                "group_a",
                "group_b",
                "p_value",
            ]
        )
    )

    if significant_raw.empty:
        print(
            "No gene-level comparison "
            "had raw p < 0.05."
        )
    else:
        print(
            significant_raw.to_string(
                index=False,
                float_format=lambda value:
                    f"{value:.4g}",
            )
        )

    print(
        "\nGene-level comparisons "
        "with BH-adjusted p < 0.10"
    )

    significant_fdr = (
        pairwise[
            pairwise["p_adj_bh"]
            < 0.10
        ]
        .sort_values(
            [
                "group_a",
                "group_b",
                "p_adj_bh",
            ]
        )
    )

    if significant_fdr.empty:
        print(
            "No gene-level comparison "
            "had BH-adjusted p < 0.10."
        )
    else:
        print(
            significant_fdr.to_string(
                index=False,
                float_format=lambda value:
                    f"{value:.4g}",
            )
        )

    print("\nCompleted successfully.")
    print(f"Sample table: {SAMPLE_OUTPUT}")
    print(f"Group summary: {GROUP_OUTPUT}")
    print(f"Pairwise tests: {PAIRWISE_OUTPUT}")
    print(f"Effect sizes: {EFFECT_OUTPUT}")
    print(f"Figures: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
