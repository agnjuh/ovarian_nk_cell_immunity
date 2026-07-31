#!/usr/bin/env python3

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scipy.stats import kruskal, mannwhitneyu
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests


PROJECT = Path(__file__).resolve().parents[1]

OVARIAN_INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "gse318490_nk_programs.h5ad"
)

ENDOMETRIOSIS_INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_nk_only_scored.h5ad"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "cross_dataset"
)

CELL_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_nk_scores_by_cell.csv"
)

SAMPLE_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_nk_scores_by_sample.csv"
)

GROUP_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_nk_scores_by_group.csv"
)

GENE_AVAILABILITY_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_signature_gene_availability.csv"
)

OMNIBUS_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_kruskal_wallis.csv"
)

PAIRWISE_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_pairwise_mannwhitney.csv"
)

EFFECT_SIZE_OUTPUT = (
    METADATA_DIR
    / "hgsoc_endometriosis_effect_sizes.csv"
)


RANDOM_STATE = 42
MIN_NK_CELLS = 50

SIGNATURES = {
    "nk_cytotoxicity_score": [
        "NKG7",
        "GNLY",
        "PRF1",
        "GZMB",
        "GZMH",
        "CTSW",
        "FGFBP2",
    ],
    "nk_maturation_score": [
        "FCGR3A",
        "FGFBP2",
        "KLRF1",
        "KLRG1",
        "SPON2",
        "ZEB2",
        "PRF1",
    ],
    "nk_residency_score": [
        "ITGA1",
        "CD69",
        "CXCR6",
        "ZNF683",
        "KLRC1",
        "NCAM1",
        "XCL1",
        "XCL2",
    ],
    "nk_interferon_score": [
        "ISG15",
        "IFI6",
        "IFIT1",
        "IFIT2",
        "IFIT3",
        "MX1",
        "MX2",
        "OAS1",
        "OAS2",
        "OAS3",
        "RSAD2",
    ],
}

SCORE_COLUMNS = list(SIGNATURES)

GROUP_ORDER = [
    "Endometriosis_Ctrl",
    "Endometriosis_EuE",
    "Endometriosis_EcO",
    "Endometriosis_EcP",
    "Endometriosis_EcPA",
    "HGSOC",
]

PRIMARY_COMPARISONS = [
    ("Endometriosis_Ctrl", "HGSOC"),
    ("Endometriosis_EuE", "HGSOC"),
    ("Endometriosis_EcO", "HGSOC"),
    ("Endometriosis_EcP", "HGSOC"),
    ("Endometriosis_EcPA", "HGSOC"),
]


def prepare_directories() -> None:
    METADATA_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )


def score_signatures(
    adata,
    dataset_name: str,
) -> pd.DataFrame:
    records = []

    for score_name, genes in SIGNATURES.items():
        available = [
            gene
            for gene in genes
            if gene in adata.var_names
        ]

        missing = sorted(
            set(genes) - set(available)
        )

        if len(available) < 3:
            raise RuntimeError(
                f"{dataset_name}: too few genes available "
                f"for {score_name}: {available}"
            )

        sc.tl.score_genes(
            adata,
            gene_list=available,
            score_name=score_name,
            ctrl_size=min(
                50,
                max(10, len(available) * 5),
            ),
            random_state=RANDOM_STATE,
            use_raw=False,
        )

        records.append(
            {
                "dataset": dataset_name,
                "score_name": score_name,
                "n_genes_requested": len(genes),
                "n_genes_used": len(available),
                "genes_used": ";".join(available),
                "genes_missing": ";".join(missing),
            }
        )

        print(
            f"{dataset_name}: {score_name}: "
            f"{len(available)} / {len(genes)} genes"
        )

    return pd.DataFrame(records)


def prepare_ovarian():
    print("Loading ovarian cancer NK object ...")

    adata = sc.read_h5ad(
        OVARIAN_INPUT
    )

    adata.var_names_make_unique()

    availability = score_signatures(
        adata,
        "HGSOC",
    )

    adata.obs["dataset"] = "HGSOC"
    adata.obs["disease_context"] = "HGSOC"
    adata.obs["tissue_code"] = "HGSOC"
    adata.obs["analysis_group"] = "HGSOC"
    adata.obs["donor_id"] = adata.obs[
        "sample_id"
    ].astype(str)

    adata.obs["common_nk_state"] = (
        adata.obs["lymphoid_cell_type"]
        .astype(str)
        .map(
            {
                "FCGR3A_FGFBP2_NK":
                    "Mature cytotoxic NK",
                "KIR_NK":
                    "KIR-enriched NK",
            }
        )
        .fillna("Other NK")
    )

    return adata, availability


def prepare_endometriosis():
    print("Loading endometriosis NK object ...")

    adata = sc.read_h5ad(
        ENDOMETRIOSIS_INPUT
    )

    adata.var_names_make_unique()

    availability = score_signatures(
        adata,
        "Endometriosis",
    )

    adata.obs["dataset"] = "Endometriosis"
    adata.obs["disease_context"] = (
        "Endometriosis"
    )

    adata.obs["analysis_group"] = (
        "Endometriosis_"
        + adata.obs["tissue_code"].astype(str)
    )

    state_mapping = {
        "NCAM1+ KLRC1+ NK":
            "Resident-like NK",
        "FCGR3A+ FGFBP2+ NK":
            "Mature cytotoxic NK",
        "KLRG1+ FGFBP2+ cytotoxic lymphocyte":
            "Mature cytotoxic NK",
        "Mitochondrial-high NK":
            "Stress-associated NK",
    }

    adata.obs["common_nk_state"] = (
        adata.obs["nkt_state"]
        .astype(str)
        .map(state_mapping)
        .fillna("Other NK")
    )

    return adata, availability


def build_cell_table(
    ovarian,
    endometriosis,
) -> pd.DataFrame:
    ovarian_columns = [
        "sample_id",
        "donor_id",
        "dataset",
        "disease_context",
        "tissue_code",
        "analysis_group",
        "common_nk_state",
    ] + SCORE_COLUMNS

    endometriosis_columns = (
        ovarian_columns
    )

    ovarian_table = (
        ovarian.obs[
            ovarian_columns
        ]
        .copy()
        .reset_index()
        .rename(
            columns={
                "index": "cell_id",
            }
        )
    )

    endometriosis_table = (
        endometriosis.obs[
            endometriosis_columns
        ]
        .copy()
        .reset_index()
        .rename(
            columns={
                "index": "cell_id",
            }
        )
    )

    table = pd.concat(
        [
            ovarian_table,
            endometriosis_table,
        ],
        ignore_index=True,
    )

    return table


def build_sample_table(
    cell_table: pd.DataFrame,
) -> pd.DataFrame:
    sample_table = (
        cell_table
        .groupby(
            [
                "dataset",
                "disease_context",
                "analysis_group",
                "sample_id",
                "donor_id",
                "tissue_code",
            ],
            observed=True,
        )
        .agg(
            n_nk_cells=(
                "common_nk_state",
                "size",
            ),
            **{
                score_name: (
                    score_name,
                    "mean",
                )
                for score_name in SCORE_COLUMNS
            },
        )
        .reset_index()
    )

    sample_table["included_primary_analysis"] = (
        sample_table["n_nk_cells"]
        >= MIN_NK_CELLS
    )

    sample_table.loc[
        sample_table["analysis_group"]
        == "Endometriosis_EcPA2",
        "included_primary_analysis",
    ] = False

    return sample_table


def build_group_summary(
    sample_table: pd.DataFrame,
) -> pd.DataFrame:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    records = []

    for group in GROUP_ORDER:
        group_data = filtered[
            filtered["analysis_group"]
            == group
        ]

        if group_data.empty:
            continue

        for score_name in SCORE_COLUMNS:
            values = (
                group_data[score_name]
                .dropna()
            )

            records.append(
                {
                    "analysis_group": group,
                    "score_name": score_name,
                    "n_samples": len(values),
                    "median": values.median(),
                    "mean": values.mean(),
                    "sd": values.std(),
                    "minimum": values.min(),
                    "maximum": values.max(),
                }
            )

    return pd.DataFrame(records)


def bh_adjust(
    dataframe: pd.DataFrame,
    p_column: str,
) -> pd.DataFrame:
    result = dataframe.copy()

    result["p_adj_bh"] = np.nan

    valid = result[p_column].notna()

    if valid.any():
        result.loc[
            valid,
            "p_adj_bh",
        ] = multipletests(
            result.loc[
                valid,
                p_column,
            ],
            method="fdr_bh",
        )[1]

    return result


def run_omnibus_tests(
    sample_table: pd.DataFrame,
) -> pd.DataFrame:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    records = []

    for score_name in SCORE_COLUMNS:
        groups = []
        groups_used = []

        for group in GROUP_ORDER:
            values = (
                filtered.loc[
                    filtered["analysis_group"]
                    == group,
                    score_name,
                ]
                .dropna()
                .to_numpy()
            )

            if len(values) >= 2:
                groups.append(values)
                groups_used.append(group)

        if len(groups) >= 2:
            result = kruskal(*groups)

            statistic = float(
                result.statistic
            )
            p_value = float(
                result.pvalue
            )
        else:
            statistic = np.nan
            p_value = np.nan

        records.append(
            {
                "score_name": score_name,
                "n_groups": len(groups),
                "groups_used": ";".join(
                    groups_used
                ),
                "n_samples": sum(
                    len(group)
                    for group in groups
                ),
                "kruskal_statistic": statistic,
                "p_value": p_value,
            }
        )

    return bh_adjust(
        pd.DataFrame(records),
        "p_value",
    )


def cliffs_delta(
    x: np.ndarray,
    y: np.ndarray,
) -> float:
    if len(x) == 0 or len(y) == 0:
        return np.nan

    greater = 0
    lower = 0

    for value_x in x:
        greater += np.sum(value_x > y)
        lower += np.sum(value_x < y)

    return (
        greater - lower
    ) / (
        len(x) * len(y)
    )


def run_pairwise_tests(
    sample_table: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    test_records = []
    effect_records = []

    for group_a, group_b in PRIMARY_COMPARISONS:
        for score_name in SCORE_COLUMNS:
            x = (
                filtered.loc[
                    filtered["analysis_group"]
                    == group_a,
                    score_name,
                ]
                .dropna()
                .to_numpy()
            )

            y = (
                filtered.loc[
                    filtered["analysis_group"]
                    == group_b,
                    score_name,
                ]
                .dropna()
                .to_numpy()
            )

            if len(x) >= 2 and len(y) >= 2:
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
                    "group_a": group_a,
                    "group_b": group_b,
                    "score_name": score_name,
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
                        np.median(x)
                        - np.median(y)
                        if len(x) and len(y)
                        else np.nan
                    ),
                    "mannwhitney_statistic":
                        statistic,
                    "p_value": p_value,
                }
            )

            effect_records.append(
                {
                    "group_a": group_a,
                    "group_b": group_b,
                    "score_name": score_name,
                    "cliffs_delta_a_vs_b": delta,
                }
            )

    pairwise = bh_adjust(
        pd.DataFrame(test_records),
        "p_value",
    )

    effects = pd.DataFrame(
        effect_records
    )

    return pairwise, effects


def save_signature_boxplots(
    sample_table: pd.DataFrame,
) -> None:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    fig, axes = plt.subplots(
        nrows=2,
        ncols=2,
        figsize=(16, 11),
    )

    axes = axes.ravel()

    groups_present = [
        group
        for group in GROUP_ORDER
        if group
        in filtered[
            "analysis_group"
        ].unique()
    ]

    for ax, score_name in zip(
        axes,
        SCORE_COLUMNS,
    ):
        values_by_group = [
            filtered.loc[
                filtered["analysis_group"]
                == group,
                score_name,
            ].to_numpy()
            for group in groups_present
        ]

        ax.boxplot(
            values_by_group,
            tick_labels=groups_present,
            showfliers=False,
        )

        for position, values in enumerate(
            values_by_group,
            start=1,
        ):
            if len(values) == 0:
                continue

            jitter = np.linspace(
                -0.08,
                0.08,
                len(values),
            )

            ax.scatter(
                np.full(
                    len(values),
                    position,
                )
                + jitter,
                values,
                s=32,
            )

        ax.set_title(
            score_name.replace(
                "_",
                " ",
            )
        )

        ax.tick_params(
            axis="x",
            rotation=45,
        )

        ax.set_ylabel(
            "Mean sample score"
        )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "hgsoc_endometriosis_nk_signature_boxplots.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_sample_heatmap(
    sample_table: pd.DataFrame,
) -> None:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    filtered["group_order"] = (
        filtered["analysis_group"]
        .map(
            {
                group: index
                for index, group
                in enumerate(
                    GROUP_ORDER
                )
            }
        )
    )

    filtered = filtered.sort_values(
        [
            "group_order",
            "sample_id",
        ]
    )

    matrix = (
        filtered[SCORE_COLUMNS]
        .to_numpy()
    )

    matrix_z = StandardScaler().fit_transform(
        matrix
    )

    fig, ax = plt.subplots(
        figsize=(
            10,
            max(
                7,
                len(filtered) * 0.28,
            ),
        )
    )

    image = ax.imshow(
        matrix_z,
        aspect="auto",
    )

    ax.set_xticks(
        np.arange(
            len(SCORE_COLUMNS)
        )
    )

    ax.set_xticklabels(
        [
            name.replace(
                "nk_",
                "",
            ).replace(
                "_score",
                "",
            ).replace(
                "_",
                " ",
            )
            for name in SCORE_COLUMNS
        ],
        rotation=45,
        ha="right",
    )

    labels = [
        f"{row.analysis_group} | "
        f"{row.sample_id}"
        for row in filtered.itertuples()
    ]

    ax.set_yticks(
        np.arange(
            len(labels)
        )
    )

    ax.set_yticklabels(
        labels,
        fontsize=7,
    )

    ax.set_title(
        "Sample-level NK functional programmes"
    )

    fig.colorbar(
        image,
        ax=ax,
        label="Standardised sample score",
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "hgsoc_endometriosis_nk_sample_heatmap.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_sample_pca(
    sample_table: pd.DataFrame,
) -> None:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    matrix = (
        filtered[SCORE_COLUMNS]
        .to_numpy()
    )

    matrix_z = StandardScaler().fit_transform(
        matrix
    )

    pca = PCA(
        n_components=2,
        random_state=RANDOM_STATE,
    )

    coordinates = pca.fit_transform(
        matrix_z
    )

    filtered["PC1"] = coordinates[:, 0]
    filtered["PC2"] = coordinates[:, 1]

    fig, ax = plt.subplots(
        figsize=(10, 7)
    )

    for group in GROUP_ORDER:
        subset = filtered[
            filtered["analysis_group"]
            == group
        ]

        if subset.empty:
            continue

        ax.scatter(
            subset["PC1"],
            subset["PC2"],
            s=70,
            label=group,
        )

    for row in filtered.itertuples():
        ax.annotate(
            str(row.sample_id),
            (
                row.PC1,
                row.PC2,
            ),
            fontsize=6,
            alpha=0.75,
        )

    variance = (
        pca.explained_variance_ratio_
        * 100
    )

    ax.set_xlabel(
        f"PC1 ({variance[0]:.1f}%)"
    )

    ax.set_ylabel(
        f"PC2 ({variance[1]:.1f}%)"
    )

    ax.set_title(
        "Sample-level NK functional programme PCA"
    )

    ax.legend(
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "hgsoc_endometriosis_nk_sample_pca.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_effect_size_plot(
    effects: pd.DataFrame,
) -> None:
    plot_data = effects.copy()

    plot_data["comparison"] = (
        plot_data["group_a"]
        .str.replace(
            "Endometriosis_",
            "",
            regex=False,
        )
        + " vs HGSOC"
    )

    comparisons = [
        comparison
        for comparison in [
            "Ctrl vs HGSOC",
            "EuE vs HGSOC",
            "EcO vs HGSOC",
            "EcP vs HGSOC",
            "EcPA vs HGSOC",
        ]
        if comparison
        in plot_data["comparison"].unique()
    ]

    scores = SCORE_COLUMNS

    matrix = np.full(
        (
            len(comparisons),
            len(scores),
        ),
        np.nan,
    )

    for i, comparison in enumerate(
        comparisons
    ):
        for j, score_name in enumerate(
            scores
        ):
            values = plot_data.loc[
                (
                    plot_data["comparison"]
                    == comparison
                )
                & (
                    plot_data["score_name"]
                    == score_name
                ),
                "cliffs_delta_a_vs_b",
            ]

            if len(values):
                matrix[i, j] = (
                    values.iloc[0]
                )

    fig, ax = plt.subplots(
        figsize=(10, 6)
    )

    image = ax.imshow(
        matrix,
        aspect="auto",
        vmin=-1,
        vmax=1,
    )

    ax.set_xticks(
        np.arange(
            len(scores)
        )
    )

    ax.set_xticklabels(
        [
            score.replace(
                "nk_",
                "",
            ).replace(
                "_score",
                "",
            ).replace(
                "_",
                " ",
            )
            for score in scores
        ],
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(
            len(comparisons)
        )
    )

    ax.set_yticklabels(
        comparisons
    )

    ax.set_title(
        "Effect sizes relative to HGSOC"
    )

    fig.colorbar(
        image,
        ax=ax,
        label=(
            "Cliff's delta\n"
            "positive = higher in endometriosis group"
        ),
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "hgsoc_endometriosis_nk_effect_sizes.png"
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

    ovarian, ovarian_availability = (
        prepare_ovarian()
    )

    (
        endometriosis,
        endometriosis_availability,
    ) = prepare_endometriosis()

    availability = pd.concat(
        [
            ovarian_availability,
            endometriosis_availability,
        ],
        ignore_index=True,
    )

    availability.to_csv(
        GENE_AVAILABILITY_OUTPUT,
        index=False,
    )

    cell_table = build_cell_table(
        ovarian,
        endometriosis,
    )

    cell_table.to_csv(
        CELL_OUTPUT,
        index=False,
    )

    sample_table = build_sample_table(
        cell_table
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

    omnibus = run_omnibus_tests(
        sample_table
    )

    omnibus.to_csv(
        OMNIBUS_OUTPUT,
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
        EFFECT_SIZE_OUTPUT,
        index=False,
    )

    save_signature_boxplots(
        sample_table
    )

    save_sample_heatmap(
        sample_table
    )

    save_sample_pca(
        sample_table
    )

    save_effect_size_plot(
        effects
    )

    print("\nSample design")
    print(
        sample_table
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
            minimum_nk_cells=(
                "n_nk_cells",
                "min",
            ),
            included_samples=(
                "included_primary_analysis",
                "sum",
            ),
        )
        .reset_index()
        .to_string(
            index=False
        )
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
            float_format=lambda value:
                f"{value:.4g}",
        )
    )

    print(
        "\nPrimary comparisons "
        "with raw p < 0.10"
    )

    print(
        pairwise[
            pairwise["p_value"]
            < 0.10
        ]
        .sort_values(
            "p_value"
        )
        .to_string(
            index=False,
            float_format=lambda value:
                f"{value:.4g}",
        )
    )

    print("\nCompleted successfully.")
    print(f"Saved: {CELL_OUTPUT}")
    print(f"Saved: {SAMPLE_OUTPUT}")
    print(f"Saved: {GROUP_OUTPUT}")
    print(f"Saved: {OMNIBUS_OUTPUT}")
    print(f"Saved: {PAIRWISE_OUTPUT}")
    print(f"Saved: {EFFECT_SIZE_OUTPUT}")
    print(f"Figures: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
