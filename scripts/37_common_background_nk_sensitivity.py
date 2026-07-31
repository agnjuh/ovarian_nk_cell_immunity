#!/usr/bin/env python3

from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from scipy.stats import (
    kruskal,
    mannwhitneyu,
    spearmanr,
)
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests


PROJECT = Path(__file__).resolve().parents[1]

HGSOC_INPUT = (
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

PREVIOUS_EFFECTS_INPUT = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "hgsoc_endometriosis_effect_sizes.csv"
)

OUTPUT_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "common_background"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "cross_dataset"
    / "common_background"
)

COMBINED_OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "cross_dataset"
    / "hgsoc_endometriosis_nk_common_scored.h5ad"
)

GENE_OUTPUT = (
    OUTPUT_DIR
    / "common_gene_space_summary.csv"
)

CELL_OUTPUT = (
    OUTPUT_DIR
    / "common_background_nk_scores_by_cell.csv"
)

SAMPLE_OUTPUT = (
    OUTPUT_DIR
    / "common_background_nk_scores_by_sample.csv"
)

GROUP_OUTPUT = (
    OUTPUT_DIR
    / "common_background_nk_scores_by_group.csv"
)

OMNIBUS_OUTPUT = (
    OUTPUT_DIR
    / "common_background_kruskal_wallis.csv"
)

PAIRWISE_OUTPUT = (
    OUTPUT_DIR
    / "common_background_pairwise_mannwhitney.csv"
)

EFFECT_OUTPUT = (
    OUTPUT_DIR
    / "common_background_effect_sizes.csv"
)

ROBUSTNESS_OUTPUT = (
    OUTPUT_DIR
    / "effect_size_robustness_comparison.csv"
)

CENTROID_OUTPUT = (
    OUTPUT_DIR
    / "distance_to_hgsoc_centroid.csv"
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
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    RESULTS_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    COMBINED_OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True,
    )


def prepare_hgsoc():
    hgsoc = sc.read_h5ad(
        HGSOC_INPUT
    )

    hgsoc.var_names_make_unique()

    hgsoc.obs["dataset"] = "HGSOC"
    hgsoc.obs["analysis_group"] = "HGSOC"
    hgsoc.obs["tissue_code"] = "HGSOC"

    hgsoc.obs["donor_id"] = (
        hgsoc.obs["sample_id"]
        .astype(str)
    )

    hgsoc.obs["original_nk_state"] = (
        hgsoc.obs["lymphoid_cell_type"]
        .astype(str)
    )

    hgsoc.obs["common_nk_state"] = (
        hgsoc.obs["original_nk_state"]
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

    return hgsoc


def prepare_endometriosis():
    endometriosis = sc.read_h5ad(
        ENDOMETRIOSIS_INPUT
    )

    endometriosis.var_names_make_unique()

    endometriosis.obs["dataset"] = (
        "Endometriosis"
    )

    endometriosis.obs["analysis_group"] = (
        "Endometriosis_"
        + endometriosis.obs[
            "tissue_code"
        ].astype(str)
    )

    endometriosis.obs["original_nk_state"] = (
        endometriosis.obs["nkt_state"]
        .astype(str)
    )

    endometriosis.obs["common_nk_state"] = (
        endometriosis.obs[
            "original_nk_state"
        ]
        .map(
            {
                "NCAM1+ KLRC1+ NK":
                    "Resident-like NK",
                "FCGR3A+ FGFBP2+ NK":
                    "Mature cytotoxic NK",
                "KLRG1+ FGFBP2+ cytotoxic lymphocyte":
                    "Mature cytotoxic NK",
                "Mitochondrial-high NK":
                    "Stress-associated NK",
            }
        )
        .fillna("Other NK")
    )

    return endometriosis


def subset_common_genes(
    hgsoc,
    endometriosis,
):
    common_genes = sorted(
        set(hgsoc.var_names)
        .intersection(
            endometriosis.var_names
        )
    )

    if not common_genes:
        raise RuntimeError(
            "No common genes found."
        )

    signature_genes = sorted(
        {
            gene
            for genes in SIGNATURES.values()
            for gene in genes
        }
    )

    missing_signature_genes = sorted(
        set(signature_genes)
        - set(common_genes)
    )

    if missing_signature_genes:
        raise RuntimeError(
            "Signature genes missing from common "
            "gene space: "
            + ", ".join(
                missing_signature_genes
            )
        )

    summary = pd.DataFrame(
        [
            {
                "hgsoc_genes":
                    hgsoc.n_vars,
                "endometriosis_genes":
                    endometriosis.n_vars,
                "common_genes":
                    len(common_genes),
                "signature_genes_requested":
                    len(signature_genes),
                "signature_genes_available":
                    len(
                        set(signature_genes)
                        .intersection(
                            common_genes
                        )
                    ),
                "signature_genes_missing":
                    ";".join(
                        missing_signature_genes
                    ),
            }
        ]
    )

    hgsoc = hgsoc[
        :,
        common_genes,
    ].copy()

    endometriosis = endometriosis[
        :,
        common_genes,
    ].copy()

    return (
        hgsoc,
        endometriosis,
        summary,
    )


def combine_objects(
    hgsoc,
    endometriosis,
):
    common_obs = [
        "sample_id",
        "donor_id",
        "dataset",
        "analysis_group",
        "tissue_code",
        "original_nk_state",
        "common_nk_state",
    ]

    hgsoc = hgsoc[
        :,
        :,
    ].copy()

    endometriosis = endometriosis[
        :,
        :,
    ].copy()

    hgsoc.obs = hgsoc.obs[
        common_obs
    ].copy()

    endometriosis.obs = (
        endometriosis.obs[
            common_obs
        ].copy()
    )

    combined = ad.concat(
        {
            "HGSOC": hgsoc,
            "Endometriosis":
                endometriosis,
        },
        axis=0,
        join="inner",
        merge="same",
        label="concat_source",
        index_unique="__",
    )

    combined.obs_names_make_unique()

    print(
        "Combined object:",
        combined.n_obs,
        "cells x",
        combined.n_vars,
        "genes",
    )

    return combined


def score_common_background(
    combined,
) -> pd.DataFrame:
    records = []

    for score_name, genes in SIGNATURES.items():
        available = [
            gene
            for gene in genes
            if gene in combined.var_names
        ]

        missing = sorted(
            set(genes)
            - set(available)
        )

        if len(available) != len(genes):
            raise RuntimeError(
                f"Incomplete signature "
                f"{score_name}: "
                f"{missing}"
            )

        sc.tl.score_genes(
            combined,
            gene_list=available,
            score_name=score_name,
            ctrl_size=min(
                50,
                max(
                    10,
                    len(available) * 5,
                ),
            ),
            random_state=RANDOM_STATE,
            use_raw=False,
        )

        records.append(
            {
                "score_name":
                    score_name,
                "n_genes_requested":
                    len(genes),
                "n_genes_used":
                    len(available),
                "genes_used":
                    ";".join(available),
                "genes_missing":
                    ";".join(missing),
            }
        )

        print(
            f"{score_name}: "
            f"{len(available)} / "
            f"{len(genes)} genes"
        )

    return pd.DataFrame(records)


def build_cell_table(
    combined,
) -> pd.DataFrame:
    columns = [
        "sample_id",
        "donor_id",
        "dataset",
        "analysis_group",
        "tissue_code",
        "original_nk_state",
        "common_nk_state",
    ] + SCORE_COLUMNS

    table = (
        combined.obs[
            columns
        ]
        .copy()
        .reset_index()
        .rename(
            columns={
                "index": "cell_id",
            }
        )
    )

    return table


def build_sample_table(
    cell_table,
) -> pd.DataFrame:
    sample_table = (
        cell_table
        .groupby(
            [
                "dataset",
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
                score: (
                    score,
                    "mean",
                )
                for score in SCORE_COLUMNS
            },
        )
        .reset_index()
    )

    sample_table[
        "included_primary_analysis"
    ] = (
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
    sample_table,
) -> pd.DataFrame:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ].copy()

    records = []

    for group in GROUP_ORDER:
        subset = filtered[
            filtered["analysis_group"]
            == group
        ]

        if subset.empty:
            continue

        for score in SCORE_COLUMNS:
            values = (
                subset[score]
                .dropna()
            )

            records.append(
                {
                    "analysis_group":
                        group,
                    "score_name":
                        score,
                    "n_samples":
                        len(values),
                    "mean":
                        values.mean(),
                    "median":
                        values.median(),
                    "sd":
                        values.std(),
                    "minimum":
                        values.min(),
                    "maximum":
                        values.max(),
                }
            )

    return pd.DataFrame(records)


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


def cliffs_delta(
    x,
    y,
) -> float:
    if len(x) == 0 or len(y) == 0:
        return np.nan

    greater = sum(
        np.sum(value > y)
        for value in x
    )

    lower = sum(
        np.sum(value < y)
        for value in x
    )

    return (
        greater - lower
    ) / (
        len(x) * len(y)
    )


def run_omnibus(
    sample_table,
) -> pd.DataFrame:
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ]

    records = []

    for score in SCORE_COLUMNS:
        groups = []
        used = []

        for group in GROUP_ORDER:
            values = (
                filtered.loc[
                    filtered["analysis_group"]
                    == group,
                    score,
                ]
                .dropna()
                .to_numpy()
            )

            if len(values) >= 2:
                groups.append(values)
                used.append(group)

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
                "score_name":
                    score,
                "n_groups":
                    len(groups),
                "groups_used":
                    ";".join(used),
                "n_samples":
                    sum(
                        len(group)
                        for group in groups
                    ),
                "kruskal_statistic":
                    statistic,
                "p_value":
                    p_value,
            }
        )

    return adjust_bh(
        pd.DataFrame(records)
    )


def run_pairwise(
    sample_table,
):
    filtered = sample_table[
        sample_table[
            "included_primary_analysis"
        ]
    ]

    test_records = []
    effect_records = []

    for group_a, group_b in PRIMARY_COMPARISONS:
        for score in SCORE_COLUMNS:
            x = (
                filtered.loc[
                    filtered["analysis_group"]
                    == group_a,
                    score,
                ]
                .dropna()
                .to_numpy()
            )

            y = (
                filtered.loc[
                    filtered["analysis_group"]
                    == group_b,
                    score,
                ]
                .dropna()
                .to_numpy()
            )

            if len(x) >= 2 and len(y) >= 2:
                result = mannwhitneyu(
                    x,
                    y,
                    alternative="two-sided",
                )

                statistic = float(
                    result.statistic
                )

                p_value = float(
                    result.pvalue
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
                    "score_name":
                        score,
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
                    "score_name":
                        score,
                    "cliffs_delta_a_vs_b":
                        delta,
                }
            )

    tests = adjust_bh(
        pd.DataFrame(
            test_records
        )
    )

    effects = pd.DataFrame(
        effect_records
    )

    return tests, effects


def compare_effect_sizes(
    current_effects,
) -> pd.DataFrame:
    if not PREVIOUS_EFFECTS_INPUT.exists():
        print(
            "Previous effect-size file not found; "
            "skipping robustness comparison."
        )

        return pd.DataFrame()

    previous = pd.read_csv(
        PREVIOUS_EFFECTS_INPUT
    )

    previous = previous.rename(
        columns={
            "cliffs_delta_a_vs_b":
                "previous_cliffs_delta",
        }
    )

    current = current_effects.rename(
        columns={
            "cliffs_delta_a_vs_b":
                "common_background_cliffs_delta",
        }
    )

    merged = previous.merge(
        current,
        on=[
            "group_a",
            "group_b",
            "score_name",
        ],
        how="inner",
        validate="one_to_one",
    )

    merged["same_direction"] = (
        np.sign(
            merged[
                "previous_cliffs_delta"
            ]
        )
        == np.sign(
            merged[
                "common_background_cliffs_delta"
            ]
        )
    )

    merged[
        "absolute_delta_difference"
    ] = (
        merged[
            "common_background_cliffs_delta"
        ]
        - merged[
            "previous_cliffs_delta"
        ]
    ).abs()

    if len(merged) >= 3:
        correlation = spearmanr(
            merged[
                "previous_cliffs_delta"
            ],
            merged[
                "common_background_cliffs_delta"
            ],
        )

        merged[
            "overall_spearman_rho"
        ] = float(
            correlation.statistic
        )

        merged[
            "overall_spearman_p"
        ] = float(
            correlation.pvalue
        )

    return merged


def calculate_centroid_distances(
    sample_table,
) -> pd.DataFrame:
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

    scaled = pd.DataFrame(
        matrix_z,
        columns=SCORE_COLUMNS,
        index=filtered.index,
    )

    filtered = pd.concat(
        [
            filtered,
            scaled.add_prefix("z_"),
        ],
        axis=1,
    )

    z_columns = [
        f"z_{score}"
        for score in SCORE_COLUMNS
    ]

    centroids = (
        filtered
        .groupby(
            "analysis_group",
            observed=True,
        )[z_columns]
        .mean()
    )

    if "HGSOC" not in centroids.index:
        raise RuntimeError(
            "HGSOC centroid not available."
        )

    hgsoc_centroid = centroids.loc[
        "HGSOC"
    ].to_numpy()

    records = []

    for group, row in centroids.iterrows():
        if group == "HGSOC":
            continue

        distance = np.linalg.norm(
            row.to_numpy()
            - hgsoc_centroid
        )

        records.append(
            {
                "analysis_group":
                    group,
                "euclidean_distance_to_hgsoc":
                    float(distance),
            }
        )

    result = pd.DataFrame(
        records
    ).sort_values(
        "euclidean_distance_to_hgsoc"
    )

    result[
        "proximity_rank"
    ] = np.arange(
        1,
        len(result) + 1,
    )

    return result


def save_effect_heatmap(
    effects,
) -> None:
    labels = [
        "Ctrl",
        "EuE",
        "EcO",
        "EcP",
        "EcPA",
    ]

    matrix = np.full(
        (
            len(labels),
            len(SCORE_COLUMNS),
        ),
        np.nan,
    )

    for i, label in enumerate(labels):
        group = (
            "Endometriosis_"
            + label
        )

        for j, score in enumerate(
            SCORE_COLUMNS
        ):
            values = effects.loc[
                (
                    effects["group_a"]
                    == group
                )
                & (
                    effects["score_name"]
                    == score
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
            len(SCORE_COLUMNS)
        )
    )

    ax.set_xticklabels(
        [
            score
            .replace("nk_", "")
            .replace("_score", "")
            .replace("_", " ")
            for score in SCORE_COLUMNS
        ],
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(
            len(labels)
        )
    )

    ax.set_yticklabels(
        [
            f"{label} vs HGSOC"
            for label in labels
        ]
    )

    ax.set_title(
        "Common-background effect sizes "
        "relative to HGSOC"
    )

    fig.colorbar(
        image,
        ax=ax,
        label=(
            "Cliff's delta\n"
            "positive = higher in "
            "endometriosis group"
        ),
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "common_background_effect_sizes.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_centroid_plot(
    distances,
) -> None:
    plot_data = distances.sort_values(
        "euclidean_distance_to_hgsoc",
        ascending=True,
    )

    fig, ax = plt.subplots(
        figsize=(9, 5)
    )

    positions = np.arange(
        len(plot_data)
    )

    ax.barh(
        positions,
        plot_data[
            "euclidean_distance_to_hgsoc"
        ],
    )

    ax.set_yticks(
        positions
    )

    ax.set_yticklabels(
        plot_data[
            "analysis_group"
        ].str.replace(
            "Endometriosis_",
            "",
            regex=False,
        )
    )

    ax.invert_yaxis()

    ax.set_xlabel(
        "Euclidean distance to HGSOC centroid"
    )

    ax.set_title(
        "Functional programme proximity to HGSOC"
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "distance_to_hgsoc_centroid.png"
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

    print("Loading input objects ...")

    hgsoc = prepare_hgsoc()
    endometriosis = (
        prepare_endometriosis()
    )

    (
        hgsoc,
        endometriosis,
        gene_summary,
    ) = subset_common_genes(
        hgsoc,
        endometriosis,
    )

    gene_summary.to_csv(
        GENE_OUTPUT,
        index=False,
    )

    combined = combine_objects(
        hgsoc,
        endometriosis,
    )

    signature_summary = (
        score_common_background(
            combined
        )
    )

    signature_summary.to_csv(
        OUTPUT_DIR
        / "common_background_signature_availability.csv",
        index=False,
    )

    print(
        f"Saving combined scored object: "
        f"{COMBINED_OUTPUT}"
    )

    combined.write_h5ad(
        COMBINED_OUTPUT,
        compression="gzip",
    )

    cell_table = build_cell_table(
        combined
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

    omnibus = run_omnibus(
        sample_table
    )

    omnibus.to_csv(
        OMNIBUS_OUTPUT,
        index=False,
    )

    pairwise, effects = run_pairwise(
        sample_table
    )

    pairwise.to_csv(
        PAIRWISE_OUTPUT,
        index=False,
    )

    effects.to_csv(
        EFFECT_OUTPUT,
        index=False,
    )

    robustness = compare_effect_sizes(
        effects
    )

    if not robustness.empty:
        robustness.to_csv(
            ROBUSTNESS_OUTPUT,
            index=False,
        )

    distances = calculate_centroid_distances(
        sample_table
    )

    distances.to_csv(
        CENTROID_OUTPUT,
        index=False,
    )

    save_effect_heatmap(
        effects
    )

    save_centroid_plot(
        distances
    )

    print("\nCommon gene-space summary")
    print(
        gene_summary.to_string(
            index=False
        )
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
            included_samples=(
                "included_primary_analysis",
                "sum",
            ),
            median_nk_cells=(
                "n_nk_cells",
                "median",
            ),
            minimum_nk_cells=(
                "n_nk_cells",
                "min",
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

    if not robustness.empty:
        print(
            "\nEffect-size robustness summary"
        )

        print(
            robustness[
                [
                    "group_a",
                    "score_name",
                    "previous_cliffs_delta",
                    "common_background_cliffs_delta",
                    "same_direction",
                    "absolute_delta_difference",
                ]
            ]
            .to_string(
                index=False,
                float_format=lambda value:
                    f"{value:.4g}",
            )
        )

        print(
            "\nDirection agreement:"
        )

        print(
            f"{robustness['same_direction'].mean():.1%}"
        )

        if (
            "overall_spearman_rho"
            in robustness.columns
        ):
            print(
                "Effect-size Spearman rho:",
                f"{robustness['overall_spearman_rho'].iloc[0]:.3f}",
            )

    print(
        "\nDistance to HGSOC centroid"
    )

    print(
        distances.to_string(
            index=False,
            float_format=lambda value:
                f"{value:.4g}",
        )
    )

    print("\nCompleted successfully.")
    print(f"Saved object: {COMBINED_OUTPUT}")
    print(f"Tables: {OUTPUT_DIR}")
    print(f"Figures: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
