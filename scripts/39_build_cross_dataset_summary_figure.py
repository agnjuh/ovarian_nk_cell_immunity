#!/usr/bin/env python3

from pathlib import Path
import textwrap

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from matplotlib.gridspec import GridSpec
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from sklearn.preprocessing import StandardScaler


PROJECT = Path(__file__).resolve().parents[1]

SCORE_GROUP_FILE = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "common_background"
    / "common_background_nk_scores_by_group.csv"
)

SCORE_SAMPLE_FILE = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "common_background"
    / "common_background_nk_scores_by_sample.csv"
)

DISTANCE_FILE = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "common_background"
    / "distance_to_hgsoc_centroid.csv"
)

MARKER_GROUP_FILE = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "marker_validation"
    / "nk_marker_expression_by_group.csv"
)

MARKER_TEST_FILE = (
    PROJECT
    / "data"
    / "metadata"
    / "cross_dataset"
    / "marker_validation"
    / "nk_marker_pairwise_mannwhitney.csv"
)

OUTPUT_DIR = (
    PROJECT
    / "results"
    / "cross_dataset"
    / "summary_figure"
)

PNG_OUTPUT = (
    OUTPUT_DIR
    / "figure_1_cross_dataset_nk_summary.png"
)

PDF_OUTPUT = (
    OUTPUT_DIR
    / "figure_1_cross_dataset_nk_summary.pdf"
)

CSV_OUTPUT = (
    OUTPUT_DIR
    / "figure_1_summary_values.csv"
)


GROUP_ORDER = [
    "Endometriosis_Ctrl",
    "Endometriosis_EuE",
    "Endometriosis_EcO",
    "Endometriosis_EcP",
    "Endometriosis_EcPA",
    "HGSOC",
]

GROUP_LABELS = {
    "Endometriosis_Ctrl": "Ctrl",
    "Endometriosis_EuE": "EuE",
    "Endometriosis_EcO": "EcO",
    "Endometriosis_EcP": "EcP",
    "Endometriosis_EcPA": "EcPA",
    "HGSOC": "HGSOC",
}

PROGRAMME_ORDER = [
    "cytotoxicity",
    "maturation",
    "residency",
]

PROGRAMME_LABELS = {
    "cytotoxicity": "Cytotoxicity",
    "maturation": "Maturation",
    "residency": "Residency",
}

MARKER_ORDER = [
    "GZMH",
    "GZMB",
    "NKG7",
    "PRF1",
    "FGFBP2",
    "FCGR3A",
    "ZEB2",
    "SPON2",
    "ITGA1",
    "KLRC1",
    "NCAM1",
    "XCL1",
]

CYTOTOXIC_MARKERS = {
    "GZMH",
    "GZMB",
    "NKG7",
    "PRF1",
    "FGFBP2",
}

MATURATION_MARKERS = {
    "FCGR3A",
    "ZEB2",
    "SPON2",
}

RESIDENCY_MARKERS = {
    "ITGA1",
    "KLRC1",
    "NCAM1",
    "XCL1",
}


def require_file(path: Path) -> None:
    if not path.exists():
        raise FileNotFoundError(
            f"Required file not found:\n{path}"
        )


def load_inputs():
    for path in [
        SCORE_GROUP_FILE,
        SCORE_SAMPLE_FILE,
        DISTANCE_FILE,
        MARKER_GROUP_FILE,
        MARKER_TEST_FILE,
    ]:
        require_file(path)

    score_group = pd.read_csv(SCORE_GROUP_FILE)
    score_sample = pd.read_csv(SCORE_SAMPLE_FILE)
    distance = pd.read_csv(DISTANCE_FILE)
    marker_group = pd.read_csv(MARKER_GROUP_FILE)
    marker_test = pd.read_csv(MARKER_TEST_FILE)

    print("Loaded input tables:")
    for name, table in [
        ("score_group", score_group),
        ("score_sample", score_sample),
        ("distance", distance),
        ("marker_group", marker_group),
        ("marker_test", marker_test),
    ]:
        print(
            f"  {name}: {table.shape[0]} rows x "
            f"{table.shape[1]} columns"
        )
        print(f"    columns: {table.columns.tolist()}")

    return (
        score_group,
        score_sample,
        distance,
        marker_group,
        marker_test,
    )


def find_column(
    dataframe: pd.DataFrame,
    candidates,
    required=True,
):
    lower_map = {
        column.lower(): column
        for column in dataframe.columns
    }

    for candidate in candidates:
        if candidate in dataframe.columns:
            return candidate

        candidate_lower = candidate.lower()

        if candidate_lower in lower_map:
            return lower_map[candidate_lower]

    for column in dataframe.columns:
        column_lower = column.lower()

        for candidate in candidates:
            if candidate.lower() in column_lower:
                return column

    if required:
        raise KeyError(
            "Could not identify any of these columns: "
            + ", ".join(candidates)
            + "\nAvailable columns: "
            + ", ".join(dataframe.columns)
        )

    return None


def infer_group_column(dataframe):
    return find_column(
        dataframe,
        [
            "analysis_group",
            "group",
            "condition",
            "tissue_group",
        ],
    )


def infer_programme_column(dataframe):
    return find_column(
        dataframe,
        [
            "programme",
            "program",
            "signature",
            "score_name",
        ],
        required=False,
    )


def infer_score_column(dataframe):
    preferred = [
        "median_score",
        "mean_score",
        "median_signature_score",
        "mean_signature_score",
        "score",
        "median",
        "mean",
    ]

    column = find_column(
        dataframe,
        preferred,
        required=False,
    )

    if column is not None:
        return column

    numeric = [
        column
        for column in dataframe.select_dtypes(
            include=np.number
        ).columns
        if not any(
            token in column.lower()
            for token in [
                "n_",
                "count",
                "cell",
                "sample",
            ]
        )
    ]

    if not numeric:
        raise KeyError(
            "No suitable numeric score column found in "
            "common-background score table."
        )

    return numeric[0]


def normalise_programme_name(value):
    value = str(value).lower().strip()

    if "cytotox" in value:
        return "cytotoxicity"

    if "matur" in value or "kir" in value:
        return "maturation"

    if "residen" in value:
        return "residency"

    if "interferon" in value or value == "ifn":
        return "interferon"

    return value


def reshape_score_table(
    score_group: pd.DataFrame,
):
    group_column = infer_group_column(
        score_group
    )

    programme_column = infer_programme_column(
        score_group
    )

    if programme_column is not None:
        score_column = infer_score_column(
            score_group
        )

        long_table = score_group[
            [
                group_column,
                programme_column,
                score_column,
            ]
        ].copy()

        long_table.columns = [
            "analysis_group",
            "programme",
            "score",
        ]

        long_table["programme"] = (
            long_table["programme"]
            .map(normalise_programme_name)
        )

    else:
        signature_columns = []

        for programme in PROGRAMME_ORDER:
            matches = [
                column
                for column in score_group.columns
                if programme in column.lower()
            ]

            if matches:
                signature_columns.append(
                    (
                        programme,
                        matches[0],
                    )
                )

        if len(signature_columns) < 3:
            raise KeyError(
                "Could not identify cytotoxicity, maturation, "
                "and residency columns in:\n"
                + ", ".join(score_group.columns)
            )

        records = []

        for _, row in score_group.iterrows():
            for programme, column in signature_columns:
                records.append(
                    {
                        "analysis_group":
                            row[group_column],
                        "programme":
                            programme,
                        "score":
                            row[column],
                    }
                )

        long_table = pd.DataFrame(records)

    long_table = long_table[
        long_table["programme"].isin(
            PROGRAMME_ORDER
        )
    ].copy()

    long_table["score"] = pd.to_numeric(
        long_table["score"],
        errors="coerce",
    )

    long_table = (
        long_table.dropna(
            subset=[
                "analysis_group",
                "programme",
                "score",
            ]
        )
        .groupby(
            [
                "analysis_group",
                "programme",
            ],
            observed=True,
        )["score"]
        .median()
        .reset_index()
    )

    return long_table


def build_programme_matrix(
    score_long,
):
    groups_present = [
        group
        for group in GROUP_ORDER
        if group
        in score_long[
            "analysis_group"
        ].unique()
    ]

    matrix = (
        score_long.pivot(
            index="analysis_group",
            columns="programme",
            values="score",
        )
        .reindex(
            index=groups_present,
            columns=PROGRAMME_ORDER,
        )
    )

    if matrix.isna().any().any():
        print(
            "Warning: missing values in programme matrix:"
        )
        print(matrix)

    matrix_z = pd.DataFrame(
        StandardScaler().fit_transform(
            matrix.to_numpy()
        ),
        index=matrix.index,
        columns=matrix.columns,
    )

    return matrix, matrix_z


def build_marker_matrix(
    marker_group,
):
    required = [
        "analysis_group",
        "gene",
        "median_mean_log_expression",
    ]

    missing = [
        column
        for column in required
        if column not in marker_group.columns
    ]

    if missing:
        raise KeyError(
            "Marker table missing columns: "
            + ", ".join(missing)
        )

    groups_present = [
        group
        for group in GROUP_ORDER
        if group
        in marker_group[
            "analysis_group"
        ].unique()
    ]

    genes_present = [
        gene
        for gene in MARKER_ORDER
        if gene
        in marker_group["gene"].unique()
    ]

    matrix = (
        marker_group[
            marker_group["gene"].isin(
                genes_present
            )
        ]
        .pivot(
            index="gene",
            columns="analysis_group",
            values="median_mean_log_expression",
        )
        .reindex(
            index=genes_present,
            columns=groups_present,
        )
    )

    matrix_z = pd.DataFrame(
        StandardScaler().fit_transform(
            matrix.T
        ).T,
        index=matrix.index,
        columns=matrix.columns,
    )

    return matrix, matrix_z


def infer_distance_table(
    distance,
):
    group_column = infer_group_column(
        distance
    )

    distance_column = find_column(
        distance,
        [
            "distance_to_hgsoc_centroid",
            "distance",
            "euclidean_distance",
            "centroid_distance",
        ],
        required=False,
    )

    if distance_column is None:
        numeric = distance.select_dtypes(
            include=np.number
        ).columns.tolist()

        numeric = [
            column
            for column in numeric
            if "sample" not in column.lower()
            and "cell" not in column.lower()
        ]

        if not numeric:
            raise KeyError(
                "Could not identify distance column."
            )

        distance_column = numeric[0]

    result = distance[
        [
            group_column,
            distance_column,
        ]
    ].copy()

    result.columns = [
        "analysis_group",
        "distance",
    ]

    result["distance"] = pd.to_numeric(
        result["distance"],
        errors="coerce",
    )

    result = (
        result.dropna()
        .groupby(
            "analysis_group",
            observed=True,
        )["distance"]
        .median()
        .reset_index()
    )

    return result


def add_panel_label(
    ax,
    label,
):
    ax.text(
        -0.08,
        1.06,
        label,
        transform=ax.transAxes,
        fontsize=15,
        fontweight="bold",
        va="top",
        ha="left",
    )


def add_box(
    ax,
    xy,
    width,
    height,
    title,
    subtitle=None,
):
    x, y = xy

    patch = FancyBboxPatch(
        (x, y),
        width,
        height,
        boxstyle=(
            "round,pad=0.015,"
            "rounding_size=0.02"
        ),
        linewidth=1.2,
        facecolor="white",
        edgecolor="black",
    )

    ax.add_patch(patch)

    ax.text(
        x + width / 2,
        y + height * 0.62,
        title,
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
    )

    if subtitle:
        ax.text(
            x + width / 2,
            y + height * 0.30,
            subtitle,
            ha="center",
            va="center",
            fontsize=8,
        )


def draw_study_overview(
    ax,
):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    add_panel_label(
        ax,
        "A",
    )

    ax.set_title(
        "Study design",
        fontsize=12,
        fontweight="bold",
        pad=12,
    )

    add_box(
        ax,
        (0.03, 0.65),
        0.34,
        0.22,
        "GSE179640",
        "Endometriosis\n33 samples • 6,522 NK cells",
    )

    add_box(
        ax,
        (0.63, 0.65),
        0.34,
        0.22,
        "GSE318490",
        "HGSOC\n10 samples • 966 NK cells",
    )

    add_box(
        ax,
        (0.29, 0.33),
        0.42,
        0.20,
        "Dataset-specific\nworkflow",
        "QC • Harmony • NK annotation",
    )

    add_box(
        ax,
        (0.31, 0.05),
        0.38,
        0.17,
        "Common gene space",
        "7,488 NK cells • 18,951 genes",
    )

    arrows = [
        ((0.20, 0.64), (0.40, 0.53)),
        ((0.80, 0.64), (0.60, 0.53)),
        ((0.50, 0.33), (0.50, 0.22)),
    ]

    for start, end in arrows:
        ax.add_patch(
            FancyArrowPatch(
                start,
                end,
                arrowstyle="-|>",
                mutation_scale=12,
                linewidth=1.2,
            )
        )


def draw_programme_heatmap(
    ax,
    programme_z,
):
    add_panel_label(
        ax,
        "B",
    )

    values = programme_z.to_numpy()

    image = ax.imshow(
        values,
        aspect="auto",
        vmin=-2,
        vmax=2,
    )

    ax.set_xticks(
        np.arange(
            len(programme_z.columns)
        )
    )

    ax.set_xticklabels(
        [
            PROGRAMME_LABELS.get(
                column,
                column,
            )
            for column in programme_z.columns
        ],
        rotation=35,
        ha="right",
    )

    ax.set_yticks(
        np.arange(
            len(programme_z.index)
        )
    )

    ax.set_yticklabels(
        [
            GROUP_LABELS.get(
                group,
                group,
            )
            for group in programme_z.index
        ]
    )

    ax.set_title(
        "Common-background NK programmes",
        fontsize=12,
        fontweight="bold",
        pad=12,
    )

    for i in range(values.shape[0]):
        for j in range(values.shape[1]):
            value = values[i, j]

            if np.isfinite(value):
                ax.text(
                    j,
                    i,
                    f"{value:.1f}",
                    ha="center",
                    va="center",
                    fontsize=8,
                )

    colorbar = plt.colorbar(
        image,
        ax=ax,
        fraction=0.046,
        pad=0.04,
    )

    colorbar.set_label(
        "Programme-wise z score",
        fontsize=9,
    )


def marker_programme_label(
    gene,
):
    if gene in CYTOTOXIC_MARKERS:
        return "C"

    if gene in MATURATION_MARKERS:
        return "M"

    if gene in RESIDENCY_MARKERS:
        return "R"

    return ""


def draw_marker_heatmap(
    ax,
    marker_z,
    marker_test,
):
    add_panel_label(
        ax,
        "C",
    )

    values = marker_z.to_numpy()

    image = ax.imshow(
        values,
        aspect="auto",
        vmin=-2.5,
        vmax=2.5,
    )

    ax.set_xticks(
        np.arange(
            len(marker_z.columns)
        )
    )

    ax.set_xticklabels(
        [
            GROUP_LABELS.get(
                group,
                group,
            )
            for group in marker_z.columns
        ],
        rotation=35,
        ha="right",
    )

    labels = [
        f"{gene}  [{marker_programme_label(gene)}]"
        for gene in marker_z.index
    ]

    ax.set_yticks(
        np.arange(
            len(marker_z.index)
        )
    )

    ax.set_yticklabels(
        labels,
        fontsize=8,
    )

    ax.set_title(
        "Marker genes underlying programme differences",
        fontsize=12,
        fontweight="bold",
        pad=12,
    )

    significant = marker_test[
        (
            marker_test["group_a"]
            == "Endometriosis_EuE"
        )
        & (
            marker_test["group_b"]
            == "HGSOC"
        )
        & (
            marker_test["p_adj_bh"]
            < 0.05
        )
    ]["gene"].tolist()

    if "Endometriosis_EuE" in marker_z.columns:
        eue_index = list(
            marker_z.columns
        ).index(
            "Endometriosis_EuE"
        )

        for row_index, gene in enumerate(
            marker_z.index
        ):
            if gene in significant:
                ax.text(
                    eue_index - 0.42,
                    row_index,
                    "*",
                    ha="center",
                    va="center",
                    fontsize=11,
                    fontweight="bold",
                )

    colorbar = plt.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.03,
    )

    colorbar.set_label(
        "Gene-wise z score",
        fontsize=9,
    )

    ax.text(
        1.0,
        -0.18,
        "[C] cytotoxicity   [M] maturation   "
        "[R] residency\n"
        "* EuE versus HGSOC, BH-adjusted p < 0.05",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8,
    )


def draw_functional_summary(
    ax,
    distance_table,
):
    ax.clear()
    ax.axis("off")

    add_panel_label(
        ax,
        "D",
    )

    ax.set_title(
        "Functional similarity to HGSOC",
        fontsize=12,
        fontweight="bold",
        pad=10,
    )

    plot_ax = ax.inset_axes(
        [0.08, 0.30, 0.88, 0.62]
    )

    text_ax = ax.inset_axes(
        [0.08, 0.02, 0.88, 0.18]
    )

    ordered_groups = [
        "Endometriosis_EcP",
        "Endometriosis_EcPA",
        "Endometriosis_Ctrl",
        "Endometriosis_EcO",
        "Endometriosis_EuE",
    ]

    plot_table = (
        distance_table[
            distance_table["analysis_group"].isin(
                ordered_groups
            )
        ]
        .copy()
        .sort_values(
            "distance",
            ascending=True,
        )
        .reset_index(drop=True)
    )

    y_positions = np.arange(
        len(plot_table)
    )[::-1]

    plot_ax.hlines(
        y=y_positions,
        xmin=0,
        xmax=plot_table["distance"],
        linewidth=1.1,
    )

    plot_ax.scatter(
        plot_table["distance"],
        y_positions,
        s=65,
        zorder=3,
    )

    for y, row in zip(
        y_positions,
        plot_table.itertuples(),
    ):
        plot_ax.text(
            row.distance + 0.06,
            y,
            f"{row.distance:.3f}",
            va="center",
            ha="left",
            fontsize=8.5,
        )

    plot_ax.set_xlim(
        0,
        3.0,
    )

    plot_ax.set_ylim(
        -0.55,
        len(plot_table) - 0.45,
    )

    plot_ax.set_yticks(
        y_positions
    )

    plot_ax.set_yticklabels(
        [
            GROUP_LABELS.get(
                group,
                group,
            )
            for group in plot_table[
                "analysis_group"
            ]
        ],
        fontsize=9,
    )

    plot_ax.set_xlabel(
        "Euclidean distance to the HGSOC programme centroid",
        fontsize=9,
        labelpad=6,
    )

    plot_ax.set_ylabel("")

    plot_ax.spines["top"].set_visible(False)
    plot_ax.spines["right"].set_visible(False)
    plot_ax.spines["left"].set_visible(False)

    plot_ax.tick_params(
        axis="y",
        length=0,
    )

    plot_ax.grid(
        axis="x",
        linewidth=0.5,
        alpha=0.35,
    )

    text_ax.axis("off")

    summary = (
        "Lower values indicate greater functional similarity to the HGSOC NK programme. "
        "EcP was the closest endometriosis group, whereas EuE remained the most distinct. "
        "EuE retained a stronger resident-like programme, while HGSOC showed the strongest "
        "mature cytotoxic programme."
    )

    text_ax.text(
        0.0,
        0.98,
        "\n".join(
            textwrap.wrap(
                summary,
                width=88,
            )
        ),
        ha="left",
        va="top",
        fontsize=8.4,
        linespacing=1.25,
    )

    text_ax.text(
        0.0,
        0.08,
        (
            "Functional similarity is descriptive and does not imply "
            "temporal progression or a causal relationship."
        ),
        ha="left",
        va="bottom",
        fontsize=8.1,
        fontstyle="italic",
    )

def save_summary_values(
    programme_matrix,
    marker_matrix,
    distance_table,
):
    records = []

    for group in programme_matrix.index:
        for programme in programme_matrix.columns:
            records.append(
                {
                    "section": "programme",
                    "analysis_group": group,
                    "feature": programme,
                    "value": programme_matrix.loc[
                        group,
                        programme,
                    ],
                }
            )

    for gene in marker_matrix.index:
        for group in marker_matrix.columns:
            records.append(
                {
                    "section": "marker_expression",
                    "analysis_group": group,
                    "feature": gene,
                    "value": marker_matrix.loc[
                        gene,
                        group,
                    ],
                }
            )

    for row in distance_table.itertuples():
        records.append(
            {
                "section": "centroid_distance",
                "analysis_group":
                    row.analysis_group,
                "feature":
                    "distance_to_hgsoc_centroid",
                "value":
                    row.distance,
            }
        )

    pd.DataFrame(records).to_csv(
        CSV_OUTPUT,
        index=False,
    )


def main():
    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    (
        score_group,
        score_sample,
        distance,
        marker_group,
        marker_test,
    ) = load_inputs()

    score_long = reshape_score_table(
        score_group
    )

    programme_matrix, programme_z = (
        build_programme_matrix(
            score_long
        )
    )

    marker_matrix, marker_z = (
        build_marker_matrix(
            marker_group
        )
    )

    distance_table = infer_distance_table(
        distance
    )

    print("\nProgramme matrix:")
    print(
        programme_matrix.to_string(
            float_format=lambda value:
                f"{value:.4f}"
        )
    )

    print("\nDistance table:")
    print(
        distance_table.to_string(
            index=False,
            float_format=lambda value:
                f"{value:.4f}"
        )
    )

    figure = plt.figure(
        figsize=(16, 13)
    )

    grid = GridSpec(
        nrows=2,
        ncols=2,
        figure=figure,
        width_ratios=[
            1.0,
            1.15,
        ],
        height_ratios=[
            0.90,
            1.22,
        ],
        hspace=0.36,
        wspace=0.42,
    )

    ax_a = figure.add_subplot(
        grid[0, 0]
    )

    ax_b = figure.add_subplot(
        grid[0, 1]
    )

    ax_c = figure.add_subplot(
        grid[1, 0]
    )

    ax_d = figure.add_subplot(
        grid[1, 1]
    )

    draw_study_overview(
        ax_a
    )

    draw_programme_heatmap(
        ax_b,
        programme_z,
    )

    draw_marker_heatmap(
        ax_c,
        marker_z,
        marker_test,
    )

    draw_functional_summary(
        ax_d,
        distance_table,
    )

    figure.suptitle(
        "Comparative single-cell analysis of NK cell functional "
        "programmes across endometriosis and HGSOC",
        fontsize=16,
        fontweight="bold",
        y=0.985,
    )


    figure.savefig(
        PNG_OUTPUT,
        dpi=300,
        bbox_inches="tight",
    )

    figure.savefig(
        PDF_OUTPUT,
        bbox_inches="tight",
    )

    plt.close(figure)

    save_summary_values(
        programme_matrix,
        marker_matrix,
        distance_table,
    )

    print("\nCompleted successfully.")
    print(f"PNG: {PNG_OUTPUT}")
    print(f"PDF: {PDF_OUTPUT}")
    print(f"Summary values: {CSV_OUTPUT}")


if __name__ == "__main__":
    main()
