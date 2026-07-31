#!/usr/bin/env python3

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc


PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_nkt_clean.h5ad"
)

OUTPUT = (
    PROJECT
    / "data"
    / "processed"
    / "GSE179640"
    / "gse179640_nk_only_scored.h5ad"
)

RESULTS_DIR = (
    PROJECT
    / "results"
    / "nk"
    / "GSE179640"
)

METADATA_DIR = (
    PROJECT
    / "data"
    / "metadata"
    / "GSE179640"
)

NK_CELL_COUNTS_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_state_counts.csv"
)

NK_SAMPLE_COMPOSITION_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_state_composition_by_sample.csv"
)

NK_DONOR_TISSUE_COMPOSITION_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_state_composition_by_donor_tissue.csv"
)

NK_SCORE_SUMMARY_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_signature_scores_by_sample.csv"
)

NK_STATE_SCORE_SUMMARY_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_signature_scores_by_state.csv"
)

NK_MATURATION_RATIO_OUTPUT = (
    METADATA_DIR
    / "gse179640_nk_maturation_ratio_by_sample.csv"
)

NK_STATES = [
    "NCAM1+ KLRC1+ NK",
    "FCGR3A+ FGFBP2+ NK",
    "KLRG1+ FGFBP2+ cytotoxic lymphocyte",
    "Mitochondrial-high NK",
]

TISSUE_ORDER = [
    "Ctrl",
    "EuE",
    "EcO",
    "EcP",
    "EcPA",
    "EcPA2",
]

RANDOM_STATE = 42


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


def save_umap(
    adata,
    color,
    filename,
    legend_loc="right margin",
    size=8,
) -> None:
    sc.pl.umap(
        adata,
        color=color,
        frameon=False,
        size=size,
        legend_loc=legend_loc,
        show=False,
    )

    output = RESULTS_DIR / filename

    plt.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close("all")

    print(f"Saved: {output}")


def add_signature_scores(
    adata,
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
                f"Too few genes available for {score_name}: "
                f"{available}"
            )

        print(
            f"{score_name}: using {len(available)} genes"
        )

        if missing:
            print(
                f"{score_name}: missing genes: "
                f"{', '.join(missing)}"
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
                "score_name": score_name,
                "n_genes_requested": len(genes),
                "n_genes_used": len(available),
                "genes_used": ";".join(available),
                "genes_missing": ";".join(missing),
            }
        )

    return pd.DataFrame(records)


def make_sample_composition(
    adata,
) -> pd.DataFrame:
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

    if (
        metadata
        .groupby(
            "sample_id",
            observed=True,
        )
        .size()
        .max()
        > 1
    ):
        raise ValueError(
            "A sample_id maps to multiple donor/tissue combinations."
        )

    states = sorted(
        adata.obs["nkt_state"]
        .astype(str)
        .unique()
    )

    complete_index = pd.MultiIndex.from_product(
        [
            sorted(
                metadata["sample_id"]
                .astype(str)
                .unique()
            ),
            states,
        ],
        names=[
            "sample_id",
            "nkt_state",
        ],
    )

    state_counts = (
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

    sample_totals = (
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
        .rename("n_nk_cells")
        .reset_index()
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
            state_counts,
            on=[
                "sample_id",
                "donor_id",
                "tissue_code",
                "nkt_state",
            ],
            how="left",
        )
        .merge(
            sample_totals,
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
        / complete["n_nk_cells"]
    )

    complete["state_percent"] = (
        100
        * complete["state_fraction"]
    )

    return complete


def make_maturation_ratio(
    sample_composition,
) -> pd.DataFrame:
    wide = (
        sample_composition
        .pivot_table(
            index=[
                "sample_id",
                "donor_id",
                "tissue_code",
                "n_nk_cells",
            ],
            columns="nkt_state",
            values="n_state_cells",
            fill_value=0,
            observed=True,
        )
        .reset_index()
    )

    resident_column = "NCAM1+ KLRC1+ NK"

    mature_columns = [
        "FCGR3A+ FGFBP2+ NK",
        "KLRG1+ FGFBP2+ cytotoxic lymphocyte",
    ]

    for column in [
        resident_column,
        *mature_columns,
    ]:
        if column not in wide.columns:
            wide[column] = 0

    wide["resident_like_nk_cells"] = (
        wide[resident_column]
    )

    wide["mature_cytotoxic_nk_cells"] = (
        wide[mature_columns].sum(axis=1)
    )

    # Pseudocount prevents division by zero.
    wide["mature_to_resident_ratio"] = (
        (
            wide["mature_cytotoxic_nk_cells"]
            + 0.5
        )
        /
        (
            wide["resident_like_nk_cells"]
            + 0.5
        )
    )

    wide["log2_mature_to_resident_ratio"] = np.log2(
        wide["mature_to_resident_ratio"]
    )

    wide["resident_like_percent"] = (
        100
        * wide["resident_like_nk_cells"]
        / wide["n_nk_cells"]
    )

    wide["mature_cytotoxic_percent"] = (
        100
        * wide["mature_cytotoxic_nk_cells"]
        / wide["n_nk_cells"]
    )

    return wide


def save_state_composition_heatmap(
    sample_composition,
) -> None:
    mean_proportions = (
        sample_composition
        .groupby(
            [
                "nkt_state",
                "tissue_code",
            ],
            observed=True,
        )["state_percent"]
        .mean()
        .unstack()
    )

    tissues_present = [
        tissue
        for tissue in TISSUE_ORDER
        if tissue in mean_proportions.columns
    ]

    mean_proportions = mean_proportions.reindex(
        index=NK_STATES,
        columns=tissues_present,
    )

    fig, ax = plt.subplots(
        figsize=(9, 5)
    )

    image = ax.imshow(
        mean_proportions.to_numpy(),
        aspect="auto",
    )

    ax.set_xticks(
        np.arange(len(tissues_present))
    )
    ax.set_xticklabels(
        tissues_present,
        rotation=45,
        ha="right",
    )

    ax.set_yticks(
        np.arange(len(mean_proportions.index))
    )
    ax.set_yticklabels(
        mean_proportions.index,
    )

    ax.set_xlabel("Tissue category")
    ax.set_ylabel("NK state")
    ax.set_title(
        "Mean sample-level NK-state abundance"
    )

    colorbar = fig.colorbar(
        image,
        ax=ax,
    )

    colorbar.set_label(
        "Mean percentage of NK cells"
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "gse179640_nk_state_composition_heatmap.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_ratio_plot(
    ratio_table,
) -> None:
    tissues_present = [
        tissue
        for tissue in TISSUE_ORDER
        if tissue
        in ratio_table["tissue_code"].unique()
    ]

    plot_data = [
        ratio_table.loc[
            ratio_table["tissue_code"] == tissue,
            "log2_mature_to_resident_ratio",
        ].to_numpy()
        for tissue in tissues_present
    ]

    fig, ax = plt.subplots(
        figsize=(9, 6)
    )

    ax.boxplot(
        plot_data,
        tick_labels=tissues_present,
        showfliers=False,
    )

    for position, values in enumerate(
        plot_data,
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
            np.full(len(values), position) + jitter,
            values,
            s=30,
        )

    ax.axhline(
        0,
        linewidth=1,
        linestyle="--",
    )

    ax.set_xlabel("Tissue category")
    ax.set_ylabel(
        "log2(mature cytotoxic NK / resident-like NK)"
    )

    ax.set_title(
        "Sample-level NK maturation balance"
    )

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "gse179640_nk_mature_to_resident_ratio.png"
    )

    fig.savefig(
        output,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)

    print(f"Saved: {output}")


def save_signature_score_boxplots(
    sample_scores,
) -> None:
    score_columns = list(SIGNATURES)

    tissues_present = [
        tissue
        for tissue in TISSUE_ORDER
        if tissue
        in sample_scores["tissue_code"].unique()
    ]

    fig, axes = plt.subplots(
        nrows=2,
        ncols=2,
        figsize=(14, 10),
    )

    axes = axes.ravel()

    for ax, score_name in zip(
        axes,
        score_columns,
    ):
        values_by_tissue = [
            sample_scores.loc[
                sample_scores["tissue_code"] == tissue,
                score_name,
            ].to_numpy()
            for tissue in tissues_present
        ]

        ax.boxplot(
            values_by_tissue,
            tick_labels=tissues_present,
            showfliers=False,
        )

        for position, values in enumerate(
            values_by_tissue,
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
                np.full(len(values), position) + jitter,
                values,
                s=24,
            )

        ax.set_title(
            score_name.replace("_", " ")
        )

        ax.tick_params(
            axis="x",
            rotation=45,
        )

        ax.set_ylabel("Mean sample score")

    fig.tight_layout()

    output = (
        RESULTS_DIR
        / "gse179640_nk_signature_score_boxplots.png"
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

    OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("Loading clean NK/T object ...", flush=True)

    source = sc.read_h5ad(INPUT)

    print(
        f"Input: {source.n_obs:,} cells x "
        f"{source.n_vars:,} HVGs"
    )

    if source.raw is None:
        raise RuntimeError(
            "source.raw is missing."
        )

    nk_mask = (
        source.obs["nkt_state"]
        .astype(str)
        .isin(NK_STATES)
    )

    n_nk_cells = int(
        nk_mask.sum()
    )

    print(
        f"Selected NK and probable-NK cells: "
        f"{n_nk_cells:,}"
    )

    if n_nk_cells < 1000:
        raise RuntimeError(
            "Unexpectedly few NK cells were selected."
        )

    # Reconstruct the complete log-normalised gene matrix.
    nk = source[nk_mask].raw.to_adata()

    nk.obs = (
        source.obs.loc[nk.obs_names]
        .copy()
    )

    if "X_umap" in source.obsm:
        nk.obsm["X_umap"] = (
            source.obsm["X_umap"][
                np.asarray(nk_mask)
            ]
            .copy()
        )

    nk.obs["nk_identity_confidence"] = np.where(
        nk.obs["nkt_state"].astype(str)
        == "KLRG1+ FGFBP2+ cytotoxic lymphocyte",
        "probable_NK",
        "NK",
    )

    nk.obs["nk_identity_confidence"] = (
        nk.obs["nk_identity_confidence"]
        .astype("category")
    )

    print(
        f"NK-only object: {nk.n_obs:,} cells x "
        f"{nk.n_vars:,} genes"
    )

    signature_metadata = add_signature_scores(
        nk
    )

    signature_metadata.to_csv(
        METADATA_DIR
        / "gse179640_nk_signature_gene_sets.csv",
        index=False,
    )

    state_counts = (
        nk.obs["nkt_state"]
        .value_counts()
        .rename_axis("nkt_state")
        .reset_index(name="n_cells")
    )

    state_counts["cell_percent"] = (
        100
        * state_counts["n_cells"]
        / nk.n_obs
    )

    state_counts.to_csv(
        NK_CELL_COUNTS_OUTPUT,
        index=False,
    )

    sample_composition = make_sample_composition(
        nk
    )

    sample_composition.to_csv(
        NK_SAMPLE_COMPOSITION_OUTPUT,
        index=False,
    )

    donor_tissue_composition = (
        sample_composition
        .groupby(
            [
                "donor_id",
                "tissue_code",
                "nkt_state",
            ],
            observed=True,
        )
        .agg(
            mean_state_percent=(
                "state_percent",
                "mean",
            ),
            n_samples=(
                "sample_id",
                "nunique",
            ),
            total_nk_cells=(
                "n_nk_cells",
                "sum",
            ),
        )
        .reset_index()
    )

    donor_tissue_composition.to_csv(
        NK_DONOR_TISSUE_COMPOSITION_OUTPUT,
        index=False,
    )

    score_columns = list(SIGNATURES)

    sample_scores = (
        nk.obs
        .groupby(
            [
                "sample_id",
                "donor_id",
                "tissue_code",
            ],
            observed=True,
        )
        .agg(
            n_nk_cells=("nkt_state", "size"),
            **{
                score_name: (
                    score_name,
                    "mean",
                )
                for score_name in score_columns
            },
        )
        .reset_index()
    )

    sample_scores.to_csv(
        NK_SCORE_SUMMARY_OUTPUT,
        index=False,
    )

    state_score_summary = (
        nk.obs
        .groupby(
            "nkt_state",
            observed=True,
        )
        .agg(
            n_cells=("nkt_state", "size"),
            **{
                f"mean_{score_name}": (
                    score_name,
                    "mean",
                )
                for score_name in score_columns
            },
            **{
                f"median_{score_name}": (
                    score_name,
                    "median",
                )
                for score_name in score_columns
            },
        )
        .reset_index()
    )

    state_score_summary.to_csv(
        NK_STATE_SCORE_SUMMARY_OUTPUT,
        index=False,
    )

    ratio_table = make_maturation_ratio(
        sample_composition
    )

    ratio_table.to_csv(
        NK_MATURATION_RATIO_OUTPUT,
        index=False,
    )

    if "X_umap" in nk.obsm:
        save_umap(
            nk,
            color="nkt_state",
            filename="gse179640_nk_umap_state.png",
        )

        save_umap(
            nk,
            color="tissue_code",
            filename="gse179640_nk_umap_tissue_code.png",
        )

        save_umap(
            nk,
            color=score_columns,
            filename="gse179640_nk_umap_signature_scores.png",
            size=6,
        )

    save_state_composition_heatmap(
        sample_composition
    )

    save_ratio_plot(
        ratio_table
    )

    save_signature_score_boxplots(
        sample_scores
    )

    nk.uns["nk_only_analysis"] = {
        "included_states": NK_STATES,
        "signature_scores": SIGNATURES,
        "probable_nk_state": (
            "KLRG1+ FGFBP2+ cytotoxic lymphocyte"
        ),
        "maturation_ratio_definition": (
            "(FCGR3A+ FGFBP2+ NK + "
            "KLRG1+ FGFBP2+ cytotoxic lymphocyte + 0.5) "
            "/ (NCAM1+ KLRC1+ NK + 0.5)"
        ),
    }

    print(f"\nSaving NK-only object: {OUTPUT}")

    nk.write_h5ad(
        OUTPUT,
        compression="gzip",
    )

    print("\nNK state counts")
    print(
        state_counts.to_string(
            index=False,
            float_format=lambda value: f"{value:.2f}",
        )
    )

    print("\nMean signature scores by NK state")
    print(
        state_score_summary.to_string(
            index=False,
            float_format=lambda value: f"{value:.3f}",
        )
    )

    print("\nSample-level maturation balance")
    print(
        ratio_table[
            [
                "sample_id",
                "donor_id",
                "tissue_code",
                "n_nk_cells",
                "resident_like_percent",
                "mature_cytotoxic_percent",
                "log2_mature_to_resident_ratio",
            ]
        ]
        .sort_values(
            [
                "tissue_code",
                "donor_id",
            ]
        )
        .to_string(
            index=False,
            float_format=lambda value: f"{value:.3f}",
        )
    )

    print("\nCompleted successfully.")
    print(f"Saved NK-only object: {OUTPUT}")
    print(
        f"Saved sample composition: "
        f"{NK_SAMPLE_COMPOSITION_OUTPUT}"
    )
    print(
        f"Saved signature scores: "
        f"{NK_SCORE_SUMMARY_OUTPUT}"
    )
    print(
        f"Saved maturation ratio: "
        f"{NK_MATURATION_RATIO_OUTPUT}"
    )
    print(f"Saved figures under: {RESULTS_DIR}")


if __name__ == "__main__":
    main()
