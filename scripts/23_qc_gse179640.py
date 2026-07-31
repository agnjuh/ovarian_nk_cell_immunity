#!/usr/bin/env python3

from pathlib import Path

import scanpy as sc
import matplotlib.pyplot as plt
import numpy as np

PROJECT = Path(__file__).resolve().parents[1]

INPUT = PROJECT / "data" / "processed" / "GSE179640" / "gse179640_raw_combined.h5ad"
OUTDIR = PROJECT / "results" / "qc" / "GSE179640"

OUTDIR.mkdir(parents=True, exist_ok=True)

print("Loading dataset...")
adata = sc.read_h5ad(INPUT)

print(adata)


# QC metrics

adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt"],
    percent_top=None,
    log1p=False,
    inplace=True,
)

print("\nQC summary")
print(adata.obs[
    [
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt",
    ]
].describe())

# Violin plots

for metric in [
    "total_counts",
    "n_genes_by_counts",
    "pct_counts_mt",
]:

    sc.pl.violin(
        adata,
        metric,
        show=False,
    )

    plt.tight_layout()
    plt.savefig(
        OUTDIR / f"{metric}_violin.png",
        dpi=300,
    )
    plt.close()


# Histograms

for metric in [
    "total_counts",
    "n_genes_by_counts",
    "pct_counts_mt",
]:

    plt.figure(figsize=(6,4))

    plt.hist(
        adata.obs[metric],
        bins=100,
    )

    plt.xlabel(metric)
    plt.ylabel("Cells")

    plt.tight_layout()

    plt.savefig(
        OUTDIR / f"{metric}_histogram.png",
        dpi=300,
    )

    plt.close()


# Save annotated object

OUTPUT = PROJECT / "data" / "processed" / "GSE179640" / "gse179640_qc_metrics.h5ad"

adata.write_h5ad(
    OUTPUT,
    compression="gzip",
)

print("\nFinished.")
print(f"Saved: {OUTPUT}")
