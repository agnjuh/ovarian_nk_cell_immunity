#!/usr/bin/env python3

from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc
from scipy import sparse


PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_DIR / "data" / "raw" / "GSE179640"
OUTPUT_DIR = PROJECT_DIR / "data" / "processed" / "GSE179640"
METADATA_DIR = PROJECT_DIR / "data" / "metadata" / "GSE179640"

OUTPUT_FILE = OUTPUT_DIR / "gse179640_raw_combined.h5ad"
CELL_SUMMARY_FILE = METADATA_DIR / "gse179640_combined_sample_summary.csv"


def extract_sample_id(file_path: Path) -> str:
    """Remove the 10x filename suffix and retain the GEO/sample identifier."""
    suffixes = [
        "_filtered_feature_bc_matrix.h5",
        "_raw_feature_bc_matrix.h5",
    ]

    sample_id = file_path.name
    for suffix in suffixes:
        if sample_id.endswith(suffix):
            return sample_id[: -len(suffix)]

    return file_path.stem


def parse_sample_metadata(sample_id: str) -> dict[str, str]:
    """
    Parse only metadata that can be derived reliably from the filename.

    Examples:
        GSM6102532_C01_Ctrl
        GSM6102537_E01_EuE
        GSM6595254_E04_EcP
        GSM6102563_EOR01
    """
    parts = sample_id.split("_")

    gsm_id = parts[0]
    donor_id = parts[1] if len(parts) >= 2 else "unknown"
    tissue_code = parts[2] if len(parts) >= 3 else "unspecified"

    return {
        "gsm_id": gsm_id,
        "donor_id": donor_id,
        "tissue_code": tissue_code,
    }


def find_h5_files() -> list[Path]:
    """Find gene-expression H5 files recursively and exclude unrelated H5 files."""
    h5_files = sorted(
        path
        for path in RAW_DIR.rglob("*.h5")
        if "filtered_feature_bc_matrix" in path.name
    )

    if not h5_files:
        raise FileNotFoundError(
            f"No filtered_feature_bc_matrix.h5 files found under {RAW_DIR}"
        )

    return h5_files


def read_sample(file_path: Path) -> tuple[str, ad.AnnData, dict[str, str]]:
    sample_id = extract_sample_id(file_path)
    metadata = parse_sample_metadata(sample_id)

    print(f"Reading {sample_id} ...", flush=True)

    adata = sc.read_10x_h5(
        file_path,
        genome=None,
        gex_only=True,
    )

    # Several 10x files contain duplicated gene symbols.
    adata.var_names_make_unique()

    # Retain sparse count matrices for memory-efficient concatenation.
    if not sparse.issparse(adata.X):
        adata.X = sparse.csr_matrix(adata.X)
    else:
        adata.X = adata.X.tocsr()

    adata.obs_names = adata.obs_names.astype(str)

    adata.obs["gsm_id"] = metadata["gsm_id"]
    adata.obs["donor_id"] = metadata["donor_id"]
    adata.obs["tissue_code"] = metadata["tissue_code"]
    adata.obs["source_file"] = file_path.name

    print(
        f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes",
        flush=True,
    )

    return sample_id, adata, metadata


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    METADATA_DIR.mkdir(parents=True, exist_ok=True)

    h5_files = find_h5_files()

    print(f"Gene-expression H5 files found: {len(h5_files)}")
    print("HTO/MTX directories are not included in this object.\n")

    sample_objects: dict[str, ad.AnnData] = {}
    summary_rows: list[dict[str, object]] = []

    for file_path in h5_files:
        sample_id, adata, metadata = read_sample(file_path)

        if sample_id in sample_objects:
            raise ValueError(f"Duplicate sample identifier detected: {sample_id}")

        sample_objects[sample_id] = adata

        summary_rows.append(
            {
                "sample_id": sample_id,
                "gsm_id": metadata["gsm_id"],
                "donor_id": metadata["donor_id"],
                "tissue_code": metadata["tissue_code"],
                "n_cells": adata.n_obs,
                "n_genes_in_matrix": adata.n_vars,
                "source_file": file_path.name,
            }
        )

    print("\nConcatenating samples ...", flush=True)

    combined = ad.concat(
        sample_objects,
        axis=0,
        join="outer",
        merge="first",
        label="sample_id",
        index_unique="-",
        fill_value=0,
    )

    combined.X = combined.X.tocsr()

    categorical_columns = [
        "sample_id",
        "gsm_id",
        "donor_id",
        "tissue_code",
        "source_file",
    ]

    for column in categorical_columns:
        if column in combined.obs.columns:
            combined.obs[column] = combined.obs[column].astype("category")

    combined.uns["dataset"] = "GSE179640"
    combined.uns["data_level"] = "raw_filtered_gene_expression_counts"
    combined.uns["n_gene_expression_samples"] = len(sample_objects)
    combined.uns["hto_matrices_included"] = False

    summary = pd.DataFrame(summary_rows).sort_values("sample_id")
    summary.to_csv(CELL_SUMMARY_FILE, index=False)

    print(
        f"Combined object: {combined.n_obs:,} cells x "
        f"{combined.n_vars:,} genes"
    )
    print(f"Samples: {combined.obs['sample_id'].nunique()}")
    print(f"Donor identifiers: {combined.obs['donor_id'].nunique()}")
    print(f"Saving to: {OUTPUT_FILE}", flush=True)

    combined.write_h5ad(
        OUTPUT_FILE,
        compression="gzip",
    )

    print("\nCompleted successfully.")
    print(f"Saved AnnData: {OUTPUT_FILE}")
    print(f"Saved summary: {CELL_SUMMARY_FILE}")


if __name__ == "__main__":
    main()
