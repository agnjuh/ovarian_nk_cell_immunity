from pathlib import Path
import re

import pandas as pd
import scanpy as sc


PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_DIR / "data" / "raw" / "GSE179640"
METADATA_DIR = PROJECT_DIR / "data" / "metadata" / "GSE179640"

METADATA_DIR.mkdir(parents=True, exist_ok=True)


def parse_sample_metadata(sample_id: str) -> dict[str, str]:
    parts = sample_id.split("_")

    gsm = parts[0]
    patient_id = parts[1] if len(parts) > 1 else "unknown"
    tissue_code = parts[2] if len(parts) > 2 else "unknown"

    tissue_mapping = {
        "Ctrl": "control_endometrium",
        "EuE": "eutopic_endometrium",
        "EcP": "ectopic_peritoneal_lesion",
        "EcPA": "peritoneal_adjacent",
        "EcPA2": "peritoneal_adjacent",
        "EcO": "ectopic_ovarian_lesion",
    }

    if patient_id.startswith("EOR"):
        tissue_type = "organoid"
    else:
        tissue_type = tissue_mapping.get(tissue_code, "unknown")

    disease_status = (
        "control"
        if tissue_code == "Ctrl"
        else "endometriosis"
    )

    return {
        "sample_id": sample_id,
        "gsm": gsm,
        "patient_id": patient_id,
        "tissue_code": tissue_code,
        "tissue_type": tissue_type,
        "disease_status": disease_status,
    }


def sample_id_from_h5(path: Path) -> str:
    suffix = "_filtered_feature_bc_matrix.h5"
    if not path.name.endswith(suffix):
        raise ValueError(f"Unexpected H5 filename: {path.name}")
    return path.name[: -len(suffix)]


def read_sample(sample_path: Path):
    if sample_path.is_file() and sample_path.suffix == ".h5":
        sample_id = sample_id_from_h5(sample_path)
        adata = sc.read_10x_h5(sample_path)
        source_format = "h5"
        return sample_id, adata, source_format

    if sample_path.is_dir():
        sample_id = sample_path.name
        adata = sc.read_10x_mtx(
            sample_path,
            var_names="gene_symbols",
            cache=False,
        )
        source_format = "mtx"
        return sample_id, adata, source_format

    raise ValueError(f"Unsupported sample path: {sample_path}")


def main():
    h5_files = sorted(RAW_DIR.glob("*_filtered_feature_bc_matrix.h5"))

    mtx_dirs = sorted(
        path
        for path in RAW_DIR.iterdir()
        if path.is_dir()
        and (path / f"{path.name}_matrix.mtx.gz").exists()
    )

    sample_paths = h5_files + mtx_dirs

    if not sample_paths:
        raise FileNotFoundError(
            f"No supported single-cell files found in {RAW_DIR}"
        )

    summary = []

    for sample_path in sample_paths:
        sample_id, adata, source_format = read_sample(sample_path)

        metadata = parse_sample_metadata(sample_id)
        metadata.update(
            {
                "source_format": source_format,
                "n_cells": adata.n_obs,
                "n_genes": adata.n_vars,
            }
        )
        summary.append(metadata)

        print(
            f"{sample_id}: "
            f"{adata.n_obs:,} cells x {adata.n_vars:,} genes "
            f"({source_format})"
        )

    summary_df = pd.DataFrame(summary).sort_values("sample_id")

    output_file = METADATA_DIR / "gse179640_sample_summary.csv"
    summary_df.to_csv(output_file, index=False)

    print()
    print(f"Samples: {len(summary_df)}")
    print(f"Total cells before QC: {summary_df['n_cells'].sum():,}")
    print(f"Saved sample summary to: {output_file}")


if __name__ == "__main__":
    main()
