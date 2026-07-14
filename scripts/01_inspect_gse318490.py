from pathlib import Path
import scanpy as sc
import pandas as pd


PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_DIR / "data" / "raw" / "GSE318490"
METADATA_DIR = PROJECT_DIR / "data" / "metadata"

METADATA_DIR.mkdir(parents=True, exist_ok=True)


def main():
    sample_dirs = sorted([p for p in RAW_DIR.iterdir() if p.is_dir() and p.name.startswith("sp")])

    summary = []

    for sample_dir in sample_dirs:
        adata = sc.read_10x_mtx(
            sample_dir,
            var_names="gene_symbols",
            cache=False,
        )

        sample_id = sample_dir.name

        summary.append(
            {
                "sample_id": sample_id,
                "n_cells": adata.n_obs,
                "n_genes": adata.n_vars,
            }
        )

        print(f"{sample_id}: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

    summary_df = pd.DataFrame(summary)
    output_file = METADATA_DIR / "gse318490_sample_summary.csv"
    summary_df.to_csv(output_file, index=False)

    print()
    print(f"Saved sample summary to: {output_file}")


if __name__ == "__main__":
    main()
