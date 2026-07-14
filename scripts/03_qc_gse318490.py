from pathlib import Path
import scanpy as sc


PROJECT_DIR = Path(__file__).resolve().parents[1]
INPUT_FILE = PROJECT_DIR / "data" / "processed" / "gse318490_raw_combined.h5ad"
OUTPUT_FILE = PROJECT_DIR / "data" / "processed" / "gse318490_qc.h5ad"


def main():
    adata = sc.read_h5ad(INPUT_FILE)

    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )

    adata = adata[
        (adata.obs["n_genes_by_counts"] > 200)
        & (adata.obs["n_genes_by_counts"] < 7000)
        & (adata.obs["pct_counts_mt"] < 20)
    ].copy()

    adata.write_h5ad(OUTPUT_FILE)

    print(adata)
    print(f"Saved: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
