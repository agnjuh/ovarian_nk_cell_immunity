from pathlib import Path
import scanpy as sc
import anndata as ad


PROJECT_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_DIR / "data" / "raw" / "GSE318490"
PROCESSED_DIR = PROJECT_DIR / "data" / "processed"

PROCESSED_DIR.mkdir(parents=True, exist_ok=True)


def main():
    sample_dirs = sorted([p for p in RAW_DIR.iterdir() if p.is_dir() and p.name.startswith("sp")])

    adatas = []

    for sample_dir in sample_dirs:
        sample_id = sample_dir.name
        print(f"Reading {sample_id}")

        adata = sc.read_10x_mtx(
            sample_dir,
            var_names="gene_symbols",
            cache=False,
        )

        adata.obs["sample_id"] = sample_id
        adata.obs_names = [f"{sample_id}_{barcode}" for barcode in adata.obs_names]

        adatas.append(adata)

    combined = ad.concat(
        adatas,
        join="outer",
        label="sample_id_concat",
        keys=[a.obs["sample_id"][0] for a in adatas],
        index_unique=None,
    )

    output_file = PROCESSED_DIR / "gse318490_raw_combined.h5ad"
    combined.write_h5ad(output_file)

    print()
    print(combined)
    print(f"Saved: {output_file}")


if __name__ == "__main__":
    main()
