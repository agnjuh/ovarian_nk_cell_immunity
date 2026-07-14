rule inspect_gse318490:
    input:
        matrices=RAW_MATRIX_FILES,
        barcodes=RAW_BARCODE_FILES,
        features=RAW_FEATURE_FILES,
    output:
        f"{METADATA_DIR}/gse318490_sample_summary.csv",
    log:
        "results/logs/01_inspect_gse318490.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/01_inspect_gse318490.py \
            > {log} 2>&1
        """


rule build_gse318490_h5ad:
    input:
        summary=f"{METADATA_DIR}/gse318490_sample_summary.csv",
        matrices=RAW_MATRIX_FILES,
        barcodes=RAW_BARCODE_FILES,
        features=RAW_FEATURE_FILES,
    output:
        f"{PROCESSED_DIR}/gse318490_raw_combined.h5ad",
    log:
        "results/logs/02_build_gse318490_h5ad.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/02_build_gse318490_h5ad.py \
            > {log} 2>&1
        """
