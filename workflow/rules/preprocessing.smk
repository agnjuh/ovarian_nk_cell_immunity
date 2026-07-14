rule qc_gse318490:
    input:
        f"{PROCESSED_DIR}/gse318490_raw_combined.h5ad",
    output:
        f"{PROCESSED_DIR}/gse318490_qc.h5ad",
    log:
        "results/logs/03_qc_gse318490.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/03_qc_gse318490.py \
            > {log} 2>&1
        """


rule preprocess_gse318490:
    input:
        f"{PROCESSED_DIR}/gse318490_qc.h5ad",
    output:
        f"{PROCESSED_DIR}/gse318490_preprocessed.h5ad",
    log:
        "results/logs/04_preprocess_gse318490.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/04_preprocess_gse318490.py \
            > {log} 2>&1
        """
