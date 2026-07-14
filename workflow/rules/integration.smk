rule harmony_integration:
    input:
        f"{PROCESSED_DIR}/gse318490_preprocessed.h5ad",
    output:
        f"{PROCESSED_DIR}/gse318490_harmony.h5ad",
    log:
        "results/logs/05_harmony_integration.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/05_harmony_integration.py \
            > {log} 2>&1
        """
