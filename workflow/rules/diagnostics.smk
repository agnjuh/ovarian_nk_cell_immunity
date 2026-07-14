rule harmony_diagnostics:
    input:
        f"{PROCESSED_DIR}/gse318490_harmony.h5ad",
    output:
        sample_summary="results/harmony_diagnostics/sample_qc_summary.csv",
        cluster_summary="results/harmony_diagnostics/cluster_qc_summary.csv",
        cluster_counts="results/harmony_diagnostics/sample_cluster_counts.csv",
        cluster_proportions="results/harmony_diagnostics/sample_cluster_proportions.csv",
        sample_umap="figures/harmony_diagnostics/umap_harmony_by_sample.png",
        cluster_umap="figures/harmony_diagnostics/umap_harmony_by_cluster.png",
        genes_umap="figures/harmony_diagnostics/umap_harmony_n_genes_by_counts.png",
        counts_umap="figures/harmony_diagnostics/umap_harmony_total_counts.png",
        mito_umap="figures/harmony_diagnostics/umap_harmony_pct_counts_mt.png",
    log:
        "results/logs/06_harmony_diagnostics.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/06_harmony_diagnostics.py \
            > {log} 2>&1
        """
