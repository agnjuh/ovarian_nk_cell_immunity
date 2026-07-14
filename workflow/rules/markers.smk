rule cluster_markers:
    input:
        f"{PROCESSED_DIR}/gse318490_harmony.h5ad",
    output:
        markers_h5ad=f"{PROCESSED_DIR}/gse318490_markers.h5ad",
        all_markers="results/cluster_markers/all_cluster_markers.csv",
        top_markers="results/cluster_markers/top20_markers_per_cluster.csv",
        dotplot="figures/cluster_markers/broad_cell_type_marker_dotplot.png",
        matrixplot="figures/cluster_markers/broad_cell_type_marker_matrixplot.png",
    log:
        "results/logs/07_cluster_markers.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/07_cluster_markers.py \
            > {log} 2>&1
        """
