rule manual_annotation:
    input:
        markers=f"{PROCESSED_DIR}/gse318490_markers.h5ad",
        annotation="config/annotations/gse318490_manual_annotation.csv",
    output:
        annotated=f"{PROCESSED_DIR}/gse318490_annotated.h5ad",
        summary="results/annotation/manual_annotation_summary.csv",
        sample_counts="results/annotation/sample_cell_type_counts.csv",
        sample_proportions="results/annotation/sample_cell_type_proportions.csv",
        broad_umap="figures/annotation/umap_manual_annotation_broad.png",
        provisional_umap="figures/annotation/umap_manual_annotation_provisional.png",
        confidence_umap="figures/annotation/umap_annotation_confidence.png",
    log:
        "results/logs/08_manual_annotation.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/08_manual_annotation.py \
            > {log} 2>&1
        """
