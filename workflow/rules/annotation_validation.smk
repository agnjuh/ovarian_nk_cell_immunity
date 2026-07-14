rule annotation_marker_validation:
    input:
        annotated=f"{PROCESSED_DIR}/gse318490_annotated.h5ad",
        markers="config/markers/gse318490_marker_panels.yaml",
    output:
        availability="results/annotation_validation/marker_gene_availability.csv",
        summary="results/annotation_validation/marker_panel_summary.csv",
        tnk_dotplot="figures/annotation_validation/dotplot_t_nk.png",
        bplasma_dotplot="figures/annotation_validation/dotplot_b_plasma.png",
        myeloid_dotplot="figures/annotation_validation/dotplot_myeloid.png",
        stromal_dotplot="figures/annotation_validation/dotplot_stromal.png",
        endothelial_dotplot="figures/annotation_validation/dotplot_endothelial.png",
        epithelial_dotplot="figures/annotation_validation/dotplot_epithelial_mesothelial.png",
        mast_dotplot="figures/annotation_validation/dotplot_mast.png",
        cycling_dotplot="figures/annotation_validation/dotplot_cycling.png",
        tnk_features="figures/annotation_validation/featureplot_t_nk.png",
        myeloid_features="figures/annotation_validation/featureplot_myeloid.png",
        stromal_features="figures/annotation_validation/featureplot_stromal_epithelial.png",
    log:
        "results/logs/09_annotation_marker_validation.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/09_annotation_marker_validation.py \
            > {log} 2>&1
        """
