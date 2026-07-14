rule extract_lymphoid:
    input:
        annotated=f"{PROCESSED_DIR}/gse318490_annotated.h5ad",
        config="config/lymphoid/gse318490_lymphoid_subset.yaml",
    output:
        subset=f"{PROCESSED_DIR}/gse318490_lymphoid_raw.h5ad",
        summary="results/lymphoid/lymphoid_subset_summary.csv",
        sample_summary="results/lymphoid/lymphoid_cells_by_sample.csv",
    log:
        "results/logs/10_extract_lymphoid.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/10_extract_lymphoid.py \
            > {log} 2>&1
        """


rule recluster_lymphoid:
    input:
        subset=f"{PROCESSED_DIR}/gse318490_lymphoid_raw.h5ad",
        config="config/lymphoid/gse318490_lymphoid_subset.yaml",
    output:
        reclustered=f"{PROCESSED_DIR}/gse318490_lymphoid_reclustered.h5ad",
        clusters="figures/lymphoid/umap_lymphoid_clusters.png",
        samples="figures/lymphoid/umap_lymphoid_by_sample.png",
        parent_annotation="figures/lymphoid/umap_lymphoid_parent_annotation.png",
    log:
        "results/logs/11_recluster_lymphoid.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/11_recluster_lymphoid.py \
            > {log} 2>&1
        """


rule lymphoid_cluster_markers:
    input:
        reclustered=f"{PROCESSED_DIR}/gse318490_lymphoid_reclustered.h5ad",
        markers="config/lymphoid/gse318490_lymphoid_markers.yaml",
    output:
        markers_h5ad=f"{PROCESSED_DIR}/gse318490_lymphoid_markers.h5ad",
        all_markers="results/lymphoid_markers/all_lymphoid_cluster_markers.csv",
        top_markers="results/lymphoid_markers/top25_markers_per_lymphoid_cluster.csv",
        availability="results/lymphoid_markers/lymphoid_marker_availability.csv",
        counts="results/lymphoid_markers/sample_lymphoid_cluster_counts.csv",
        proportions="results/lymphoid_markers/sample_lymphoid_cluster_proportions.csv",
        broad_dotplot="figures/lymphoid_markers/lymphoid_marker_dotplot.png",
        lineage_dotplot="figures/lymphoid_markers/dotplot_t_nk_lineage.png",
        cd4_ilc_dotplot="figures/lymphoid_markers/dotplot_cd4_ilc_treg.png",
        activation_dotplot="figures/lymphoid_markers/dotplot_activation_cycling.png",
    log:
        "results/logs/12_lymphoid_cluster_markers.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/12_lymphoid_cluster_markers.py \
            > {log} 2>&1
        """


rule annotate_lymphoid:
    input:
        markers=f"{PROCESSED_DIR}/gse318490_lymphoid_markers.h5ad",
        annotation="config/annotations/gse318490_lymphoid_annotation.csv",
    output:
        annotated=f"{PROCESSED_DIR}/gse318490_lymphoid_annotated.h5ad",
        summary="results/lymphoid_annotation/lymphoid_annotation_summary.csv",
        sample_counts="results/lymphoid_annotation/sample_lymphoid_cell_type_counts.csv",
        sample_proportions="results/lymphoid_annotation/sample_lymphoid_cell_type_proportions.csv",
        cell_types="figures/lymphoid_annotation/umap_lymphoid_cell_types.png",
        compartments="figures/lymphoid_annotation/umap_lymphoid_compartments.png",
        confidence="figures/lymphoid_annotation/umap_lymphoid_annotation_confidence.png",
        exclusion="figures/lymphoid_annotation/umap_lymphoid_exclusion_status.png",
    log:
        "results/logs/13_annotate_lymphoid.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/13_annotate_lymphoid.py \
            > {log} 2>&1
        """


rule nk_programs:
    input:
        annotated=f"{PROCESSED_DIR}/gse318490_lymphoid_annotated.h5ad",
        config="config/nk/gse318490_nk_programs.yaml",
    output:
        nk_h5ad=f"{PROCESSED_DIR}/gse318490_nk_programs.h5ad",
        cell_scores="results/nk_programs/nk_cell_program_scores.csv",
        sample_scores="results/nk_programs/nk_program_scores_by_sample.csv",
        state_scores="results/nk_programs/nk_program_scores_by_state.csv",
        gene_availability="results/nk_programs/nk_program_gene_availability.csv",
        availability_summary="results/nk_programs/nk_program_availability_summary.csv",
        state_counts="results/nk_programs/nk_state_counts_by_sample.csv",
        state_proportions="results/nk_programs/nk_state_proportions_by_sample.csv",
        violin="figures/nk_programs/nk_program_scores_by_state_violin.png",
        matrixplot="figures/nk_programs/nk_program_scores_by_state_matrixplot.png",
        program_umap="figures/nk_programs/nk_program_scores_umap.png",
        state_umap="figures/nk_programs/nk_states_and_samples_umap.png",
    log:
        "results/logs/14_nk_programs.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/14_nk_programs.py \
            > {log} 2>&1
        """


rule nk_sample_program_summary:
    input:
        nk_programs=f"{PROCESSED_DIR}/gse318490_nk_programs.h5ad",
        qc="results/nk_programs/nk_program_scores_by_sample_qc.csv",
    output:
        sample_summary="results/nk_sample_summary/fcgr3a_fgfbp2_nk_program_scores_by_sample.csv",
        median_matrix="results/nk_sample_summary/fcgr3a_fgfbp2_nk_program_median_matrix.csv",
        zscores="results/nk_sample_summary/fcgr3a_fgfbp2_nk_program_median_zscores.csv",
        kir_summary="results/nk_sample_summary/kir_nk_descriptive_summary.csv",
        state_comparison="results/nk_sample_summary/nk_state_program_median_comparison.csv",
        heatmap="figures/nk_sample_summary/fcgr3a_fgfbp2_nk_program_heatmap.png",
    log:
        "results/logs/15_nk_sample_program_summary.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/15_nk_sample_program_summary.py \
            > {log} 2>&1
        """


rule nk_sample_qc:
    input:
        sample_scores="results/nk_programs/nk_program_scores_by_sample.csv",
    output:
        qc="results/nk_programs/nk_program_scores_by_sample_qc.csv",
    run:
        import pandas as pd

        table = pd.read_csv(
            input.sample_scores
        )

        table["sample_analysis_status"] = table["n_cells"].apply(
            lambda n: "adequate" if n >= 30 else "low_n"
        )

        table["include_in_descriptive_heatmap"] = (
            table["n_cells"] >= 30
        )

        table.to_csv(
            output.qc,
            index=False,
        )


rule lymphoid_functional_programs:
    input:
        annotated=f"{PROCESSED_DIR}/gse318490_lymphoid_annotated.h5ad",
        config="config/lymphoid/gse318490_lymphoid_programs.yaml",
    output:
        programmes=f"{PROCESSED_DIR}/gse318490_lymphoid_programs.h5ad",
        cell_scores="results/lymphoid_programs/lymphoid_cell_program_scores.csv",
        state_scores="results/lymphoid_programs/lymphoid_program_scores_by_state.csv",
        compartment_scores="results/lymphoid_programs/lymphoid_program_scores_by_compartment.csv",
        gene_availability="results/lymphoid_programs/lymphoid_program_gene_availability.csv",
        availability_summary="results/lymphoid_programs/lymphoid_program_availability_summary.csv",
        state_matrix="figures/lymphoid_programs/lymphoid_program_matrixplot_by_state.png",
        compartment_matrix="figures/lymphoid_programs/lymphoid_program_matrixplot_by_compartment.png",
        programme_umap="figures/lymphoid_programs/lymphoid_program_scores_umap.png",
        annotation_umap="figures/lymphoid_programs/lymphoid_states_and_compartments_umap.png",
    log:
        "results/logs/16_lymphoid_functional_programs.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/16_lymphoid_functional_programs.py \
            > {log} 2>&1
        """


rule lymphoid_state_similarity:
    input:
        programmes=f"{PROCESSED_DIR}/gse318490_lymphoid_programs.h5ad",
    output:
        median_matrix="results/lymphoid_state_similarity/state_program_median_matrix.csv",
        mean_matrix="results/lymphoid_state_similarity/state_program_mean_matrix.csv",
        zscores="results/lymphoid_state_similarity/state_program_median_zscores.csv",
        similarity="results/lymphoid_state_similarity/state_functional_similarity_spearman.csv",
        ordered_similarity="results/lymphoid_state_similarity/state_functional_similarity_spearman_ordered.csv",
        ordered_zscores="results/lymphoid_state_similarity/state_program_median_zscores_ordered.csv",
        order="results/lymphoid_state_similarity/state_hierarchical_order.csv",
        summary="results/lymphoid_state_similarity/lymphoid_state_functional_summary.csv",
        similarity_figure="figures/lymphoid_state_similarity/lymphoid_state_functional_similarity.png",
        programme_figure="figures/lymphoid_state_similarity/lymphoid_state_programme_heatmap.png",
        dendrogram="figures/lymphoid_state_similarity/lymphoid_state_functional_dendrogram.png",
    log:
        "results/logs/17_lymphoid_state_similarity.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/17_lymphoid_state_similarity.py \
            > {log} 2>&1
        """


rule lymphoid_state_robustness:
    input:
        annotated=f"{PROCESSED_DIR}/gse318490_lymphoid_annotated.h5ad",
    output:
        counts="results/lymphoid_state_robustness/state_sample_counts.csv",
        presence="results/lymphoid_state_robustness/state_sample_presence.csv",
        state_summary="results/lymphoid_state_robustness/state_summary.csv",
        robustness_summary="results/lymphoid_state_robustness/state_robustness_summary.csv",
        counts_figure="figures/lymphoid_state_robustness/state_counts_heatmap.png",
        presence_figure="figures/lymphoid_state_robustness/state_presence_heatmap.png",
    log:
        "results/logs/18_lymphoid_state_robustness.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/18_lymphoid_state_robustness.py \
            > {log} 2>&1
        """
