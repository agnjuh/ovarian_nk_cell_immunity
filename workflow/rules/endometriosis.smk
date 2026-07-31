# GSE179640 endometriosis single-cell workflow
# Scripts 21–35
#

from pathlib import Path


ENDOMETRIOSIS_RAW_H5 = sorted(
    str(path)
    for path in Path("data/raw/GSE179640").glob(
        "*_filtered_feature_bc_matrix.h5"
    )
)


rule inspect_gse179640:
    input:
        ENDOMETRIOSIS_RAW_H5,
    output:
        summary=(
            "data/metadata/GSE179640/"
            "gse179640_sample_summary.csv"
        ),
    log:
        "results/logs/21_inspect_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/21_inspect_gse179640.py \
            > {log} 2>&1
        """


rule build_gse179640_h5ad:
    input:
        inspection=(
            "data/metadata/GSE179640/"
            "gse179640_sample_summary.csv"
        ),
        raw_h5=ENDOMETRIOSIS_RAW_H5,
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_raw_combined.h5ad"
        ),
        sample_summary=(
            "data/metadata/GSE179640/"
            "gse179640_combined_sample_summary.csv"
        ),
    log:
        "results/logs/22_build_gse179640_h5ad.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/22_build_gse179640_h5ad.py \
            > {log} 2>&1
        """


rule qc_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_raw_combined.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_qc_metrics.h5ad"
        ),
        genes_violin=(
            "results/qc/GSE179640/"
            "n_genes_by_counts_violin.png"
        ),
        counts_violin=(
            "results/qc/GSE179640/"
            "total_counts_violin.png"
        ),
        mito_violin=(
            "results/qc/GSE179640/"
            "pct_counts_mt_violin.png"
        ),
    log:
        "results/logs/23_qc_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/23_qc_gse179640.py \
            > {log} 2>&1
        """


rule qc_diagnostics_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_qc_metrics.h5ad"
        ),
    output:
        sample_summary=(
            "data/metadata/GSE179640/"
            "gse179640_qc_summary_by_sample.csv"
        ),
        thresholds=(
            "data/metadata/GSE179640/"
            "gse179640_candidate_qc_thresholds.csv"
        ),
        retention=(
            "data/metadata/GSE179640/"
            "gse179640_candidate_retention_by_sample.csv"
        ),
        genes_boxplot=(
            "results/qc/GSE179640/"
            "n_genes_by_sample_boxplot.png"
        ),
        mito_boxplot=(
            "results/qc/GSE179640/"
            "pct_mt_by_sample_boxplot.png"
        ),
    log:
        "results/logs/24_qc_diagnostics_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/24_qc_diagnostics_gse179640.py \
            > {log} 2>&1
        """


rule filter_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_qc_metrics.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_qc.h5ad"
        ),
        summary=(
            "data/metadata/GSE179640/"
            "gse179640_filtering_summary.csv"
        ),
        retention=(
            "data/metadata/GSE179640/"
            "gse179640_qc_retention_by_sample.csv"
        ),
    log:
        "results/logs/25_filter_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/25_filter_gse179640.py \
            > {log} 2>&1
        """


rule detect_doublets_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_qc.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_doublet_scores.h5ad"
        ),
        summary=(
            "data/metadata/GSE179640/"
            "gse179640_doublet_summary_by_sample.csv"
        ),
    log:
        "results/logs/26_detect_doublets_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/26_detect_doublets_gse179640.py \
            > {log} 2>&1
        """


rule preprocess_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_doublet_scores.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_preprocessed.h5ad"
        ),
    log:
        "results/logs/27_preprocess_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/27_preprocess_gse179640.py \
            > {log} 2>&1
        """


rule inspect_clusters_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_preprocessed.h5ad"
        ),
    output:
        counts=(
            "data/metadata/GSE179640/"
            "gse179640_leiden_cluster_counts.csv"
        ),
        qc_summary=(
            "data/metadata/GSE179640/"
            "gse179640_cluster_qc_summary.csv"
        ),
        all_markers=(
            "results/markers/GSE179640/"
            "gse179640_leiden_markers_wilcoxon.csv"
        ),
        top_markers=(
            "results/markers/GSE179640/"
            "gse179640_leiden_top20_markers.csv"
        ),
        umap=(
            "results/clustering/GSE179640/"
            "gse179640_umap_leiden.png"
        ),
        marker_dotplot=(
            "results/clustering/GSE179640/"
            "gse179640_leiden_canonical_marker_dotplot.png"
        ),
    log:
        "results/logs/28_inspect_clusters_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/28_inspect_clusters_gse179640.py \
            > {log} 2>&1
        """


rule annotate_broad_lineages_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_preprocessed.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_broad_annotated.h5ad"
        ),
        annotations=(
            "data/metadata/GSE179640/"
            "gse179640_broad_cluster_annotations.csv"
        ),
        counts=(
            "data/metadata/GSE179640/"
            "gse179640_broad_lineage_counts.csv"
        ),
        tissue=(
            "data/metadata/GSE179640/"
            "gse179640_broad_lineage_by_tissue.csv"
        ),
        umap=(
            "results/annotation/GSE179640/"
            "gse179640_umap_broad_lineage.png"
        ),
    log:
        "results/logs/29_annotate_broad_lineages_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/29_annotate_broad_lineages_gse179640.py \
            > {log} 2>&1
        """


rule recluster_nkt_gse179640:
    input:
        counts=(
            "data/processed/GSE179640/"
            "gse179640_doublet_scores.h5ad"
        ),
        annotated=(
            "data/processed/GSE179640/"
            "gse179640_broad_annotated.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_nkt_reclustered.h5ad"
        ),
        subset_summary=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_subset_summary.csv"
        ),
        cluster_counts=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_counts.csv"
        ),
        tissue_counts=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_by_tissue.csv"
        ),
        sample_counts=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_by_sample.csv"
        ),
        umap=(
            "results/nkt/GSE179640/"
            "gse179640_nkt_umap_leiden.png"
        ),
    log:
        "results/logs/30_recluster_nkt_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/30_recluster_nkt_gse179640.py \
            > {log} 2>&1
        """


rule rank_nkt_markers_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_nkt_reclustered.h5ad"
        ),
    output:
        all_markers=(
            "results/markers/GSE179640/nkt/"
            "gse179640_nkt_markers_wilcoxon.csv"
        ),
        top20=(
            "results/markers/GSE179640/nkt/"
            "gse179640_nkt_top20_markers.csv"
        ),
        top10=(
            "results/markers/GSE179640/nkt/"
            "gse179640_nkt_top10_markers.csv"
        ),
        composition=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_composition.csv"
        ),
        donor=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_by_donor.csv"
        ),
        tissue_proportions=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_by_tissue_proportions.csv"
        ),
        dotplot=(
            "results/nkt/GSE179640/"
            "gse179640_nkt_top5_marker_dotplot.png"
        ),
        matrixplot=(
            "results/nkt/GSE179640/"
            "gse179640_nkt_top5_marker_matrixplot.png"
        ),
    log:
        "results/logs/31_rank_nkt_markers_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/31_rank_nkt_markers_gse179640.py \
            > {log} 2>&1
        """


rule annotate_nkt_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_nkt_reclustered.h5ad"
        ),
    output:
        annotated=(
            "data/processed/GSE179640/"
            "gse179640_nkt_annotated.h5ad"
        ),
        clean=(
            "data/processed/GSE179640/"
            "gse179640_nkt_clean.h5ad"
        ),
        annotations=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_cluster_annotations.csv"
        ),
        state_counts=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_counts.csv"
        ),
        tissue_proportions=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_by_tissue_proportions.csv"
        ),
        donor_proportions=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_by_donor_proportions.csv"
        ),
        state_umap=(
            "results/nkt/GSE179640/"
            "gse179640_nkt_umap_state.png"
        ),
    log:
        "results/logs/32_annotate_nkt_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/32_annotate_nkt_gse179640.py \
            > {log} 2>&1
        """


rule compare_nkt_state_composition_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_nkt_clean.h5ad"
        ),
    output:
        sample_design=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_sample_design.csv"
        ),
        sample_proportions=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_proportions_by_sample.csv"
        ),
        donor_tissue=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_proportions_by_donor_tissue.csv"
        ),
        tissue_summary=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_tissue_summary.csv"
        ),
        omnibus=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_kruskal_wallis.csv"
        ),
        paired=(
            "data/metadata/GSE179640/"
            "gse179640_nkt_state_paired_wilcoxon.csv"
        ),
        heatmap=(
            "results/nkt/GSE179640/composition/"
            "gse179640_nkt_state_mean_proportion_heatmap.png"
        ),
        boxplots=(
            "results/nkt/GSE179640/composition/"
            "gse179640_selected_nkt_state_sample_boxplots.png"
        ),
    log:
        "results/logs/33_compare_nkt_state_composition_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/33_compare_nkt_state_composition_gse179640.py \
            > {log} 2>&1
        """


rule analyse_nk_states_gse179640:
    input:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_nkt_clean.h5ad"
        ),
    output:
        h5ad=(
            "data/processed/GSE179640/"
            "gse179640_nk_only_scored.h5ad"
        ),
        gene_sets=(
            "data/metadata/GSE179640/"
            "gse179640_nk_signature_gene_sets.csv"
        ),
        cell_counts=(
            "data/metadata/GSE179640/"
            "gse179640_nk_state_counts.csv"
        ),
        sample_composition=(
            "data/metadata/GSE179640/"
            "gse179640_nk_state_composition_by_sample.csv"
        ),
        donor_tissue=(
            "data/metadata/GSE179640/"
            "gse179640_nk_state_composition_by_donor_tissue.csv"
        ),
        sample_scores=(
            "data/metadata/GSE179640/"
            "gse179640_nk_signature_scores_by_sample.csv"
        ),
        state_scores=(
            "data/metadata/GSE179640/"
            "gse179640_nk_signature_scores_by_state.csv"
        ),
        maturation_ratio=(
            "data/metadata/GSE179640/"
            "gse179640_nk_maturation_ratio_by_sample.csv"
        ),
        score_boxplots=(
            "results/nk/GSE179640/"
            "gse179640_nk_signature_score_boxplots.png"
        ),
        composition_heatmap=(
            "results/nk/GSE179640/"
            "gse179640_nk_state_composition_heatmap.png"
        ),
    log:
        "results/logs/34_analyse_nk_states_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/34_analyse_nk_states_gse179640.py \
            > {log} 2>&1
        """


rule test_nk_sample_level_gse179640:
    input:
        ratio=(
            "data/metadata/GSE179640/"
            "gse179640_nk_maturation_ratio_by_sample.csv"
        ),
        scores=(
            "data/metadata/GSE179640/"
            "gse179640_nk_signature_scores_by_sample.csv"
        ),
    output:
        filtered=(
            "data/metadata/GSE179640/"
            "gse179640_nk_sample_level_filtered.csv"
        ),
        group_summary=(
            "data/metadata/GSE179640/"
            "gse179640_nk_sample_level_group_summary.csv"
        ),
        omnibus=(
            "data/metadata/GSE179640/"
            "gse179640_nk_sample_level_kruskal_wallis.csv"
        ),
        pairwise=(
            "data/metadata/GSE179640/"
            "gse179640_nk_sample_level_pairwise_mannwhitney.csv"
        ),
        paired=(
            "data/metadata/GSE179640/"
            "gse179640_nk_sample_level_paired_wilcoxon.csv"
        ),
        figure=(
            "results/nk/GSE179640/statistics/"
            "gse179640_nk_maturation_balance_filtered.png"
        ),
    log:
        "results/logs/35_test_nk_sample_level_gse179640.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/35_test_nk_sample_level_gse179640.py \
            > {log} 2>&1
        """
