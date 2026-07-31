# Cross-dataset NK comparison and validation
# Scripts 36–39
#


rule compare_hgsoc_endometriosis_nk:
    input:
        hgsoc=(
            "data/processed/"
            "gse318490_nk_programs.h5ad"
        ),
        endometriosis=(
            "data/processed/GSE179640/"
            "gse179640_nk_only_scored.h5ad"
        ),
    output:
        cell_scores=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_nk_scores_by_cell.csv"
        ),
        sample_scores=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_nk_scores_by_sample.csv"
        ),
        group_scores=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_nk_scores_by_group.csv"
        ),
        availability=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_signature_gene_availability.csv"
        ),
        omnibus=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_kruskal_wallis.csv"
        ),
        pairwise=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_pairwise_mannwhitney.csv"
        ),
        effects=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_effect_sizes.csv"
        ),
        boxplots=(
            "results/cross_dataset/"
            "hgsoc_endometriosis_nk_signature_boxplots.png"
        ),
        heatmap=(
            "results/cross_dataset/"
            "hgsoc_endometriosis_nk_sample_heatmap.png"
        ),
        pca=(
            "results/cross_dataset/"
            "hgsoc_endometriosis_nk_sample_pca.png"
        ),
        effect_plot=(
            "results/cross_dataset/"
            "hgsoc_endometriosis_nk_effect_sizes.png"
        ),
    log:
        "results/logs/36_compare_hgsoc_endometriosis_nk.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/36_compare_hgsoc_endometriosis_nk.py \
            > {log} 2>&1
        """


rule common_background_nk_sensitivity:
    input:
        hgsoc=(
            "data/processed/"
            "gse318490_nk_programs.h5ad"
        ),
        endometriosis=(
            "data/processed/GSE179640/"
            "gse179640_nk_only_scored.h5ad"
        ),
        previous_effects=(
            "data/metadata/cross_dataset/"
            "hgsoc_endometriosis_effect_sizes.csv"
        ),
    output:
        h5ad=(
            "data/processed/cross_dataset/"
            "hgsoc_endometriosis_nk_common_scored.h5ad"
        ),
        gene_space=(
            "data/metadata/cross_dataset/common_background/"
            "common_gene_space_summary.csv"
        ),
        availability=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_signature_availability.csv"
        ),
        cell_scores=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_nk_scores_by_cell.csv"
        ),
        sample_scores=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_nk_scores_by_sample.csv"
        ),
        group_scores=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_nk_scores_by_group.csv"
        ),
        omnibus=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_kruskal_wallis.csv"
        ),
        pairwise=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_pairwise_mannwhitney.csv"
        ),
        effects=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_effect_sizes.csv"
        ),
        robustness=(
            "data/metadata/cross_dataset/common_background/"
            "effect_size_robustness_comparison.csv"
        ),
        centroid=(
            "data/metadata/cross_dataset/common_background/"
            "distance_to_hgsoc_centroid.csv"
        ),
        effect_plot=(
            "results/cross_dataset/common_background/"
            "common_background_effect_sizes.png"
        ),
        centroid_plot=(
            "results/cross_dataset/common_background/"
            "distance_to_hgsoc_centroid.png"
        ),
    log:
        "results/logs/37_common_background_nk_sensitivity.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/37_common_background_nk_sensitivity.py \
            > {log} 2>&1
        """


rule validate_cross_dataset_nk_marker_genes:
    input:
        h5ad=(
            "data/processed/cross_dataset/"
            "hgsoc_endometriosis_nk_common_scored.h5ad"
        ),
    output:
        sample_expression=(
            "data/metadata/cross_dataset/marker_validation/"
            "nk_marker_expression_by_sample.csv"
        ),
        group_expression=(
            "data/metadata/cross_dataset/marker_validation/"
            "nk_marker_expression_by_group.csv"
        ),
        pairwise=(
            "data/metadata/cross_dataset/marker_validation/"
            "nk_marker_pairwise_mannwhitney.csv"
        ),
        effects=(
            "data/metadata/cross_dataset/marker_validation/"
            "nk_marker_effect_sizes.csv"
        ),
        expression_heatmap=(
            "results/cross_dataset/marker_validation/"
            "nk_marker_group_expression_heatmap.png"
        ),
        dotplot=(
            "results/cross_dataset/marker_validation/"
            "nk_marker_group_dotplot.png"
        ),
        effect_heatmap=(
            "results/cross_dataset/marker_validation/"
            "nk_marker_effect_size_heatmap.png"
        ),
    log:
        "results/logs/38_validate_cross_dataset_nk_marker_genes.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/38_validate_cross_dataset_nk_marker_genes.py \
            > {log} 2>&1
        """


rule build_cross_dataset_summary_figure:
    input:
        group_scores=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_nk_scores_by_group.csv"
        ),
        sample_scores=(
            "data/metadata/cross_dataset/common_background/"
            "common_background_nk_scores_by_sample.csv"
        ),
        centroid=(
            "data/metadata/cross_dataset/common_background/"
            "distance_to_hgsoc_centroid.csv"
        ),
        marker_groups=(
            "data/metadata/cross_dataset/marker_validation/"
            "nk_marker_expression_by_group.csv"
        ),
        marker_tests=(
            "data/metadata/cross_dataset/marker_validation/"
            "nk_marker_pairwise_mannwhitney.csv"
        ),
    output:
        png=(
            "results/cross_dataset/summary_figure/"
            "figure_1_cross_dataset_nk_summary.png"
        ),
        pdf=(
            "results/cross_dataset/summary_figure/"
            "figure_1_cross_dataset_nk_summary.pdf"
        ),
        values=(
            "results/cross_dataset/summary_figure/"
            "figure_1_summary_values.csv"
        ),
    log:
        "results/logs/39_build_cross_dataset_summary_figure.log",
    shell:
        """
        mkdir -p results/logs
        python scripts/39_build_cross_dataset_summary_figure.py \
            > {log} 2>&1
        """
