# Ovarian NK cell immunity

*A reproducible single-cell transcriptomics workflow for characterising lymphoid and natural killer cell states in high-grade serous ovarian cancer and endometriosis and evaluating their robustness across independent datasets.*

## Overview

Natural killer (NK) cells are central components of innate immune surveillance, but their functional state is strongly influenced by the tissue microenvironment. In high-grade serous ovarian cancer (HGSOC), NK-cell activity may be altered by tumour-associated immune regulation. Endometriosis is also characterised by chronic inflammation, tissue remodelling and local immune dysregulation, providing an independent biological context in which to examine NK-cell transcriptional states.

This repository implements a modular single-cell RNA-sequencing workflow for:

- quality control and preprocessing;
- sample-aware integration;
- broad cell-lineage annotation;
- independent lymphoid and NK/T-cell reclustering;
- marker-supported cell-state annotation;
- NK functional programme scoring;
- sample-level composition and programme analysis;
- cross-dataset comparison between HGSOC and endometriosis;
- robustness analysis in a shared gene-expression space;
- cross-dataset marker validation.

The complete analysis is organised as a Snakemake workflow connecting raw expression matrices to processed AnnData objects, statistical summaries and publication-quality figures.

## Scientific rationale

Single-cell analyses frequently identify cell populations that appear specific to an individual cohort, sequencing experiment or analytical representation. This makes it difficult to distinguish reproducible biological states from dataset-specific technical or compositional effects.

The workflow therefore combines within-dataset NK-cell characterisation with cross-dataset evaluation. HGSOC and endometriosis are processed independently before their NK-cell programmes are compared at the sample level. Additional analyses restrict both datasets to a common gene background and test whether the observed programme-level differences remain detectable in a shared feature space.

The analysis does not assume that identically named clusters represent identical biological populations. Annotation, programme scoring, composition analysis and marker-level validation are therefore evaluated together.

---

## Datasets

### GSE318490: high-grade serous ovarian cancer

| Property | Value |
|---|---|
| GEO accession | GSE318490 |
| Disease context | High-grade serous ovarian cancer |
| Assay | Single-cell RNA sequencing |
| Samples analysed | 10 |
| Initial combined dataset | 111,452 cells × 33,538 genes |
| Integration method | Harmony |

The HGSOC workflow performs broad cell annotation followed by independent reclustering of the lymphoid compartment. The refined lymphoid analysis includes T-cell, innate-like lymphoid and NK-cell states, functional programme scoring and state-level robustness analysis.

The lymphoid subset contains 29,819 cells. Sixteen transcriptional clusters were resolved during lymphoid reclustering. After annotation and contaminant exclusion, the NK compartment contains 966 cells distributed across an FCGR3A/FGFBP2-associated state and a smaller KIR-enriched state.

The KIR-enriched state was detected only in one sample and is therefore treated as a sample-specific state rather than a broadly reproduced population.

### GSE179640: endometriosis

| Property | Value |
|---|---|
| GEO accession | GSE179640 |
| Disease context | Endometriosis |
| Assay | Single-cell RNA sequencing |
| Primary role | Independent NK-state analysis and cross-dataset comparison |

The endometriosis workflow includes:

1. raw matrix inspection and construction of a combined AnnData object;
2. quality-control metric calculation and diagnostic visualisation;
3. cell filtering and doublet detection;
4. preprocessing and dimensionality reduction;
5. broad lineage annotation;
6. NK/T-cell extraction and independent reclustering;
7. marker ranking and NK/T-state annotation;
8. tissue- and sample-level composition analysis;
9. NK functional programme scoring;
10. donor-aware and sample-level statistical testing.

The analysis retains tissue and donor metadata so that cell-state proportions and transcriptional programme scores can be evaluated at the biological-sample level rather than treating individual cells as independent replicates.

---

## Analysis design

    GSE318490: HGSOC                         GSE179640: endometriosis
            │                                           │
            ▼                                           ▼
    Raw matrix inspection                       Raw matrix inspection
            │                                           │
            ▼                                           ▼
    AnnData construction                         AnnData construction
            │                                           │
            ▼                                           ▼
    Quality control                              Quality control
            │                                           │
            ▼                                           ▼
    Preprocessing and integration                Filtering and doublet detection
            │                                           │
            ▼                                           ▼
    Broad lineage annotation                     Preprocessing and clustering
            │                                           │
            ▼                                           ▼
    Lymphoid extraction                          Broad lineage annotation
            │                                           │
            ▼                                           ▼
    Lymphoid reclustering                        NK/T-cell reclustering
            │                                           │
            ▼                                           ▼
    Lymphoid and NK annotation                   NK/T-state annotation
            │                                           │
            ▼                                           ▼
    Functional programme scoring                 Functional programme scoring
            │                                           │
            └─────────────────────┬─────────────────────┘
                                  │
                                  ▼
                        Cross-dataset comparison
                                  │
                                  ▼
                      Common-background sensitivity
                                  │
                                  ▼
                       Marker-level validation
                                  │
                                  ▼
                         Integrated summary figure

---

## Cross-dataset NK analysis

The cross-dataset workflow compares NK-cell transcriptional programmes across:

- HGSOC;
- endometriosis-associated eutopic endometrium;
- endometriotic lesion-associated tissue groups represented in GSE179640.

The comparison is performed using sample-level summaries derived independently from each dataset. This avoids interpreting thousands of cells from the same donor as independent biological replicates.

The cross-dataset workflow includes:

- harmonised NK functional signatures;
- per-cell and per-sample score summaries;
- group-level effect-size estimation;
- non-parametric statistical testing;
- sample-level principal-component analysis;
- programme-score heatmaps;
- shared-gene-space sensitivity analysis;
- distance-to-HGSOC-centroid analysis;
- marker-gene validation across biological groups;
- an integrated summary figure.

## Cross-dataset summary

<p align="center">
  <img src="docs/figures/cross_dataset_nk_summary.png" width="100%" alt="Cross-dataset NK-cell summary">
</p>

**Figure 1. Cross-dataset comparison of NK-cell states in HGSOC and endometriosis.**  
The figure integrates sample-level NK functional programme scores, programme-level effect sizes, shared-background sensitivity analysis and marker-gene validation. The corresponding numerical values are exported to `results/cross_dataset/summary_figure/figure_1_summary_values.csv`.

The figure should be interpreted as a comparison of transcriptional programmes across independently processed datasets, not as evidence that every observed difference is disease-specific. Cohort composition, tissue source, sample processing and sequencing design may also contribute to cross-dataset variation.

---

## Analysis workflow

### HGSOC workflow

The HGSOC analysis is implemented primarily in scripts `01`–`18`.

    01–04  Data inspection, AnnData construction, QC and preprocessing
    08–09  Broad cell annotation and marker validation
    10–13  Lymphoid extraction, reclustering, marker analysis and annotation
    14–15  NK functional programmes and sample-level summaries
    16–18  Pan-lymphoid programmes, state similarity and robustness

### Endometriosis workflow

The endometriosis analysis is implemented in scripts `21`–`35`.

    21      Inspect GSE179640 input files
    22      Build the combined AnnData object
    23      Calculate quality-control metrics
    24      Generate QC diagnostic figures
    25      Apply cell-level filtering
    26      Detect potential doublets
    27      Preprocess and construct the integrated representation
    28      Inspect clusters and diagnostic markers
    29      Annotate broad cell lineages
    30      Extract and recluster NK/T cells
    31      Rank NK/T-cluster marker genes
    32      Annotate NK/T-cell states
    33      Compare NK/T-state composition
    34      Analyse NK functional states
    35      Perform sample-level NK statistical analysis

Scripts `24`, `28` and `31` are primarily diagnostic. Their outputs support threshold selection, annotation and interpretation but do not constitute independent biological tests.

### Cross-dataset workflow

The comparative analysis is implemented in scripts `36`–`39`.

    36      Compare HGSOC and endometriosis NK programmes
    37      Test robustness in a common gene background
    38      Validate cross-dataset NK marker genes
    39      Construct the integrated summary figure

---

## Functional programme analysis

The repository evaluates predefined transcriptional programmes associated with NK-cell biology. Depending on the dataset and analysis stage, these include programmes related to:

- cytotoxic effector function;
- NK-cell maturation;
- tissue residency;
- cytokine responsiveness;
- interferon-associated activity;
- cellular stress and activation;
- inhibitory or regulatory receptor expression.

Programme scores are interpreted as relative transcriptional summaries. They are not direct measurements of cytotoxic activity, cytokine secretion or receptor-mediated cellular function.

Gene availability is checked before scoring so that missing features can be identified explicitly. Cross-dataset sensitivity analysis further restricts comparisons to a common gene space.

---

## Statistical framework

Where biological replicate information is available, inferential analyses are performed on donor- or sample-level summaries.

The workflow uses:

- Kruskal–Wallis tests for multi-group comparisons;
- Mann–Whitney U tests for independent pairwise comparisons;
- Wilcoxon signed-rank tests for paired tissue comparisons;
- false-discovery-rate correction for multiple testing;
- programme-level effect sizes;
- sample-level dimensionality reduction and distance analyses.

Cell-level visualisations are used to describe transcriptional distributions, whereas sample-level summaries provide the principal unit for group comparisons.

---

## Main outputs

### Processed HGSOC objects

    data/processed/
    ├── gse318490_raw_combined.h5ad
    ├── gse318490_qc.h5ad
    ├── gse318490_preprocessed.h5ad
    └── gse318490_harmony.h5ad

### Processed endometriosis objects

    data/processed/GSE179640/
    ├── gse179640_raw_combined.h5ad
    ├── gse179640_qc_metrics.h5ad
    ├── gse179640_qc.h5ad
    ├── gse179640_doublet_scores.h5ad
    ├── gse179640_preprocessed.h5ad
    ├── gse179640_broad_annotated.h5ad
    ├── gse179640_nkt_reclustered.h5ad
    ├── gse179640_nkt_annotated.h5ad
    ├── gse179640_nkt_clean.h5ad
    └── gse179640_nk_only_scored.h5ad

### Cross-dataset object

    data/processed/cross_dataset/
    └── hgsoc_endometriosis_nk_common_scored.h5ad

### Cross-dataset figures

    results/cross_dataset/
    ├── hgsoc_endometriosis_nk_signature_boxplots.png
    ├── hgsoc_endometriosis_nk_sample_heatmap.png
    ├── hgsoc_endometriosis_nk_sample_pca.png
    ├── hgsoc_endometriosis_nk_effect_sizes.png
    ├── common_background/
    │   ├── common_background_effect_sizes.png
    │   └── distance_to_hgsoc_centroid.png
    ├── marker_validation/
    │   ├── nk_marker_effect_size_heatmap.png
    │   ├── nk_marker_group_dotplot.png
    │   └── nk_marker_group_expression_heatmap.png
    └── summary_figure/
        ├── figure_1_cross_dataset_nk_summary.png
        ├── figure_1_cross_dataset_nk_summary.pdf
        └── figure_1_summary_values.csv

Large processed objects and complete result directories may be excluded from version control. Selected figures used in the README are stored under `docs/figures/`.

---

## Repository structure

    ovarian_nk_cell_immunity/
    ├── config/
    │   └── Analysis parameters, marker panels and programme definitions
    ├── data/
    │   ├── raw/
    │   ├── processed/
    │   └── metadata/
    ├── docs/
    │   └── figures/
    ├── notebooks/
    ├── results/
    ├── scripts/
    │   ├── 01–18  HGSOC and lymphoid/NK workflow
    │   ├── 21–35  Endometriosis workflow
    │   └── 36–39  Cross-dataset workflow
    ├── src/
    ├── workflow/
    │   └── rules/
    │       ├── endometriosis.smk
    │       └── cross_dataset.smk
    ├── environment.yml
    ├── Snakefile
    └── README.md

---

## Reproducibility

### 1. Clone the repository

    git clone https://github.com/agnjuh/ovarian_nk_cell_immunity.git
    cd ovarian_nk_cell_immunity

### 2. Create the Conda environment

    conda env create -f environment.yml
    conda activate ovarian_nk_cell_immunity

### 3. Add the raw datasets

Place the downloaded source files in the corresponding directories:

    data/raw/GSE318490/
    data/raw/GSE179640/

Raw sequencing and processed `.h5ad` files are not distributed through Git because of their size.

### 4. Inspect the workflow

    snakemake --lint
    snakemake --dry-run --printshellcmds

### 5. Run the complete workflow

    snakemake \
      --cores 1 \
      --rerun-incomplete \
      --printshellcmds \
      --show-failed-logs

The number of cores can be increased according to the available system resources.

### 6. Generate the cross-dataset summary figure

    snakemake \
      --cores 1 \
      results/cross_dataset/summary_figure/figure_1_cross_dataset_nk_summary.png

---

## Software

The workflow is implemented in Python and Snakemake. Principal dependencies include:

- Python;
- Scanpy;
- AnnData;
- Harmony;
- Snakemake;
- pandas;
- NumPy;
- SciPy;
- scikit-learn;
- Matplotlib;
- Scrublet.

Exact package specifications are recorded in `environment.yml`.

---

## Interpretation and limitations

This repository provides a reproducible computational analysis of publicly available scRNA-seq datasets. Several limitations should be considered:

1. HGSOC and endometriosis were generated in separate studies and are not experimentally matched.
2. Tissue source, dissociation, library preparation, sequencing depth and cohort composition may influence cross-dataset comparisons.
3. Transcriptional programme scores are indirect summaries and do not replace functional assays.
4. Rare NK states may be sensitive to donor composition and cell-number thresholds.
5. Cell-state annotation depends on the combined interpretation of markers, programme activity, cluster structure and sample distribution.
6. Statistical comparisons are limited by the number of biological samples, not by the larger number of individual cells.
7. The cross-dataset analysis identifies similarities and differences in the analysed data but does not establish causality.

---

## Data availability

The source datasets are publicly available from the NCBI Gene Expression Omnibus:

- **GSE318490** — high-grade serous ovarian cancer single-cell RNA-seq;
- **GSE179640** — endometriosis single-cell RNA-seq.

Users should obtain the original data directly from GEO and comply with the terms and metadata supplied by the original investigators.

---

## Author

**Ágnes J. Juhász**

GitHub: [github.com/agnjuh](https://github.com/agnjuh)


---

## License

This repository is distributed under the MIT License. See [`LICENSE`](LICENSE) for details.

## Citation

This repository is an independent computational analysis of publicly available datasets. A formal repository citation will be added if an archived release with a persistent identifier is created.

When reusing the workflow or derived results, please also cite the original publications and GEO records associated with GSE318490 and GSE179640.
