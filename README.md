# Omics in Practice

**Course:** Omics in Practice (NWI-BM094)  
**Programme:** MSc Medical Epigenomics, Radboud University

## Project overview

This repository contains scripts, processed data and analysis results from the Omics in Practice course. The project combines transcriptomic, proteomic and publicly available datasets to investigate molecular changes in K562 cells and the function of transcription factors.

The individual focus of this work is **ZBTB33**, including its genomic binding patterns, association with gene expression and potential role in cellular responses. Some analyses were performed jointly during the practical course and also include PBX2.

## Repository structure

```text
omics-in-practice/
├── data/
│   ├── metadata/             # Sample and ChIP-seq metadata
│   ├── processed/            # Processed BRB-seq and ChIP-seq data
│   └── reference/            # Reference datasets, including ZBTB33 binding
│
├── results/
│   ├── BRBseq/               # Differential expression, PCA and heatmaps
│   ├── ChIPseq/              # Binding, promoter and correlation analyses
│   ├── integration/          # Multi-omics integration and DepMap results
│   ├── pathway_enrichment/   # g:Profiler enrichment results
│   └── single_cell/          # PBMC marker-gene results
│
├── scripts/
│   ├── BRBseq/               # RNA-seq and proteomics analysis scripts
│   ├── ChIPseq/              # ChIP-seq integration scripts
│   └── integration/          # Integration, DepMap and candidate prioritisation
│
└── manuscript/               # Manuscript and results notes
```

## Analyses included

- **BRB-seq / RNA-seq:** Quality control, principal component analysis, differential expression and gene-expression visualisation across K562 timepoints.
- **Proteomics:** Protein abundance analysis and comparison with transcriptomic results.
- **ChIP-seq:** Analysis of ZBTB33 binding regions, promoter overlap and associations with histone modifications.
- **Multi-omics integration:** Integration of transcriptomic, proteomic and ChIP-seq results, including candidate-gene prioritisation.
- **DepMap:** CRISPR dependency analysis to investigate gene dependencies in K562 cells.
- **Pathway enrichment:** Functional enrichment analysis using g:Profiler.
- **Single-cell RNA-seq:** Exploratory analysis of a public 68K PBMC dataset, including cell-type marker analysis and comparisons with K562 expression data.

## Data and reproducibility

The repository contains selected processed datasets, analysis scripts, figures and result tables. Large raw sequencing files and original DepMap source files are not included.

Some scripts require input files or software environments that were available on the university server during the course. Therefore, the repository is intended primarily as a record of the analyses performed and their outputs, rather than a fully self-contained computational pipeline.

Laboratory protocols are documented separately and linked in the manuscript.

## Main software and resources

- R and Bioconductor, including DESeq2
- Python and Scanpy
- STARsolo
- Perseus
- g:Profiler
- DepMap

Software versions, parameters and additional methodological details are documented in the relevant analysis scripts and manuscript where available.
