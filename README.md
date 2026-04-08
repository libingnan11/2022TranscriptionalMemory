# Transcriptional Memory (2022)

This repository contains data analysis workflows and code for the study of Transcriptional Memory. It integrates multiple next-generation sequencing pipelines to explore epigenetic and transcriptional dynamics.

## Overview of Pipelines

The project leverages several different sequencing technologies, each with its dedicated data processing and downstream analysis code:

*   **MNase-Seq / ChIP-Seq**:
    *   Processing raw data using the `nf-core/mnaseseq` Nextflow pipeline.
    *   Normalizing and comparing bigWig files to track nucleosome dyads and histone modifications (e.g., H3K4me2, H3K4me3) around transcriptional start sites (TSS).
*   **RNA-Seq**:
    *   Aligning reads to the genome using `STAR`.
    *   Quantifying transcript abundances with `featureCounts`.
    *   Performing differential expression and memory effect quantification using `DESeq2`.
    *   Integrating spike-in normalization and analyzing changes across wild-type (WT) and mutant (e.g., *rrp6Δ*) strains during galactose induction and repression.
*   **Slam-Seq**:
    *   Analyzing nascent RNA turnover by tracking T-to-C conversions.
    *   Using the `nf-core/slamseq` (Slamdunk) pipeline for mapping and variant calling.
    *   Analyzing intrinsic affinity to nuclear decay pathways leveraging CRAC data.

## Directory Structure

To maintain a clean and structured repository, the code has been modularized:

*   **`analysis/`**: Contains the original R Markdown (`.Rmd`) notebooks detailing the analysis methodology, commands, and logic flow:
    *   `MNaseChIP.Rmd`
    *   `RNASEQ.Rmd`
    *   `Slamseq.Rmd`
*   **`scripts/`**: Houses all extracted, standalone scripts used throughout the analyses, organized by language. These are auto-formatted for maximum readability.
    *   **`R/`**: Contains pure R scripts for data wrangling, statistical analysis, and plot generation (`RNASEQ.R`, `Slamseq.R`).
    *   **`bash/`**: Contains shell scripts for initiating bioinformatics pipelines (e.g., Nextflow, `deepTools`, `featureCounts`) and interacting with high-performance computing clusters (`MNaseChIP.sh`, `RNASEQ.sh`, `Slamseq.sh`).
    *   **`python/`**: Contains Python helper scripts (`Slamseq.py`).

## Getting Started

1.  Review the Markdown documents in the `analysis/` folder to understand the end-to-end analytical logic and data dependencies.
2.  Use the individual scripts in `scripts/` to run specific parts of the pipeline or adapt them for your own environments.
