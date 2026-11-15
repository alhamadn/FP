# Final Project Proposal: Re-analysis of Glacier 18S Amplicon Data with nf-core/ampliseq

**Author:** Mohammed Abdullah M Alhamadn\
**Date:** 2026-11-15\
**OSC directory:** `/fs/ess/PAS3493/people/alhamadn.1/FP`

## 1. General description

I will re-analyze paired-end Illumina 18S rRNA gene amplicon data from Quelccaya ice cap (Peru) samples collected by my team at the Byrd Center for my PhD research: **142 FASTQ files, 71 samples (\~585 MB)** at OSC in `data/fastq/`, sequenced with Earth Microbiome Project 18S primers 1391f / EukBr (`GTACACACCGCCCGTC` / `TGATCCTTCTGCAGGTTCACCTAC`). For the scope of the class (and possibly a paper), I focus only on snow and firn samples using the workflow provided by Dr. Jelmer, (https://nf-co.re/ampliseq/2.18.0/). A prior QIIME 2 (v2024.10) run with a Naïve-Bayes PR2 classifier left many ASVs unassigned at order level, so I re-process the same reads with **nf-core/ampliseq v2.18.0** for a reproducible ASV table, taxonomy, and tree, then diversity analysis in R. The Metadata (`data/quelccaya_metadata.tsv`) is also added in the project folder.

**Outputs:** eukaryotic cells at different glacier depths, relative abundance of microbial life between samples, PCoA, heatmap of environmental drivers and top taxa, alpha/beta diversity, and others as what the workflow would suggest.

## 2. Planned technical workflow

**A. Upstream analysis done all in Slurm batch jobs:**

1.  **Input prep** (`scripts/01_prepare_inputs.sh`, shell). I will subset the samples to the snow and firn `fastq` samples, and rename the first metadata column to `ID`, which i observed before that qiime2 only accept id var to be named that way.

2.  **Amplicon pipeline**: Run nf-core/ampliseq v2.18.0 with `scripts/02_run_ampliseq.sh`, submitted as a `sbatch`. This flow will Include automated steps such as:

    -   Import raw files (Nextflow)

    -   Quality control (FastQC)

    -   Primer removal (Cutadapt)

    -   Quality filtering (DADA2)

    -   Denoising (DADA2)

    -   ASV generation (DADA2)

    -   Chimera removal (DADA2)

    -   Taxonomic classification (DADA2 with PR2)

    -   Generate abundance table (QIIME2)

    -   Generate reports and visualization (QIIME2, MultiQC)

**B. Downstream analysis.**

In this step I will perform manual microbiome analysis to generate plots to use for my manuscript. However, before that, I will need to export the data to R.

1.  **Import into R** (`doc/analysis.qmd`, rendered via `scripts/03_render_report.sh`): load ASV table, taxonomy, tree, and metadata into `phyloseq`.

2.  **Alpha and beta diversity.** **Alpha**: Observed, Shannon, Faith's PD, Pielou evenness, compared across `Type`/`type_original` groups. **Beta diversity:** PCoA and NMDS on weighted/unweighted UniFrac and Bray–Curtis; PERMANOVA (`vegan::adonis2`) with `depth_m` as covariate.

3.  **Report:** render Quarto to HTML; commit code, TSV metadata, and rendered report. `data/`, `results/`, and `work/` are gitignored.

**Directory structure:** `data/` (gitignored), `scripts/`, `doc/`, `results/` (gitignored).

## 3. Uncertainties and open questions

-   **Truncation lengths:** Initially, I assumed that when quality drops below **25**, I should trim one base pair before that point, which is why my prior analysis used 150/135. Here, I hope the workflow will auto-detect where to trim so I do not have to keep guessing.
-   **Classifier and reproducibility:** I previously trained my own classifier using a custom native full-length database, which resulted in a higher number of unassigned ASVs at the order level **(80%).** The QIIME 2 community has stated that region-specific training is no longer required (<https://github.com/shenjean/diversity/wiki/Step-6:-Taxonomy-assignment>). However, a few papers report finding more ASVs when classifiers are trained on specific regions (like in my case it is v9). My biggest concern is therefore the classifier. Meaning, I am unsure whether to use the same one I used and trained before or rely on the workflow's own trained classifier (***IF*** they have one that is ready to use?). This was the biggest issue in my previous analysis.

## 4. Why I chose this project

This project directly advances my PhD research by possibly replacing my previous QIIME 2 workflow with a reproducible Nextflow pipeline, and by giving me dataset I can trust to work on in R. I am hoping, frankly, that the output I will see are the same in the workflow (same level of unassigned ASVs at order-level). This is because I want to make sure the unassigned are due to novel cells or poor classifier characterization of those eukaryotic community rather than code errors. I think I am interested to see the results of this and possibly to include what I found as a chapter later on in my dissertation. This is mainly because glacier work and microbial analysis filed is new and I am interested to see what I will learn from this project.