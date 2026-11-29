# Final Project: Glacier Eukaryotic Microbiome Analysis with nf-core/ampliseq

### Mohammed Alhamadn

### homework FP 2

I compare two bioinformatics pipelines on the same 18S rRNA metabarcoding dataset from Quelccaya ice cores (Peru). The first is my original QIIME2 analysis, which used a custom-retrained PR2 database, no Cutadapt, and produced 3,294 ASVs across 61 samples. The second is nf-core/ampliseq v3.1.0, which uses built-in PR2 and `--skip_cutadapt`. I committed two ampliseq runs: a 38-sample run with manual 150/135 truncation and pseudo inference, and a 71-sample run with independent inference and auto truncation.

My goal is to understand why the taxonomic profiles differ so much between pipelines, especially for Saccharomycotina (yeasts). Ampliseq puts yeasts at about 64% of reads per sample, while my original QIIME2 run shows only 0.0432%. I want to know whether this comes from classifier resolution, compositional dominance in low-biomass samples, real biology, or a pipeline artifact.

## Repository layout

-   `scripts/` holds the two ampliseq sbatch scripts and the Nextflow configs each one uses
-   `R/` holds the phyloseq and ggplot2 analysis and plotting code
-   `data/` holds sample sheets, metadata, and the ID mapping; I gitignore FASTQs and results
-   `doc/progress-report.md` is my FP2 progress report
-   `doc/proposal.md` is my original project proposal
-   `protocol.md` is my step-by-step protocol

## Environment notes (OSC Pitzer)

-   I load `nextflow/26.10.2`
-   I submit to the `cpu` queue with `--account=PAS3493`
-   My sample sheet uses the standardized header `sample,fastq_1,fastq_2` and my sample IDs contain no dots (which I had issues with before)
-   I always pass `--skip_cutadapt` because the sequencing facility already removed the primers