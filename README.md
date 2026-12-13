# Final Project: Glacier Eukaryotic Microbiome Analysis with nf-core/ampliseq

### Mohammed Alhamadn

### Final Project 4 (Final Submission)

Here, I compare two bioinformatics pipelines on the same 18S rRNA V9 metabarcoding dataset from Quelccaya ice cores (Peru). The first is my original QIIME2 analysis, which used a custom-retrained PR2 database, no Cutadapt, and produced 3,294 ASVs across 61 samples. The second is `nf-core/ampliseq` v3.1.0, which uses built-in PR2 taxonomy but ran on a subset of the data (only snow and firn samples of 27 samples and 11 negative controls, n=38 samples).

My main goal was to understand why the taxonomic profiles differed so much between pipelines, especially for Saccharomycotina (yeasts), where early `nf-core/ampliseq` runs showed \~64% of reads per sample compared to only 0.0432% in my original QIIME2 run. By inspecting the reads, negative controls, and ASV sequences, I found two main drivers: 1. **3' primer/adapter read-through** across \~84–97% of reads per sample, which I resolved by pre-trimming with Cutadapt (`-a GTAGGTGAACCTGCAGAAGGATCA -A GACGGGCGGTGTGTAC -m 50`) before running `nf-core/ampliseq` with `--skip_cutadapt`, `--sample_inference pseudo`, and `--trunclenf 0 --trunclenr 0`. 2. **Low-biomass contamination**, including two *Komagataella* ASVs confirmed at 100% sequence identity via BLAST and enriched in negative controls, alongside background field and lab blank contaminants. I addressed this in R using layered decontamination (organelle removal, exact *Komagataella* ASV pruning, and sequential prevalence-based `decontam` at `threshold = 0.10` across field blanks then lab controls) before rarefying biological samples (`Snow Pit` and `Shallow Core`) to 2,624 reads.

## Repository layout

-   `scripts/01_run_cutadapt_ampliseq.sbatch`: active Slurm batch script that runs 3' Cutadapt trimming on the 38-sample set (`Snow Pit`, `Shallow Core`, and negative controls) and then runs `nf-core/ampliseq` v3.1.0 with built-in PR2 (`scripts/osc_ampliseq.config`)
-   `R/01_phyloseq_explore.R`: earlier exploratory `phyloseq` and `ggplot2` script
-   `R/02_decontam_explore.R`: finalized R pipeline for organelle and *Komagataella* removal, sequential `decontam`, rarefaction (2,624 reads), diversity metrics, PCoA + PERMANOVA, taxonomic barplots, and heatmaps
-   `data/`: sample sheets (`data/samplesheet_sf_ctrl_38.tsv`, `data/samplesheet_sf_ctrl_38_trimmed.csv`), metadata (`data/metadata_ampliseq.tsv`, `data/quelccaya_metadata.xlsx`), and ID mapping; raw and trimmed FASTQs are ignored via `.gitignore`
-   `doc/progress-report.md`: FP2 progress report
-   `doc/proposal.md`: original project proposal
-   `protocol.md`: step-by-step protocol to rerun the workflow on OSC
-   `archive/`: earlier trial `.sbatch`/`.config` scripts and old `results_*` directories (ignored via `.gitignore`). Those are ran before knowing the read-through and contamination issues.

## Environment notes (OSC Pitzer)

-   I load `nextflow/26.10.2` and use Singularity (`autoMounts = true`) on OSC with `--account=PAS3493`
-   My sample sheet uses the standardized header `sample,fastq_1,fastq_2` and sample IDs contain no dots (which caused issues in earlier runs)
-   Because `scripts/01_run_cutadapt_ampliseq.sbatch` performs 3' primer/adapter trimming **WITH** Cutadapt before Nextflow, I pass `--skip_cutadapt` to `nf-core/ampliseq` so Cutadapt does not run a second time inside Nextflow

## Work in progress and future directions

-   Finishing direct quantitative comparisons between the cleaned `nf-core/ampliseq` + PR2 community profiles and the original QIIME2 dataset across depth intervals
-   Incorporating ice-core geochemical and glaciological metadata (`Depth_m`, dust, major ions) to model vertical community transitions down the 10.5 m profile

## GenAI usage

I used generative AI tools (Gemini and Deepseek) to help edit my writing and update R script structure. I also asked it if the organization of my repository is clean and reproducibility according to the checklist, which said it was. All pipeline parameters, debugging steps, and biological interpretations were tested and verified by me.