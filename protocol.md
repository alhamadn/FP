# Cutadapt + nf-core/ampliseq + Sequential Decontam

- Author: Mohammed Alhamadn
- Date: 2026-12-13
- This was run at the Ohio Supercomputer Center (OSC), Pitzer PAS3493

## Set up: environment and input paths

Raw data and inputs live under `/fs/ess/PAS3493/people/alhamadn.1/FP/data/` (`fastq/`, `samplesheet_sf_ctrl_38.tsv`, `metadata_ampliseq.tsv`, and `quelccaya_metadata.xlsx`). From the root of a fresh clone of this repository, link the raw FASTQ directory:

```bash
ln -s /fs/ess/PAS3493/people/alhamadn.1/FP/data/fastq data/fastq
ln -s /fs/scratch/PAS1212/singularity_cache singularity_cache
module load nextflow/26.10.2
```

## Step 1: Cutadapt trimming and nf-core/ampliseq

`scripts/01_run_cutadapt_ampliseq.sbatch` trims 3′ primer/adapter read-through with Cutadapt (`-a GTAGGTGAACCTGCAGAAGGATCA -A GACGGGCGGTGTGTAC -m 50`) on the 38-sample sheet (`Snow Pit`, `Shallow Core`, and negative controls), then runs `nf-core/ampliseq` v3.1.0 (`--skip_cutadapt`, `--sample_inference pseudo`, `--trunclenf 0`, `--trunclenr 0`, `--dada_ref_taxonomy pr2`) with `scripts/osc_ampliseq.config` into `results_sf_ctrl_38_revcomp_t0/`.

```bash
sbatch scripts/01_run_cutadapt_ampliseq.sbatch
```


## Step 2: downstream analysis: Contaminant filtering, rarefaction, and plots in R

`R/02_decontam_explore.R` removes organelles and the two Komagataella ASVs, drops biological samples below 2,624 reads (D0_25_A_S431_L001 kept), runs sequential prevalence `decontam` (0.10) on field then lab blanks, rarefies biological samples to `2,624` reads, and makes the figures: diversity, PCoA + PERMANOVA, barplot, and heatmap that test environmental variables vs. top 15 taxa (requires `phyloseq, readxl, ggplot2, dplyr, tidyr, vegan, ggrepel, RColorBrewer, patchwork, decontam, and Biostrings`).

``` bash
module load R/4.4.0
Rscript R/02_decontam_explore.R
```
