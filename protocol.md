# Quelccaya 18S: QIIME2 vs nf-core/ampliseq

- Author: Mohammed Alhamadn
- Date: 2026-11-29
- This was run at the Ohio Supercomputer Center (OSC)

## Set up: environment and input paths

```bash
module load nextflow/26.10.2
fp_dir=/fs/ess/PAS3493/people/alhamadn.1/FP
```

## Step 1: ampliseq on 38 samples with manual 150/135 truncation

`run_ampliseq_sf_ctrl_t150_135.sbatch` runs nf-core/ampliseq once on the 38-sample sheet (snow + firn + negative controls), with pseudo inference, manual 150/135 truncation, `--skip_cutadapt`, and built-in PR2. It uses `scripts/osc_fast.config` and writes to `results_sf_ctrl_38_t150_135/`.

```bash
sbatch "$fp_dir/scripts/run_ampliseq_sf_ctrl_t150_135.sbatch"
```

## Step 2: ampliseq on all 71 samples, independent inference

`run_ampliseq_independent.sbatch` runs nf-core/ampliseq once on the full 71-sample set, with independent inference, auto truncation, `--skip_cutadapt`, and built-in PR2. It uses `scripts/osc_ampliseq.config` and writes to `results_ampliseq_independent_v2/`.

```bash
sbatch "$fp_dir/scripts/run_ampliseq_independent.sbatch"
```

## Step 3: downstream phyloseq analysis

`01_phyloseq_explore.R` runs the phyloseq/ggplot2 analysis (rarefaction, alpha diversity, Bray-Curtis PCoA + PERMANOVA, Order-rank barplot) and takes no arguments.

```bash
Rscript "$fp_dir/R/01_phyloseq_explore.R"
```

## Step 4: Biostrings ASV matching (planned)

Exact + substring match of QIIME2's 5 Family=Saccharomycetales ASVs against the 132 Saccharomycotina ASVs from Step 1.

## Step 5: region-specific PR2 training (planned)

Re-run Step 1 with `--cut_dada_ref_taxonomy` to test whether the discrepancy is a classifier-resolution issue.

## Step 6: external 5′ overhang trimming (planned)

Try to trim the 5′ pad/adapter overhang left by `--skip_cutadapt` and re-run, if Step 5 does not resolve the discrepancy. 