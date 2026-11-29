# FP2 Progress Report: Quelccaya 18S pipeline

### Mohammed Alhamadn

### Date: 2026-11-29

### homework FP 2

**This was run at the Ohio Supercomputer Center (OSC)**

### **1. One or more (Bash/R/Quarto) scripts with a significant amount of code.**

**Pipeline scripts (Bash + Nextflow configs) are all located in `scripts/`:**

-   `scripts/run_ampliseq_sf_ctrl_t150_135.sbatch`: runs 38 samples (snow and firm wit their negative controls), here I used pseudo ASVs inference, and 150/135 manual truncation, `--skip_cutadapt`, built-in PR2 with no regional training so it was the general regions. **This is the key or main parameter that I intend to mprove for my actual project.**

-   `scripts/run_ampliseq_independent.sbatch`: Runs 71-sample full-dataset run: independent ASVs inference, auto truncation, `--skip_cutadapt`, built-in PR2. **This is the run closest number of ASVs to the original QIIME2 analysis performed before (3,388 vs 3,294 ASVs).**

-   `scripts/osc_fast.config`: The Nextflow resource profile used by the first sbatch script.

-   `scripts/osc_ampliseq.config`: Nextflow resource profile used by the 71-sample sbatch script.

    Note: Each script uses its config.

**Analysis code (R) copied my local computer code to this folder and called it `R/`** however the major sections of the R code includes:

-   Load packages: `phyloseq, vegan, ggplot2, dplyr, tidyr, readxl, ggrepel, RColorBrewer, patchwork`.
-   Define a shared theme to use for all plots: a `theme_pub()` function so every figure has the same clean publication style.
-   Loads `dada2_phyloseq.rds` and filters controls (`exclude_samples`) that are not of interest for this analysis.
-   Aligns Quelccaya metadata from `quelccaya_metadata.xlsx` (`18_sample_id` column)
-   **Figures making (in total four):**
    -   Rarefies, computes alpha diversity (Observed richness, Pielou evenness)
    -   Bray-Curtis PCoA with PERMANOVA (Snow Pit vs Shallow Core)
    -   Order-rank taxonomic barplot (top-15 + Other `#404040` + Unassigned `#CCCCCC`)

### **2. A sensible directory structure, a README, and a draft protocol.**

Directory structure (tree below). `README.md` states the project goal plus OSC environment notes. In addition, I made a draft protocol and add the latest code used so far, which I intended to adjust slightly.

```         
FP/
├── README.md
├── protocol.md
├── .gitignore
├── doc/
│   ├── proposal.md
│   └── progress-report.md
├── scripts/
├── R/
└── data/
```

### **3. A file `doc/progress-report.md`**, with the following sections:

### A. An overview of all the scripts you envision writing, and what each one does.

**scripts/run_ampliseq_sf_ctrl_t150_135.sbatch** (Bash): runs 38 samples (snow + firn + negative controls), pseudo inference, manual 150/135 truncation, `--skip_cutadapt`, built-in PR2.

``` bash
module load nextflow/26.10.2

nextflow run nf-core/ampliseq -r 3.1.0 -profile singularity \
  --input samplesheet_sf_ctrl_38.tsv \
  --skip_cutadapt \
  --sample_inference pseudo \
  --trunclenf 150 --trunclenr 135 \
  --dada_ref_taxonomy pr2 \
  --outdir results_sf_ctrl_38_t150_135
```

**scripts/run_ampliseq_independent.sbatch** (Bash): runs 71 samples, independent inference, auto truncation, `--skip_cutadapt`, built-in PR2.

**scripts/osc_fast.config** (Nextflow config): resource profile used by the 38-sample sbatch script.

**scripts/osc_ampliseq.config** (Nextflow config): resource profile used by the 71-sample sbatch script.

**R/01_phyloseq_explore.R** (R): loads phyloseq, aligns metadata, filters controls, removes mitochondria/plastids if not removed, rarefies, alpha diversity, Bray-Curtis PCoA + PERMANOVA, Order-rank barplot.

**protocol.md** (Markdown): step-by-step commands (what is done and what is planned).

------------------------------------------------------------------------

### B. A to-do list.

-   [ ] Write and run a code to investigate highly abundant taxa, Saccharomycetales, ASVs in the latest code. And compare it to my original run.
-   [ ] Run region-specific PR2 training with `--cut_dada_ref_taxonomy` on the 38-sample set (one suggestion stated in an email that I have not yet tried).
-   [ ] If unresolved: externally trim the 5′ pad/adapter and re-run the pipeline and cleaning steps.
-   [ ] Keep testing parameters to isolate what drives the high Saccharomycetales signal and the higher assignment rate.
-   [ ] Finalize Order-rank barplots for both pipelines, and make presentation for our final week.

------------------------------------------------------------------------

### C. How you have addressed the feedback on your proposal.

The email listed a few suggestion, which I have tried some of them. 1. Is to try region-specific PR2 training (`--cut_dada_ref_taxonomy`), 2- skip the default Cutadapt since primers were removed by the facility, and 3- trim the 3′ adapter readthrough since V9 amplicons are shorter than read length.

I have used `--skip_cutadapt` in all the runs, checked 3′ readthrough (0–4 per 10,000 reads, small number of them?), and tried both auto and manual 150/135 truncation. Region-specific training is the next step, and I will email Jelmer about about any points I where am stuck at.

------------------------------------------------------------------------

### D. Optional: requests for feedback.

-   Feedback is welcome on the parameters or any remarks on how to handle Ampliseq pipeline.