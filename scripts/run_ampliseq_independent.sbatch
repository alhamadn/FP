#!/bin/bash
#SBATCH --job-name=ampliseq_indep
#SBATCH --account=PAS3493
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=16:00:00
#SBATCH --output=/fs/ess/PAS3493/people/alhamadn.1/FP/logs/ampliseq_indep_%j.out
#SBATCH --error=/fs/ess/PAS3493/people/alhamadn.1/FP/logs/ampliseq_indep_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=alhamadn.1@osu.edu

set -euo pipefail
IFS=$'\n\t'

module load nextflow/26.10.2
cd /fs/ess/PAS3493/people/alhamadn.1/FP

nextflow run nf-core/ampliseq \
-r 3.1.0 \
-profile singularity \
-c scripts/osc_ampliseq.config \
-work-dir /fs/scratch/PAS1212/ampliseq_work \
--input data/samplesheet_standardized.csv \
--skip_cutadapt \
--sample_inference independent \
--metadata data/metadata_ampliseq.tsv \
--dada_ref_taxonomy pr2 \
--email alhamadn.1@osu.edu \
--outdir results_ampliseq_independent_v2 \
-name ampliseq_indep_v2 \
-resume
