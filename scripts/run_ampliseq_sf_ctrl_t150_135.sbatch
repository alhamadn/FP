#!/bin/bash
#SBATCH --job-name=ampliseq_sf_ctrl
#SBATCH --account=PAS3493
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/fs/ess/PAS3493/people/alhamadn.1/FP/logs/ampliseq_sf_ctrl_%j.out
#SBATCH --error=/fs/ess/PAS3493/people/alhamadn.1/FP/logs/ampliseq_sf_ctrl_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=alhamadn.1@osu.edu

set -euo pipefail
IFS=$'\n\t'

FP_DIR="/fs/ess/PAS3493/people/alhamadn.1/FP"
SAMPLESHEET="$FP_DIR/data/samplesheet_sf_ctrl_38.tsv"
OUTDIR="/fs/ess/PAS3493/people/alhamadn.1/FP/results_sf_ctrl_38_t150_135"
WORKDIR="/fs/scratch/PAS1212/work_sf_ctrl_38"
SING_CACHE="/fs/scratch/PAS1212/singularity_cache"

module load nextflow/26.10.2
command -v nextflow >/dev/null 2>&1 || { echo "ERROR: nextflow not in PATH"; exit 1; }

test -s "$SAMPLESHEET" || { echo "ERROR: missing or empty samplesheet $SAMPLESHEET"; exit 1; }

cd "$FP_DIR"
mkdir -p logs "$OUTDIR" "$WORKDIR" "$SING_CACHE"

export NXF_SINGULARITY_CACHEDIR="$SING_CACHE"
export SINGULARITY_CACHEDIR="$SING_CACHE"
export APPTAINER_CACHEDIR="$SING_CACHE"

nextflow run nf-core/ampliseq \
  -r 3.1.0 \
  -profile singularity \
  -c "$FP_DIR/scripts/osc_fast.config" \
  -work-dir "$WORKDIR" \
  --input "$SAMPLESHEET" \
  --skip_cutadapt \
  --dada_ref_taxonomy pr2 \
  --sample_inference pseudo \
  --trunclenf 150 \
  --trunclenr 135 \
  --email alhamadn.1@osu.edu \
  --outdir "$OUTDIR" \
  -name ampliseq_sf_ctrl_38_t150_135_v1 \
  -resume
