#!/bin/bash
#SBATCH --job-name=ampliseq_revcomp_t0
#SBATCH --output=logs/ampliseq_revcomp_t0_%j.log
#SBATCH --time=16:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --account=PAS3493
#SBATCH --mail-user=alhamadn.1@osu.edu
#SBATCH --mail-type=END,FAIL

set -euo pipefail

# ---- TOP-LEVEL PARAMETERS (relative to project root) ----
SAMPLESHEET_RAW="data/samplesheet_sf_ctrl_38.tsv"
TRIMMED_DIR="data/fastq_trimmed"
TRIMMED_SHEET="data/samplesheet_sf_ctrl_38_trimmed.csv"
LOG_DIR="logs"
METADATA_FILE="data/metadata_ampliseq.tsv"
AMPLISEQ_CONFIG="scripts/osc_ampliseq.config"
WORK_DIR="${WORK_DIR:-work_sf_ctrl_38_revcomp_t0}"
OUT_DIR="results_sf_ctrl_38_revcomp_t0"
AMPLISEQ_VERSION="3.1.0"
RUN_NAME="ampliseq_sf_ctrl_38_revcomp_t0_v3"
# Cutadapt settings: remove 3' reverse-complement primer read-through in short 18S V9 amplicons and drop short/empty read pairs
CUTADAPT_THREADS=4
MIN_READ_LEN=50
FWD_3P_TRIM="GTAGGTGAACCTGCAGAAGGATCA"
REV_3P_TRIM="GACGGGCGGTGTGTAC"
CUTADAPT_IMG="${CUTADAPT_IMG:-singularity_cache/depot.galaxyproject.org-singularity-cutadapt-5.2--py311haab0aaa_0.img}"

# Ensure submission is run from the project root directory so relative paths and singularity_cache resolve reliably
# Reset previous run directories so stale trimmed FASTQs or Nextflow caches do not contaminate a fresh run
mkdir -p "$TRIMMED_DIR" "$LOG_DIR"
rm -rf "${TRIMMED_DIR:?}"/* "$TRIMMED_SHEET" "$WORK_DIR" "$OUT_DIR"

module purge
module load nextflow/26.10.2

[[ -s "$SAMPLESHEET_RAW" ]] || { echo "Missing samplesheet: $SAMPLESHEET_RAW" >&2; exit 1; }
[[ -s "$CUTADAPT_IMG" ]] || { echo "Missing Cutadapt Singularity image: $CUTADAPT_IMG" >&2; exit 1; }

CUTADAPT_CMD="singularity exec --bind ${PWD} ${CUTADAPT_IMG} cutadapt"

echo "sample,fastq_1,fastq_2" > "$TRIMMED_SHEET"

# Trim 3' primer/adapter read-through per sample while preserving sample sheet order (prevents artificial primer tails from inflating DADA2 error rates)
tail -n +2 "$SAMPLESHEET_RAW" | tr -d '\r' | while IFS=$'\t' read -r sample r1 r2; do
    [[ -n "$sample" ]] || continue
    [[ -s "$r1" ]] || { echo "Missing R1 for $sample: $r1" >&2; exit 1; }
    [[ -s "$r2" ]] || { echo "Missing R2 for $sample: $r2" >&2; exit 1; }

    out1="${TRIMMED_DIR}/${sample}_R1.trimmed.fastq.gz"
    out2="${TRIMMED_DIR}/${sample}_R2.trimmed.fastq.gz"

    $CUTADAPT_CMD \
      -j "$CUTADAPT_THREADS" \
      -a "$FWD_3P_TRIM" \
      -A "$REV_3P_TRIM" \
      -m "$MIN_READ_LEN" \
      -o "$out1" \
      -p "$out2" \
      "$r1" "$r2" > "${LOG_DIR}/cutadapt_${sample}.log" 2>&1

    [[ -s "$out1" && -s "$out2" ]] || { echo "Cutadapt failed to produce outputs for $sample" >&2; exit 1; }
    printf '%s,%s,%s\n' "$sample" "$out1" "$out2" >> "$TRIMMED_SHEET"
done

# Verify header + 38 samples = 39 lines so Nextflow fails fast if any sample was skipped during trimming
test "$(wc -l < "$TRIMMED_SHEET")" -eq 39

# Run nf-core/ampliseq on pre-trimmed reads using PR2 taxonomy:
# --skip_cutadapt avoids trimming a second time; --sample_inference pseudo pools low-biomass samples; --trunclenf/r 0 avoids over-truncating short V9 reads
nextflow run nf-core/ampliseq \
  -r "$AMPLISEQ_VERSION" \
  -profile singularity \
  -c "$AMPLISEQ_CONFIG" \
  -work-dir "$WORK_DIR" \
  --input "$TRIMMED_SHEET" \
  --metadata "$METADATA_FILE" \
  --skip_cutadapt \
  --sample_inference pseudo \
  --trunclenf 0 \
  --trunclenr 0 \
  --dada_ref_taxonomy pr2 \
  --email alhamadn.1@osu.edu \
  --outdir "$OUT_DIR" \
  -name "$RUN_NAME"
