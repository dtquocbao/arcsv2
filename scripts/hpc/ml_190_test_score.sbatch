#!/bin/bash
#SBATCH --job-name=arcsv2-ml190
#SBATCH --account=132702112504
#SBATCH --partition=medium
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --time=04:00:00
#SBATCH --output=%x-%j.out
#SBATCH --error=%x-%j.err
#
# Score the 1.9.0 test calls with the saved ML2 models.
# Submit after the label controller, with /usr/bin/sbatch:
#   /usr/bin/sbatch -N 1 -n 1 --cpus-per-task=1 --mem=10G --partition=medium \
#     --account=132702112504 --dependency=afterok:CONTROLLER \
#     scripts/hpc/ml_190_test_score.sbatch
# Do not use /sw/local/bin/sbatch.

set -euo pipefail

SCRATCH=${SCRATCH:-/scratch/user/dtquocbao}
REPO=${ARCSV2_REPO:-${SLURM_SUBMIT_DIR:-$PWD}}
if [[ ! -f "${REPO}/scripts/ml_190_test_score.py" ]]; then
  REPO=${SCRATCH}/arcsv2/repo
fi
SIF=${ARCSV2_SIF:-${SCRATCH}/arcsv2/sif/arcsv2_1.9.0.sif}
DATA=${SCRATCH}/arcsv2/data
REF=${SCRATCH}/arcsv2/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa

singularity exec -B /scratch "${SIF}" \
  env PYTHONPATH="${REPO}/python" \
  python "${REPO}/scripts/build_ml2_dataset_v1.py" \
    --data-root "${SCRATCH}/arcsv2" \
    --labels-dir "${DATA}/labels_ml2test_190" \
    --results-dir "${DATA}/results_ml2test_190" \
    --test-samples "${REPO}/workflows/config/samples.ml2_test20.tsv" \
    --ml0 "${REPO}/export/ml0/dataset_v0.tsv.gz" \
    --reference "${REF}" \
    --gaps "${SCRATCH}/arcsv2/ref/gaps.bed" \
    --segdups "${SCRATCH}/arcsv2/ref/segdups.bed" \
    --simple-repeats "${SCRATCH}/arcsv2/ref/simple_repeats.bed" \
    --out "${DATA}/ml2test_190_dataset"

singularity exec -B /scratch "${SIF}" \
  env PYTHONPATH="${REPO}/python" \
  python "${REPO}/scripts/ml_190_test_score.py" \
    --baseline "${REPO}/export/ml2/dataset_v1.tsv.gz" \
    --calls "${DATA}/ml2test_190_dataset/dataset_v1.tsv.gz" \
    --manifest "${REPO}/export/ml2/test/final/manifest.json" \
    --baseline-report "${REPO}/export/ml2/test/report.json" \
    --out "${DATA}/ml2test_190_score"
