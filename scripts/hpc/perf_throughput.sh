#!/bin/bash
# Throughput test: many genomes under ONE Snakemake controller (no 10-genome
# batches waiting on each other's stragglers).
#
# Uses the first N samples of the frozen test split (default 10). Their
# haplotypes are already on scratch, and results_ml2_test / labels_ml2_test
# (image 1.6.1, ML2 run) are the reference for the output check.
#
#   cd $SCRATCH/arcsv2/repo && bash scripts/hpc/perf_throughput.sh submit
#   ...when the controller is done:
#   bash scripts/hpc/perf_throughput.sh report
#
# Env: THRU_TAG (default thru1), THRU_N (default 10), THRU_JOBS (default 120),
#      ARCSV2_SIF (default: run_label.sh default, image 1.7.1).
#
# Disk: label.smk ranks coverage above call above fetch_region, and this jobs
# cap stops the controller from starting another fetch while BAMs are waiting.
# Together they bound how many region BAMs exist at once, about jobs × 1.8 GB
# (120 jobs is roughly 200–250 GB) however many genomes are in the run.
# Check showquota first.

set -euo pipefail
ROOT="${SCRATCH}/arcsv2"
REPO="${ROOT}/repo"
TAG="${THRU_TAG:-thru1}"
N="${THRU_N:-10}"
JOBS="${THRU_JOBS:-120}"
BASE_CFG="${REPO}/workflows/config/label.ml2.test.yaml"
CFG="${REPO}/workflows/config/label.${TAG}.yaml"
OUT="${REPO}/export/perf/${TAG}"
SAMPLES_FILE="${ROOT}/logs/${TAG}.samples"
cd "${REPO}"

case "${1:-}" in
submit)
  [[ -f "${BASE_CFG}" ]] || { echo "missing ${BASE_CFG}" >&2; exit 1; }
  # First N test samples, in the sample-list order.
  grep -hv '^#' workflows/config/samples.ml2.test.tsv | awk -F'\t' '$1!="sample" && $1!=""{print $1}' \
    | head -n "${N}" > "${SAMPLES_FILE}"
  echo "samples ($(wc -l < "${SAMPLES_FILE}")): $(paste -sd' ' "${SAMPLES_FILE}")"
  grep -v -E '^(results_dir|labels_dir|mem_mb_floor|call_threads|call_mem_mb|threads|label_threads|label_mem_mb|call_min_per_mb):' \
    "${BASE_CFG}" > "${CFG}"
  cat >> "${CFG}" <<EOF
results_dir: results_${TAG}
labels_dir: labels_${TAG}
call_threads: 2
call_mem_mb: 15000
call_min_per_mb: 2.0
label_threads: 4
label_mem_mb: 30000
threads: 4
EOF
  # Restrict to the chosen samples without rewriting the YAML samples block.
  LIST=$(awk '{printf "%s\"%s\"", (NR>1?",":""), $1}' "${SAMPLES_FILE}")
  showquota 2>/dev/null | grep -i scratch || true
  JOB=$(/usr/bin/sbatch --parsable -J "${TAG}" scripts/hpc/run_label.sbatch "${CFG}" \
    --jobs "${JOBS}" --config "samples=[${LIST}]")
  echo "controller job ${JOB} (jobs cap ${JOBS})"
  echo "${JOB}" > "${ROOT}/logs/${TAG}.jobid"
  ;;
report)
  mkdir -p "${OUT}"
  JOB=$(cat "${ROOT}/logs/${TAG}.jobid")
  START=$(sacct -j "${JOB}" -X -n -o Start | head -1 | tr -d ' ')
  # Pick logs by the creation time in their file name (YYYY-MM-DDTHHMMSS...),
  # between this controller's Start and End. Selecting by mtime (find -newermt)
  # also caught other controllers' logs that were still being written when
  # runs overlapped (perf4 + thru1).
  END=$(sacct -j "${JOB}" -X -n -o End | head -1 | tr -d ' ')
  [[ "${END}" =~ ^[0-9] ]] || END="9999-12-31T23:59:59"
  _lo=$(echo "${START}" | tr -d ':'); _hi=$(echo "${END}" | tr -d ':')
  LOGS=$(ls .snakemake/log/*.snakemake.log 2>/dev/null |
    awk -v lo="${_lo}" -v hi="${_hi}" '{ n=$0; sub(/.*\//, "", n); t=substr(n, 1, 17); if (t >= lo && t <= hi) print }' | sort)
  echo "controller: $(sacct -j "${JOB}" -X -n -o State,Elapsed | head -1)"
  python3 scripts/hpc/run_metrics.py --title "Throughput ${TAG}: $(wc -l < "${SAMPLES_FILE}") genomes, one controller" \
    --out "${OUT}" ${LOGS} > /dev/null
  # Peak concurrency from jobs.tsv (running jobs and allocated cores over time).
  python3 - "${OUT}/jobs.tsv" <<'PY' > "${OUT}/concurrency.md"
import csv, sys
from datetime import datetime
rows = [r for r in csv.DictReader(open(sys.argv[1]), delimiter="\t") if r["start"] and r["end"]]
P = lambda t: datetime.strptime(t, "%Y-%m-%dT%H:%M:%S")
ev = []
for r in rows:
    c = int(r["cpus"] or 1)
    ev.append((P(r["start"]), 1, c))
    ev.append((P(r["end"]), -1, -c))
ev.sort(key=lambda e: (e[0], e[1]))
jobs = cores = pj = pc = 0
for _, dj, dc in ev:
    jobs += dj; cores += dc
    pj = max(pj, jobs); pc = max(pc, cores)
waits = sorted(float(r["wait_s"]) for r in rows if r["wait_s"])
med = waits[len(waits) // 2] if waits else 0
p95 = waits[int(0.95 * (len(waits) - 1))] if waits else 0
print("## Concurrency\n")
print("| Metric | Value |\n|:--|--:|")
print(f"| Peak running jobs | {pj} |")
print(f"| Peak allocated cores | {pc} |")
print(f"| Queue wait median / p95 / max (s) | {med:.0f} / {p95:.0f} / {waits[-1] if waits else 0:.0f} |")
PY
  # Output identity against the ML2 run of the same genomes.
  {
    echo "## Output check (vs results_ml2_test / labels_ml2_test)"
    echo
    echo "| Sample | merged.tab | labeled.tsv |"
    echo "|:--|:--|:--|"
    while read -r s; do
      m="missing"; l="missing"
      a="${ROOT}/data/results_${TAG}/${s}/merged.tab"; b="${ROOT}/data/results_ml2_test/${s}/merged.tab"
      [[ -f "$a" && -f "$b" ]] && { cmp -s "$a" "$b" && m="identical" || m="DIFFERS"; }
      a="${ROOT}/data/labels_${TAG}/${s}.labeled.tsv"; b="${ROOT}/data/labels_ml2_test/${s}.labeled.tsv"
      [[ -f "$a" && -f "$b" ]] && { cmp -s "$a" "$b" && l="identical" || l="DIFFERS"; }
      echo "| ${s} | ${m} | ${l} |"
    done < "${SAMPLES_FILE}"
  } > "${OUT}/output_check.md"
  sed -n '/^## Run/,/^## Per rule/p' "${OUT}/report.md" | sed '$d'
  sed -n '/^## Per genome/,$p' "${OUT}/report.md" | sed -n '1,8p'
  cat "${OUT}/concurrency.md"
  echo
  cat "${OUT}/output_check.md"
  ;;
*)
  echo "usage: $0 submit|report" >&2
  exit 2
  ;;
esac
