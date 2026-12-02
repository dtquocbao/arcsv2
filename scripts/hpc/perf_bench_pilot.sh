#!/bin/bash
# Before/after benchmark of the label workflow on the 3 pilot genomes.
#
# "Before" is the ML2 pilot run (2026-11-23, 1 CPU per job, 28 GB call floor):
# results_ml2_pilot / labels_ml2_pilot and its Snakemake log.
# "After" reruns the same genomes with the current label.smk + Grace settings
# (call_threads 2 as real cores, call_mem_mb 15000, label on 4 real cores) into
# results_perf1 / labels_perf1, then compares speed, SU and output.
#
#   cd $SCRATCH/arcsv2/repo && bash scripts/hpc/perf_bench_pilot.sh submit
#   ...when the job is done:
#   bash scripts/hpc/perf_bench_pilot.sh report
#
# Cost: about 3 x 21 SU expected (about 160 SU at the old settings).
#
# Refuses to start when data/results_<tag> or data/labels_<tag> already
# exists, because Snakemake would reuse those outputs. PERF_FORCE=1 overrides.

set -euo pipefail
ROOT="${SCRATCH}/arcsv2"
REPO="${ROOT}/repo"
TAG="${PERF_TAG:-perf1}"
BASE_CFG="${REPO}/workflows/config/label.ml2.pilot.yaml"
CFG="${REPO}/workflows/config/label.${TAG}.yaml"
OUT="${REPO}/export/perf/${TAG}"
cd "${REPO}"

case "${1:-}" in
submit)
  [[ -f "${BASE_CFG}" ]] || { echo "missing ${BASE_CFG}" >&2; exit 1; }
  blocked=0
  for kind in results labels; do
    d="${ROOT}/data/${kind}_${TAG}"
    if [[ -e "${d}" ]]; then
      echo "${d} already exists. Snakemake would reuse those outputs and the timing would be wrong." >&2
      blocked=1
    fi
  done
  if [[ "${blocked}" -eq 1 && "${PERF_FORCE:-}" != "1" ]]; then
    echo "Pick a new PERF_TAG. Set PERF_FORCE=1 to reuse these directories." >&2
    exit 1
  fi
  # Same samples, refs, BEDs and URLs as the pilot; new output dirs and the
  # new resource keys. Old call sizing keys are dropped.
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
  echo "config ${CFG}:"
  grep -E '^(data_root|results_dir|labels_dir|call_|label_|threads|samples)' "${CFG}" || true
  JOB=$(/usr/bin/sbatch --parsable -J "${TAG}" scripts/hpc/run_label.sbatch "${CFG}")
  echo "controller job ${JOB}"
  echo "${JOB}" > "${ROOT}/logs/${TAG}.jobid"
  ;;
report)
  mkdir -p "${OUT}"
  JOB=$(cat "${ROOT}/logs/${TAG}.jobid")
  # Snakemake logs written while the controller ran. The before log is the pilot.
  START=$(sacct -j "${JOB}" -X -n -o Start | head -1 | tr -d ' ')
  # Pick logs by the creation time in their file name (YYYY-MM-DDTHHMMSS...),
  # between this controller's Start and End. Selecting by mtime (find -newermt)
  # also caught other controllers' logs that were still being written when
  # runs overlapped (perf4 + thru1).
  END=$(sacct -j "${JOB}" -X -n -o End | head -1 | tr -d ' ')
  [[ "${END}" =~ ^[0-9] ]] || END="9999-12-31T23:59:59"
  _lo=$(echo "${START}" | tr -d ':'); _hi=$(echo "${END}" | tr -d ':')
  AFTER_LOGS=$(ls .snakemake/log/*.snakemake.log 2>/dev/null |
    awk -v lo="${_lo}" -v hi="${_hi}" '{ n=$0; sub(/.*\//, "", n); t=substr(n, 1, 17); if (t >= lo && t <= hi) print }' | sort)
  BEFORE_LOG=$(ls .snakemake/log/2026-11-23T191328*.snakemake.log)
  echo "before log: ${BEFORE_LOG}"
  echo "after logs: ${AFTER_LOGS}"
  python3 scripts/hpc/run_metrics.py --title "Before: ML2 pilot (1 CPU, 28 GB floor)" \
    --out "${OUT}/before" ${BEFORE_LOG} > /dev/null
  python3 scripts/hpc/run_metrics.py --title "After: ${TAG} (call 2 cores / 15 GB, label 4 cores)" \
    --out "${OUT}/after" ${AFTER_LOGS} > /dev/null

  # Output identity: merged calls and labels must match the pilot.
  {
    echo "## Output check (after vs before)"
    echo
    echo "| Sample | merged.tab | labeled.tsv |"
    echo "|:--|:--|:--|"
    for s in $(grep -h -o -E '\b(HG|NA)[0-9]{5}\b' "${CFG}" | sort -u); do
      m="missing"; l="missing"
      a="${ROOT}/data/results_${TAG}/${s}/merged.tab"; b="${ROOT}/data/results_ml2_pilot/${s}/merged.tab"
      [[ -f "$a" && -f "$b" ]] && { cmp -s "$a" "$b" && m="identical" || m="DIFFERS ($(diff <(sort "$a") <(sort "$b") | grep -c '^[<>]') lines)"; }
      a="${ROOT}/data/labels_${TAG}/${s}.labeled.tsv"; b="${ROOT}/data/labels_ml2_pilot/${s}.labeled.tsv"
      [[ -f "$a" && -f "$b" ]] && { cmp -s "$a" "$b" && l="identical" || l="DIFFERS ($(diff <(sort "$a") <(sort "$b") | grep -c '^[<>]') lines)"; }
      echo "| ${s} | ${m} | ${l} |"
    done
  } > "${OUT}/output_check.md"

  python3 - "${OUT}" <<'PY'
import csv, sys, statistics
from collections import defaultdict
out = sys.argv[1]

def load(tag):
    rows = list(csv.DictReader(open(f"{out}/{tag}/jobs.tsv"), delimiter="\t"))
    return [r for r in rows if r["state"] == "COMPLETED"]

def summary(rows):
    by = defaultdict(list)
    for r in rows:
        by[r["rule"]].append(r)
    samples = {r["sample"] for r in rows if r["sample"]}
    n = max(1, len(samples))
    su = sum(float(r["su"]) for r in rows)
    calls = by.get("call", [])
    return {
        "genomes": len(samples),
        "su_per_genome": su / n,
        "call_su_per_genome": sum(float(r["su"]) for r in calls) / n,
        "label_su_per_genome": sum(float(r["su"]) for r in by.get("label", [])) / n,
        "call_cpus": sorted({r["cpus"] for r in calls}),
        "call_req_gb": statistics.median(float(r["req_gb"]) for r in calls) if calls else None,
        "call_median_min": statistics.median(int(r["elapsed_s"]) for r in calls) / 60 if calls else None,
        "slowest_call_min": max(int(r["elapsed_s"]) for r in calls) / 60 if calls else None,
        "label_median_min": statistics.median(int(r["elapsed_s"]) for r in by.get("label", [{"elapsed_s": 0}])) / 60,
    }

def chrom_med(rows):
    d = defaultdict(list)
    for r in rows:
        if r["rule"] == "call":
            d[r["chrom"]].append(int(r["elapsed_s"]) / 60)
    return {c: statistics.median(v) for c, v in d.items()}

b, a = load("before"), load("after")
sb, sa = summary(b), summary(a)

def fmt(v):
    if isinstance(v, float):
        return f"{v:.1f}"
    return str(v)

lines = ["# Label workflow benchmark: 3 pilot genomes, before vs after", "",
         "| Metric | Before | After | Change |", "|:--|--:|--:|--:|"]
for key, label in [("su_per_genome", "SU per genome"), ("call_su_per_genome", "call SU per genome"),
                   ("label_su_per_genome", "label SU per genome"), ("call_cpus", "call CPUs allocated"),
                   ("call_req_gb", "call memory requested (GB)"), ("call_median_min", "call median (min)"),
                   ("slowest_call_min", "slowest call (min)"), ("label_median_min", "label median (min)")]:
    x, y = sb[key], sa[key]
    ch = f"{(y / x - 1) * 100:+.0f}%" if isinstance(x, float) and x else ""
    lines.append(f"| {label} | {fmt(x)} | {fmt(y)} | {ch} |")
lines += ["", "Per-genome wall and run wall: see before/report.md and after/report.md (Per genome / Run).", ""]
cb, ca = chrom_med(b), chrom_med(a)
key = lambda c: (0, int(c[3:])) if c[3:].isdigit() else (1, c)
lines += ["## call median by chromosome (min)", "", "| Chrom | Before | After | Speedup |", "|:--|--:|--:|--:|"]
for c in sorted(set(cb) & set(ca), key=key):
    lines.append(f"| {c} | {cb[c]:.1f} | {ca[c]:.1f} | {cb[c] / ca[c]:.2f}x |")
lines.append("")
lines.append(open(f"{out}/output_check.md").read())
open(f"{out}/comparison.md", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
PY
  ;;
*)
  echo "usage: $0 submit|report" >&2
  exit 2
  ;;
esac
