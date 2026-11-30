#!/usr/bin/env python3
"""Measure a label-workflow run on Grace from Snakemake logs plus sacct.

Usage (login node; plain python3 3.6 is enough, no SIF):

    python3 scripts/hpc/run_metrics.py --out export/perf/ml2_baseline \\
        .snakemake/log/2026-11-24T*.snakemake.log .snakemake/log/2026-11-2[5-7]T*.snakemake.log

    python3 scripts/hpc/run_metrics.py --stages export/perf/perf2 --out export/perf/perf2

``--stages`` reads ``stage_times.json`` written beside each ``arcsv_out.tab``.
It does not call sacct. Pass logs and ``--stages`` together to append the
stage table to the sacct report.

Writes ``jobs.tsv`` (one row per SLURM job) and ``report.md``:

- run: genomes, wall time, total SU, SU per genome, failed and retried jobs
- per rule: jobs, SU, elapsed (median / p95 / max), peak RSS vs requested memory
- per chromosome for ``call``: elapsed and memory, which shows the stragglers
- per sample: wall from first submit to last end, and the share spent waiting
  for the slowest ``call`` job (the critical path)
- queue wait (submit to start)

SU follows the Grace rule: elapsed hours x max(AllocCPUS, requested GB / 7.5).
sacct's billing= field undercounts memory, so it is not used.
"""

import argparse
import json
import os
import re
import statistics
import subprocess
import sys
from collections import defaultdict
from datetime import datetime

RULE_RE = re.compile(r"^(?:local)?rule\s+([^:]+):")
JOBID_RE = re.compile(r"^\s*jobid:\s*(\d+)")
WILD_RE = re.compile(r"^\s*wildcards:\s*(.+)$")
SUBMIT_RE = re.compile(r"Job\s+(\d+)\s+has\s+been\s+submitted\s+with\s+SLURM\s+jobid\s+(\d+)")
EXTERNAL_RE = re.compile(r"external\s+jobid\s+['\"]?(\d+)")
SACCT_FIELDS = "JobID,State,Submit,Start,End,ElapsedRaw,AllocCPUS,ReqMem,MaxRSS,NodeList"


def parse_log(path):
    """Return a list of dicts: rule, smk_id, slurm_id, sample, chrom, log."""
    jobs = []
    smk = {}  # smk job id -> (rule, wildcards)
    rule = None
    pending_id = None
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            m = RULE_RE.match(line)
            if m:
                rule = m.group(1).strip()
                pending_id = None
                continue
            m = JOBID_RE.match(line)
            if m and rule:
                pending_id = m.group(1)
                smk[pending_id] = (rule, {})
                continue
            m = WILD_RE.match(line)
            if m and pending_id in smk:
                wild = {}
                for part in m.group(1).split(","):
                    if "=" in part:
                        key, value = part.split("=", 1)
                        wild[key.strip()] = value.strip()
                smk[pending_id] = (smk[pending_id][0], wild)
                continue
            m = SUBMIT_RE.search(line)
            smk_id = slurm_id = None
            if m:
                smk_id, slurm_id = m.group(1), m.group(2)
            else:
                m = EXTERNAL_RE.search(line)
                if m:
                    slurm_id = m.group(1)
                    smk_id = pending_id
            if slurm_id:
                rule_name, wild = smk.get(smk_id, (rule or "unknown", {}))
                jobs.append({
                    "log": os.path.basename(path),
                    "rule": rule_name,
                    "smk_id": smk_id or "",
                    "slurm_id": slurm_id,
                    "sample": wild.get("sample", ""),
                    "chrom": wild.get("chrom", wild.get("region", "")),
                })
    return jobs


def mem_gb(token, cpus):
    """sacct ReqMem/MaxRSS token -> GB. Handles K/M/G/T and the per-CPU c / per-node n suffix."""
    if not token:
        return None
    token = token.strip()
    m = re.match(r"^([0-9.]+)([KMGTkmgt]?)([cn]?)$", token)
    if not m:
        return None
    value = float(m.group(1))
    unit = m.group(2).upper() or "M"
    scale = {"K": 1.0 / (1024 * 1024), "M": 1.0 / 1024, "G": 1.0, "T": 1024.0}[unit]
    gb = value * scale
    if m.group(3) == "c":
        gb *= max(1, cpus)
    return gb


def parse_time(text):
    if not text or text in ("Unknown", "None"):
        return None
    try:
        return datetime.strptime(text, "%Y-%m-%dT%H:%M:%S")
    except ValueError:
        return None


def run_sacct(ids):
    """Parent rows plus the max MaxRSS over their steps."""
    rows = {}
    for start in range(0, len(ids), 400):
        chunk = ids[start:start + 400]
        out = subprocess.check_output(
            ["sacct", "-j", ",".join(chunk), "--format=" + SACCT_FIELDS, "-P", "-n"],
            universal_newlines=True,
        )
        for line in out.splitlines():
            cells = line.split("|")
            if len(cells) < 10:
                continue
            jobid = cells[0]
            parent = jobid.split(".")[0]
            if "." not in jobid:
                rows[parent] = {
                    "state": cells[1].split()[0] if cells[1] else "",
                    "submit": parse_time(cells[2]),
                    "start": parse_time(cells[3]),
                    "end": parse_time(cells[4]),
                    "elapsed_s": int(cells[5] or 0),
                    "cpus": int(cells[6] or 0),
                    "req_mem": cells[7],
                    "max_rss_gb": None,
                    "node": cells[9],
                }
            else:
                row = rows.setdefault(parent, {"max_rss_gb": None})
                rss = mem_gb(cells[8], 1)
                if rss is not None and (row.get("max_rss_gb") is None or rss > row["max_rss_gb"]):
                    row["max_rss_gb"] = rss
    return rows


def su(elapsed_s, cpus, req_gb):
    charge = max(cpus or 0, (req_gb or 0) / 7.5)
    return elapsed_s / 3600.0 * charge


def q(values, frac):
    if not values:
        return None
    values = sorted(values)
    k = min(len(values) - 1, max(0, int(round(frac * (len(values) - 1)))))
    return values[k]


def hm(seconds):
    if seconds is None:
        return "NA"
    seconds = int(seconds)
    return "{}:{:02d}".format(seconds // 3600, (seconds % 3600) // 60)


def f(value, digits=1):
    return "NA" if value is None else ("{:." + str(digits) + "f}").format(value)


def chrom_key(chrom):
    m = re.match(r"chr(\d+)$", chrom)
    if m:
        return (0, int(m.group(1)))
    return (1, chrom)


def build(jobs, acct):
    merged = []
    for job in jobs:
        row = acct.get(job["slurm_id"])
        if not row or "state" not in row:
            continue
        cpus = row["cpus"]
        req = mem_gb(row["req_mem"], cpus)
        rec = dict(job)
        rec.update(row)
        rec["req_gb"] = req
        rec["su"] = su(row["elapsed_s"], cpus, req)
        rec["wait_s"] = (row["start"] - row["submit"]).total_seconds() if row["start"] and row["submit"] else None
        merged.append(rec)
    # attempts per (log, smk job id): later attempts are retries
    seen = defaultdict(int)
    for rec in sorted(merged, key=lambda r: (r["submit"] or datetime.min)):
        key = (rec["log"], rec["smk_id"], rec["rule"], rec["sample"], rec["chrom"])
        seen[key] += 1
        rec["attempt"] = seen[key]
    return merged


def write_tsv(path, merged):
    cols = ["log", "rule", "sample", "chrom", "slurm_id", "attempt", "state", "node", "cpus", "req_gb",
            "max_rss_gb", "elapsed_s", "wait_s", "su", "submit", "start", "end"]
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("\t".join(cols) + "\n")
        for rec in merged:
            out = []
            for col in cols:
                value = rec.get(col)
                if isinstance(value, float):
                    value = "{:.4f}".format(value)
                elif isinstance(value, datetime):
                    value = value.strftime("%Y-%m-%dT%H:%M:%S")
                out.append("" if value is None else str(value))
            handle.write("\t".join(out) + "\n")


def report(merged, title):
    lines = ["# " + title, ""]
    samples = sorted({r["sample"] for r in merged if r["sample"]})
    n_gen = max(1, len(samples))
    total_su = sum(r["su"] for r in merged)
    starts = [r["submit"] for r in merged if r["submit"]]
    ends = [r["end"] for r in merged if r["end"]]
    wall = (max(ends) - min(starts)).total_seconds() if starts and ends else None
    failed = [r for r in merged if r["state"] not in ("COMPLETED", "RUNNING", "PENDING")]
    retries = [r for r in merged if r["attempt"] > 1]
    waits = [r["wait_s"] for r in merged if r["wait_s"] is not None]
    lines += [
        "## Run",
        "",
        "| Metric | Value |",
        "|:--|--:|",
        "| Genomes | {} |".format(len(samples)),
        "| SLURM jobs | {} |".format(len(merged)),
        "| Wall, first submit to last end | {} |".format(hm(wall)),
        "| Total SU | {} |".format(f(total_su)),
        "| SU per genome | {} |".format(f(total_su / n_gen)),
        "| Failed jobs (TIMEOUT / OOM / FAILED) | {} |".format(len(failed)),
        "| Retried jobs | {} |".format(len(retries)),
        "| Queue wait median / p95 | {} / {} |".format(hm(q(waits, 0.5)), hm(q(waits, 0.95))),
        "",
    ]
    if failed:
        by = defaultdict(int)
        for r in failed:
            by[(r["rule"], r["state"])] += 1
        lines += ["Failures: " + ", ".join("{} {} x{}".format(k[0], k[1], v) for k, v in sorted(by.items())), ""]

    lines += [
        "## Per rule",
        "",
        "| Rule | Jobs | SU | SU / genome | Share | Elapsed median | p95 | max | Req GB | Peak RSS GB median / max | Mem used |",
        "|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|",
    ]
    by_rule = defaultdict(list)
    for r in merged:
        by_rule[r["rule"]].append(r)
    for rule, rows in sorted(by_rule.items(), key=lambda kv: -sum(r["su"] for r in kv[1])):
        el = [r["elapsed_s"] for r in rows]
        rss = [r["max_rss_gb"] for r in rows if r["max_rss_gb"] is not None]
        req = [r["req_gb"] for r in rows if r["req_gb"]]
        used = (statistics.median(rss) / statistics.median(req)) if rss and req else None
        rsu = sum(r["su"] for r in rows)
        lines.append("| {} | {} | {} | {} | {}% | {} | {} | {} | {} | {} / {} | {} |".format(
            rule, len(rows), f(rsu), f(rsu / n_gen, 2), f(100 * rsu / total_su if total_su else 0, 0),
            hm(statistics.median(el)), hm(q(el, 0.95)), hm(max(el)),
            f(statistics.median(req)) if req else "NA",
            f(statistics.median(rss)) if rss else "NA", f(max(rss)) if rss else "NA",
            (f(100 * used, 0) + "%") if used is not None else "NA"))
    lines.append("")

    calls = [r for r in by_rule.get("call", []) if r["state"] == "COMPLETED"]
    if calls:
        lines += [
            "## call by chromosome (completed jobs)",
            "",
            "| Chrom | Jobs | Elapsed median | max | Peak RSS GB median / max | SU / genome |",
            "|:--|--:|--:|--:|--:|--:|",
        ]
        by_chrom = defaultdict(list)
        for r in calls:
            by_chrom[r["chrom"]].append(r)
        for chrom in sorted(by_chrom, key=chrom_key):
            rows = by_chrom[chrom]
            el = [r["elapsed_s"] for r in rows]
            rss = [r["max_rss_gb"] for r in rows if r["max_rss_gb"] is not None]
            lines.append("| {} | {} | {} | {} | {} / {} | {} |".format(
                chrom, len(rows), hm(statistics.median(el)), hm(max(el)),
                f(statistics.median(rss)) if rss else "NA", f(max(rss)) if rss else "NA",
                f(sum(r["su"] for r in rows) / max(1, len({r["sample"] for r in rows})), 2)))
        lines.append("")

    per_sample = []
    for sample in samples:
        rows = [r for r in merged if r["sample"] == sample and r["submit"] and r["end"]]
        if not rows:
            continue
        span = (max(r["end"] for r in rows) - min(r["submit"] for r in rows)).total_seconds()
        call_rows = [r for r in rows if r["rule"] == "call" and r["state"] == "COMPLETED"]
        slowest = max((r["elapsed_s"] for r in call_rows), default=None)
        per_sample.append((sample, span, slowest))
    if per_sample:
        spans = [s for _, s, _ in per_sample]
        slow = [c for _, _, c in per_sample if c]
        share = [c / s for _, s, c in per_sample if c and s]
        lines += [
            "## Per genome",
            "",
            "| Metric | Median | p95 | Max |",
            "|:--|--:|--:|--:|",
            "| Genome wall (first submit to last end) | {} | {} | {} |".format(
                hm(statistics.median(spans)), hm(q(spans, 0.95)), hm(max(spans))),
            "| Slowest call job | {} | {} | {} |".format(
                hm(statistics.median(slow)) if slow else "NA", hm(q(slow, 0.95)), hm(max(slow)) if slow else "NA"),
            "| Slowest call / genome wall | {} | {} | {} |".format(
                f(statistics.median(share), 2) if share else "NA", f(q(share, 0.95), 2), f(max(share), 2) if share else "NA"),
            "",
        ]
    return "\n".join(lines) + "\n"


STAGE_KEYS = (
    "load_bam",
    "fit_libs",
    "discover",
    "build_graph",
    "insertions",
    "genotype",
)
# Breakdown of load_bam. Shown in the table; not included in ``total``.
LOAD_SPLIT_KEYS = (
    "load_native",
    "load_convert",
    "convert_pairs",
    "convert_takes",
    "convert_clip_bps",
    "convert_gc",
)


def _display_keys():
    return ("load_bam",) + LOAD_SPLIT_KEYS + STAGE_KEYS[1:]


def load_stage_times(root):
    """Read ``stage_times.json`` files under ``root``.

    Sample and chromosome come from ``.../SAMPLE/chrom/stage_times.json`` when
    the JSON does not already name the chromosome.
    """
    rows = []
    for dirpath, _dirnames, filenames in os.walk(root):
        if "stage_times.json" not in filenames:
            continue
        path = os.path.join(dirpath, "stage_times.json")
        with open(path, encoding="utf-8") as handle:
            data = json.load(handle)
        chrom = data.get("chrom") or os.path.basename(dirpath)
        parent = os.path.basename(os.path.dirname(dirpath))
        root_name = os.path.basename(os.path.normpath(root))
        sample = parent if parent and parent != root_name and parent != chrom else ""
        row = {
            "sample": sample,
            "chrom": chrom,
            "threads": data.get("threads", ""),
            "path": path,
        }
        for key in STAGE_KEYS:
            row[key] = float(data.get(key, 0.0))
        for key in LOAD_SPLIT_KEYS:
            row[key] = float(data.get(key, 0.0))
        row["total"] = float(data.get("total", sum(row[key] for key in STAGE_KEYS)))
        rows.append(row)
    rows.sort(key=lambda item: (item["sample"], str(item["chrom"])))
    return rows


def stage_section(rows):
    """Markdown table of per-stage seconds, with a median row."""
    headers = ["Sample", "Chrom", "Threads"] + list(_display_keys()) + ["Total"]
    lines = [
        "## Stage times",
        "",
        "| " + " | ".join(headers) + " |",
        "|" + "|".join(["--"] * len(headers)) + "|",
    ]

    def cell(value):
        return "{:.1f}".format(value)

    for row in rows:
        fields = [row["sample"], str(row["chrom"]), str(row["threads"])]
        fields.extend(cell(row[key]) for key in _display_keys())
        fields.append(cell(row["total"]))
        lines.append("| " + " | ".join(fields) + " |")
    if rows:
        fields = ["median", "", ""]
        for key in list(_display_keys()) + ["total"]:
            fields.append(cell(statistics.median([row[key] for row in rows])))
        lines.append("| " + " | ".join(fields) + " |")
    lines.append("")
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("logs", nargs="*", help="Snakemake log files")
    parser.add_argument("--out", required=True, help="output folder")
    parser.add_argument("--title", default="Label workflow metrics")
    parser.add_argument(
        "--stages",
        default=None,
        help="directory of stage_times.json files (per-stage seconds, no sacct)",
    )
    args = parser.parse_args(argv)
    if not args.logs and not args.stages:
        sys.exit("pass Snakemake logs, --stages, or both")

    if not os.path.isdir(args.out):
        os.makedirs(args.out)
    text = ""
    if args.logs:
        jobs = []
        for path in args.logs:
            jobs.extend(parse_log(path))
        if not jobs:
            sys.exit("no SLURM job ids found in the logs")
        ids = sorted({j["slurm_id"] for j in jobs})
        sys.stderr.write("{} jobs from {} logs; querying sacct\n".format(len(ids), len(args.logs)))
        acct = run_sacct(ids)
        merged = build(jobs, acct)
        write_tsv(os.path.join(args.out, "jobs.tsv"), merged)
        text = report(merged, args.title)
    if args.stages:
        rows = load_stage_times(args.stages)
        if not rows:
            sys.exit("no stage_times.json under " + args.stages)
        section = stage_section(rows)
        if text:
            text = text + section
        else:
            text = "# {}\n\n{}".format(args.title, section)
    with open(os.path.join(args.out, "report.md"), "w", encoding="utf-8") as handle:
        handle.write(text)
    sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
