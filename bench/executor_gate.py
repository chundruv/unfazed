"""Step 7 executor gate: time -t 1 against -t 4 on the synthetic SNV cohort.

Pre-registered rule (plan Step 7): keep the thread executor unless -t 4 with
threads is less than 2.0x faster than -t 1; only then adopt ProcessPoolExecutor.
The decision uses the thread runs alone. Process runs, when requested, are
descriptive (they show what the adopted executor delivers).

Runs are interleaved (t1, t4, ... per repeat) after a warm-up run, with the page
cache warmed first. Load averages are recorded around every run because the
machine is shared. Every run's output must be byte-identical.

Usage (needs bench/work/synthetic_cohort from bench/make_synthetic_cohort.py):

    .venv/bin/python -m bench.executor_gate --repeats 3 --executors thread,process
"""

import argparse
import hashlib
import json
import os
import platform
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List

REPO_ROOT = Path(__file__).resolve().parents[1]
COHORT_MANIFEST = REPO_ROOT / "bench/work/synthetic_cohort/cohort_manifest.json"
OUT_PATH = REPO_ROOT / "bench/results/step7_executor_gate.json"
GATE_SPEEDUP = 2.0

# A __main__ guard is required: spawned worker processes re-import the main module.
DRIVER = """
import dataclasses
import sys

sys.path.insert(0, {repo!r})

from unfazed.__main__ import setup_args
from unfazed.unfazed import unfazed
from unfazed.utils import PhasingConfig


def _main():
    args = setup_args().parse_args(sys.argv[2:])
    unfazed(dataclasses.replace(PhasingConfig.from_args(args), executor=sys.argv[1]))


if __name__ == "__main__":
    _main()
"""


# Descriptive: wall time of the coordinator's serial insert-size scans (one per
# active BAM), which run before any chunk and bound the -t 4 speedup.
SCAN_PROBE = """
import json, sys, time
sys.path.insert(0, {repo!r})
from unfazed import read_collector as rc
from unfazed.informative_site_finder import autophaseable
from unfazed.unfazed import get_bam_names, parse_ped, read_vars_vcf
from unfazed.utils import PhasingConfig, ThreadLocalWorkerPool

cm = json.load(open({manifest!r}))
bams = get_bam_names(cm["bam_dir"], None, None)
dnms = []
for d in read_vars_vcf(cm["snv_cohort"]["vcf"]):
    if d["kid"] in bams:
        d["bam"] = sorted(bams[d["kid"]])[0]
        d["cram_ref"] = None
        dnms.append(d)
ped = parse_ped(cm["ped"], {{d["kid"] for d in dnms}}, quiet=True)
dnms = [d for d in dnms if d["kid"] in ped]
cfg = PhasingConfig(threads=4)
t0 = time.perf_counter()
with ThreadLocalWorkerPool() as pool:
    lens = rc.compute_concordant_upper_lens(
        dnms, ped, cfg, pool, lambda d, p, b: autophaseable(d, p, b, config=cfg))
print(json.dumps({{"n_active_bams": len(lens), "wall_sec": round(time.perf_counter() - t0, 4)}}))
"""


def measure_coordinator_scans() -> Dict:
    proc = subprocess.run(
        [sys.executable, "-c", SCAN_PROBE.format(repo=str(REPO_ROOT), manifest=str(COHORT_MANIFEST))],
        cwd=REPO_ROOT, capture_output=True, text=True, check=True,
    )
    return json.loads(proc.stdout.strip().splitlines()[-1])


def loadavg() -> List[float]:
    try:
        return [round(x, 2) for x in os.getloadavg()]
    except OSError:
        return []


def source_digest() -> str:
    h = hashlib.sha256()
    for p in sorted((REPO_ROOT / "unfazed").glob("*.py")):
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()


def git_head() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"], cwd=REPO_ROOT,
            capture_output=True, text=True, check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return ""


def warm(paths: List[Path]) -> None:
    for p in paths:
        with open(p, "rb") as fh:
            while fh.read(1 << 20):
                pass


def run_once(driver: Path, cm: Dict, executor: str, threads: int, out: Path) -> Dict:
    cmd = [
        sys.executable, str(driver), executor,
        "-d", cm["snv_cohort"]["vcf"], "-s", cm.get("sites_600_full_bcf") or cm["sites_600_islands_bcf"],
        "-p", cm["ped"], "-b", cm["bam_dir"], "-g", "37", "-t", str(threads),
        "-o", "bed", "--quiet", "--outfile", str(out),
    ]
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    load_before = loadavg()
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if proc.returncode != 0:
        raise RuntimeError(f"run failed ({executor}, -t {threads}): {proc.stderr[-2000:]}")
    return {
        "executor": executor,
        "threads": threads,
        "wall_sec": round(wall, 4),
        "cpu_sec": round(
            (after.ru_utime - before.ru_utime) + (after.ru_stime - before.ru_stime), 4
        ),
        "loadavg_before": load_before,
        "loadavg_after": loadavg(),
        "output_sha256": hashlib.sha256(out.read_bytes()).hexdigest(),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--executors", default="thread", help="comma list: thread[,process]")
    ap.add_argument("--out", type=Path, default=OUT_PATH)
    args = ap.parse_args()
    executors = [e for e in args.executors.split(",") if e]
    if "thread" not in executors:
        raise SystemExit("the gate is decided by the thread runs; include 'thread'")

    os.chdir(REPO_ROOT)
    cm = json.loads(COHORT_MANIFEST.read_text(encoding="utf-8"))
    sites = cm.get("sites_600_full_bcf") or cm["sites_600_islands_bcf"]
    bam_dir = Path(cm["bam_dir"])
    warm(
        [Path(cm["snv_cohort"]["vcf"]), Path(sites), Path(cm["ped"])]
        + sorted(bam_dir.glob("*.bam")) + sorted(bam_dir.glob("*.bai"))
    )

    runs: List[Dict] = []
    with tempfile.TemporaryDirectory(prefix="unfazed_gate_") as tmp:
        driver = Path(tmp) / "gate_driver.py"
        driver.write_text(DRIVER.format(repo=str(REPO_ROOT)), encoding="utf-8")
        out = Path(tmp) / "out.bed"
        warmup = run_once(driver, cm, "thread", 1, out)
        warmup["warmup"] = True
        runs.append(warmup)
        schedule = [("thread", 1), ("thread", 4)] + [
            (e, 4) for e in executors if e != "thread"
        ]
        for rep in range(args.repeats):
            for executor, threads in schedule:
                rec = run_once(driver, cm, executor, threads, out)
                rec["repeat"] = rep
                runs.append(rec)
                print(f"[gate] rep {rep} {executor} -t {threads}: {rec['wall_sec']} s", flush=True)

    scans = measure_coordinator_scans()
    scans["loadavg_after"] = loadavg()
    timed = [r for r in runs if not r.get("warmup")]
    medians = {}
    for executor, threads in sorted({(r["executor"], r["threads"]) for r in timed}):
        walls = [r["wall_sec"] for r in timed if r["executor"] == executor and r["threads"] == threads]
        medians[f"{executor}_t{threads}"] = round(statistics.median(walls), 4)
    speedup = round(medians["thread_t1"] / medians["thread_t4"], 3)
    decision = "process" if speedup < GATE_SPEEDUP else "thread"
    result = {
        "rule": (
            "adopt ProcessPoolExecutor (spawn) only if -t 4 with threads is < "
            f"{GATE_SPEEDUP}x faster than -t 1 on the synthetic SNV cohort; else keep threads"
        ),
        "gate_speedup": GATE_SPEEDUP,
        "cohort": {
            "dnms": cm["snv_cohort"]["vcf"],
            "n_dnms": cm["snv_cohort"]["n_total_dnms"],
            "n_kids": cm["snv_cohort"]["n_kids"],
            "sites": sites,
            "n_sites_samples": cm.get("n_bcf_samples"),
        },
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cpu_count": os.cpu_count(),
        "git_head": git_head(),
        "unfazed_source_sha256": source_digest(),
        "repeats": args.repeats,
        "runs": runs,
        "median_wall_sec": medians,
        "thread_speedup_t4_vs_t1": speedup,
        "decision": decision,
        "outputs_identical": len({r["output_sha256"] for r in runs}) == 1,
    }
    if "process_t4" in medians:
        result["process_speedup_t4_vs_t1"] = round(medians["thread_t1"] / medians["process_t4"], 3)
    result["coordinator_insert_scans"] = scans
    result["notes"] = (
        "Descriptive only (not part of the rule): the coordinator's serial insert-size "
        "scans (coordinator_insert_scans.wall_sec) run before any chunk at every -t, so "
        "they cap the -t 4 speedup; the chunk phase alone scales better than the whole run."
    )
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: result[k] for k in ("median_wall_sec", "thread_speedup_t4_vs_t1", "decision", "outputs_identical")}))


if __name__ == "__main__":
    main()
