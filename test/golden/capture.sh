#!/usr/bin/env bash
set -euo pipefail

# Capture Unfazed golden outputs across PYTHONHASHSEED in {0,1,2} and -t in {1,2}.
# Freezes a cell in test/golden/expected/ ONLY if all runs succeed and normalized
# outputs agree; otherwise documents the failure/variance in capture_manifest.json.

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT_DIR"

if [[ -x "$ROOT_DIR/.venv/bin/python" ]]; then
    PYTHON_BIN="$ROOT_DIR/.venv/bin/python"
    export PATH="$ROOT_DIR/.venv/bin:$PATH"
else
    PYTHON_BIN="$(command -v python3 || command -v python)"
fi

MAX_WORKERS="${GOLDEN_WORKERS:-8}"

"$PYTHON_BIN" - "$ROOT_DIR" "$MAX_WORKERS" <<'PY'
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

root_dir = Path(sys.argv[1])
max_workers = int(sys.argv[2])
_spec = importlib.util.spec_from_file_location("golden_normalize", root_dir / "test/golden/normalize.py")
_norm_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_norm_mod)
normalize_text = _norm_mod.normalize_text

expected_dir = root_dir / "test" / "golden" / "expected"
expected_dir.mkdir(parents=True, exist_ok=True)

unfazed_bin = str(Path(sys.executable).parent / "unfazed")
if not os.path.exists(unfazed_bin):
    unfazed_bin = "unfazed"

bam = "test/data/NA12878.bam"
sites = "test/data/trio_snvs_chr22.vcf.gz"
ped = "test/data/trio.ped"
snv_vcf = "test/data/trio_hets_snvs_chr22.vcf.gz"
snv_bed = "test/data/trio_hets_snvs_chr22.bed"
sv_vcf = "test/data/trio_hets_svs_chr22.vcf.gz"
sv_bed = "test/data/trio_hets_svs_chr22.bed"
auto_vcf = "test/data/autophase_dnm.vcf.gz"
auto_sites = "test/data/autophase_sites.vcf.gz"
auto_ped = "test/data/autophase.trio.ped"

CELLS = [
    # SNV x {VCF->VCF, VCF->BED --verbose, BED->BED --verbose} x {default, --include-ambiguous}
    {"id": "snv_vcf_to_vcf", "file": "snv_vcf_to_vcf.vcf", "fmt": "vcf",
     "args": ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "vcf", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "snv_vcf_to_vcf_ambig", "file": "snv_vcf_to_vcf_ambig.vcf", "fmt": "vcf",
     "args": ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "vcf", "--include-ambiguous", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "snv_vcf_to_bed", "file": "snv_vcf_to_bed.bed", "fmt": "bed",
     "args": ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "snv_vcf_to_bed_ambig", "file": "snv_vcf_to_bed_ambig.bed", "fmt": "bed",
     "args": ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--include-ambiguous", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "snv_bed_to_bed", "file": "snv_bed_to_bed.bed", "fmt": "bed",
     "args": ["-d", snv_bed, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "snv_bed_to_bed_ambig", "file": "snv_bed_to_bed_ambig.bed", "fmt": "bed",
     "args": ["-d", snv_bed, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--include-ambiguous", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},

    # SV x {VCF->VCF, VCF->BED --verbose, BED->BED --verbose} x {default, --include-ambiguous}
    {"id": "sv_vcf_to_vcf", "file": "sv_vcf_to_vcf.vcf", "fmt": "vcf",
     "args": ["-d", sv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "vcf", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "sv_vcf_to_vcf_ambig", "file": "sv_vcf_to_vcf_ambig.vcf", "fmt": "vcf",
     "args": ["-d", sv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "vcf", "--include-ambiguous", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "sv_vcf_to_bed", "file": "sv_vcf_to_bed.bed", "fmt": "bed",
     "args": ["-d", sv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "sv_vcf_to_bed_ambig", "file": "sv_vcf_to_bed_ambig.bed", "fmt": "bed",
     "args": ["-d", sv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--include-ambiguous", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "sv_bed_to_bed", "file": "sv_bed_to_bed.bed", "fmt": "bed",
     "args": ["-d", sv_bed, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "sv_bed_to_bed_ambig", "file": "sv_bed_to_bed_ambig.bed", "fmt": "bed",
     "args": ["-d", sv_bed, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--include-ambiguous", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},

    # --multiread-proc-min 1 cells
    {"id": "snv_vcf_to_bed_multiread", "file": "snv_vcf_to_bed_multiread.bed", "fmt": "bed",
     "args": ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--multiread-proc-min", "1", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "snv_vcf_to_vcf_multiread", "file": "snv_vcf_to_vcf_multiread.vcf", "fmt": "vcf",
     "args": ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "vcf", "--multiread-proc-min", "1", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},
    {"id": "sv_vcf_to_bed_multiread", "file": "sv_vcf_to_bed_multiread.bed", "fmt": "bed",
     "args": ["-d", sv_vcf, "-s", sites, "-p", ped, "-g", "38", "-o", "bed", "--verbose", "--multiread-proc-min", "1", "--quiet", "--bam-pairs", f"NA12878:{bam}"]},

    # Sex-chromosome autophasing cells
    {"id": "autophase_snv_vcf_to_bed", "file": "autophase_snv_vcf_to_bed.bed", "fmt": "bed",
     "args": ["-d", auto_vcf, "-s", auto_sites, "-p", auto_ped, "-g", "37", "-o", "bed", "--verbose", "--quiet", "--bam-pairs", f"NA0000:{bam}"]},
    {"id": "autophase_snv_vcf_to_bed_multiread", "file": "autophase_snv_vcf_to_bed_multiread.bed", "fmt": "bed",
     "args": ["-d", auto_vcf, "-s", auto_sites, "-p", auto_ped, "-g", "37", "-o", "bed", "--verbose", "--multiread-proc-min", "1", "--quiet", "--bam-pairs", f"NA0000:{bam}"]},
]

RUN_MATRIX = [(seed, threads) for threads in (1, 2) for seed in (0, 1, 2)]


def run_one(cell: dict, seed: int, threads: int) -> dict:
    with tempfile.TemporaryDirectory(prefix=f"gold_{cell['id']}_") as tmp:
        out_path = Path(tmp) / cell["file"]
        env = dict(os.environ)
        env["PYTHONHASHSEED"] = str(seed)
        cmd = [unfazed_bin] + cell["args"] + ["-t", str(threads), "--outfile", str(out_path)]
        proc = subprocess.run(
            cmd, cwd=str(root_dir), env=env, capture_output=True, text=True
        )
        raw_text = out_path.read_text(encoding="utf-8") if out_path.exists() else ""
        norm_text = normalize_text(raw_text, fmt=cell["fmt"]) if proc.returncode == 0 else ""
        return {
            "cell_id": cell["id"],
            "seed": seed,
            "threads": threads,
            "exit_code": proc.returncode,
            "raw_sha256": hashlib.sha256(raw_text.encode("utf-8")).hexdigest() if proc.returncode == 0 else None,
            "normalized_sha256": hashlib.sha256(norm_text.encode("utf-8")).hexdigest() if proc.returncode == 0 else None,
            "normalized_text": norm_text,
            "stderr_tail": "\n".join(proc.stderr.strip().splitlines()[-5:])
            .replace(str(root_dir) + os.sep, "")
            .replace(str(Path.home()), "~"),
        }


tasks = []
with ThreadPoolExecutor(max_workers=max_workers) as pool:
    for cell in CELLS:
        for seed, threads in RUN_MATRIX:
            tasks.append(pool.submit(run_one, cell, seed, threads))
    results = [f.result() for f in as_completed(tasks)]

by_cell = {}
for r in results:
    by_cell.setdefault(r["cell_id"], []).append(r)

manifest_cells = []
n_frozen = 0
for cell in CELLS:
    cid = cell["id"]
    runs = sorted(by_cell[cid], key=lambda x: (x["threads"], x["seed"]))
    all_ok = all(r["exit_code"] == 0 for r in runs)
    raw_hashes = sorted({r["raw_sha256"] for r in runs if r["raw_sha256"]})
    norm_hashes = sorted({r["normalized_sha256"] for r in runs if r["normalized_sha256"]})
    raw_det = all_ok and len(raw_hashes) == 1
    norm_det = all_ok and len(norm_hashes) == 1

    target_file = expected_dir / cell["file"]
    variance_note = None
    if norm_det:
        target_file.write_text(runs[0]["normalized_text"], encoding="utf-8")
        n_frozen += 1
        if not raw_det:
            variance_note = "Raw output varies across PYTHONHASHSEED/threads due to set-ordered read lists in v1.0.3; normalized output is 100% identical across all 6 captures."
    else:
        if target_file.exists():
            target_file.unlink()
        if not all_ok:
            failed = [f"(t={r['threads']},seed={r['seed']}): exit={r['exit_code']} {r['stderr_tail']}" for r in runs if r["exit_code"] != 0]
            variance_note = "Not frozen in v1.0.3 because runs failed/diverged: " + "; ".join(failed)
        else:
            variance_note = f"Not frozen because normalized hashes disagreed across runs: {norm_hashes}"

    clean_runs = [
        {
            "threads": r["threads"],
            "seed": r["seed"],
            "exit_code": r["exit_code"],
            "raw_sha256": r["raw_sha256"],
            "normalized_sha256": r["normalized_sha256"],
        }
        for r in runs
    ]
    manifest_cells.append(
        {
            "id": cid,
            "file": cell["file"],
            "format": cell["fmt"],
            "args": cell["args"],
            "frozen": norm_det,
            "all_succeeded": all_ok,
            "raw_deterministic": raw_det,
            "normalized_deterministic": norm_det,
            "expected_normalized_sha256": norm_hashes[0] if norm_det else None,
            "variance_note": variance_note,
            "runs": clean_runs,
        }
    )
    status = "FROZEN" if norm_det else "UNFROZEN (VARIANCE/ERROR DOCUMENTED)"
    print(f"[{status}] {cid}: raw_det={raw_det}, norm_det={norm_det}")

manifest = {
    "captured_against_version": "1.0.3",
    "runs_per_cell": len(RUN_MATRIX),
    "seeds": [0, 1, 2],
    "threads_tested": [1, 2],
    "n_total_cells": len(CELLS),
    "n_frozen_cells": n_frozen,
    "cells": manifest_cells,
}
(expected_dir / "capture_manifest.json").write_text(
    json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
)
print(f"Golden capture complete: {n_frozen}/{len(CELLS)} cells frozen.")
PY
