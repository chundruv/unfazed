#!/usr/bin/env bash
set -euo pipefail

# Compare current Unfazed outputs against frozen golden files in test/golden/expected/.
# Usage: bash test/golden/compare.sh [--raw] [--threads N] [--threads-list 1,2,4] [--seeds 0,1,2] [--report-json PATH] [--strip-deps-header]

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT_DIR"

if [[ -x "$ROOT_DIR/.venv/bin/python" ]]; then
    PYTHON_BIN="$ROOT_DIR/.venv/bin/python"
    export PATH="$ROOT_DIR/.venv/bin:$PATH"
else
    PYTHON_BIN="$(command -v python3 || command -v python)"
fi

"$PYTHON_BIN" - "$ROOT_DIR" "$@" <<'PY'
import argparse
import difflib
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
cli_args = sys.argv[2:]

parser = argparse.ArgumentParser()
parser.add_argument("--raw", action="store_true", help="Compare raw output without v1.0.3 normalization")
parser.add_argument("--threads", type=int, default=2, help="Threads to pass to unfazed (-t) when --threads-list is omitted")
parser.add_argument("--threads-list", type=str, default=None, help="Comma-separated thread counts to test (e.g. 1,2,4)")
parser.add_argument("--seeds", type=str, default=None, help="Comma-separated PYTHONHASHSEED values to test (e.g. 0,1,2)")
parser.add_argument("--report-json", type=str, default=None, help="Optional JSON path to record per-cell hash results")
parser.add_argument("--workers", type=int, default=6, help="Parallel cell workers")
parser.add_argument("--strip-deps-header", action="store_true", help="Ignore ##unfazedDeps= header line")
args = parser.parse_args(cli_args)

threads_list = (
    [int(x.strip()) for x in args.threads_list.split(",") if x.strip()]
    if args.threads_list
    else [int(args.threads)]
)
seeds_list = (
    [int(x.strip()) for x in args.seeds.split(",") if x.strip()]
    if args.seeds is not None
    else [None]
)

_spec = importlib.util.spec_from_file_location("golden_normalize", root_dir / "test/golden/normalize.py")
_norm_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_norm_mod)
normalize_text = _norm_mod.normalize_text

expected_dir = root_dir / "test" / "golden" / "expected"
manifest_path = expected_dir / "capture_manifest.json"
if not manifest_path.exists():
    sys.exit(f"Missing golden manifest: {manifest_path}. Run test/golden/capture.sh first.")

manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
frozen_cells = [c for c in manifest["cells"] if c["frozen"]]

unfazed_script = Path(sys.executable).parent / "unfazed"
if unfazed_script.exists():
    unfazed_cmd = [str(unfazed_script)]
else:
    unfazed_cmd = [sys.executable, "-m", "unfazed"]


def check_cell(cell: dict) -> dict:
    expected_path = expected_dir / cell["file"]
    expected_bytes = expected_path.read_bytes()
    expected_text = expected_bytes.decode("utf-8")
    expected_raw_sha256 = hashlib.sha256(expected_bytes).hexdigest()
    if not args.raw:
        expected_cmp = normalize_text(
            expected_text, fmt=cell["format"], strip_deps_header=args.strip_deps_header
        )
    else:
        expected_cmp = expected_text

    run_records = []
    raw_hashes = set()
    cmp_hashes = set()

    with tempfile.TemporaryDirectory(prefix=f"cmp_{cell['id']}_") as tmp:
        for t_val in threads_list:
            for seed_val in seeds_list:
                suffix = f"t{t_val}_s{seed_val if seed_val is not None else 'env'}"
                out_path = Path(tmp) / f"{suffix}_{cell['file']}"
                cmd = unfazed_cmd + cell["args"] + ["-t", str(t_val), "--outfile", str(out_path)]
                env = dict(os.environ)
                if seed_val is not None:
                    env["PYTHONHASHSEED"] = str(seed_val)
                proc = subprocess.run(cmd, cwd=str(root_dir), env=env, capture_output=True, text=True)
                if proc.returncode != 0:
                    return {
                        "id": cell["id"],
                        "ok": False,
                        "error": f"(threads={t_val}, seed={seed_val}) Exit code {proc.returncode}:\n{proc.stderr}",
                        "runs": run_records,
                    }
                actual_bytes = out_path.read_bytes()
                actual_raw = actual_bytes.decode("utf-8")
                raw_sha = hashlib.sha256(actual_bytes).hexdigest()
                actual_cmp = (
                    actual_raw
                    if args.raw
                    else normalize_text(
                        actual_raw, fmt=cell["format"], strip_deps_header=args.strip_deps_header
                    )
                )
                cmp_sha = hashlib.sha256(actual_cmp.encode("utf-8")).hexdigest()
                raw_hashes.add(raw_sha)
                cmp_hashes.add(cmp_sha)
                run_records.append(
                    {
                        "threads": t_val,
                        "seed": seed_val,
                        "exit_code": 0,
                        "raw_sha256": raw_sha,
                        "compared_sha256": cmp_sha,
                    }
                )
                if actual_cmp != expected_cmp:
                    diff = "".join(
                        difflib.unified_diff(
                            expected_cmp.splitlines(keepends=True),
                            actual_cmp.splitlines(keepends=True),
                            fromfile=f"expected/{cell['file']}",
                            tofile=f"actual/{suffix}/{cell['file']}",
                            n=3,
                        )
                    )
                    return {
                        "id": cell["id"],
                        "ok": False,
                        "error": f"(threads={t_val}, seed={seed_val})\n" + diff[:4000],
                        "runs": run_records,
                    }

    if args.raw and len(raw_hashes) != 1:
        return {
            "id": cell["id"],
            "ok": False,
            "error": f"Multiple raw hashes across matrix: {sorted(raw_hashes)}",
            "runs": run_records,
        }

    return {
        "id": cell["id"],
        "file": cell["file"],
        "format": cell["format"],
        "ok": True,
        "error": None,
        "expected_raw_sha256": expected_raw_sha256,
        "unique_raw_sha256": sorted(raw_hashes),
        "single_raw_hash": len(raw_hashes) == 1,
        "runs": run_records,
    }


results = []
with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futs = [pool.submit(check_cell, c) for c in frozen_cells]
    for fut in as_completed(futs):
        results.append(fut.result())

results.sort(key=lambda r: r["id"])
failures = [r for r in results if not r["ok"]]
for r in results:
    tag = "PASS" if r["ok"] else "FAIL"
    n_runs = len(r.get("runs", []))
    extra = f" ({n_runs} runs, sha256={r['unique_raw_sha256'][0][:12]}...)" if (r["ok"] and n_runs > 1) else ""
    print(f"[{tag}] {r['id']}{extra}")
    if not r["ok"]:
        print(r["error"], file=sys.stderr)

if args.report_json:
    from unfazed import __version__ as unfazed_version

    report = {
        "unfazed_version": unfazed_version,
        "raw_mode": bool(args.raw),
        "seeds": [s for s in seeds_list if s is not None],
        "threads_tested": threads_list,
        "runs_per_cell": len(threads_list) * len(seeds_list),
        "n_frozen_cells": len(results),
        "n_passed_cells": sum(1 for r in results if r["ok"]),
        "all_cells_single_raw_hash": all(r.get("single_raw_hash", False) for r in results),
        "cells": [
            {
                "id": r["id"],
                "file": r.get("file"),
                "format": r.get("format"),
                "ok": r["ok"],
                "single_raw_hash": r.get("single_raw_hash", False),
                "expected_raw_sha256": r.get("expected_raw_sha256"),
                "unique_raw_sha256": r.get("unique_raw_sha256", []),
                "runs": r.get("runs", []),
            }
            for r in results
        ],
    }
    report_path = Path(args.report_json)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

if failures:
    sys.exit(f"Golden comparison failed on {len(failures)}/{len(results)} cells.")
print(
    f"All {len(results)} frozen golden cells matched "
    f"({len(threads_list) * len(seeds_list)} run(s) per cell)."
)
PY
