#!/usr/bin/env bash
set -euo pipefail

# Compare current Unfazed outputs against frozen golden files in test/golden/expected/.
# Usage: bash test/golden/compare.sh [--raw] [--threads N] [--strip-deps-header]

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
parser.add_argument("--threads", type=int, default=2, help="Threads to pass to unfazed (-t)")
parser.add_argument("--workers", type=int, default=6, help="Parallel cell workers")
parser.add_argument("--strip-deps-header", action="store_true", help="Ignore ##unfazedDeps= header line")
args = parser.parse_args(cli_args)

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

unfazed_bin = str(Path(sys.executable).parent / "unfazed")
if not os.path.exists(unfazed_bin):
    unfazed_bin = "unfazed"


def check_cell(cell: dict) -> dict:
    expected_path = expected_dir / cell["file"]
    expected_text = expected_path.read_text(encoding="utf-8")
    if not args.raw:
        expected_cmp = normalize_text(
            expected_text, fmt=cell["format"], strip_deps_header=args.strip_deps_header
        )
    else:
        expected_cmp = expected_text

    with tempfile.TemporaryDirectory(prefix=f"cmp_{cell['id']}_") as tmp:
        out_path = Path(tmp) / cell["file"]
        cmd = [unfazed_bin] + cell["args"] + ["-t", str(args.threads), "--outfile", str(out_path)]
        proc = subprocess.run(cmd, cwd=str(root_dir), capture_output=True, text=True)
        if proc.returncode != 0:
            return {
                "id": cell["id"],
                "ok": False,
                "error": f"Exit code {proc.returncode}:\n{proc.stderr}",
            }
        actual_raw = out_path.read_text(encoding="utf-8")
        actual_cmp = (
            actual_raw
            if args.raw
            else normalize_text(
                actual_raw, fmt=cell["format"], strip_deps_header=args.strip_deps_header
            )
        )
        if actual_cmp != expected_cmp:
            diff = "".join(
                difflib.unified_diff(
                    expected_cmp.splitlines(keepends=True),
                    actual_cmp.splitlines(keepends=True),
                    fromfile=f"expected/{cell['file']}",
                    tofile=f"actual/{cell['file']}",
                    n=3,
                )
            )
            return {"id": cell["id"], "ok": False, "error": diff[:4000]}
        return {"id": cell["id"], "ok": True, "error": None}


results = []
with ThreadPoolExecutor(max_workers=args.workers) as pool:
    futs = [pool.submit(check_cell, c) for c in frozen_cells]
    for fut in as_completed(futs):
        results.append(fut.result())

results.sort(key=lambda r: r["id"])
failures = [r for r in results if not r["ok"]]
for r in results:
    tag = "PASS" if r["ok"] else "FAIL"
    print(f"[{tag}] {r['id']}")
    if not r["ok"]:
        print(r["error"], file=sys.stderr)

if failures:
    sys.exit(f"Golden comparison failed on {len(failures)}/{len(results)} cells.")
print(f"All {len(results)} frozen golden cells matched.")
PY
