#!/usr/bin/env python3
"""Refresh the frozen golden cells for the current defaults and audit the change.

Used at a release (Step 8): for every frozen cell in
``test/golden/expected/capture_manifest.json`` the CLI runs at ``-t 1/2`` x
``PYTHONHASHSEED`` 0/1/2. A cell is refreshed only if all six raw outputs are
identical and equal to their normalized form. The previous expected file is
diffed row by row against the new output (BED rows keyed by chrom, start, end,
vartype, kid; VCF records by CHROM, POS, ID, REF, ALT; header lines compared as
sets), the expected file is rewritten, and the cell's hashes in the manifest
are updated in place. Unfrozen cells are left untouched.

Usage: python test/golden/refresh_goldens.py --diff-out test/golden/expected/step8_golden_diff.json \
           --old-label step5 --new-label v2.0.0
"""

import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EXPECTED = ROOT / "test/golden/expected"
RUN_MATRIX = [(seed, threads) for threads in (1, 2) for seed in (0, 1, 2)]

_spec = importlib.util.spec_from_file_location("golden_normalize", ROOT / "test/golden/normalize.py")
_norm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_norm)


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _run(cell: dict, seed: int, threads: int) -> dict:
    with tempfile.TemporaryDirectory(prefix=f"refresh_{cell['id']}_") as tmp:
        out = Path(tmp) / cell["file"]
        env = dict(os.environ, PYTHONHASHSEED=str(seed))
        cmd = [sys.executable, "-m", "unfazed"] + cell["args"] + ["-t", str(threads), "--outfile", str(out)]
        proc = subprocess.run(cmd, cwd=str(ROOT), env=env, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"{cell['id']} (t={threads}, seed={seed}) failed: {proc.stderr[-2000:]}")
        raw = out.read_text(encoding="utf-8")
    norm = _norm.normalize_text(raw, fmt=cell["format"])
    return {"threads": threads, "seed": seed, "exit_code": 0, "raw": raw,
            "raw_sha256": _sha(raw), "normalized_sha256": _sha(norm)}


def _row_key(line: str, fmt: str) -> str:
    return "\t".join(line.split("\t")[:5])


def diff_rows(old: str, new: str, fmt: str, old_label: str, new_label: str) -> dict:
    old_lines = [ln for ln in old.splitlines() if ln]
    new_lines = [ln for ln in new.splitlines() if ln]
    old_hdr = [ln for ln in old_lines if ln.startswith("##")]
    new_hdr = [ln for ln in new_lines if ln.startswith("##")]
    old_rows = {_row_key(ln, fmt): ln for ln in old_lines if not ln.startswith("#")}
    new_rows = {_row_key(ln, fmt): ln for ln in new_lines if not ln.startswith("#")}
    row_diffs = []
    for key in sorted(set(old_rows) | set(new_rows)):
        a, b = old_rows.get(key), new_rows.get(key)
        if a != b:
            row_diffs.append({"key": key, f"{old_label}_row": a, f"{new_label}_row": b})
    return {
        "header_added": [h for h in new_hdr if h not in old_hdr],
        "header_removed": [h for h in old_hdr if h not in new_hdr],
        "n_row_diffs": len(row_diffs),
        "row_diffs": row_diffs,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--diff-out", type=Path, required=True)
    ap.add_argument("--old-label", default="step5")
    ap.add_argument("--new-label", default="v2.0.0")
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()

    sys.path.insert(0, str(ROOT))
    from unfazed import __version__

    manifest_path = EXPECTED / "capture_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cells = [c for c in manifest["cells"] if c["frozen"]]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {(c["id"], s, t): pool.submit(_run, c, s, t) for c in cells for s, t in RUN_MATRIX}
        runs = {k: f.result() for k, f in futs.items()}

    diff_cells = []
    for cell in cells:
        cell_runs = [runs[(cell["id"], s, t)] for s, t in RUN_MATRIX]
        raw_hashes = {r["raw_sha256"] for r in cell_runs}
        if len(raw_hashes) != 1:
            raise SystemExit(f"{cell['id']}: raw output not deterministic: {sorted(raw_hashes)}")
        new = cell_runs[0]["raw"]
        if cell_runs[0]["normalized_sha256"] != cell_runs[0]["raw_sha256"]:
            raise SystemExit(f"{cell['id']}: raw output differs from its normalized form")
        path = EXPECTED / cell["file"]
        old = path.read_text(encoding="utf-8")
        d = diff_rows(old, new, cell["format"], args.old_label, args.new_label)
        diff_cells.append({
            "id": cell["id"], "file": cell["file"], "format": cell["format"],
            f"{args.old_label}_raw_sha256": _sha(old),
            f"{args.new_label}_raw_sha256": cell_runs[0]["raw_sha256"],
            "raw_equals_normalized": True,
            "changed": old != new,
            **d,
        })
        path.write_text(new, encoding="utf-8")
        cell["expected_normalized_sha256"] = cell_runs[0]["normalized_sha256"]
        cell["raw_deterministic"] = True
        cell["normalized_deterministic"] = True
        cell["runs"] = [{k: r[k] for k in ("threads", "seed", "exit_code", "raw_sha256", "normalized_sha256")}
                        for r in sorted(cell_runs, key=lambda r: (r["threads"], r["seed"]))]

    manifest["frozen_cells_refreshed_for_version"] = __version__
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    report = {
        "description": f"Row-by-row golden diff: {args.old_label} expected outputs vs {args.new_label} "
                       f"(unfazed {__version__}) across all {len(cells)} frozen cells.",
        "unfazed_version": __version__,
        "n_frozen_cells": len(cells),
        "n_changed_cells": sum(1 for c in diff_cells if c["changed"]),
        "all_cells_raw_deterministic_6runs": True,
        "all_cells_raw_equals_normalized": True,
        "cells": sorted(diff_cells, key=lambda c: c["id"]),
    }
    args.diff_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"refreshed {len(cells)} cells; changed: "
          f"{[c['id'] for c in report['cells'] if c['changed']]}")


if __name__ == "__main__":
    main()
