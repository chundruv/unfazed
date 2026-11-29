#!/usr/bin/env python3
"""Re-freeze the Step 1 truth set and re-capture the v1.0.3 reference evaluations.

Run from the repository root while ``unfazed/`` is still v1.0.3:

    python -m bench.truth.regen_step1

Steps (all outputs are written by the builder code, never by hand):
1. Check that ``blocks.json`` and the 15x downsample metadata reproduce exactly.
2. Rebuild ``sv_truth.{json,tsv}`` and the pseudo-DNM truth tables (with the
   self-exclusion proof), then re-freeze ``manifest.json``.
3. Run v1.0.3 three times, concurrently:
   - full depth, ``-t 1``, ``PYTHONHASHSEED=0`` (the A1/A4 reference);
   - full depth, ``-t 2``, ``PYTHONHASHSEED=1`` (reproducibility check only);
   - 15x, ``PYTHONHASHSEED=0`` (descriptive track): pseudo-DNMs at ``-t 1``, SVs at
     ``-t 2`` because v1.0.3 aborts at ``-t 1`` on at least one 15x SV; a probe run
     records the first error, and at ``-t 2`` v1.0.3 silently leaves failing SVs
     unphased.
   Finished runs are cached under ``bench/work/regen_cache/`` (git-ignored), keyed
   by run parameters, truth manifest and code hashes, so a failed run can resume.
   The cache holds unsealed hold-out outcomes, so it is deleted on success.
   Tune views go to ``bench/results/v1.0.3_truth_{full,15x}.json``; hold-out
   aggregates (no per-item outcomes, SHA-256 commitment only) go to
   ``bench/results/sealed/``. Nothing from the hold-out is printed.
4. Write ``bench/results/v1.0.3_baseline_repro.json``: the truth-set diff against
   the previous freeze, and per-item agreement of the ``-t 1`` reference with the
   ``-t 2`` run and with the previously committed evaluation (hold-out
   disagreements are reported as counts only).
"""

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, Optional, Tuple

from .blocks import compute_bam_coverage_and_blocks, strip_chr
from .build_pseudo_dnms import build_pseudo_dnms
from .downsample_bam import downsample_bam
from .eval_truth import (
    UNSEALED_SPLITS,
    canonical_sha256,
    collect_run_provenance,
    file_sha256,
    run_unfazed_and_evaluate,
    split_sealed_views,
    write_frozen_manifest,
    write_json,
)
from .sv_truth import build_sv_truth, parse_single_trio_ped, write_sv_truth_tsv

REPO_ROOT = Path(__file__).resolve().parents[2]
TRUTH_DIR = Path("bench/truth/data")
RESULTS_DIR = Path("bench/results")
SEALED_DIR = RESULTS_DIR / "sealed"
BAM = Path("test/data/NA12878.bam")
BAM_15X = Path("bench/work/NA12878_15x.bam")
SITES = Path("test/data/trio_snvs_chr22.vcf.gz")
PROXY = Path("test/data/trio_hets_snvs_chr22.vcf.gz")
SV_VCF = Path("test/data/trio_hets_svs_chr22.vcf.gz")
PED = Path("test/data/trio.ped")
CACHE_DIR = Path("bench/work/regen_cache")
COMPARED_FIELDS = ("outcome", "called_parent", "uet", "uops")


def _repo_relative(text: str) -> str:
    return text.replace(str(REPO_ROOT) + os.sep, "").replace(str(Path.home()), "~")


def probe_sv_run(bam: Path, threads: int, seed: int = 0) -> Dict:
    """Run v1.0.3 on the SV truth input alone and record exit code and stderr tail."""
    kid_id, _, _ = parse_single_trio_ped(PED)
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = str(seed)
    with tempfile.TemporaryDirectory(prefix="unfazed_probe_") as tmp:
        cmd = [
            sys.executable, "-m", "unfazed", "-d", str(SV_VCF), "-s", str(SITES), "-p", str(PED),
            "-g", "37", "-t", str(threads), "-o", "vcf", "--include-ambiguous", "--quiet",
            "--bam-pairs", f"{kid_id}:{bam}", "--outfile", str(Path(tmp) / "probe.vcf"),
        ]
        proc = subprocess.run(cmd, cwd=str(REPO_ROOT), env=env, capture_output=True, text=True)
    return {
        "bam_path": str(bam),
        "threads": threads,
        "pythonhashseed": seed,
        "exit_code": proc.returncode,
        "stderr_tail": _repo_relative("\n".join(proc.stderr.strip().splitlines()[-4:])),
    }


def _parse_truth_keys(tsv_text: str) -> Dict[str, Tuple]:
    return {
        r["item_id"]: (strip_chr(r["chrom"]), int(r["start"]), int(r["end"]), r["ref"], r["alt"])
        for r in csv.DictReader(tsv_text.splitlines(), delimiter="\t")
    }


def _read_truth_keys(tsv_path: Path) -> Dict[str, Tuple]:
    return _parse_truth_keys(Path(tsv_path).read_text(encoding="utf-8"))


def _git_show(rev: str, rel_path: Path) -> bytes:
    """Committed content of a file (the previous freeze), independent of the working tree."""
    return subprocess.run(
        ["git", "show", f"{rev}:{rel_path.as_posix()}"],
        cwd=str(REPO_ROOT), capture_output=True, check=True,
    ).stdout


def _compare_items(ref_items: Dict, other_items: Dict, id_map: Optional[Dict[str, str]] = None) -> Dict:
    """Per-item agreement; hold-out mismatches are counted, never listed."""
    out = {
        "n_compared": {"tune": 0, "holdout": 0},
        "n_mismatched": {"tune": 0, "holdout": 0},
        "tune_mismatched_item_ids": [],
        "n_unmapped": 0,
    }
    for ref_id, ref_rec in ref_items.items():
        other_id = id_map.get(ref_id) if id_map is not None else ref_id
        other = other_items.get(other_id) if other_id is not None else None
        if other is None:
            out["n_unmapped"] += 1
            continue
        split = ref_rec["split"]
        out["n_compared"][split] += 1
        if any(ref_rec.get(f) != other.get(f) for f in COMPARED_FIELDS):
            out["n_mismatched"][split] += 1
            if split == "tune":
                out["tune_mismatched_item_ids"].append(ref_id)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--jobs", type=int, default=3, help="Concurrent Unfazed evaluations")
    parser.add_argument(
        "--previous-rev", default="HEAD", help="Git revision holding the previous freeze (default: HEAD)"
    )
    args = parser.parse_args()
    os.chdir(REPO_ROOT)

    # The previous freeze is read from git, so a partially completed earlier run
    # that already rewrote the working tree cannot corrupt the comparison.
    prev_keys = _parse_truth_keys(
        _git_show(args.previous_rev, TRUTH_DIR / "pseudo_dnms_truth.tsv").decode("utf-8")
    )
    prev_sv_sha = hashlib.sha256(_git_show(args.previous_rev, TRUTH_DIR / "sv_truth.json")).hexdigest()
    prev_eval = json.loads(_git_show(args.previous_rev, RESULTS_DIR / "v1.0.3_truth_full.json"))
    prev_items = prev_eval.get("item_outcomes", {})
    prev_eval_meta = prev_eval.get("meta", {})

    # 1. Reproduction checks for inputs that are not rebuilt.
    blocks_data = json.loads((TRUTH_DIR / "blocks.json").read_text(encoding="utf-8"))
    recomputed = compute_bam_coverage_and_blocks(
        BAM, gap_threshold=blocks_data["gap_threshold"], readlen=blocks_data["readlen"]
    )
    if recomputed != blocks_data:
        raise RuntimeError("blocks.json does not reproduce from test/data/NA12878.bam")
    ds_meta_path = TRUTH_DIR / "downsample_15x_meta.json"
    ds_meta = json.loads(ds_meta_path.read_text(encoding="utf-8"))
    ds_new = downsample_bam(BAM, BAM_15X, target_depth=15.0, measured_depth=blocks_data["mean_depth"])
    if ds_new != ds_meta:
        raise RuntimeError(f"15x downsample does not reproduce: {ds_new} != {ds_meta}")
    print("[regen] blocks.json and 15x downsample reproduce exactly", flush=True)

    # 2. Rebuild truth tables and re-freeze.
    sv_data = build_sv_truth(SV_VCF, PED, blocks_data["blocks"])
    write_json(TRUTH_DIR / "sv_truth.json", sv_data)
    write_sv_truth_tsv(sv_data, TRUTH_DIR / "sv_truth.tsv")
    summary = build_pseudo_dnms(
        sites_vcf_path=SITES,
        proxy_dnms_vcf_path=PROXY,
        ped_path=PED,
        blocks_data=blocks_data,
        out_vcf_gz=TRUTH_DIR / "pseudo_dnms.vcf.gz",
        out_tsv=TRUTH_DIR / "pseudo_dnms_truth.tsv",
        out_summary_json=TRUTH_DIR / "pseudo_dnms_summary.json",
    )
    manifest = write_frozen_manifest(TRUTH_DIR)
    print(
        f"[regen] truth re-frozen: SNV={summary['n_snv_selected']}, INDEL={summary['n_indel_selected']}, "
        f"SV events={sv_data['n_events']}, rules sha256={manifest['exclusion_rules_sha256']}",
        flush=True,
    )

    new_keys = _read_truth_keys(TRUTH_DIR / "pseudo_dnms_truth.tsv")
    prev_by_key = {k: i for i, k in prev_keys.items()}
    new_by_key = {k: i for i, k in new_keys.items()}
    removed = sorted(prev_by_key[k] for k in set(prev_by_key) - set(new_by_key))
    added = sorted(new_by_key[k] for k in set(new_by_key) - set(prev_by_key))
    sv_truth_unchanged = file_sha256(TRUTH_DIR / "sv_truth.json") == prev_sv_sha

    # 3. v1.0.3 evaluations.
    runs = {
        "full_t1": dict(bam_path=BAM, track_label="full_32x", threads=1, seed=0),
        "full_t2": dict(bam_path=BAM, track_label="full_32x", threads=2, seed=1),
        "x15": dict(bam_path=BAM_15X, track_label="downsampled_15x", threads=1, sv_threads=2, seed=0),
    }
    code_identity = {
        "manifest": file_sha256(TRUTH_DIR / "manifest.json"),
        "unfazed_source_sha256": collect_run_provenance()["unfazed_source_sha256"],
        "eval_truth_py": file_sha256(Path(__file__).resolve().parent / "eval_truth.py"),
    }

    def _run(name: str) -> Dict:
        key = canonical_sha256({"name": name, "kwargs": {k: str(v) for k, v in runs[name].items()}, **code_identity})
        cache_path = CACHE_DIR / f"{name}_{key[:16]}.json"
        if cache_path.exists():
            print(f"[regen] reusing cached v1.0.3 {name}", flush=True)
            return json.loads(cache_path.read_text(encoding="utf-8"))
        print(f"[regen] running v1.0.3 {name} ...", flush=True)
        res = run_unfazed_and_evaluate(
            truth_dir=TRUTH_DIR,
            sites_vcf=SITES,
            sv_dnms_vcf=SV_VCF,
            ped_path=PED,
            splits=UNSEALED_SPLITS,
            **runs[name],
        )
        write_json(cache_path, res)
        print(f"[regen] finished v1.0.3 {name}", flush=True)
        return res

    with ThreadPoolExecutor(max_workers=max(1, args.jobs) + 1) as pool:
        futures = {name: pool.submit(_run, name) for name in runs}
        probe_future = pool.submit(probe_sv_run, BAM_15X, 1)
        results = {name: fut.result() for name, fut in futures.items()}
        sv_15x_t1_probe = probe_future.result()

    full_tune, full_holdout = split_sealed_views(results["full_t1"])
    x15_tune, x15_holdout = split_sealed_views(results["x15"])
    write_json(RESULTS_DIR / "v1.0.3_truth_full.json", full_tune)
    write_json(SEALED_DIR / "v1.0.3_holdout_full.json", full_holdout)
    write_json(RESULTS_DIR / "v1.0.3_truth_15x.json", x15_tune)
    write_json(SEALED_DIR / "v1.0.3_holdout_15x.json", x15_holdout)

    # 4. Reproducibility report.
    ref_items = results["full_t1"]["item_outcomes"]
    t2_items = results["full_t2"]["item_outcomes"]
    _, t2_holdout = split_sealed_views(results["full_t2"])

    id_map = {}
    for new_id, key in new_keys.items():
        if key in prev_by_key:
            id_map[new_id] = prev_by_key[key]
    if sv_truth_unchanged:
        for item_id, rec in ref_items.items():
            if item_id.startswith("sv_event_"):
                id_map[item_id] = item_id

    repro = {
        "truth_set_diff_vs_previous_freeze": {
            "n_previous_pseudo_dnms": len(prev_keys),
            "n_current_pseudo_dnms": len(new_keys),
            "removed_previous_item_ids": removed,
            "added_current_item_ids": added,
            "sv_truth_unchanged": sv_truth_unchanged,
            "reason": "exact +-1 bp neighbour sweep replaced the 50 bp lookback",
        },
        "reference_run": {k: results["full_t1"]["meta"][k] for k in ("threads", "pythonhashseed", "provenance")},
        "t1_seed0_vs_t2_seed1": {
            **_compare_items(ref_items, t2_items),
            "holdout_commitment_equal": full_holdout["holdout_item_outcomes_sha256"]
            == t2_holdout["holdout_item_outcomes_sha256"],
            "tune_gated_summary_equal": canonical_sha256(results["full_t1"]["splits"]["tune"]["gated_strata"])
            == canonical_sha256(results["full_t2"]["splits"]["tune"]["gated_strata"]),
        },
        "t1_seed0_vs_previous_committed_eval": {
            "previous_eval_meta": {k: prev_eval_meta.get(k) for k in ("threads", "extra_args")},
            **_compare_items(ref_items, prev_items, id_map=id_map),
        },
        "x15_sv_t1_probe": {
            **sv_15x_t1_probe,
            "note": "v1.0.3 aborts on the 15x SV input at -t 1 (first error shown); the 15x track "
            "therefore runs SVs at -t 2, where v1.0.3 swallows worker exceptions and leaves "
            "failing SVs unphased.",
        },
    }
    write_json(RESULTS_DIR / "v1.0.3_baseline_repro.json", repro)
    # The cache holds per-item hold-out outcomes; keep them off disk once sealed.
    shutil.rmtree(CACHE_DIR, ignore_errors=True)

    gs = full_tune["splits"]["tune"]["gated_strata"]
    print(
        "[regen] v1.0.3 full tune: "
        + ", ".join(f"{s}: {gs[s]['n_phased']}/{gs[s]['n_total']} disc={gs[s]['n_discordant']}" for s in gs)
    )
    c2 = repro["t1_seed0_vs_t2_seed1"]
    cp = repro["t1_seed0_vs_previous_committed_eval"]
    print(
        f"[regen] t1 vs t2 mismatches: tune={c2['n_mismatched']['tune']}, holdout={c2['n_mismatched']['holdout']}; "
        f"t1 vs previous committed: tune={cp['n_mismatched']['tune']}, holdout={cp['n_mismatched']['holdout']}, "
        f"unmapped={cp['n_unmapped']}"
    )


if __name__ == "__main__":
    main()
