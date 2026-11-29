#!/usr/bin/env python3
"""Step 8 release gate: freeze check, one-shot hold-out unsealing, A2/A4 verdict.

Run from the repository root (``python -m bench.truth.release_gate <command>``):

- ``verify-v103``: re-runs v1.0.3 (``git show 2d5c57c:unfazed/*``) on the
  full-depth track at ``-t 1``, ``PYTHONHASHSEED=0`` and checks that it reproduces
  the sealed A4 reference (``bench/results/sealed/v1.0.3_holdout_full.json``):
  the hold-out per-item SHA-256 commitment and every aggregate, plus the tune
  evaluation in ``bench/results/v1.0.3_truth_full.json``. Hold-out per-item
  outcomes stay in memory; only booleans and commitments are written.
- ``precheck``: tune blocks only, nothing unsealed. The shipped defaults must
  enable exactly the switches selected by the pre-registered ablation
  (``step6_ablation_tune.json``) and reproduce its selected-state tune counts; an
  explicit all-switches-off run must equal ``step5_truth_full.json`` item for item.
- ``unseal``: the single hold-out run. Refuses to run if
  ``bench/results/sealed/v2.0.0_holdout_full.json`` exists, if the precheck did
  not pass, or if ``unfazed/`` changed since the precheck. Runs the shipped
  defaults ("frozen") and the explicit all-off configuration (the Step 5
  reference) on the full-depth track (gated) and the 15x track (descriptive),
  then applies, unchanged, ``check_a2_or_a4_gate``:

  * A2: frozen vs all-off (Step 5) on hold-out blocks,
  * A4: frozen vs sealed v1.0.3 on hold-out blocks,
  * A4-fallback: all-off vs sealed v1.0.3 on hold-out blocks.

  Verdict (pre-registered, plan Step 8): A2 and A4 pass -> ship the frozen
  switches; otherwise fall back to all switches off, which must pass A4; if it
  does not, stop and leave the release to the human. No switch is re-selected
  on hold-out data.

The frozen run uses ``python -m unfazed`` with no heuristic flags (there are
none), so it scores exactly what ships. The all-off run sets every switch to
False explicitly through a driver script.
"""

import argparse
import datetime
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Optional

from .ablate import check_step5_parity, counts
from .eval_truth import (
    GATED_STRATA,
    TUNE_SPLITS,
    UNSEALED_SPLITS,
    check_a2_or_a4_gate,
    collect_run_provenance,
    run_unfazed_and_evaluate,
    split_sealed_views,
    write_json,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
TRUTH_DIR = REPO_ROOT / "bench/truth/data"
BAM = REPO_ROOT / "test/data/NA12878.bam"
BAM_15X = REPO_ROOT / "bench/work/NA12878_15x.bam"
SITES = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"
SV_VCF = REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz"
PED = REPO_ROOT / "test/data/trio.ped"
RESULTS = REPO_ROOT / "bench/results"
SEALED = RESULTS / "sealed"

ABLATION = RESULTS / "step6_ablation_tune.json"
STEP5_REF = RESULTS / "step5_truth_full.json"
V103_TUNE_FULL = RESULTS / "v1.0.3_truth_full.json"
V103_TUNE_15X = RESULTS / "v1.0.3_truth_15x.json"
V103_SEALED_FULL = SEALED / "v1.0.3_holdout_full.json"
V103_SEALED_15X = SEALED / "v1.0.3_holdout_15x.json"
LEGACY_REV = "2d5c57c"

V103_REPRO_OUT = RESULTS / "step8_v103_repro.json"
PRECHECK_OUT = RESULTS / "step8_tune_precheck.json"
GATE_OUT = RESULTS / "step8_release_gate.json"
FROZEN_TUNE = {"full_32x": RESULTS / "v2.0.0_truth_full.json", "downsampled_15x": RESULTS / "v2.0.0_truth_15x.json"}
FROZEN_HOLDOUT = {
    "full_32x": SEALED / "v2.0.0_holdout_full.json",
    "downsampled_15x": SEALED / "v2.0.0_holdout_15x.json",
}
ALLOFF_TUNE = {
    "full_32x": RESULTS / "step8_all_off_truth_full.json",
    "downsampled_15x": RESULTS / "step8_all_off_truth_15x.json",
}
ALLOFF_HOLDOUT = {
    "full_32x": SEALED / "step8_all_off_holdout_full.json",
    "downsampled_15x": SEALED / "step8_all_off_holdout_15x.json",
}
TRACK_BAM = {"full_32x": BAM, "downsampled_15x": BAM_15X}

ALL_OFF_DRIVER = """
import dataclasses
import sys

sys.path.insert(0, {repo!r})

from unfazed.__main__ import setup_args
from unfazed.unfazed import unfazed
from unfazed.utils import ALL_HEURISTICS_OFF, PhasingConfig


def _main():
    cfg = PhasingConfig.from_args(setup_args().parse_args(sys.argv[1:]))
    unfazed(dataclasses.replace(cfg, heuristics=dict(ALL_HEURISTICS_OFF)))


if __name__ == "__main__":
    _main()
"""

LEGACY_DRIVER = """
import sys

from unfazed.__main__ import main

if __name__ == "__main__":
    sys.exit(main() or 0)
"""


def _now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def _load(path: Path) -> Dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _plain(obj):
    """Round-trip through JSON so fresh results compare equal to loaded files."""
    return json.loads(json.dumps(obj))


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=str(REPO_ROOT), capture_output=True, check=True).stdout.decode()


def shipped_switches() -> List[str]:
    sys.path.insert(0, str(REPO_ROOT))
    from unfazed.utils import DEFAULT_HEURISTICS

    return sorted(k for k, v in DEFAULT_HEURISTICS.items() if v)


def stratum_table(ev: Dict, split: str) -> Dict:
    """Per gated stratum: counts, rates and both CI kinds, plus descriptive breakdowns."""
    sp = ev["splits"][split]
    keys = (
        "n_total", "n_phased", "n_concordant", "n_discordant", "n_ambiguous", "n_unphased",
        "n_missing", "n_blocks", "n_blocks_with_items", "yield_rate", "yield_wilson_95_ci",
        "yield_block_bootstrap_95_ci", "accuracy", "accuracy_wilson_95_ci",
        "accuracy_block_bootstrap_95_ci", "discordance_rate", "discordance_wilson_95_ci",
        "discordance_block_bootstrap_95_ci", "uet_breakdown",
    )
    out = {s: {k: sp["gated_strata"][s][k] for k in keys} for s in GATED_STRATA}
    desc = sp["descriptive"]
    out["descriptive"] = {
        "sv_events_by_parental_gt": {
            g: {k: v[k] for k in ("n_total", "n_phased", "n_concordant", "n_discordant", "n_ambiguous")}
            for g, v in desc["sv_events_by_parental_gt"].items()
        },
        "sv_events_by_svtype": {
            t: {k: v[k] for k in ("n_total", "n_phased", "n_concordant", "n_discordant", "n_ambiguous")}
            for t, v in desc["sv_events_by_svtype"].items()
        },
    }
    return out


def _evaluate(track: str, splits, unfazed_cmd: Optional[List[str]] = None) -> Dict:
    return run_unfazed_and_evaluate(
        bam_path=TRACK_BAM[track], truth_dir=TRUTH_DIR, sites_vcf=SITES, sv_dnms_vcf=SV_VCF,
        ped_path=PED, track_label=track, threads=1, seed=0, unfazed_cmd=unfazed_cmd,
        splits=splits,
    )


# ---------------------------------------------------------------- verify-v103
def verify_v103() -> Dict:
    names = [n for n in _git("ls-tree", "-r", "--name-only", LEGACY_REV, "unfazed/").split() if n]
    src = hashlib.sha256()
    with tempfile.TemporaryDirectory(prefix="unfazed_v103_") as tmp:
        tmpd = Path(tmp)
        for name in sorted(names):
            blob = subprocess.run(["git", "show", f"{LEGACY_REV}:{name}"], cwd=str(REPO_ROOT),
                                  capture_output=True, check=True).stdout
            dest = tmpd / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(blob)
            if name.endswith(".py"):
                src.update(Path(name).name.encode())
                src.update(blob)
        driver = tmpd / "run_v103.py"  # sys.path[0] = tmp, so `import unfazed` is v1.0.3
        driver.write_text(LEGACY_DRIVER, encoding="utf-8")
        res = _evaluate("full_32x", UNSEALED_SPLITS, unfazed_cmd=[sys.executable, str(driver)])
    tune_view, holdout_view = (_plain(v) for v in split_sealed_views(res))
    sealed = _load(V103_SEALED_FULL)
    tune_ref = _load(V103_TUNE_FULL)
    checks = {
        "holdout_commitment_reproduced": holdout_view["holdout_item_outcomes_sha256"]
        == sealed["holdout_item_outcomes_sha256"],
        "n_holdout_items_equal": holdout_view["n_holdout_items"] == sealed["n_holdout_items"],
        "holdout_and_all_splits_equal": holdout_view["splits"] == sealed["splits"],
        "truth_manifest_equal": holdout_view["truth_manifest_sha256"] == sealed["truth_manifest_sha256"],
        "tune_item_outcomes_equal": tune_view["item_outcomes"] == tune_ref["item_outcomes"],
        "tune_split_equal": tune_view["splits"] == tune_ref["splits"],
    }
    report = {
        "description": "Step 8: v1.0.3 re-run on the full-depth track reproduces the sealed A4 reference.",
        "legacy_rev": LEGACY_REV,
        "legacy_source_sha256": src.hexdigest(),
        "threads": 1,
        "pythonhashseed": 0,
        "utc": _now(),
        "holdout_item_outcomes_sha256": holdout_view["holdout_item_outcomes_sha256"],
        "sealed_reference": str(V103_SEALED_FULL.relative_to(REPO_ROOT)),
        "checks": checks,
        "passed": all(checks.values()),
        "environment": {k: v for k, v in collect_run_provenance().items()
                        if k in ("python", "pysam", "cyvcf2", "numpy", "platform")},
    }
    write_json(V103_REPRO_OUT, report)
    return report


# ---------------------------------------------------------------- precheck
def precheck() -> Dict:
    ablation = _load(ABLATION)
    step5 = _load(STEP5_REF)
    selected = sorted(ablation["selected_switches"])
    shipped = shipped_switches()
    with tempfile.TemporaryDirectory(prefix="unfazed_step8_") as tmp:
        driver = Path(tmp) / "all_off_driver.py"
        driver.write_text(ALL_OFF_DRIVER.format(repo=str(REPO_ROOT)), encoding="utf-8")
        frozen = _evaluate("full_32x", TUNE_SPLITS)
        all_off = _evaluate("full_32x", TUNE_SPLITS, unfazed_cmd=[sys.executable, str(driver)])
    parity = check_step5_parity(all_off, step5)
    frozen_counts = _plain(counts(frozen))
    a2_tune = check_a2_or_a4_gate(frozen, step5, split="tune", gate_name="A2-tune")
    checks = {
        "shipped_defaults_equal_ablation_selection": shipped == selected,
        "frozen_tune_counts_equal_ablation_selected_counts": frozen_counts == ablation["selected_counts"],
        "all_off_tune_equals_step5": bool(parity["passed"]),
        "frozen_a2_vs_step5_tune": bool(a2_tune["passed"]),
    }
    report = {
        "description": "Step 8 tune-only precheck (no hold-out data computed).",
        "utc": _now(),
        "selected_switches": selected,
        "shipped_switches": shipped,
        "ablation_sha256": hashlib.sha256(ABLATION.read_bytes()).hexdigest(),
        "frozen_tune_counts": frozen_counts,
        "ablation_selected_counts": ablation["selected_counts"],
        "all_off_step5_parity": parity,
        "a2_tune_vs_step5": a2_tune,
        "checks": checks,
        "passed": all(checks.values()),
        "unfazed_source_sha256": collect_run_provenance()["unfazed_source_sha256"],
    }
    write_json(PRECHECK_OUT, report)
    return report


# ---------------------------------------------------------------- unseal
def unseal() -> Dict:
    if FROZEN_HOLDOUT["full_32x"].exists():
        raise SystemExit(
            f"{FROZEN_HOLDOUT['full_32x'].relative_to(REPO_ROOT)} exists: the hold-out has already "
            "been used once. Delete it only as a deliberate, documented human decision."
        )
    pre = _load(PRECHECK_OUT)
    source = collect_run_provenance()["unfazed_source_sha256"]
    if not pre.get("passed"):
        raise SystemExit("precheck did not pass; refusing to unseal")
    if pre["unfazed_source_sha256"] != source:
        raise SystemExit("unfazed/ changed since the precheck; re-run precheck first")
    ablation = _load(ABLATION)
    step5 = _load(STEP5_REF)
    if shipped_switches() != sorted(ablation["selected_switches"]):
        raise SystemExit("shipped defaults are not the ablation selection")

    views: Dict[str, Dict[str, Dict]] = {}
    with tempfile.TemporaryDirectory(prefix="unfazed_step8_") as tmp:
        driver = Path(tmp) / "all_off_driver.py"
        driver.write_text(ALL_OFF_DRIVER.format(repo=str(REPO_ROOT)), encoding="utf-8")
        for track in ("full_32x", "downsampled_15x"):
            for label, cmd in (("frozen", None), ("all_off", [sys.executable, str(driver)])):
                res = _evaluate(track, UNSEALED_SPLITS, unfazed_cmd=cmd)
                tune_view, holdout_view = (_plain(v) for v in split_sealed_views(res))
                views[f"{label}|{track}"] = {"tune": tune_view, "holdout": holdout_view}

    # Consistency on tune before any hold-out number is used.
    parity = check_step5_parity(views["all_off|full_32x"]["tune"], step5)
    if not parity["passed"]:
        raise SystemExit(f"all-off tune view differs from Step 5: {parity}")
    if counts(views["frozen|full_32x"]["tune"]) != ablation["selected_counts"]:
        raise SystemExit("frozen tune view differs from the ablation's selected counts")

    for track in ("full_32x", "downsampled_15x"):
        write_json(FROZEN_TUNE[track], views[f"frozen|{track}"]["tune"])
        write_json(FROZEN_HOLDOUT[track], views[f"frozen|{track}"]["holdout"])
        write_json(ALLOFF_TUNE[track], views[f"all_off|{track}"]["tune"])
        write_json(ALLOFF_HOLDOUT[track], views[f"all_off|{track}"]["holdout"])

    v103_full = _load(V103_SEALED_FULL)
    frozen_h = views["frozen|full_32x"]["holdout"]
    alloff_h = views["all_off|full_32x"]["holdout"]
    a2 = check_a2_or_a4_gate(frozen_h, alloff_h, split="holdout", gate_name="A2")
    a4 = check_a2_or_a4_gate(frozen_h, v103_full, split="holdout", gate_name="A4")
    a4_fallback = check_a2_or_a4_gate(alloff_h, v103_full, split="holdout", gate_name="A4-fallback")
    if a2["passed"] and a4["passed"]:
        verdict = "ship_frozen_switches"
    elif a4_fallback["passed"]:
        verdict = "fallback_all_switches_off"
    else:
        verdict = "stop_human_decides"

    v103_15x = _load(V103_SEALED_15X)
    descriptive_15x = {
        "a2_style_frozen_vs_all_off": check_a2_or_a4_gate(
            views["frozen|downsampled_15x"]["holdout"], views["all_off|downsampled_15x"]["holdout"],
            split="holdout", gate_name="A2-15x-descriptive"),
        "a4_style_frozen_vs_v103": check_a2_or_a4_gate(
            views["frozen|downsampled_15x"]["holdout"], v103_15x, split="holdout",
            gate_name="A4-15x-descriptive"),
    }
    tables = {}
    for key, v in views.items():
        tables[key] = {"tune": stratum_table(v["tune"], "tune"), "holdout": stratum_table(v["holdout"], "holdout")}
    tables["v1.0.3|full_32x"] = {"tune": stratum_table(_load(V103_TUNE_FULL), "tune"),
                                 "holdout": stratum_table(v103_full, "holdout")}
    tables["v1.0.3|downsampled_15x"] = {"tune": stratum_table(_load(V103_TUNE_15X), "tune"),
                                        "holdout": stratum_table(v103_15x, "holdout")}

    report = {
        "description": "Step 8 single hold-out run: A2 (vs Step 5 = all switches off) and A4 (vs v1.0.3) "
                       "on hold-out blocks, full-depth track; 15x descriptive.",
        "utc": _now(),
        "frozen_switches": sorted(ablation["selected_switches"]),
        "selection_source": {"file": str(ABLATION.relative_to(REPO_ROOT)),
                             "sha256": hashlib.sha256(ABLATION.read_bytes()).hexdigest()},
        "not_adopted_descriptive_variant": "template-chaining with chain_min_support=1, chain_max_hops=2 "
                                           "(not selected by the pre-registered rule; human decision)",
        "runs": {"threads": 1, "pythonhashseed": 0,
                 "frozen": "python -m unfazed (shipped defaults)",
                 "all_off": "driver setting every heuristic switch to False"},
        "gates": {"A2": a2, "A4": a4, "A4_fallback": a4_fallback},
        "verdict": verdict,
        "tune_consistency": {"all_off_equals_step5": parity, "frozen_equals_ablation_selected_counts": True},
        "descriptive_15x": descriptive_15x,
        "tables": tables,
        "holdout_commitments": {k: v["holdout"]["holdout_item_outcomes_sha256"] for k, v in views.items()},
        "unfazed_source_sha256": source,
        "git_head": _git("rev-parse", "--short", "HEAD").strip(),
    }
    write_json(GATE_OUT, report)
    return report


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=("verify-v103", "precheck", "unseal"))
    args = ap.parse_args()
    if args.command == "verify-v103":
        rep = verify_v103()
        print(json.dumps({"passed": rep["passed"], "checks": rep["checks"]}))
    elif args.command == "precheck":
        rep = precheck()
        print(json.dumps({"passed": rep["passed"], "checks": rep["checks"]}))
    else:
        rep = unseal()
        print(json.dumps({"verdict": rep["verdict"],
                          "gates": {k: v["passed"] for k, v in rep["gates"].items()}}))


if __name__ == "__main__":
    main()
