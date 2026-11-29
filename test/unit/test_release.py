"""Step 8: frozen switch vector, single hold-out run (A2/A4), release 2.0.0."""

import argparse
import dataclasses
import hashlib
import json
import re
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from bench.truth.eval_truth import GATED_STRATA, check_a2_or_a4_gate
from unfazed import __version__
from unfazed.__main__ import setup_args
from unfazed.unfazed import unfazed
from unfazed.utils import ALL_HEURISTICS_OFF, DEFAULT_HEURISTICS, PhasingConfig

RESULTS = REPO_ROOT / "bench/results"
SEALED = RESULTS / "sealed"
EXPECTED = REPO_ROOT / "test/golden/expected"


def _load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _shipped() -> list:
    return sorted(k for k, v in DEFAULT_HEURISTICS.items() if v)


# ------------------------------------------------------------------ frozen vector
def test_shipped_defaults_follow_the_release_verdict():
    ablation = _load(RESULTS / "step6_ablation_tune.json")
    gate = _load(RESULTS / "step8_release_gate.json")
    assert gate["frozen_switches"] == sorted(ablation["selected_switches"])
    assert gate["frozen_switches"] == ["cigar-qc", "indel-cigar", "max-reads", "primary-mate"]
    if gate["verdict"] == "ship_frozen_switches":
        assert _shipped() == gate["frozen_switches"]
    elif gate["verdict"] == "fallback_all_switches_off":
        assert _shipped() == []
    else:
        pytest.fail(f"release verdict {gate['verdict']!r}: nothing may ship")
    assert ALL_HEURISTICS_OFF == {k: False for k in DEFAULT_HEURISTICS}


def test_version_is_2_0_0():
    assert __version__ == "2.0.0"
    setup_py = (REPO_ROOT / "setup.py").read_text(encoding="utf-8")
    assert "__version__" in setup_py  # setup.py reads the version from unfazed/__init__.py


# ------------------------------------------------------------------ hold-out gates
def test_release_gate_recomputes_from_committed_results():
    gate = _load(RESULTS / "step8_release_gate.json")
    frozen_h = _load(SEALED / "v2.0.0_holdout_full.json")
    alloff_h = _load(SEALED / "step8_all_off_holdout_full.json")
    v103_h = _load(SEALED / "v1.0.3_holdout_full.json")
    a2 = check_a2_or_a4_gate(frozen_h, alloff_h, split="holdout", gate_name="A2")
    a4 = check_a2_or_a4_gate(frozen_h, v103_h, split="holdout", gate_name="A4")
    a4f = check_a2_or_a4_gate(alloff_h, v103_h, split="holdout", gate_name="A4-fallback")
    assert gate["gates"]["A2"] == a2
    assert gate["gates"]["A4"] == a4
    assert gate["gates"]["A4_fallback"] == a4f
    if a2["passed"] and a4["passed"]:
        expected = "ship_frozen_switches"
    elif a4f["passed"]:
        expected = "fallback_all_switches_off"
    else:
        expected = "stop_human_decides"
    assert gate["verdict"] == expected
    # The same truth tables and hold-out blocks on every side.
    shas = {frozen_h["truth_manifest_sha256"], alloff_h["truth_manifest_sha256"], v103_h["truth_manifest_sha256"]}
    assert len(shas) == 1
    assert frozen_h["n_holdout_items"] == alloff_h["n_holdout_items"] == v103_h["n_holdout_items"]


def test_holdout_files_are_commitments_and_runs_are_reproducible():
    gate = _load(RESULTS / "step8_release_gate.json")
    for name in ("v2.0.0_holdout_full.json", "v2.0.0_holdout_15x.json",
                 "step8_all_off_holdout_full.json", "step8_all_off_holdout_15x.json"):
        view = _load(SEALED / name)
        assert view["splits_computed"] == ["holdout", "all"]
        assert "item_outcomes" not in view  # SHA-256 commitment only
        assert len(view["holdout_item_outcomes_sha256"]) == 64
        assert view["meta"]["threads"] == 1 and view["meta"]["pythonhashseed"] == 0
        for s in GATED_STRATA:
            gs = view["splits"]["holdout"]["gated_strata"][s]
            assert gs["n_missing"] == 0
            for ci in ("yield_wilson_95_ci", "yield_block_bootstrap_95_ci",
                       "accuracy_wilson_95_ci", "accuracy_block_bootstrap_95_ci"):
                assert len(gs[ci]) == 2
    # Tune views of the same runs: all-off equals Step 5, frozen equals the ablation's selected state.
    assert gate["tune_consistency"]["all_off_equals_step5"]["passed"] is True
    pre = _load(RESULTS / "step8_tune_precheck.json")
    assert pre["passed"] is True and all(pre["checks"].values())
    repro = _load(RESULTS / "step8_v103_repro.json")
    assert repro["passed"] is True and all(repro["checks"].values())
    v103 = _load(SEALED / "v1.0.3_holdout_full.json")
    assert repro["holdout_item_outcomes_sha256"] == v103["holdout_item_outcomes_sha256"]
    # Descriptive breakdowns are reported for every configuration and track.
    for key in ("frozen|full_32x", "all_off|full_32x", "frozen|downsampled_15x", "v1.0.3|full_32x"):
        desc = gate["tables"][key]["holdout"]["descriptive"]
        assert set(desc["sv_events_by_parental_gt"]) == {"(0/1,0/0)", "(1/1,0/0)", "(1/1,0/1)"}
        assert set(desc["sv_events_by_svtype"]) == {"DEL", "DUP", "INV"}


# ------------------------------------------------------------------ goldens
def _as_step5_headers(text: str, step5_deps_line: str) -> str:
    """Put back the two header lines that name versions as Step 5 wrote them: the
    unfazed version, and the library versions (which differ between environments)."""
    text = re.sub(r"^##unfazed=[^.]+\.[^.]+\.[^.]+\. ", "##unfazed=1.0.3. ", text, count=1, flags=re.M)
    return re.sub(r"^##unfazedDeps=.*$", lambda _m: step5_deps_line, text, count=1, flags=re.M)


def test_all_switches_off_still_reproduces_step5_goldens(tmp_path):
    """Every switch off gives the Step 5 output on all 16 frozen cells (version lines aside)."""
    diff5_doc = _load(EXPECTED / "step5_golden_diff.json")
    diff5 = {c["id"]: c for c in diff5_doc["cells"]}
    deps = {h for c in diff5_doc["cells"] for h in c["header_added"] if h.startswith("##unfazedDeps=")}
    assert len(deps) == 1
    step5_deps_line = deps.pop()
    manifest = _load(EXPECTED / "capture_manifest.json")
    cells = [c for c in manifest["cells"] if c["frozen"]]
    assert len(cells) == 16
    for cell in cells:
        out = tmp_path / cell["file"]
        args = setup_args().parse_args(
            [str(REPO_ROOT / a) if a.startswith("test/") else a for a in cell["args"]]
            + ["-t", "1", "--outfile", str(out)]
        )
        args.bam_pairs = [[k, str(REPO_ROOT / p) if p.startswith("test/") else p] for k, p in args.bam_pairs]
        cfg = dataclasses.replace(PhasingConfig.from_args(args), heuristics=dict(ALL_HEURISTICS_OFF))
        unfazed(cfg)
        got = hashlib.sha256(
            _as_step5_headers(out.read_text(encoding="utf-8"), step5_deps_line).encode()
        ).hexdigest()
        assert got == diff5[cell["id"]]["step5_raw_sha256"], cell["id"]


def test_step8_golden_diff_is_audited():
    diff = _load(EXPECTED / "step8_golden_diff.json")
    assert diff["unfazed_version"] == "2.0.0"
    assert diff["n_frozen_cells"] == 16 and len(diff["cells"]) == 16
    assert diff["all_cells_raw_deterministic_6runs"] is True
    for cell in diff["cells"]:
        current = (EXPECTED / cell["file"]).read_bytes()
        assert cell["v2.0.0_raw_sha256"] == hashlib.sha256(current).hexdigest()
        # The frozen switches change no row of the in-repo cells; VCFs differ only in the version line.
        assert cell["n_row_diffs"] == 0, cell["id"]
        if cell["changed"]:
            assert cell["format"] == "vcf"
            assert [h[:16] for h in cell["header_added"]] == ["##unfazed=2.0.0."]
            assert [h[:16] for h in cell["header_removed"]] == ["##unfazed=1.0.3."]
    det = _load(EXPECTED / "step2_raw_determinism.json")
    assert det["unfazed_version"] == "2.0.0" and det["all_cells_single_raw_hash"] is True


# ------------------------------------------------------------------ docs and tools
def _help_options() -> set:
    opts = set()
    for action in setup_args()._actions:
        if isinstance(action, argparse._HelpAction):
            continue
        opts.update(o for o in action.option_strings if o.startswith("--"))
    return opts


def test_readme_usage_lists_every_cli_option_and_changelog_covers_2_0_0():
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    for opt in sorted(_help_options()):
        assert opt in readme, opt
    assert "UNFAZED v2.0.0" in readme
    changelog = (REPO_ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert changelog.startswith("# Changelog")
    assert "## 2.0.0" in changelog
    for needle in ("--checkpoint-dir", "--on-error", "--max-reads", "--multiread-proc-min",
                   "--evidence-min-ratio", "UOPS", "##unfazedDeps", "cigar-qc", "primary-mate",
                   "indel-cigar", "max-reads", "PAR", "1.0.3"):
        assert needle in changelog, needle


def test_ablation_runner_sets_every_switch_explicitly(monkeypatch):
    import unfazed.unfazed as u_unf
    from bench.truth import ablate

    seen = []
    monkeypatch.setattr(u_unf, "unfazed", lambda cfg: seen.append(cfg))
    job = {"dnms": "d.vcf.gz", "sites": "s.vcf.gz", "ped": "p.ped", "kid": "K", "bam": "k.bam",
           "out": "o.vcf", "heuristics": []}
    ablate.run_job(job)
    ablate.run_job(dict(job, heuristics=["template-chaining"]))
    assert dict(seen[0].heuristics) == ALL_HEURISTICS_OFF
    assert dict(seen[1].heuristics) == dict(ALL_HEURISTICS_OFF, **{"template-chaining": True})
