#!/usr/bin/env python3
"""Pre-registered tune-only ablation of the Step 6 heuristics.

Run from the repository root (``python -m bench.truth.ablate``). Step 8 freezes
the selected switch vector; this script never changes defaults and never reads
or computes anything outside the tune blocks:

- Inputs are subset to tune truth rows (pseudo-DNMs and SV rows of tune events),
  so hold-out variants are never phased. The evaluator runs with
  ``splits=("tune",)``; every tune stratum must have ``n_missing == 0``.
- Before any decision the all-switches-off run must equal the Step 5 reference
  (``bench/results/step5_truth_full.json``) item for item on the tune blocks.

Pre-registered rule (constants below, fixed before the first run): switches are
added cumulatively in ``ORDER``. A switch is accepted iff

1. A2 holds on every gated stratum against the current set
   (``check_a2_or_a4_gate``: n_concordant >= current; count rule when
   min(n_phased) < 100, otherwise discordance rate +<= 1.0 pp), and
2. either it is a gain switch - in some stratum, delta n_concordant >=
   max(2, ceil(1% of the CURRENT set's n_phased in that stratum)) and the
   paired block-bootstrap 95% lower bound of that delta is >= 0 - or it is a
   safety switch (``SAFETY``) and no stratum gets worse (n_concordant does not
   fall and n_discordant does not rise in any gated stratum).

Each cumulative state is also checked with A2 against the Step 5 reference
(recorded, not a selection criterion), so per-step +1 pp drift is visible.
One-at-a-time (marginal) results and the template-chaining parameter variants
are descriptive only.

Each configuration runs Unfazed in-process (no CLI flag selects heuristics):
the tune pseudo-DNMs are split into shards that run as parallel subprocesses
(``--run-job``), plus one SV job; per-DNM phasing is independent, and the
Step 5 parity check also covers the sharding.
"""

import argparse
import datetime
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import pysam
from cyvcf2 import VCF, Writer

from .eval_truth import (
    GATED_STRATA,
    canonical_sha256,
    check_a2_or_a4_gate,
    collect_run_provenance,
    evaluate_phased_vcfs,
    file_sha256,
    load_pseudo_dnm_truth_tsv,
    paired_block_bootstrap_delta_ci_95,
    write_json,
)
from .sv_truth import parse_single_trio_ped

REPO_ROOT = Path(__file__).resolve().parents[2]
TRUTH_DIR = Path("bench/truth/data")
BAM = Path("test/data/NA12878.bam")
SITES = Path("test/data/trio_snvs_chr22.vcf.gz")
SV_VCF = Path("test/data/trio_hets_svs_chr22.vcf.gz")
PED = Path("test/data/trio.ped")
STEP5_REF = Path("bench/results/step5_truth_full.json")
OUT = Path("bench/results/step6_ablation_tune.json")

# ---- Pre-registered constants (plan Step 8 order; do not edit after the first run) ----
ORDER: Tuple[str, ...] = (
    "fragment-length",
    "cigar-qc",
    "sv-banned-reads",
    "primary-mate",
    "sv-pair-model",
    "sv-site-windows",
    "cnv-kid-quality",
    "het-site-kid-quality",
    "site-base-quality",
    "overlapping-pairs",
    "multisnp-allele-check",
    "template-chaining",
    "indel-cigar",
    "max-reads",
    "strict-ambig-both",
)
SAFETY = frozenset({"cigar-qc", "max-reads", "primary-mate", "strict-ambig-both"})
GAIN_MIN_ABS = 2
GAIN_MIN_FRAC = 0.01  # of the current set's n_phased in the stratum
# template-chaining defaults used in the cumulative run come from PhasingConfig
# (bridge_min_mapq=20, chain_min_support=2, chain_max_hops=0). Descriptive variants:
DESCRIPTIVE_VARIANTS: Dict[str, Tuple[Tuple[str, ...], Dict[str, int]]] = {
    "template-chaining|bridge_min_mapq=min_map_qual(1)": (("template-chaining",), {"bridge_min_mapq": 1}),
    "template-chaining|chain_min_support=1,chain_max_hops=2": (
        ("template-chaining",), {"chain_min_support": 1, "chain_max_hops": 2},
    ),
}
COMPARED_FIELDS = ("outcome", "called_parent", "uet", "uops")


# ---------------------------------------------------------------- inputs
def _bgzip_index(raw: Path) -> Path:
    gz = Path(str(raw) + ".gz")
    pysam.tabix_compress(str(raw), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    raw.unlink()
    return gz


def _subset_vcf(src: Path, keys, out_raw: Path) -> int:
    vcf = VCF(str(src))
    w = Writer(str(out_raw), vcf)
    n = 0
    for v in vcf:
        alt = ",".join(str(a) for a in v.ALT) if v.ALT else "."
        if (str(v.CHROM).replace("chr", ""), int(v.start), int(v.end), str(v.REF), alt) in keys:
            w.write_record(v)
            n += 1
    w.close()
    vcf.close()
    return n


def build_tune_inputs(workdir: Path, n_shards: int) -> Dict:
    """Tune-only DNM inputs: pseudo-DNM shards and the SV rows of tune events."""
    rows = [r for r in load_pseudo_dnm_truth_tsv(TRUTH_DIR / "pseudo_dnms_truth.tsv") if r["split"] == "tune"]
    shards: List[set] = [set() for _ in range(n_shards)]
    for i, r in enumerate(rows):
        shards[i * n_shards // len(rows)].add((r["chrom"], r["start"], r["end"], r["ref"], r["alt"]))
    shard_paths, n_pseudo = [], 0
    for k, keys in enumerate(shards):
        raw = workdir / f"pseudo_tune_{k}.vcf"
        n_pseudo += _subset_vcf(TRUTH_DIR / "pseudo_dnms.vcf.gz", keys, raw)
        shard_paths.append(str(_bgzip_index(raw)))
    sv_truth = json.loads((TRUTH_DIR / "sv_truth.json").read_text(encoding="utf-8"))
    sv_keys = {
        (str(r["chrom"]).replace("chr", ""), int(r["start"]), int(r["end"]), r["ref"], r["alt"])
        for ev in sv_truth["events"] if ev["split"] == "tune" for r in ev["rows"]
    }
    sv_raw = workdir / "sv_tune.vcf"
    n_sv = _subset_vcf(SV_VCF, sv_keys, sv_raw)
    if n_pseudo != len(rows) or n_sv != len(sv_keys):
        raise RuntimeError(f"tune subset incomplete: pseudo {n_pseudo}/{len(rows)}, sv {n_sv}/{len(sv_keys)}")
    return {"pseudo_shards": shard_paths, "sv": str(_bgzip_index(sv_raw)),
            "n_pseudo": n_pseudo, "n_sv_rows": n_sv}


# ---------------------------------------------------------------- running
def run_job(job: Dict) -> None:
    """Phase one DNM file in-process with the given heuristics (subprocess entry point)."""
    sys.path.insert(0, str(REPO_ROOT))
    from unfazed.unfazed import unfazed
    from unfazed.utils import ALL_HEURISTICS_OFF, PhasingConfig

    # Every switch is set explicitly: since Step 8 an unlisted switch takes the
    # shipped default, which would turn the "all off" baseline into the frozen set.
    heuristics = dict(ALL_HEURISTICS_OFF, **{h: True for h in job["heuristics"]})
    cfg = PhasingConfig(
        dnms=job["dnms"], sites=job["sites"], ped=job["ped"],
        bam_pairs=[(job["kid"], job["bam"])], threads=int(job.get("threads", 1)),
        output_type="vcf", include_ambiguous=True, quiet=True, outfile=job["out"],
        build="37", heuristics=heuristics, **job.get("params", {}),
    )
    unfazed(cfg)


def _merge_vcfs(paths: Sequence[str], out: Path) -> None:
    header, body = None, []
    for p in paths:
        lines = Path(p).read_text(encoding="utf-8").splitlines(keepends=True)
        hdr = [ln for ln in lines if ln.startswith("#")]
        header = header or hdr
        body.extend(ln for ln in lines if not ln.startswith("#"))
    out.write_text("".join(header) + "".join(body), encoding="utf-8")


def evaluate_config(inputs: Dict, heuristics: Sequence[str], params: Dict, workdir: Path,
                    jobs: int) -> Dict:
    tag = canonical_sha256({"h": sorted(heuristics), "p": params})[:12]
    kid, _, _ = parse_single_trio_ped(PED)
    common = {"sites": str(SITES.resolve()), "ped": str(PED.resolve()), "kid": kid,
              "bam": str(BAM.resolve()), "heuristics": sorted(heuristics), "params": params}
    job_specs = []
    for k, shard in enumerate(inputs["pseudo_shards"]):
        job_specs.append(dict(common, dnms=shard, out=str(workdir / f"{tag}_p{k}.vcf")))
    job_specs.append(dict(common, dnms=inputs["sv"], out=str(workdir / f"{tag}_sv.vcf")))

    def _launch(spec):
        spec_path = Path(spec["out"] + ".job.json")
        spec_path.write_text(json.dumps(spec), encoding="utf-8")
        subprocess.run([sys.executable, "-m", "bench.truth.ablate", "--run-job", str(spec_path)],
                       cwd=str(REPO_ROOT), check=True, env=dict(os.environ, PYTHONHASHSEED="0"))

    with ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        list(pool.map(_launch, job_specs))
    merged = workdir / f"{tag}_pseudo.vcf"
    _merge_vcfs([s["out"] for s in job_specs[:-1]], merged)
    ev = evaluate_phased_vcfs(
        merged, Path(job_specs[-1]["out"]), TRUTH_DIR, PED, track_label="full_32x",
        splits=("tune",), allow_missing=True,
    )
    gs = ev["splits"]["tune"]["gated_strata"]
    missing = {s: gs[s]["n_missing"] for s in GATED_STRATA if gs[s]["n_missing"]}
    if missing:
        raise RuntimeError(f"tune truth rows missing from the phased output: {missing}")
    if any(rec["split"] != "tune" for rec in ev["item_outcomes"].values()):
        raise RuntimeError("non-tune item in a tune-only evaluation")
    return ev


# ---------------------------------------------------------------- decisions
def _stratum_of(item_id: str) -> str:
    if item_id.startswith("pseudo_snv_"):
        return "snv_pseudo_dnms"
    if item_id.startswith("pseudo_indel_"):
        return "indel_pseudo_dnms"
    return "sv_events"


def concordant_by_block(ev: Dict) -> Dict[str, Dict[int, int]]:
    out: Dict[str, Dict[int, int]] = {s: {} for s in GATED_STRATA}
    for item_id, rec in ev["item_outcomes"].items():
        if rec["outcome"] == "concordant":
            d = out[_stratum_of(item_id)]
            d[int(rec["block_id"])] = d.get(int(rec["block_id"]), 0) + 1
    return out


def counts(ev: Dict) -> Dict:
    gs = ev["splits"]["tune"]["gated_strata"]
    keys = ("n_total", "n_phased", "n_concordant", "n_discordant", "n_ambiguous",
            "n_unphased", "n_missing", "discordance_rate")
    return {s: {k: gs[s][k] for k in keys} for s in GATED_STRATA}


def decide(switch: str, cand: Dict, cur: Dict, block_ids: List[int]) -> Dict:
    """Apply the pre-registered acceptance rule to one candidate switch."""
    a2 = check_a2_or_a4_gate(cand, cur, split="tune", gate_name="A2-vs-current")
    c_gs = cand["splits"]["tune"]["gated_strata"]
    r_gs = cur["splits"]["tune"]["gated_strata"]
    c_blk, r_blk = concordant_by_block(cand), concordant_by_block(cur)
    gains = {}
    for s in GATED_STRATA:
        delta = c_gs[s]["n_concordant"] - r_gs[s]["n_concordant"]
        thr = max(GAIN_MIN_ABS, math.ceil(GAIN_MIN_FRAC * r_gs[s]["n_phased"]))
        ci = paired_block_bootstrap_delta_ci_95(block_ids, c_blk[s], r_blk[s])
        gains[s] = {"delta_concordant": delta, "threshold": thr, "bootstrap_ci95": ci,
                    "delta_discordant": c_gs[s]["n_discordant"] - r_gs[s]["n_discordant"],
                    "gain": bool(delta >= thr and ci[0] >= 0)}
    worse = [s for s in GATED_STRATA
             if c_gs[s]["n_concordant"] < r_gs[s]["n_concordant"]
             or c_gs[s]["n_discordant"] > r_gs[s]["n_discordant"]]
    is_gain = any(g["gain"] for g in gains.values())
    is_safety = switch in SAFETY and not worse
    accepted = bool(a2["passed"] and (is_gain or is_safety))
    if not a2["passed"]:
        reason = "A2 failed against the current set"
    elif is_gain:
        reason = "gain"
    elif is_safety:
        reason = "safety switch, no stratum worse"
    elif switch in SAFETY:
        reason = f"safety switch but worse in {worse}"
    else:
        reason = "no qualifying gain"
    return {"switch": switch, "accepted": accepted, "reason": reason, "a2": a2,
            "per_stratum": gains, "worse_strata": worse, "is_safety_switch": switch in SAFETY}


def check_step5_parity(baseline: Dict, step5: Dict) -> Dict:
    s5_items = {k: v for k, v in step5["item_outcomes"].items() if v["split"] == "tune"}
    b_items = baseline["item_outcomes"]
    mism = sorted(
        k for k in set(s5_items) | set(b_items)
        if k not in s5_items or k not in b_items
        or any(s5_items[k].get(f) != b_items[k].get(f) for f in COMPARED_FIELDS)
    )
    same_counts = counts(baseline) == {
        s: {k: step5["splits"]["tune"]["gated_strata"][s][k] for k in counts(baseline)[s]}
        for s in GATED_STRATA
    }
    return {"n_items": len(b_items), "n_mismatched": len(mism), "mismatched_item_ids": mism[:50],
            "gated_counts_equal": same_counts, "passed": not mism and same_counts}


def run_ablation(jobs: int, out_path: Path) -> Dict:
    os.chdir(REPO_ROOT)
    step5 = json.loads(STEP5_REF.read_text(encoding="utf-8"))
    blocks = json.loads((TRUTH_DIR / "blocks.json").read_text(encoding="utf-8"))
    block_ids = [int(b["block_id"]) for b in blocks["blocks"] if b["split"] == "tune"]
    cache: Dict[str, Dict] = {}
    configs_run: Dict[str, Dict] = {}

    with tempfile.TemporaryDirectory(prefix="unfazed_ablate_") as tmp:
        work = Path(tmp)
        inputs = build_tune_inputs(work, n_shards=max(1, jobs - 1))

        def ev_of(heur: Sequence[str], params: Optional[Dict] = None) -> Dict:
            params = params or {}
            key = canonical_sha256({"h": sorted(heur), "p": params})
            if key not in cache:
                print(f"[ablate] evaluating {sorted(heur)} {params}", flush=True)
                cache[key] = evaluate_config(inputs, heur, params, work, jobs)
                configs_run[key] = {"heuristics": sorted(heur), "params": params,
                                    "tune_counts": counts(cache[key])}
            return cache[key]

        baseline = ev_of([])
        parity = check_step5_parity(baseline, step5)
        if not parity["passed"]:
            raise RuntimeError(f"all-switches-off tune run differs from Step 5: {parity}")

        current: List[str] = []
        cur_ev = baseline
        cumulative = []
        for sw in ORDER:
            cand_ev = ev_of(current + [sw])
            d = decide(sw, cand_ev, cur_ev, block_ids)
            d["candidate_set"] = sorted(current + [sw])
            d["a2_vs_step5_if_accepted"] = check_a2_or_a4_gate(cand_ev, step5, split="tune", gate_name="A2-vs-step5")
            d["candidate_counts"] = counts(cand_ev)
            cumulative.append(d)
            print(f"[ablate] {sw}: {'ACCEPT' if d['accepted'] else 'reject'} ({d['reason']})", flush=True)
            if d["accepted"]:
                current.append(sw)
                cur_ev = cand_ev

        marginal = []
        for sw in ORDER:
            m = decide(sw, ev_of([sw]), baseline, block_ids)
            m["counts"] = counts(ev_of([sw]))
            marginal.append(m)
        variants = {}
        for name, (heur, params) in DESCRIPTIVE_VARIANTS.items():
            v = decide(heur[0], ev_of(list(heur), params), baseline, block_ids)
            v["counts"] = counts(ev_of(list(heur), params))
            v["params"] = params
            variants[name] = v

        final_ev = cur_ev
        result = {
            "description": "Pre-registered tune-only ablation of the Step 6 heuristics; "
                           "selection input for Step 8 (defaults unchanged here).",
            "rule": {
                "order": list(ORDER), "safety_switches": sorted(SAFETY),
                "gain": f"delta n_concordant >= max({GAIN_MIN_ABS}, ceil({GAIN_MIN_FRAC} x current n_phased)) "
                        "in some stratum and paired block-bootstrap 95% lower bound >= 0",
                "safety": "no stratum: n_concordant falls or n_discordant rises",
                "a2": "check_a2_or_a4_gate vs the current set on tune (count rule when min n_phased < 100)",
                "chaining_defaults": {"bridge_min_mapq": 20, "chain_min_support": 2, "chain_max_hops": 0},
            },
            "step5_parity": parity,
            "baseline_counts": counts(baseline),
            "cumulative": cumulative,
            "selected_switches": sorted(current),
            "selected_counts": counts(final_ev),
            "selected_a2_vs_step5": check_a2_or_a4_gate(final_ev, step5, split="tune", gate_name="A2-vs-step5"),
            "marginal_descriptive": marginal,
            "chaining_variants_descriptive": variants,
            "configs_evaluated": list(configs_run.values()),
            "meta": {
                "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                "splits_computed": ["tune"],
                "inputs": {"n_tune_pseudo_dnms": inputs["n_pseudo"], "n_tune_sv_rows": inputs["n_sv_rows"],
                           "pseudo_shards": len(inputs["pseudo_shards"])},
                "truth_manifest_sha256": baseline.get("truth_manifest_sha256"),
                "step5_reference_sha256": file_sha256(STEP5_REF),
                "python_executable": Path(sys.executable).name,
                "python": platform.python_version(),
                "provenance": collect_run_provenance(),
                "threads_per_job": 1,
                "jobs": jobs,
            },
        }
    write_json(out_path, result)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--jobs", type=int, default=8, help="parallel phasing subprocesses")
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--run-job", type=Path, default=None, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.run_job is not None:
        run_job(json.loads(args.run_job.read_text(encoding="utf-8")))
        return
    res = run_ablation(args.jobs, args.out)
    print(f"[ablate] selected: {res['selected_switches']}")


if __name__ == "__main__":
    main()
