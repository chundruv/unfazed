#!/usr/bin/env python3
"""Truth-set evaluator, frozen truth-error exclusion rules, CIs, and accuracy gates.

Frozen truth-error exclusions:
- SNV/INDEL pseudo-DNMs (GATK AD/GQ): exclude a row if
  1) any trio member has GQ < 20, or
  2) a parent called homozygous has >= 2 reads, or AB >= 0.05, for the allele
     it is called not to carry, or
  3) the kid's AB is outside [0.2, 0.8].
- SVs (SVTyper RO/AO/AB, no AD): exclude a row ONLY if any trio member has GQ < 20.
"""

import argparse
import csv
import hashlib
import inspect
import json
import math
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from cyvcf2 import VCF

from .blocks import strip_chr
from .sv_truth import parse_single_trio_ped

HOM_REF = 0
HET = 1
HOM_ALT = 3

GATED_STRATA = ("snv_pseudo_dnms", "indel_pseudo_dnms", "sv_events")
Z_95 = 1.959963984540054


# === BEGIN FROZEN TRUTH-ERROR EXCLUSION RULES ===
FROZEN_EXCLUSION_CONSTANTS = {
    "snv_indel_min_gq": 20.0,
    "snv_indel_hom_max_ discordant_reads": 1,  # exclude if >= 2 reads
    "snv_indel_hom_max_discordant_ab_exclusive": 0.05,  # exclude if >= 0.05
    "snv_indel_kid_ab_range": [0.2, 0.8],
    "sv_min_gq": 20.0,
}


def snv_indel_passes_truth_qc(
    kid_gt: int,
    dad_gt: int,
    mom_gt: int,
    kid_gq: float,
    dad_gq: float,
    mom_gq: float,
    kid_ref_ad: int,
    kid_alt_ad: int,
    dad_ref_ad: int,
    dad_alt_ad: int,
    mom_ref_ad: int,
    mom_alt_ad: int,
) -> Tuple[bool, str]:
    """Apply frozen SNV/INDEL truth-error exclusions. Returns (keep, reason)."""
    if min(float(kid_gq), float(dad_gq), float(mom_gq)) < 20.0:
        return False, "trio_gq_lt_20"

    kid_dp = int(kid_ref_ad) + int(kid_alt_ad)
    dad_dp = int(dad_ref_ad) + int(dad_alt_ad)
    mom_dp = int(mom_ref_ad) + int(mom_alt_ad)
    if kid_dp <= 0 or dad_dp <= 0 or mom_dp <= 0:
        return False, "zero_ad_depth"

    if int(kid_gt) != HET:
        return False, "kid_not_het"

    kid_ab = float(kid_alt_ad) / float(kid_dp)
    if kid_ab < 0.2 or kid_ab > 0.8:
        return False, "kid_ab_outside_0.2_0.8"

    for label, p_gt, p_ref, p_alt, p_dp in (
        ("dad", int(dad_gt), int(dad_ref_ad), int(dad_alt_ad), dad_dp),
        ("mom", int(mom_gt), int(mom_ref_ad), int(mom_alt_ad), mom_dp),
    ):
        if p_gt == HOM_REF:
            if p_alt >= 2 or (float(p_alt) / float(p_dp)) >= 0.05:
                return False, f"{label}_homref_alt_leakage"
        elif p_gt == HOM_ALT:
            if p_ref >= 2 or (float(p_ref) / float(p_dp)) >= 0.05:
                return False, f"{label}_homalt_ref_leakage"

    return True, "ok"


def sv_passes_truth_qc(
    kid_gq: float, dad_gq: float, mom_gq: float
) -> Tuple[bool, str]:
    """Apply frozen SV truth-error exclusion (GQ < 20 only)."""
    if min(float(kid_gq), float(dad_gq), float(mom_gq)) < 20.0:
        return False, "trio_gq_lt_20"
    return True, "ok"
# === END FROZEN TRUTH-ERROR EXCLUSION RULES ===


def exclusion_rules_sha256() -> str:
    """Compute canonical SHA-256 of the frozen truth-error exclusion rules."""
    payload = "\n".join(
        [
            json.dumps(FROZEN_EXCLUSION_CONSTANTS, sort_keys=True),
            inspect.getsource(snv_indel_passes_truth_qc),
            inspect.getsource(sv_passes_truth_qc),
        ]
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def wilson_ci_95(k: int, n: int) -> List[Optional[float]]:
    if n <= 0:
        return [None, None]
    p = float(k) / float(n)
    z2 = Z_95 * Z_95
    denom = 1.0 + z2 / float(n)
    center = (p + z2 / (2.0 * float(n))) / denom
    rad = max(0.0, (p * (1.0 - p) / float(n)) + (z2 / (4.0 * float(n) * float(n))))
    half = (Z_95 / denom) * math.sqrt(rad)
    lo = max(0.0, center - half)
    hi = min(1.0, center + half)
    return [round(lo, 6), round(hi, 6)]


def block_bootstrap_ratio_ci_95(
    block_ids: List[int],
    k_by_block: Dict[int, int],
    n_by_block: Dict[int, int],
    n_boot: int = 2000,
    seed: int = 20260101,
) -> List[Optional[float]]:
    if not block_ids or sum(n_by_block.get(b, 0) for b in block_ids) <= 0:
        return [None, None]
    k_arr = np.array([k_by_block.get(b, 0) for b in block_ids], dtype=np.float64)
    n_arr = np.array([n_by_block.get(b, 0) for b in block_ids], dtype=np.float64)
    m = len(block_ids)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    k_sum = k_arr[idx].sum(axis=1)
    n_sum = n_arr[idx].sum(axis=1)
    valid = n_sum > 0
    if not np.any(valid):
        return [None, None]
    ratios = k_sum[valid] / n_sum[valid]
    lo, hi = np.percentile(ratios, [2.5, 97.5])
    return [round(float(lo), 6), round(float(hi), 6)]


def paired_block_bootstrap_delta_ci_95(
    block_ids: List[int],
    cand_by_block: Dict[int, int],
    ref_by_block: Dict[int, int],
    n_boot: int = 2000,
    seed: int = 20260101,
) -> List[float]:
    """95% block-bootstrap CI for sum(cand - ref) across resampled blocks."""
    if not block_ids:
        return [0.0, 0.0]
    diff_arr = np.array(
        [cand_by_block.get(b, 0) - ref_by_block.get(b, 0) for b in block_ids],
        dtype=np.float64,
    )
    m = len(block_ids)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    deltas = diff_arr[idx].sum(axis=1)
    lo, hi = np.percentile(deltas, [2.5, 97.5])
    return [round(float(lo), 4), round(float(hi), 4)]


def parse_phased_vcf_calls(
    phased_vcf_path: Path, kid_id: str, dad_id: str, mom_id: str
) -> Dict[Tuple[str, int, int, str, str], Dict]:
    """Parse kid GT, UOPS, UET from an Unfazed-annotated VCF."""
    vcf = VCF(str(phased_vcf_path))
    samples = list(vcf.samples)
    kid_idx = samples.index(kid_id)

    calls: Dict[Tuple[str, int, int, str, str], Dict] = {}
    for row_idx, variant in enumerate(vcf):
        gts = variant.genotypes[kid_idx]  # [allele1, allele2, phased_bool]
        a1, a2, is_phased = int(gts[0]), int(gts[1]), bool(gts[2])
        uops_arr = variant.format("UOPS")
        uet_arr = variant.format("UET")
        uops = float(uops_arr[kid_idx][0]) if uops_arr is not None else -1.0
        uet = int(round(float(uet_arr[kid_idx][0]))) if uet_arr is not None else -1

        called_parent = None
        if is_phased and uet in (0, 1, 2, 6):
            if a1 == 1 and a2 == 0:
                called_parent = dad_id
            elif a1 == 0 and a2 == 1:
                called_parent = mom_id

        alt_str = str(variant.ALT[0]) if variant.ALT else "."
        key = (
            strip_chr(str(variant.CHROM)),
            int(variant.start),
            int(variant.end),
            str(variant.REF),
            alt_str,
        )
        calls[key] = {
            "row_index": row_idx,
            "called_parent": called_parent,
            "is_phased": is_phased,
            "gt": f"{a1}{'|' if is_phased else '/'}{a2}",
            "uops": uops,
            "uet": uet,
        }
    return calls


def summarize_evaluated_items(
    items: List[Dict], active_block_ids: List[int]
) -> Dict:
    """Compute counts, rates, Wilson CIs, block-bootstrap CIs, and UET breakdown."""
    n_total = len(items)
    n_concordant = sum(1 for it in items if it["outcome"] == "concordant")
    n_discordant = sum(1 for it in items if it["outcome"] == "discordant")
    n_ambiguous = sum(1 for it in items if it["outcome"] == "ambiguous")
    n_unphased = sum(1 for it in items if it["outcome"] == "unphased")
    n_phased = n_concordant + n_discordant

    tot_by_blk: Dict[int, int] = Counter()
    phased_by_blk: Dict[int, int] = Counter()
    conc_by_blk: Dict[int, int] = Counter()
    disc_by_blk: Dict[int, int] = Counter()
    uet_counts: Counter = Counter()

    for it in items:
        b = int(it["block_id"])
        tot_by_blk[b] += 1
        uet_counts[str(it["uet"])] += 1
        if it["outcome"] in ("concordant", "discordant"):
            phased_by_blk[b] += 1
            if it["outcome"] == "concordant":
                conc_by_blk[b] += 1
            else:
                disc_by_blk[b] += 1

    yield_rate = round(float(n_phased) / float(n_total), 6) if n_total > 0 else 0.0
    accuracy = round(float(n_concordant) / float(n_phased), 6) if n_phased > 0 else None
    discordance_rate = (
        round(float(n_discordant) / float(n_phased), 6) if n_phased > 0 else None
    )

    return {
        "n_total": n_total,
        "n_phased": n_phased,
        "n_concordant": n_concordant,
        "n_discordant": n_discordant,
        "n_ambiguous": n_ambiguous,
        "n_unphased": n_unphased,
        "n_blocks": len(active_block_ids),
        "n_blocks_with_items": sum(1 for b in active_block_ids if tot_by_blk.get(b, 0) > 0),
        "yield_rate": yield_rate,
        "yield_wilson_95_ci": wilson_ci_95(n_phased, n_total),
        "yield_block_bootstrap_95_ci": block_bootstrap_ratio_ci_95(
            active_block_ids, phased_by_blk, tot_by_blk
        ),
        "accuracy": accuracy,
        "accuracy_wilson_95_ci": wilson_ci_95(n_concordant, n_phased),
        "accuracy_block_bootstrap_95_ci": block_bootstrap_ratio_ci_95(
            active_block_ids, conc_by_blk, phased_by_blk
        ),
        "discordance_rate": discordance_rate,
        "discordance_wilson_95_ci": wilson_ci_95(n_discordant, n_phased),
        "discordance_block_bootstrap_95_ci": block_bootstrap_ratio_ci_95(
            active_block_ids, disc_by_blk, phased_by_blk
        ),
        "uet_breakdown": {
            str(k): int(uet_counts.get(str(k), 0))
            for k in (-1, 0, 1, 2, 3, 4, 5, 6)
        },
    }


def load_pseudo_dnm_truth_tsv(tsv_path: Path) -> List[Dict]:
    rows = []
    with open(tsv_path, "r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            ok, reason = snv_indel_passes_truth_qc(
                kid_gt=int(r["kid_gt"]),
                dad_gt=int(r["dad_gt"]),
                mom_gt=int(r["mom_gt"]),
                kid_gq=float(r["kid_gq"]),
                dad_gq=float(r["dad_gq"]),
                mom_gq=float(r["mom_gq"]),
                kid_ref_ad=int(r["kid_ref_ad"]),
                kid_alt_ad=int(r["kid_alt_ad"]),
                dad_ref_ad=int(r["dad_ref_ad"]),
                dad_alt_ad=int(r["dad_alt_ad"]),
                mom_ref_ad=int(r["mom_ref_ad"]),
                mom_alt_ad=int(r["mom_alt_ad"]),
            )
            if not ok:
                raise ValueError(f"Row {r['item_id']} failed frozen SNV/INDEL QC: {reason}")
            rows.append(
                {
                    "item_id": r["item_id"],
                    "stratum": r["stratum"],
                    "chrom": strip_chr(r["chrom"]),
                    "start": int(r["start"]),
                    "end": int(r["end"]),
                    "ref": r["ref"],
                    "alt": r["alt"],
                    "kid": r["kid"],
                    "truth_parent": r["truth_parent"],
                    "other_parent": r["other_parent"],
                    "parental_gt_category": r["parental_gt_category"],
                    "block_id": int(r["block_id"]),
                    "split": r["split"],
                }
            )
    return rows


def evaluate_phased_vcfs(
    phased_pseudo_vcf: Path,
    phased_sv_vcf: Path,
    truth_dir: Path,
    ped_path: Path,
    track_label: str = "full_32x",
    verify_manifest: bool = True,
    extra_meta: Optional[Dict] = None,
) -> Dict:
    manifest_path = truth_dir / "manifest.json"
    if verify_manifest and manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        cur_rule_sha = exclusion_rules_sha256()
        if manifest["exclusion_rules_sha256"] != cur_rule_sha:
            raise RuntimeError(
                f"Frozen exclusion rules SHA-256 mismatch: expected {manifest['exclusion_rules_sha256']}, got {cur_rule_sha}"
            )
        for rel_name, expected_sha in manifest["file_sha256"].items():
            actual_sha = file_sha256(truth_dir / rel_name)
            if actual_sha != expected_sha:
                raise RuntimeError(
                    f"Frozen truth file {rel_name} SHA-256 mismatch: expected {expected_sha}, got {actual_sha}"
                )

    blocks_data = json.loads((truth_dir / "blocks.json").read_text(encoding="utf-8"))
    sv_truth_data = json.loads((truth_dir / "sv_truth.json").read_text(encoding="utf-8"))
    pseudo_rows = load_pseudo_dnm_truth_tsv(truth_dir / "pseudo_dnms_truth.tsv")
    kid_id, dad_id, mom_id = parse_single_trio_ped(ped_path)

    pseudo_calls = parse_phased_vcf_calls(phased_pseudo_vcf, kid_id, dad_id, mom_id)
    sv_calls = parse_phased_vcf_calls(phased_sv_vcf, kid_id, dad_id, mom_id)

    snv_items: List[Dict] = []
    indel_items: List[Dict] = []
    item_outcomes: Dict[str, Dict] = {}

    for row in pseudo_rows:
        key = (row["chrom"], row["start"], row["end"], row["ref"], row["alt"])
        call = pseudo_calls.get(
            key, {"called_parent": None, "uet": -1, "uops": -1.0, "gt": "0/1"}
        )
        uet = int(call["uet"])
        called_parent = call["called_parent"]
        if called_parent is not None and uet in (0, 1, 2, 6):
            outcome = (
                "concordant" if called_parent == row["truth_parent"] else "discordant"
            )
        elif uet in (3, 4, 5):
            outcome = "ambiguous"
        else:
            outcome = "unphased"

        rec = {
            "item_id": row["item_id"],
            "block_id": row["block_id"],
            "split": row["split"],
            "truth_parent": row["truth_parent"],
            "called_parent": called_parent,
            "outcome": outcome,
            "uet": uet,
            "uops": call["uops"],
            "parental_gt_category": row["parental_gt_category"],
        }
        item_outcomes[row["item_id"]] = rec
        if row["stratum"] == "snv":
            snv_items.append(rec)
        else:
            indel_items.append(rec)

    sv_event_items: List[Dict] = []
    sv_row_items: List[Dict] = []
    for ev in sv_truth_data["events"]:
        row_outcomes_for_ev = []
        for r in ev["rows"]:
            ok, reason = sv_passes_truth_qc(r["kid_gq"], r["dad_gq"], r["mom_gq"])
            if not ok:
                raise ValueError(f"SV row {r['row_index']} failed frozen SV QC: {reason}")
            key = (strip_chr(r["chrom"]), int(r["start"]), int(r["end"]), r["ref"], r["alt"])
            call = sv_calls.get(
                key, {"called_parent": None, "uet": -1, "uops": -1.0, "gt": "0/1"}
            )
            uet = int(call["uet"])
            cp = call["called_parent"]
            if cp is not None and uet in (0, 1, 2, 6):
                r_out = "concordant" if cp == r["truth_parent"] else "discordant"
            elif uet in (3, 4, 5):
                r_out = "ambiguous"
            else:
                r_out = "unphased"
            r_rec = {
                "item_id": f"{ev['event_id']}_row{r['row_index']}",
                "row_index": r["row_index"],
                "event_id": ev["event_id"],
                "svtype": r["svtype"],
                "parental_gt_category": r["parental_gt_category"],
                "block_id": ev["block_id"],
                "split": ev["split"],
                "truth_parent": r["truth_parent"],
                "called_parent": cp,
                "outcome": r_out,
                "uet": uet,
                "uops": call["uops"],
            }
            row_outcomes_for_ev.append(r_rec)
            sv_row_items.append(r_rec)

        # Event-level aggregation: any discordant row counts as discordant.
        if any(x["outcome"] == "discordant" for x in row_outcomes_for_ev):
            ev_outcome = "discordant"
            disc_rows = [x for x in row_outcomes_for_ev if x["outcome"] == "discordant"]
            ev_uet = disc_rows[0]["uet"]
            ev_cp = disc_rows[0]["called_parent"]
        elif any(x["outcome"] == "concordant" for x in row_outcomes_for_ev):
            ev_outcome = "concordant"
            conc_rows = [x for x in row_outcomes_for_ev if x["outcome"] == "concordant"]
            # Prefer UET=2 if present, else first concordant row's UET
            ev_uet = 2 if any(x["uet"] == 2 for x in conc_rows) else conc_rows[0]["uet"]
            ev_cp = conc_rows[0]["called_parent"]
        elif any(x["outcome"] == "ambiguous" for x in row_outcomes_for_ev):
            ev_outcome = "ambiguous"
            amb_rows = [x for x in row_outcomes_for_ev if x["outcome"] == "ambiguous"]
            ev_uet = amb_rows[0]["uet"]
            ev_cp = None
        else:
            ev_outcome = "unphased"
            ev_uet = -1
            ev_cp = None

        ev_rec = {
            "item_id": ev["event_id"],
            "svtype": ev["svtype"],
            "parental_gt_category": ev["parental_gt_category"],
            "block_id": int(ev["block_id"]),
            "split": ev["split"],
            "truth_parent": ev["truth_parent"],
            "called_parent": ev_cp,
            "outcome": ev_outcome,
            "uet": ev_uet,
        }
        sv_event_items.append(ev_rec)
        item_outcomes[ev["event_id"]] = ev_rec

    all_blocks = blocks_data["blocks"]
    splits_result = {}
    for split_name in ("all", "tune", "holdout"):
        if split_name == "all":
            blk_ids = [int(b["block_id"]) for b in all_blocks]
            f_snv = snv_items
            f_ind = indel_items
            f_sv = sv_event_items
            f_sv_rows = sv_row_items
        else:
            blk_ids = [int(b["block_id"]) for b in all_blocks if b["split"] == split_name]
            f_snv = [x for x in snv_items if x["split"] == split_name]
            f_ind = [x for x in indel_items if x["split"] == split_name]
            f_sv = [x for x in sv_event_items if x["split"] == split_name]
            f_sv_rows = [x for x in sv_row_items if x["split"] == split_name]

        sv_by_gt = {
            gt_cat: summarize_evaluated_items(
                [x for x in f_sv if x["parental_gt_category"] == gt_cat], blk_ids
            )
            for gt_cat in ("(0/1,0/0)", "(1/1,0/0)", "(1/1,0/1)")
        }
        sv_by_type = {
            svt: summarize_evaluated_items(
                [x for x in f_sv if x["svtype"] == svt], blk_ids
            )
            for svt in ("DEL", "DUP", "INV")
        }

        splits_result[split_name] = {
            "gated_strata": {
                "snv_pseudo_dnms": summarize_evaluated_items(f_snv, blk_ids),
                "indel_pseudo_dnms": summarize_evaluated_items(f_ind, blk_ids),
                "sv_events": summarize_evaluated_items(f_sv, blk_ids),
            },
            "descriptive": {
                "sv_events_by_parental_gt": sv_by_gt,
                "sv_events_by_svtype": sv_by_type,
                "sv_rows_all_informative": summarize_evaluated_items(f_sv_rows, blk_ids),
            },
        }

    result = {
        "track": track_label,
        "exclusion_rules_sha256": exclusion_rules_sha256(),
        "n_blocks_total": blocks_data["n_blocks"],
        "n_tune_blocks": blocks_data["n_tune_blocks"],
        "n_holdout_blocks": blocks_data["n_holdout_blocks"],
        "splits": splits_result,
        "item_outcomes": item_outcomes,
    }
    if extra_meta:
        result["meta"] = extra_meta
    return result


def check_a1_gate(step5_eval: Dict, v103_eval: Dict, split: str = "tune") -> Dict:
    """Evaluate Step 5 defect-fix gate A1 against v1.0.3 on tune blocks."""
    failures = []
    lost_concordant_details = []
    s5_strata = step5_eval["splits"][split]["gated_strata"]
    v1_strata = v103_eval["splits"][split]["gated_strata"]

    for stratum in GATED_STRATA:
        d5 = s5_strata[stratum]["n_discordant"]
        d1 = v1_strata[stratum]["n_discordant"]
        if d5 > d1:
            failures.append(f"{stratum}: n_discordant({d5}) > v1.0.3({d1})")

    s5_items = step5_eval.get("item_outcomes", {})
    v1_items = v103_eval.get("item_outcomes", {})
    for item_id, v1_rec in v1_items.items():
        if split != "all" and v1_rec.get("split") != split:
            continue
        if v1_rec["outcome"] == "concordant":
            s5_rec = s5_items.get(item_id)
            if s5_rec is None or s5_rec["outcome"] != "concordant":
                uet5 = s5_rec["uet"] if s5_rec is not None else -1
                lost_concordant_details.append({"item_id": item_id, "step5_uet": uet5})
                if uet5 not in (3, 4, 5):
                    failures.append(
                        f"{item_id}: lost v1.0.3 concordant call has UET={uet5} (must be 3, 4, or 5)"
                    )

    return {
        "gate": "A1",
        "split": split,
        "passed": len(failures) == 0,
        "failures": failures,
        "lost_concordant_calls": lost_concordant_details,
    }


def check_a2_or_a4_gate(
    candidate_eval: Dict,
    reference_eval: Dict,
    split: str = "holdout",
    gate_name: str = "A4",
) -> Dict:
    """Evaluate A2 (vs Step 5) or A4 (vs v1.0.3) per gated stratum."""
    failures = []
    cand_strata = candidate_eval["splits"][split]["gated_strata"]
    ref_strata = reference_eval["splits"][split]["gated_strata"]

    for stratum in GATED_STRATA:
        c = cand_strata[stratum]
        r = ref_strata[stratum]
        if c["n_concordant"] < r["n_concordant"]:
            failures.append(
                f"{stratum}: n_concordant({c['n_concordant']}) < ref({r['n_concordant']})"
            )
        if c["n_phased"] < 100:
            if c["n_discordant"] > r["n_discordant"]:
                failures.append(
                    f"{stratum}: n_phased={c['n_phased']}<100 and n_discordant({c['n_discordant']}) > ref({r['n_discordant']})"
                )
        else:
            c_dr = float(c["discordance_rate"] or 0.0)
            r_dr = float(r["discordance_rate"] or 0.0)
            if c_dr > r_dr + 0.01 + 1e-12:
                failures.append(
                    f"{stratum}: discordance_rate({c_dr:.6f}) > ref({r_dr:.6f}) + 0.01"
                )

    return {
        "gate": gate_name,
        "split": split,
        "passed": len(failures) == 0,
        "failures": failures,
    }


def run_unfazed_and_evaluate(
    bam_path: Path,
    truth_dir: Path,
    sites_vcf: Path,
    sv_dnms_vcf: Path,
    ped_path: Path,
    track_label: str,
    threads: int = 2,
    build: str = "37",
    unfazed_bin: Optional[str] = None,
    extra_args: Optional[List[str]] = None,
) -> Dict:
    unfazed_cmd = unfazed_bin or str(Path(sys.executable).parent / "unfazed")
    pseudo_dnms_vcf = truth_dir / "pseudo_dnms.vcf.gz"
    kid_id, _, _ = parse_single_trio_ped(ped_path)
    extra_args = extra_args or []

    with tempfile.TemporaryDirectory(prefix="unfazed_eval_") as tmpdir:
        tmp = Path(tmpdir)
        out_pseudo = tmp / "phased_pseudo.vcf"
        out_sv = tmp / "phased_sv.vcf"

        for dnm_vcf, out_vcf in ((pseudo_dnms_vcf, out_pseudo), (sv_dnms_vcf, out_sv)):
            cmd = [
                unfazed_cmd,
                "-d",
                str(dnm_vcf),
                "-s",
                str(sites_vcf),
                "-p",
                str(ped_path),
                "-g",
                str(build),
                "-t",
                str(threads),
                "-o",
                "vcf",
                "--include-ambiguous",
                "--quiet",
                "--bam-pairs",
                f"{kid_id}:{bam_path}",
                "--outfile",
                str(out_vcf),
            ] + extra_args
            subprocess.run(cmd, check=True)

        return evaluate_phased_vcfs(
            phased_pseudo_vcf=out_pseudo,
            phased_sv_vcf=out_sv,
            truth_dir=truth_dir,
            ped_path=ped_path,
            track_label=track_label,
            extra_meta={
                "bam_path": str(bam_path),
                "threads": threads,
                "build": build,
                "extra_args": extra_args,
            },
        )


def write_frozen_manifest(truth_dir: Path, extra_fields: Optional[Dict] = None) -> Dict:
    truth_files = [
        "blocks.json",
        "pseudo_dnms.vcf.gz",
        "pseudo_dnms_truth.tsv",
        "pseudo_dnms_summary.json",
        "sv_truth.json",
        "sv_truth.tsv",
    ]
    file_hashes = {name: file_sha256(truth_dir / name) for name in truth_files}
    blocks_data = json.loads((truth_dir / "blocks.json").read_text(encoding="utf-8"))
    pseudo_summary = json.loads(
        (truth_dir / "pseudo_dnms_summary.json").read_text(encoding="utf-8")
    )
    sv_data = json.loads((truth_dir / "sv_truth.json").read_text(encoding="utf-8"))

    manifest = {
        "exclusion_rules_sha256": exclusion_rules_sha256(),
        "eval_truth_py_sha256": file_sha256(Path(__file__).resolve()),
        "file_sha256": file_hashes,
        "counts": {
            "n_blocks": blocks_data["n_blocks"],
            "n_tune_blocks": blocks_data["n_tune_blocks"],
            "n_holdout_blocks": blocks_data["n_holdout_blocks"],
            "covered_bp": blocks_data["covered_bp"],
            "mean_depth": blocks_data["mean_depth"],
            "median_depth": blocks_data["median_depth"],
            "legacy_concordant_upper_len": blocks_data["legacy_concordant_upper_len"],
            "m_edge": blocks_data["m_edge"],
            "n_snv_pseudo_dnms": pseudo_summary["n_snv_selected"],
            "n_indel_pseudo_dnms": pseudo_summary["n_indel_selected"],
            "n_total_pseudo_dnms": pseudo_summary["n_total_selected"],
            "n_sv_informative_rows": sv_data["n_informative_rows"],
            "n_sv_events": sv_data["n_events"],
            "sv_events_by_svtype": sv_data["events_by_svtype"],
        },
    }
    if extra_fields:
        manifest.update(extra_fields)

    manifest_path = truth_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth-dir", type=Path, default=Path("bench/truth/data"))
    parser.add_argument("--bam", type=Path, default=Path("test/data/NA12878.bam"))
    parser.add_argument(
        "--sites-vcf", type=Path, default=Path("test/data/trio_snvs_chr22.vcf.gz")
    )
    parser.add_argument(
        "--sv-dnms-vcf", type=Path, default=Path("test/data/trio_hets_svs_chr22.vcf.gz")
    )
    parser.add_argument("--ped", type=Path, default=Path("test/data/trio.ped"))
    parser.add_argument("--track", type=str, default="full_32x")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--build", type=str, default="37")
    parser.add_argument("--phased-pseudo-vcf", type=Path, default=None)
    parser.add_argument("--phased-sv-vcf", type=Path, default=None)
    parser.add_argument("--freeze-manifest", action="store_true")
    parser.add_argument("--omit-item-outcomes", action="store_true")
    parser.add_argument(
        "--out", type=Path, default=Path("bench/results/v1.0.3_truth_full.json")
    )
    args = parser.parse_args()

    if args.freeze_manifest:
        manifest = write_frozen_manifest(args.truth_dir)
        print(f"Wrote frozen truth manifest (rules sha256={manifest['exclusion_rules_sha256']})")

    if args.phased_pseudo_vcf and args.phased_sv_vcf:
        result = evaluate_phased_vcfs(
            phased_pseudo_vcf=args.phased_pseudo_vcf,
            phased_sv_vcf=args.phased_sv_vcf,
            truth_dir=args.truth_dir,
            ped_path=args.ped,
            track_label=args.track,
        )
    else:
        result = run_unfazed_and_evaluate(
            bam_path=args.bam,
            truth_dir=args.truth_dir,
            sites_vcf=args.sites_vcf,
            sv_dnms_vcf=args.sv_dnms_vcf,
            ped_path=args.ped,
            track_label=args.track,
            threads=args.threads,
            build=args.build,
        )

    if args.omit_item_outcomes:
        result = dict(result)
        result.pop("item_outcomes", None)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")

    for sp in ("all", "tune", "holdout"):
        gs = result["splits"][sp]["gated_strata"]
        print(
            f"[{args.track} | {sp}] "
            + ", ".join(
                f"{st}: phased={gs[st]['n_phased']}/{gs[st]['n_total']} "
                f"(conc={gs[st]['n_concordant']}, disc={gs[st]['n_discordant']})"
                for st in GATED_STRATA
            )
        )


if __name__ == "__main__":
    main()
