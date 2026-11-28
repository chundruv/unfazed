#!/usr/bin/env python3
"""Truth-set evaluator, CIs, and accuracy gates (A1, A2, A4).

Frozen truth-error exclusions live in ``bench/truth/rules.py`` and are hashed into
``bench/truth/data/manifest.json``.

Hold-out sealing: by default only the ``tune`` split is computed, printed and
written, and ``item_outcomes`` holds tune items only. ``--unseal-holdout`` (Step 8,
and the one-off v1.0.3 A4 reference capture) additionally computes the ``holdout``
and ``all`` splits and writes them to a separate ``--holdout-out`` file that is
never printed. Per-item hold-out outcomes are replaced by a SHA-256 commitment
unless ``--holdout-item-outcomes`` is also given.

Row accounting: every truth row must match exactly one record of the phased VCF.
A truth key that appears twice raises; a truth row absent from the VCF raises
unless ``--allow-missing`` is given, in which case it is scored ``missing`` (never
``unphased``) and every gate fails while ``n_missing > 0``.
"""

import argparse
import csv
import datetime
import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from cyvcf2 import VCF

from .blocks import strip_chr
from .rules import (  # noqa: F401  (re-exported for callers and tests)
    FROZEN_EXCLUSION_CONSTANTS,
    HET,
    HOM_ALT,
    HOM_REF,
    exclusion_rules_sha256,
    snv_indel_passes_truth_qc,
    sv_passes_truth_qc,
)
from .sv_truth import parse_single_trio_ped

REPO_ROOT = Path(__file__).resolve().parents[2]

GATED_STRATA = ("snv_pseudo_dnms", "indel_pseudo_dnms", "sv_events")
PHASED_UETS = (0, 1, 2, 6)
AMBIGUOUS_UETS = (3, 4, 5)
TUNE_SPLITS: Tuple[str, ...] = ("tune",)
UNSEALED_SPLITS: Tuple[str, ...] = ("tune", "holdout", "all")
RATE_RULE_MIN_N_PHASED = 100
RATE_RULE_MAX_DISCORDANCE_INCREASE = 0.01
Z_95 = 1.959963984540054

CallKey = Tuple[str, int, int, str, str]


def file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def canonical_sha256(obj) -> str:
    return hashlib.sha256(
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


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
    """Percentile CI of sum(k)/sum(n) over blocks resampled with replacement.

    All blocks of the split are resampled, including blocks with no items in the
    stratum, so every stratum is resampled over the same spatial units (a
    resample that draws only empty blocks is dropped from the ratio).
    """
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
) -> Tuple[Dict[CallKey, Dict], Dict[CallKey, int]]:
    """Parse kid GT, UOPS, UET from an Unfazed-annotated VCF.

    Returns ``(calls, duplicates)``: ``calls`` maps (chrom, start, end, ref, alt)
    to the first record with that key; ``duplicates`` maps every key seen more
    than once to its record count, so callers can refuse ambiguous truth keys.
    """
    vcf = VCF(str(phased_vcf_path))
    samples = list(vcf.samples)
    if kid_id not in samples:
        raise ValueError(f"Kid {kid_id} not found in {phased_vcf_path}")
    kid_idx = samples.index(kid_id)

    calls: Dict[CallKey, Dict] = {}
    seen: Counter = Counter()
    for row_idx, variant in enumerate(vcf):
        alt_str = ",".join(str(a) for a in variant.ALT) if variant.ALT else "."
        key = (
            strip_chr(str(variant.CHROM)),
            int(variant.start),
            int(variant.end),
            str(variant.REF),
            alt_str,
        )
        seen[key] += 1
        if seen[key] > 1:
            continue

        gts = variant.genotypes[kid_idx]  # [allele1, allele2, ..., phased_bool]
        is_phased = bool(gts[-1])
        alleles = [int(a) for a in gts[:-1]]
        a1 = alleles[0] if alleles else -1
        a2 = alleles[1] if len(alleles) > 1 else -1
        uops_arr = variant.format("UOPS")
        uet_arr = variant.format("UET")
        uops = float(uops_arr[kid_idx][0]) if uops_arr is not None else -1.0
        uet = int(round(float(uet_arr[kid_idx][0]))) if uet_arr is not None else -1

        called_parent = None
        if is_phased and uet in PHASED_UETS:
            if a1 == 1 and a2 == 0:
                called_parent = dad_id
            elif a1 == 0 and a2 == 1:
                called_parent = mom_id

        calls[key] = {
            "row_index": row_idx,
            "called_parent": called_parent,
            "is_phased": is_phased,
            "gt": ("|" if is_phased else "/").join(str(a) for a in alleles),
            "uops": uops,
            "uet": uet,
        }
    duplicates = {k: int(n) for k, n in seen.items() if n > 1}
    return calls, duplicates


def classify_call(
    call: Optional[Dict], truth_parent: str
) -> Tuple[str, Optional[str], int, float]:
    """Return (outcome, called_parent, uet, uops) for one truth row.

    ``missing``: no VCF record for the truth key. ``concordant``/``discordant``:
    UET in (0, 1, 2, 6) with a 1|0 or 0|1 kid GT. ``ambiguous``: UET in (3, 4, 5).
    ``unphased``: anything else (UET -1, unphased GT, or a phased GT that is
    neither 1|0 nor 0|1).
    """
    if call is None:
        return "missing", None, -1, -1.0
    uet = int(call["uet"])
    cp = call["called_parent"]
    if cp is not None and uet in PHASED_UETS:
        outcome = "concordant" if cp == truth_parent else "discordant"
    elif uet in AMBIGUOUS_UETS:
        outcome = "ambiguous"
    else:
        outcome = "unphased"
    return outcome, cp, uet, float(call["uops"])


def aggregate_sv_event(row_recs: List[Dict]) -> Tuple[str, int, Optional[str]]:
    """Event outcome from its rows: discordant > missing > concordant > ambiguous > unphased.

    Any discordant row makes the event discordant, so a missing row can never
    hide a wrong call. Concordant events report UET 2 if any concordant row is
    UET 2, else the first concordant row's UET.
    """
    by_outcome: Dict[str, List[Dict]] = {}
    for r in row_recs:
        by_outcome.setdefault(r["outcome"], []).append(r)
    if "discordant" in by_outcome:
        first = by_outcome["discordant"][0]
        return "discordant", first["uet"], first["called_parent"]
    if "missing" in by_outcome:
        return "missing", -1, None
    if "concordant" in by_outcome:
        conc = by_outcome["concordant"]
        uet = 2 if any(x["uet"] == 2 for x in conc) else conc[0]["uet"]
        return "concordant", uet, conc[0]["called_parent"]
    if "ambiguous" in by_outcome:
        return "ambiguous", by_outcome["ambiguous"][0]["uet"], None
    return "unphased", -1, None


def summarize_evaluated_items(
    items: List[Dict], active_block_ids: List[int]
) -> Dict:
    """Compute counts, rates, Wilson CIs, block-bootstrap CIs, and UET breakdown."""
    outcome_counts = Counter(it["outcome"] for it in items)
    n_total = len(items)
    n_concordant = outcome_counts["concordant"]
    n_discordant = outcome_counts["discordant"]
    n_ambiguous = outcome_counts["ambiguous"]
    n_unphased = outcome_counts["unphased"]
    n_missing = outcome_counts["missing"]
    n_phased = n_concordant + n_discordant

    tot_by_blk: Dict[int, int] = Counter()
    phased_by_blk: Dict[int, int] = Counter()
    conc_by_blk: Dict[int, int] = Counter()
    disc_by_blk: Dict[int, int] = Counter()
    uet_counts: Counter = Counter()

    for it in items:
        b = int(it["block_id"])
        tot_by_blk[b] += 1
        if it["outcome"] != "missing":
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
        "n_matched": n_total - n_missing,
        "n_missing": n_missing,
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


def verify_truth_manifest(truth_dir: Path) -> str:
    """Check the frozen rules hash and truth-file hashes; return the manifest SHA-256."""
    manifest_path = truth_dir / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"Frozen truth manifest not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    cur_rule_sha = exclusion_rules_sha256()
    if manifest["exclusion_rules_sha256"] != cur_rule_sha:
        raise RuntimeError(
            f"Frozen exclusion rules SHA-256 mismatch: expected "
            f"{manifest['exclusion_rules_sha256']}, got {cur_rule_sha}"
        )
    for rel_name, expected_sha in manifest["file_sha256"].items():
        actual_sha = file_sha256(truth_dir / rel_name)
        if actual_sha != expected_sha:
            raise RuntimeError(
                f"Frozen truth file {rel_name} SHA-256 mismatch: expected {expected_sha}, got {actual_sha}"
            )
    return file_sha256(manifest_path)


def _summarize_split(
    split_name: str,
    blocks: List[Dict],
    snv_items: List[Dict],
    indel_items: List[Dict],
    sv_event_items: List[Dict],
    sv_row_items: List[Dict],
) -> Dict:
    if split_name == "all":
        blk_ids = [int(b["block_id"]) for b in blocks]

        def keep(_x):
            return True
    else:
        blk_ids = [int(b["block_id"]) for b in blocks if b["split"] == split_name]

        def keep(x):
            return x["split"] == split_name

    f_snv = [x for x in snv_items if keep(x)]
    f_ind = [x for x in indel_items if keep(x)]
    f_sv = [x for x in sv_event_items if keep(x)]
    f_sv_rows = [x for x in sv_row_items if keep(x)]

    return {
        "gated_strata": {
            "snv_pseudo_dnms": summarize_evaluated_items(f_snv, blk_ids),
            "indel_pseudo_dnms": summarize_evaluated_items(f_ind, blk_ids),
            "sv_events": summarize_evaluated_items(f_sv, blk_ids),
        },
        "descriptive": {
            "sv_events_by_parental_gt": {
                gt_cat: summarize_evaluated_items(
                    [x for x in f_sv if x["parental_gt_category"] == gt_cat], blk_ids
                )
                for gt_cat in ("(0/1,0/0)", "(1/1,0/0)", "(1/1,0/1)")
            },
            "sv_events_by_svtype": {
                svt: summarize_evaluated_items([x for x in f_sv if x["svtype"] == svt], blk_ids)
                for svt in ("DEL", "DUP", "INV")
            },
            "sv_rows_all_informative": summarize_evaluated_items(f_sv_rows, blk_ids),
        },
    }


def evaluate_phased_vcfs(
    phased_pseudo_vcf: Path,
    phased_sv_vcf: Path,
    truth_dir: Path,
    ped_path: Path,
    track_label: str = "full_32x",
    verify_manifest: bool = True,
    extra_meta: Optional[Dict] = None,
    splits: Sequence[str] = TUNE_SPLITS,
    allow_missing: bool = False,
) -> Dict:
    """Score phased VCFs against the frozen truth for the requested splits.

    ``item_outcomes`` contains only items whose split is in ``splits`` (every item
    when ``"all"`` is requested). Requesting ``holdout`` or ``all`` unseals the
    hold-out blocks; only ``--unseal-holdout`` should do that.
    """
    for s in splits:
        if s not in UNSEALED_SPLITS:
            raise ValueError(f"Unknown split {s!r}")
    manifest_sha = verify_truth_manifest(truth_dir) if verify_manifest else None

    blocks_data = json.loads((truth_dir / "blocks.json").read_text(encoding="utf-8"))
    sv_truth_data = json.loads((truth_dir / "sv_truth.json").read_text(encoding="utf-8"))
    pseudo_rows = load_pseudo_dnm_truth_tsv(truth_dir / "pseudo_dnms_truth.tsv")
    kid_id, dad_id, mom_id = parse_single_trio_ped(ped_path)

    pseudo_calls, pseudo_dups = parse_phased_vcf_calls(phased_pseudo_vcf, kid_id, dad_id, mom_id)
    sv_calls, sv_dups = parse_phased_vcf_calls(phased_sv_vcf, kid_id, dad_id, mom_id)

    snv_items: List[Dict] = []
    indel_items: List[Dict] = []
    sv_event_items: List[Dict] = []
    sv_row_items: List[Dict] = []
    dup_truth_keys: List[str] = []
    missing_item_ids: List[str] = []

    for row in pseudo_rows:
        key = (row["chrom"], row["start"], row["end"], row["ref"], row["alt"])
        if key in pseudo_dups:
            dup_truth_keys.append(f"{row['item_id']} x{pseudo_dups[key]}")
        outcome, cp, uet, uops = classify_call(pseudo_calls.get(key), row["truth_parent"])
        if outcome == "missing":
            missing_item_ids.append(row["item_id"])
        rec = {
            "item_id": row["item_id"],
            "block_id": row["block_id"],
            "split": row["split"],
            "truth_parent": row["truth_parent"],
            "called_parent": cp,
            "outcome": outcome,
            "uet": uet,
            "uops": uops,
            "parental_gt_category": row["parental_gt_category"],
        }
        (snv_items if row["stratum"] == "snv" else indel_items).append(rec)

    for ev in sv_truth_data["events"]:
        row_recs = []
        for r in ev["rows"]:
            ok, reason = sv_passes_truth_qc(r["kid_gq"], r["dad_gq"], r["mom_gq"])
            if not ok:
                raise ValueError(f"SV row {r['row_index']} failed frozen SV QC: {reason}")
            key = (strip_chr(r["chrom"]), int(r["start"]), int(r["end"]), r["ref"], r["alt"])
            item_id = f"{ev['event_id']}_row{r['row_index']}"
            if key in sv_dups:
                dup_truth_keys.append(f"{item_id} x{sv_dups[key]}")
            outcome, cp, uet, uops = classify_call(sv_calls.get(key), r["truth_parent"])
            if outcome == "missing":
                missing_item_ids.append(item_id)
            r_rec = {
                "item_id": item_id,
                "row_index": r["row_index"],
                "event_id": ev["event_id"],
                "svtype": r["svtype"],
                "parental_gt_category": r["parental_gt_category"],
                "block_id": int(ev["block_id"]),
                "split": ev["split"],
                "truth_parent": r["truth_parent"],
                "called_parent": cp,
                "outcome": outcome,
                "uet": uet,
                "uops": uops,
            }
            row_recs.append(r_rec)
            sv_row_items.append(r_rec)

        ev_outcome, ev_uet, ev_cp = aggregate_sv_event(row_recs)
        sv_event_items.append(
            {
                "item_id": ev["event_id"],
                "svtype": ev["svtype"],
                "parental_gt_category": ev["parental_gt_category"],
                "block_id": int(ev["block_id"]),
                "split": ev["split"],
                "truth_parent": ev["truth_parent"],
                "called_parent": ev_cp,
                "outcome": ev_outcome,
                "uet": ev_uet,
                "n_rows": len(row_recs),
            }
        )

    if dup_truth_keys:
        raise ValueError(
            f"{len(dup_truth_keys)} truth keys match more than one phased VCF record: "
            f"{dup_truth_keys[:5]}"
        )
    if missing_item_ids and not allow_missing:
        raise ValueError(
            f"{len(missing_item_ids)} truth rows are absent from the phased VCFs "
            f"(first: {missing_item_ids[:5]}); rerun with allow_missing to score them as missing"
        )

    all_items = snv_items + indel_items + sv_event_items
    split_set = set(splits)
    if "all" in split_set:
        item_outcomes = {it["item_id"]: it for it in all_items}
    else:
        item_outcomes = {it["item_id"]: it for it in all_items if it["split"] in split_set}

    result = {
        "track": track_label,
        "exclusion_rules_sha256": exclusion_rules_sha256(),
        "truth_manifest_sha256": manifest_sha,
        "n_blocks_total": blocks_data["n_blocks"],
        "n_tune_blocks": blocks_data["n_tune_blocks"],
        "n_holdout_blocks": blocks_data["n_holdout_blocks"],
        "splits_computed": list(splits),
        "row_accounting": {
            "n_pseudo_vcf_records": len(pseudo_calls) + sum(n - 1 for n in pseudo_dups.values()),
            "n_sv_vcf_records": len(sv_calls) + sum(n - 1 for n in sv_dups.values()),
            "n_duplicate_nontruth_keys": len(pseudo_dups) + len(sv_dups),
            "allow_missing": bool(allow_missing),
        },
        "splits": {
            s: _summarize_split(s, blocks_data["blocks"], snv_items, indel_items, sv_event_items, sv_row_items)
            for s in splits
        },
        "item_outcomes": item_outcomes,
    }
    if extra_meta:
        result["meta"] = extra_meta
    return result


def split_sealed_views(
    unsealed: Dict, include_holdout_items: bool = False
) -> Tuple[Dict, Dict]:
    """Split an unsealed evaluation into (tune_view, holdout_view).

    The tune view has the same shape as a default (sealed) evaluation. The
    hold-out view has the ``holdout`` and ``all`` splits; its per-item outcomes are
    replaced by a SHA-256 commitment unless ``include_holdout_items``.
    """
    common = {
        k: v
        for k, v in unsealed.items()
        if k not in ("splits", "item_outcomes", "splits_computed", "meta")
    }
    items = unsealed["item_outcomes"]
    tune_items = {k: v for k, v in items.items() if v["split"] == "tune"}
    holdout_items = {k: v for k, v in items.items() if v["split"] == "holdout"}
    meta = dict(unsealed.get("meta") or {})

    tune_view = dict(common)
    tune_view["splits_computed"] = ["tune"]
    tune_view["splits"] = {"tune": unsealed["splits"]["tune"]}
    tune_view["item_outcomes"] = tune_items
    tune_meta = {k: v for k, v in meta.items() if k != "holdout_unsealed"}
    if tune_meta:
        tune_view["meta"] = tune_meta

    holdout_view = dict(common)
    holdout_view["splits_computed"] = ["holdout", "all"]
    holdout_view["splits"] = {s: unsealed["splits"][s] for s in ("holdout", "all")}
    holdout_view["holdout_item_outcomes_sha256"] = canonical_sha256(holdout_items)
    holdout_view["n_holdout_items"] = len(holdout_items)
    if include_holdout_items:
        holdout_view["item_outcomes"] = holdout_items
    if meta:
        holdout_view["meta"] = meta
    return tune_view, holdout_view


def _require_split(ev: Dict, split: str, label: str) -> Dict:
    if split not in ev.get("splits", {}):
        raise ValueError(
            f"{label} evaluation has no {split!r} split (computed: {ev.get('splits_computed')}); "
            "hold-out splits exist only in --unseal-holdout outputs"
        )
    return ev["splits"][split]["gated_strata"]


def _common_gate_failures(cand: Dict, ref: Dict, cand_strata: Dict, ref_strata: Dict) -> List[str]:
    failures = []
    for label, ev, strata in (("candidate", cand, cand_strata), ("reference", ref, ref_strata)):
        for stratum in GATED_STRATA:
            n_missing = int(strata[stratum].get("n_missing", 0))
            if n_missing > 0:
                failures.append(f"{label} {stratum}: {n_missing} truth rows missing from the phased VCF")
    c_sha = cand.get("truth_manifest_sha256")
    r_sha = ref.get("truth_manifest_sha256")
    if c_sha is not None and r_sha is not None and c_sha != r_sha:
        failures.append(f"truth manifest differs: candidate {c_sha} vs reference {r_sha}")
    return failures


def check_a1_gate(step5_eval: Dict, v103_eval: Dict, split: str = "tune") -> Dict:
    """Evaluate Step 5 defect-fix gate A1 against v1.0.3 on tune blocks."""
    s5_strata = _require_split(step5_eval, split, "Step 5")
    v1_strata = _require_split(v103_eval, split, "v1.0.3")
    s5_items = step5_eval.get("item_outcomes") or {}
    v1_items = v103_eval.get("item_outcomes") or {}
    if not s5_items or not v1_items:
        raise ValueError("A1 needs per-item outcomes in both evaluations (item_outcomes is empty)")

    failures = _common_gate_failures(step5_eval, v103_eval, s5_strata, v1_strata)
    lost_concordant_details = []

    for stratum in GATED_STRATA:
        d5 = s5_strata[stratum]["n_discordant"]
        d1 = v1_strata[stratum]["n_discordant"]
        if d5 > d1:
            failures.append(f"{stratum}: n_discordant({d5}) > v1.0.3({d1})")

    for item_id, v1_rec in v1_items.items():
        if split != "all" and v1_rec.get("split") != split:
            continue
        if v1_rec["outcome"] == "concordant":
            s5_rec = s5_items.get(item_id)
            if s5_rec is None or s5_rec["outcome"] != "concordant":
                uet5 = s5_rec["uet"] if s5_rec is not None else -1
                lost_concordant_details.append({"item_id": item_id, "step5_uet": uet5})
                if uet5 not in AMBIGUOUS_UETS:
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
    """Evaluate A2 (vs Step 5) or A4 (vs v1.0.3) per gated stratum.

    Pre-registered rule choice: the rate rule (discordance rate may rise by at
    most 1.0 percentage point) applies only when
    ``min(candidate n_phased, reference n_phased) >= 100``; otherwise the count
    rule (``n_discordant <= reference``) applies. Given the
    ``n_concordant >= reference`` requirement this is equivalent to deciding by
    the reference's n_phased, so a candidate cannot reach the lenient rule by
    phasing more variants.
    """
    cand_strata = _require_split(candidate_eval, split, "candidate")
    ref_strata = _require_split(reference_eval, split, "reference")
    failures = _common_gate_failures(candidate_eval, reference_eval, cand_strata, ref_strata)
    rules_applied = {}

    for stratum in GATED_STRATA:
        c = cand_strata[stratum]
        r = ref_strata[stratum]
        if c["n_concordant"] < r["n_concordant"]:
            failures.append(
                f"{stratum}: n_concordant({c['n_concordant']}) < ref({r['n_concordant']})"
            )
        n_rule = min(int(c["n_phased"]), int(r["n_phased"]))
        if n_rule < RATE_RULE_MIN_N_PHASED:
            rules_applied[stratum] = "count"
            if c["n_discordant"] > r["n_discordant"]:
                failures.append(
                    f"{stratum}: min(n_phased)={n_rule}<{RATE_RULE_MIN_N_PHASED} and "
                    f"n_discordant({c['n_discordant']}) > ref({r['n_discordant']})"
                )
        else:
            rules_applied[stratum] = "rate"
            c_dr = float(c["discordance_rate"] or 0.0)
            r_dr = float(r["discordance_rate"] or 0.0)
            if c_dr > r_dr + RATE_RULE_MAX_DISCORDANCE_INCREASE + 1e-12:
                failures.append(
                    f"{stratum}: discordance_rate({c_dr:.6f}) > ref({r_dr:.6f}) + 0.01"
                )

    return {
        "gate": gate_name,
        "split": split,
        "passed": len(failures) == 0,
        "failures": failures,
        "rules_applied": rules_applied,
    }


def _repo_rel(path: Path) -> str:
    p = Path(path).resolve()
    try:
        return str(p.relative_to(REPO_ROOT))
    except ValueError:
        return str(path)


def collect_run_provenance() -> Dict:
    """Versions and source identity of the code that produced an evaluation."""
    import cyvcf2
    import pysam

    src_hash = hashlib.sha256()
    for py in sorted((REPO_ROOT / "unfazed").glob("*.py")):
        src_hash.update(py.name.encode("utf-8"))
        src_hash.update(py.read_bytes())

    def _git(*args: str) -> Optional[str]:
        try:
            out = subprocess.run(
                ["git", *args], cwd=str(REPO_ROOT), capture_output=True, text=True, check=True
            )
            return out.stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return None

    status = _git("status", "--porcelain", "--", "unfazed")
    unfazed_version = None
    for line in (REPO_ROOT / "unfazed" / "__init__.py").read_text(encoding="utf-8").splitlines():
        if line.startswith("__version__"):
            unfazed_version = line.split("=", 1)[1].strip().strip("\"'")
    return {
        "unfazed_version": unfazed_version,
        "unfazed_source_sha256": src_hash.hexdigest(),
        "git_commit": _git("rev-parse", "HEAD"),
        "unfazed_dir_dirty": (status != "") if status is not None else None,
        "python": platform.python_version(),
        "pysam": pysam.__version__,
        "cyvcf2": cyvcf2.__version__,
        "numpy": np.__version__,
        "platform": platform.platform(),
    }


def run_unfazed_and_evaluate(
    bam_path: Path,
    truth_dir: Path,
    sites_vcf: Path,
    sv_dnms_vcf: Path,
    ped_path: Path,
    track_label: str,
    threads: int = 1,
    seed: int = 0,
    build: str = "37",
    unfazed_cmd: Optional[List[str]] = None,
    extra_args: Optional[List[str]] = None,
    splits: Sequence[str] = TUNE_SPLITS,
    allow_missing: bool = False,
    sv_threads: Optional[int] = None,
) -> Dict:
    """Run Unfazed from this repository on the pseudo-DNM and SV truth inputs, then score.

    The default command is ``<this python> -m unfazed`` with cwd at the repo root,
    so the working-tree package is evaluated, never an installed copy.
    ``PYTHONHASHSEED`` is pinned to ``seed``. ``sv_threads`` (default: ``threads``)
    sets ``-t`` for the SV run only. Keep ``-t 1`` for gated references: v1.0.3
    swallows worker exceptions at ``-t >= 2``.
    """
    sv_threads = threads if sv_threads is None else sv_threads
    cmd_prefix = list(unfazed_cmd) if unfazed_cmd else [sys.executable, "-m", "unfazed"]
    truth_dir = Path(truth_dir).resolve()
    bam_path = Path(bam_path).resolve()
    pseudo_dnms_vcf = truth_dir / "pseudo_dnms.vcf.gz"
    kid_id, _, _ = parse_single_trio_ped(ped_path)
    extra_args = list(extra_args or [])
    env = dict(os.environ)
    env["PYTHONHASHSEED"] = str(seed)

    with tempfile.TemporaryDirectory(prefix="unfazed_eval_") as tmpdir:
        tmp = Path(tmpdir)
        out_pseudo = tmp / "phased_pseudo.vcf"
        out_sv = tmp / "phased_sv.vcf"

        for dnm_vcf, out_vcf, n_threads in (
            (pseudo_dnms_vcf, out_pseudo, threads),
            (Path(sv_dnms_vcf), out_sv, sv_threads),
        ):
            cmd = cmd_prefix + [
                "-d", str(Path(dnm_vcf).resolve()),
                "-s", str(Path(sites_vcf).resolve()),
                "-p", str(Path(ped_path).resolve()),
                "-g", str(build),
                "-t", str(n_threads),
                "-o", "vcf",
                "--include-ambiguous",
                "--quiet",
                "--bam-pairs", f"{kid_id}:{bam_path}",
                "--outfile", str(out_vcf),
            ] + extra_args
            subprocess.run(cmd, check=True, cwd=str(REPO_ROOT), env=env)

        meta = {
            "bam_path": _repo_rel(bam_path),
            "bam_sha256": file_sha256(bam_path),
            "sites_vcf": _repo_rel(Path(sites_vcf)),
            "sv_dnms_vcf": _repo_rel(Path(sv_dnms_vcf)),
            "threads": int(threads),
            "sv_threads": int(sv_threads),
            "pythonhashseed": int(seed),
            "build": str(build),
            "extra_args": extra_args,
            "unfazed_cmd": "python -m unfazed" if not unfazed_cmd else " ".join(unfazed_cmd),
            "provenance": collect_run_provenance(),
        }
        if any(s != "tune" for s in splits):
            meta["holdout_unsealed"] = {
                "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                "config_sha256": canonical_sha256(meta),
            }
        return evaluate_phased_vcfs(
            phased_pseudo_vcf=out_pseudo,
            phased_sv_vcf=out_sv,
            truth_dir=truth_dir,
            ped_path=ped_path,
            track_label=track_label,
            extra_meta=meta,
            splits=splits,
            allow_missing=allow_missing,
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
        "rules_py_sha256": file_sha256(Path(__file__).resolve().parent / "rules.py"),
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
        "self_exclusion_proof": pseudo_summary.get("self_exclusion_proof"),
    }
    if extra_fields:
        manifest.update(extra_fields)

    manifest_path = truth_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def write_json(path: Path, obj: Dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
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
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=0, help="PYTHONHASHSEED for the Unfazed runs")
    parser.add_argument("--build", type=str, default="37")
    parser.add_argument("--phased-pseudo-vcf", type=Path, default=None)
    parser.add_argument("--phased-sv-vcf", type=Path, default=None)
    parser.add_argument("--freeze-manifest", action="store_true")
    parser.add_argument("--allow-missing", action="store_true")
    parser.add_argument(
        "--unseal-holdout",
        action="store_true",
        help="Also score hold-out blocks (Step 8 / v1.0.3 A4 reference only); "
        "written to --holdout-out, never printed",
    )
    parser.add_argument("--holdout-out", type=Path, default=None)
    parser.add_argument(
        "--holdout-item-outcomes",
        action="store_true",
        help="With --unseal-holdout, keep per-item hold-out outcomes instead of a SHA-256 commitment",
    )
    parser.add_argument(
        "--out", type=Path, default=Path("bench/results/v1.0.3_truth_full.json")
    )
    args = parser.parse_args()

    if args.unseal_holdout and args.holdout_out is None:
        parser.error("--unseal-holdout requires --holdout-out")
    if args.holdout_out is not None and not args.unseal_holdout:
        parser.error("--holdout-out requires --unseal-holdout")

    if args.freeze_manifest:
        manifest = write_frozen_manifest(args.truth_dir)
        print(f"Wrote frozen truth manifest (rules sha256={manifest['exclusion_rules_sha256']})")

    splits = UNSEALED_SPLITS if args.unseal_holdout else TUNE_SPLITS
    if args.phased_pseudo_vcf and args.phased_sv_vcf:
        meta = None
        if args.unseal_holdout:
            meta = {
                "holdout_unsealed": {
                    "utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                    "config_sha256": canonical_sha256(
                        {"pseudo": file_sha256(args.phased_pseudo_vcf), "sv": file_sha256(args.phased_sv_vcf)}
                    ),
                }
            }
        result = evaluate_phased_vcfs(
            phased_pseudo_vcf=args.phased_pseudo_vcf,
            phased_sv_vcf=args.phased_sv_vcf,
            truth_dir=args.truth_dir,
            ped_path=args.ped,
            track_label=args.track,
            extra_meta=meta,
            splits=splits,
            allow_missing=args.allow_missing,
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
            seed=args.seed,
            build=args.build,
            splits=splits,
            allow_missing=args.allow_missing,
        )

    if args.unseal_holdout:
        tune_view, holdout_view = split_sealed_views(result, args.holdout_item_outcomes)
        write_json(args.out, tune_view)
        write_json(args.holdout_out, holdout_view)
        print(f"[{args.track}] hold-out results written to {args.holdout_out} (not printed)")
    else:
        tune_view = result
        write_json(args.out, tune_view)

    gs = tune_view["splits"]["tune"]["gated_strata"]
    print(
        f"[{args.track} | tune] "
        + ", ".join(
            f"{st}: phased={gs[st]['n_phased']}/{gs[st]['n_total']} "
            f"(conc={gs[st]['n_concordant']}, disc={gs[st]['n_discordant']}, missing={gs[st]['n_missing']})"
            for st in GATED_STRATA
        )
    )


if __name__ == "__main__":
    main()
