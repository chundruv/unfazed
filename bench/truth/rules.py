"""Frozen truth-error exclusion rules.

The rules below are hashed (constants + function source) into
``bench/truth/data/manifest.json`` as ``exclusion_rules_sha256``; the evaluator
refuses to run if the hash changes. Edit them only together with a full re-freeze
of the truth tables and every reference evaluation.

- SNV/INDEL pseudo-DNMs (GATK AD/GQ): exclude a row if
  1) any trio member has a missing/non-finite GQ or GQ < 20, or
  2) any trio member has missing AD or zero AD depth, or
  3) a parent called homozygous has >= 2 reads, or AB >= 0.05, for the allele
     it is called not to carry, or
  4) the kid's AB is outside [0.2, 0.8].
- SVs (SVTyper RO/AO/AB, no AD): exclude a row ONLY if any trio member has a
  missing/non-finite GQ or GQ < 20.
"""

import hashlib
import inspect
import json
import math
from typing import Iterable, Tuple

HOM_REF = 0
HET = 1
HOM_ALT = 3


# === BEGIN FROZEN TRUTH-ERROR EXCLUSION RULES ===
FROZEN_EXCLUSION_CONSTANTS = {
    "snv_indel_min_gq": 20.0,
    "snv_indel_hom_max_discordant_reads": 1,  # exclude if >= 2 reads
    "snv_indel_hom_discordant_ab_exclude_at": 0.05,  # exclude if AB >= 0.05
    "snv_indel_kid_ab_range": [0.2, 0.8],  # inclusive bounds
    "sv_min_gq": 20.0,
}


def _gq_status(gqs: Iterable[float], min_gq: float) -> str:
    """Return 'missing' if any GQ is non-finite, 'low' if any is < min_gq, else 'ok'."""
    vals = [float(g) for g in gqs]
    if any(not math.isfinite(g) for g in vals):
        return "missing"
    if min(vals) < min_gq:
        return "low"
    return "ok"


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
    c = FROZEN_EXCLUSION_CONSTANTS
    gq = _gq_status((kid_gq, dad_gq, mom_gq), c["snv_indel_min_gq"])
    if gq == "missing":
        return False, "trio_gq_missing"
    if gq == "low":
        return False, "trio_gq_lt_20"

    ads = [int(x) for x in (kid_ref_ad, kid_alt_ad, dad_ref_ad, dad_alt_ad, mom_ref_ad, mom_alt_ad)]
    if min(ads) < 0:
        return False, "trio_ad_missing"
    kid_dp = ads[0] + ads[1]
    dad_dp = ads[2] + ads[3]
    mom_dp = ads[4] + ads[5]
    if kid_dp <= 0 or dad_dp <= 0 or mom_dp <= 0:
        return False, "zero_ad_depth"

    if int(kid_gt) != HET:
        return False, "kid_not_het"

    kid_ab = float(ads[1]) / float(kid_dp)
    ab_lo, ab_hi = c["snv_indel_kid_ab_range"]
    if kid_ab < ab_lo or kid_ab > ab_hi:
        return False, "kid_ab_outside_0.2_0.8"

    max_reads = c["snv_indel_hom_max_discordant_reads"]
    ab_cut = c["snv_indel_hom_discordant_ab_exclude_at"]
    for label, p_gt, p_ref, p_alt, p_dp in (
        ("dad", int(dad_gt), ads[2], ads[3], dad_dp),
        ("mom", int(mom_gt), ads[4], ads[5], mom_dp),
    ):
        if p_gt == HOM_REF:
            if p_alt > max_reads or (float(p_alt) / float(p_dp)) >= ab_cut:
                return False, f"{label}_homref_alt_leakage"
        elif p_gt == HOM_ALT:
            if p_ref > max_reads or (float(p_ref) / float(p_dp)) >= ab_cut:
                return False, f"{label}_homalt_ref_leakage"

    return True, "ok"


def sv_passes_truth_qc(
    kid_gq: float, dad_gq: float, mom_gq: float
) -> Tuple[bool, str]:
    """Apply frozen SV truth-error exclusion (missing GQ or GQ < 20 only)."""
    gq = _gq_status((kid_gq, dad_gq, mom_gq), FROZEN_EXCLUSION_CONSTANTS["sv_min_gq"])
    if gq == "missing":
        return False, "trio_gq_missing"
    if gq == "low":
        return False, "trio_gq_lt_20"
    return True, "ok"
# === END FROZEN TRUTH-ERROR EXCLUSION RULES ===


def exclusion_rules_sha256() -> str:
    """Canonical SHA-256 of the frozen constants and rule function source."""
    payload = "\n".join(
        [
            json.dumps(FROZEN_EXCLUSION_CONSTANTS, sort_keys=True),
            inspect.getsource(_gq_status),
            inspect.getsource(snv_indel_passes_truth_qc),
            inspect.getsource(sv_passes_truth_qc),
        ]
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()
