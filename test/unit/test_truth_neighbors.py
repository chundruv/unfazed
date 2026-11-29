"""Exact +-1 bp neighbour rule for pseudo-DNM selection."""

import csv
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pytest
from cyvcf2 import VCF

from bench.truth.blocks import strip_chr
from bench.truth.build_pseudo_dnms import flag_records_with_neighbor_within_1bp

TRUTH_DIR = REPO_ROOT / "bench" / "truth" / "data"


def _brute_force_flags(spans):
    flags = []
    for i, (ci, si, ei) in enumerate(spans):
        hit = False
        for j, (cj, sj, ej) in enumerate(spans):
            if i != j and ci == cj and not (ej + 1 <= si or ei + 1 <= sj):
                hit = True
                break
        flags.append(hit)
    return flags


def test_exact_sweep_catches_long_upstream_deletion():
    spans = [
        ("22", 1000, 1200),  # 200 bp deletion starting 150 bp before the SNV
        ("22", 1100, 1101),  # SNV inside the deletion (the 50 bp lookback missed this)
        ("22", 1150, 1151),  # SNV inside the deletion
        ("22", 1300, 1301),  # isolated SNV
        ("22", 1302, 1303),  # 1 bp gap: touches neither (e=1301, s=1302 -> e+1 <= s)
        ("22", 1400, 1401),
        ("22", 1401, 1402),  # adjacent to the previous record -> both flagged
        ("X", 1401, 1402),   # same coordinates on another contig -> not a neighbour
    ]
    flags = flag_records_with_neighbor_within_1bp(spans)
    assert flags == _brute_force_flags(spans)
    assert flags == [True, True, True, False, False, True, True, False]


def test_exact_sweep_matches_brute_force_on_dense_random_spans():
    import random

    rng = random.Random(7)
    spans = []
    for c in ("1", "2"):
        for _ in range(300):
            s = rng.randrange(0, 5000)
            spans.append((c, s, s + rng.choice([1, 1, 1, 2, 5, 60, 300])))
    spans.sort(key=lambda t: (t[0], t[1]))
    assert flag_records_with_neighbor_within_1bp(spans) == _brute_force_flags(spans)


def test_exact_sweep_rejects_unsorted_input():
    with pytest.raises(ValueError):
        flag_records_with_neighbor_within_1bp([("22", 500, 501), ("22", 100, 101)])


def test_frozen_pseudo_dnms_satisfy_exact_neighbor_rule():
    sites = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"
    spans = []
    keys = []
    for v in VCF(str(sites)):
        spans.append((strip_chr(str(v.CHROM)), int(v.start), int(v.end)))
        keys.append(
            (strip_chr(str(v.CHROM)), int(v.start), int(v.end), str(v.REF), ",".join(v.ALT))
        )
    flags = flag_records_with_neighbor_within_1bp(spans)
    flagged = {k for k, f in zip(keys, flags) if f}

    with open(TRUTH_DIR / "pseudo_dnms_truth.tsv", "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    violating = [
        r["item_id"]
        for r in rows
        if (strip_chr(r["chrom"]), int(r["start"]), int(r["end"]), r["ref"], r["alt"]) in flagged
    ]
    assert violating == [], f"{len(violating)} frozen pseudo-DNMs violate the +-1 bp rule: {violating[:10]}"
