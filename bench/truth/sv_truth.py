#!/usr/bin/env python3
"""Construct Mendelian-informative SV truth rows and 50%-reciprocal-overlap events.

Rules (frozen):
- Kid is heterozygous (0/1).
- Parental genotypes are Mendelian-informative:
  - (0/1, 0/0) or (0/0, 0/1): ALT attributed to the 0/1 parent.
  - (1/1, 0/0) or (0/0, 1/1): ALT attributed to the 1/1 parent.
  - (1/1, 0/1) or (0/1, 1/1): ALT attributed to the 1/1 parent (both carry CNV).
- SV truth-error exclusion (bench/truth/rules.py): drop row ONLY if any trio member
  has a missing/non-finite GQ or GQ < 20.
  (No AB exclusion because SVTyper breakpoint AB is routinely 0.10-0.20.)
- Group surviving rows into events when they share chrom, SVTYPE, truth_parent,
  and >= 50% reciprocal overlap. Overlapping deletions in trans stay separate.
"""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from cyvcf2 import VCF

from .blocks import BlockIndex, strip_chr
from .rules import FROZEN_EXCLUSION_CONSTANTS, HET, HOM_ALT, HOM_REF, sv_passes_truth_qc

MIN_SV_TRIO_GQ = FROZEN_EXCLUSION_CONSTANTS["sv_min_gq"]


def parse_single_trio_ped(ped_path: Path) -> Tuple[str, str, str]:
    with open(ped_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.strip().split()
            if len(fields) >= 4 and fields[2] != "0" and fields[3] != "0":
                return fields[1], fields[2], fields[3]
    raise ValueError(f"No complete trio row found in {ped_path}")


def reciprocal_overlap(start_a: int, end_a: int, start_b: int, end_b: int) -> float:
    inter = max(0, min(end_a, end_b) - max(start_a, start_b))
    if inter <= 0:
        return 0.0
    len_a = max(1, end_a - start_a)
    len_b = max(1, end_b - start_b)
    return min(inter / float(len_a), inter / float(len_b))


def sv_row_passes_qc(kid_gq: float, dad_gq: float, mom_gq: float) -> bool:
    """Frozen SV truth-error exclusion rule (delegates to the hashed rule in rules.py)."""
    return sv_passes_truth_qc(kid_gq, dad_gq, mom_gq)[0]


def infer_sv_mendelian_parent(
    kid_gt: int, dad_gt: int, mom_gt: int, dad_id: str, mom_id: str
) -> Tuple[Optional[str], Optional[str]]:
    """Return (truth_parent, parental_gt_category) or (None, None) if uninformative."""
    if kid_gt != HET:
        return None, None
    if dad_gt == HET and mom_gt == HOM_REF:
        return dad_id, "(0/1,0/0)"
    if mom_gt == HET and dad_gt == HOM_REF:
        return mom_id, "(0/1,0/0)"
    if dad_gt == HOM_ALT and mom_gt == HOM_REF:
        return dad_id, "(1/1,0/0)"
    if mom_gt == HOM_ALT and dad_gt == HOM_REF:
        return mom_id, "(1/1,0/0)"
    if dad_gt == HOM_ALT and mom_gt == HET:
        return dad_id, "(1/1,0/1)"
    if mom_gt == HOM_ALT and dad_gt == HET:
        return mom_id, "(1/1,0/1)"
    return None, None


def group_sv_rows_into_events(
    rows: List[Dict], block_index: BlockIndex, overlap_threshold: float = 0.5
) -> List[Dict]:
    n = len(rows)
    visited = [False] * n
    events: List[Dict] = []

    for i in range(n):
        if visited[i]:
            continue
        comp = [i]
        visited[i] = True
        queue = [i]
        while queue:
            u = queue.pop(0)
            ru = rows[u]
            for w in range(n):
                if visited[w]:
                    continue
                rw = rows[w]
                if (
                    strip_chr(ru["chrom"]) == strip_chr(rw["chrom"])
                    and ru["svtype"] == rw["svtype"]
                    and ru["truth_parent"] == rw["truth_parent"]
                    and reciprocal_overlap(ru["start"], ru["end"], rw["start"], rw["end"])
                    >= overlap_threshold
                ):
                    visited[w] = True
                    comp.append(w)
                    queue.append(w)

        comp.sort(key=lambda idx: (rows[idx]["start"], rows[idx]["end"], rows[idx]["row_index"]))
        member_rows = [rows[idx] for idx in comp]
        chrom = strip_chr(member_rows[0]["chrom"])
        env_start = min(r["start"] for r in member_rows)
        env_end = max(r["end"] for r in member_rows)
        blk = block_index.assign_overlapping_block(chrom, env_start, env_end)
        if blk is None:
            raise ValueError(f"Could not assign SV event {chrom}:{env_start}-{env_end} to a block")

        event_id = f"sv_event_{len(events):03d}"
        for r in member_rows:
            r["event_id"] = event_id
            r["block_id"] = blk["block_id"]
            r["split"] = blk["split"]

        events.append(
            {
                "event_id": event_id,
                "chrom": chrom,
                "start": env_start,
                "end": env_end,
                "svtype": member_rows[0]["svtype"],
                "kid": member_rows[0]["kid"],
                "truth_parent": member_rows[0]["truth_parent"],
                "other_parent": member_rows[0]["other_parent"],
                "parental_gt_category": member_rows[0]["parental_gt_category"],
                "block_id": blk["block_id"],
                "split": blk["split"],
                "n_rows": len(member_rows),
                "rows": member_rows,
            }
        )
    return events


def build_sv_truth(sv_vcf_path: Path, ped_path: Path, blocks: List[Dict]) -> Dict:
    kid_id, dad_id, mom_id = parse_single_trio_ped(ped_path)
    vcf = VCF(str(sv_vcf_path))
    samples = list(vcf.samples)
    kid_idx = samples.index(kid_id)
    dad_idx = samples.index(dad_id)
    mom_idx = samples.index(mom_id)

    informative_rows: List[Dict] = []
    n_total_vcf_rows = 0
    n_non_informative = 0
    n_excluded_gq = 0

    for row_index, variant in enumerate(vcf):
        n_total_vcf_rows += 1
        gts = variant.gt_types
        gqs = variant.gt_quals
        ab_arr = variant.format("AB")

        k_gt, d_gt, m_gt = int(gts[kid_idx]), int(gts[dad_idx]), int(gts[mom_idx])
        k_gq, d_gq, m_gq = float(gqs[kid_idx]), float(gqs[dad_idx]), float(gqs[mom_idx])

        truth_parent, gt_cat = infer_sv_mendelian_parent(k_gt, d_gt, m_gt, dad_id, mom_id)
        if truth_parent is None:
            n_non_informative += 1
            continue

        if not sv_row_passes_qc(k_gq, d_gq, m_gq):
            n_excluded_gq += 1
            continue

        other_parent = mom_id if truth_parent == dad_id else dad_id
        svtype = variant.INFO.get("SVTYPE") or "SV"
        alt_str = variant.ALT[0] if variant.ALT else "."
        ab_vals = ab_arr.flatten().tolist() if ab_arr is not None else [None, None, None]

        informative_rows.append(
            {
                "row_index": row_index,
                "chrom": str(variant.CHROM),
                "start": int(variant.start),
                "end": int(variant.end),
                "ref": str(variant.REF),
                "alt": str(alt_str),
                "svtype": str(svtype),
                "kid": kid_id,
                "truth_parent": truth_parent,
                "other_parent": other_parent,
                "parental_gt_category": gt_cat,
                "kid_gt": k_gt,
                "dad_gt": d_gt,
                "mom_gt": m_gt,
                "kid_gq": k_gq,
                "dad_gq": d_gq,
                "mom_gq": m_gq,
                "kid_ab": float(ab_vals[kid_idx]) if ab_vals[kid_idx] is not None else None,
                "dad_ab": float(ab_vals[dad_idx]) if ab_vals[dad_idx] is not None else None,
                "mom_ab": float(ab_vals[mom_idx]) if ab_vals[mom_idx] is not None else None,
            }
        )

    block_index = BlockIndex(blocks)
    events = group_sv_rows_into_events(informative_rows, block_index=block_index)

    by_svtype = dict(Counter(e["svtype"] for e in events))
    by_parent_gt = dict(Counter(e["parental_gt_category"] for e in events))
    by_split = dict(Counter(e["split"] for e in events))
    rows_by_parent_gt = dict(Counter(r["parental_gt_category"] for r in informative_rows))

    return {
        "sv_vcf_path": str(sv_vcf_path),
        "ped_path": str(ped_path),
        "min_trio_gq": MIN_SV_TRIO_GQ,
        "reciprocal_overlap_threshold": 0.5,
        "n_total_vcf_rows": n_total_vcf_rows,
        "n_non_informative_rows": n_non_informative,
        "n_excluded_gq_rows": n_excluded_gq,
        "n_informative_rows": len(informative_rows),
        "n_events": len(events),
        "events_by_svtype": by_svtype,
        "events_by_parental_gt": by_parent_gt,
        "events_by_split": by_split,
        "rows_by_parental_gt": rows_by_parent_gt,
        "events": events,
    }


def write_sv_truth_tsv(sv_truth_data: Dict, tsv_path: Path) -> None:
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "event_id",
        "row_index",
        "chrom",
        "start",
        "end",
        "svtype",
        "kid",
        "truth_parent",
        "other_parent",
        "parental_gt_category",
        "kid_gq",
        "dad_gq",
        "mom_gq",
        "block_id",
        "split",
    ]
    with open(tsv_path, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for ev in sv_truth_data["events"]:
            for row in ev["rows"]:
                writer.writerow({k: row[k] for k in fieldnames})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sv-vcf",
        type=Path,
        default=Path("test/data/trio_hets_svs_chr22.vcf.gz"),
    )
    parser.add_argument(
        "--ped",
        type=Path,
        default=Path("test/data/trio.ped"),
    )
    parser.add_argument(
        "--blocks",
        type=Path,
        default=Path("bench/truth/data/blocks.json"),
    )
    parser.add_argument(
        "--out-json",
        type=Path,
        default=Path("bench/truth/data/sv_truth.json"),
    )
    parser.add_argument(
        "--out-tsv",
        type=Path,
        default=Path("bench/truth/data/sv_truth.tsv"),
    )
    args = parser.parse_args()

    blocks_data = json.loads(args.blocks.read_text(encoding="utf-8"))
    sv_data = build_sv_truth(args.sv_vcf, args.ped, blocks_data["blocks"])
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(sv_data, indent=2) + "\n", encoding="utf-8")
    write_sv_truth_tsv(sv_data, args.out_tsv)
    print(
        f"SV truth: {sv_data['n_informative_rows']}/{sv_data['n_total_vcf_rows']} informative rows -> "
        f"{sv_data['n_events']} events ({sv_data['events_by_svtype']}), splits={sv_data['events_by_split']}"
    )


if __name__ == "__main__":
    main()
