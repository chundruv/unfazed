#!/usr/bin/env python3
"""Construct leave-one-out Mendelian-informative SNV/INDEL pseudo-DNMs.

Rules (frozen):
- Biallelic SNV or INDEL records from trio_snvs_chr22.vcf.gz.
- Kid is HET (0/1); parents are (HOM_REF, HET or HOM_ALT) or (HET, HOM_ALT).
  (ALT allele origin is attributed to the carrier parent when one parent is HOM_REF,
  or to the HOM_ALT parent when parents are HET x HOM_ALT.)
- Passes frozen SNV/INDEL truth-error exclusions in rules.py.
- > 10 bp away from all proxy DNMs in trio_hets_snvs_chr22.vcf.gz.
- No other record in trio_snvs_chr22.vcf.gz within +-1 bp (exact interval check,
  including long upstream deletions; trio-monomorphic records count too).
- Lies at least M_edge = L + 2*READLEN inside a coverage island boundary.
- Stays in --sites; instrumented check proves self-exclusion in informative_site_finder.
"""

import argparse
import csv
import json
import os
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pysam
from cyvcf2 import VCF, Writer

from .blocks import BlockIndex, strip_chr
from .rules import HET, HOM_ALT, HOM_REF, snv_indel_passes_truth_qc
from .sv_truth import parse_single_trio_ped


def infer_pseudo_dnm_origin(
    kid_gt: int, dad_gt: int, mom_gt: int, dad_id: str, mom_id: str
) -> Tuple[Optional[str], Optional[str]]:
    if kid_gt != HET:
        return None, None
    if dad_gt in (HET, HOM_ALT) and mom_gt == HOM_REF:
        return dad_id, "(0/1,0/0)" if dad_gt == HET else "(1/1,0/0)"
    if mom_gt in (HET, HOM_ALT) and dad_gt == HOM_REF:
        return mom_id, "(0/1,0/0)" if mom_gt == HET else "(1/1,0/0)"
    if dad_gt == HOM_ALT and mom_gt == HET:
        return dad_id, "(1/1,0/1)"
    if mom_gt == HOM_ALT and dad_gt == HET:
        return mom_id, "(1/1,0/1)"
    return None, None


def flag_records_with_neighbor_within_1bp(
    spans: List[Tuple[str, int, int]]
) -> List[bool]:
    """Exact +-1 bp neighbour check over coordinate-sorted 0-based half-open spans.

    Record i is flagged if any other record j satisfies
    ``not (e_j + 1 <= s_i or e_i + 1 <= s_j)``, i.e. the spans overlap or touch.
    Records are sorted by (contig, start) as in a tabix-indexed VCF, so:
    - every earlier record j has s_j <= s_i and is a neighbour iff e_j >= s_i;
      tracking the running maximum end of earlier records on the contig is exact,
      including long upstream deletions that span the candidate;
    - every later record j has s_j >= s_i and is a neighbour iff s_j <= e_i;
      the next record has the smallest start, so checking it alone is exact.
    Every record counts as a neighbour, including records that are monomorphic
    in the trio (conservative: the rule is about the sites VCF, not the trio).
    """
    n = len(spans)
    flags = [False] * n
    max_prev_end: Optional[int] = None
    prev_chrom: Optional[str] = None
    for i, (ci, si, ei) in enumerate(spans):
        if ci != prev_chrom:
            max_prev_end = None
            prev_chrom = ci
        elif max_prev_end is not None and si < spans[i - 1][1]:
            raise ValueError(
                f"Sites VCF is not coordinate-sorted at record {i} ({ci}:{si})"
            )
        if max_prev_end is not None and max_prev_end >= si:
            flags[i] = True
        elif i + 1 < n and spans[i + 1][0] == ci and spans[i + 1][1] <= ei:
            flags[i] = True
        max_prev_end = ei if max_prev_end is None else max(max_prev_end, ei)
    return flags


def verify_pseudo_dnm_self_exclusion(
    pseudo_vcf_path: Path,
    sites_vcf_path: Path,
    ped_path: Path,
    pseudo_rows: List[Dict],
) -> Dict:
    """Prove via Unfazed's site finder that no pseudo-DNM's own record leaks into its sites."""
    from unfazed.informative_site_finder import find
    from unfazed.unfazed import parse_ped, read_vars_vcf

    dnms_raw = list(read_vars_vcf(str(pseudo_vcf_path)))
    kids = {d["kid"] for d in dnms_raw}
    pedigrees = parse_ped(str(ped_path), kids)
    dnms_find = [d for d in dnms_raw if d["kid"] in pedigrees]

    truth_alleles_by_span = {
        (strip_chr(r["chrom"]), int(r["start"]), int(r["end"])): (r["ref"], r["alt"])
        for r in pseudo_rows
    }

    # Test both default per-variant find() and find_many() (multiread_proc_min=1)
    annotated_find = find(
        [dict(d) for d in dnms_find],
        pedigrees,
        str(sites_vcf_path),
        5000,
        1,
        "37",
        10**9,
        True,
        [0.0, 0.2],
        [0.8, 1.0],
        [0.2, 0.8],
        20,
        10,
        whole_region=False,
    )
    annotated_find_many = find(
        [dict(d) for d in dnms_find],
        pedigrees,
        str(sites_vcf_path),
        5000,
        1,
        "37",
        1,
        True,
        [0.0, 0.2],
        [0.8, 1.0],
        [0.2, 0.8],
        20,
        10,
        whole_region=False,
    )

    leaked_own_record = []
    interior_snv_in_long_del = 0

    for mode_name, annotated in (
        ("find", annotated_find),
        ("find_many", annotated_find_many),
    ):
        for d in annotated:
            span_key = (strip_chr(d["chrom"]), int(d["start"]), int(d["end"]))
            own_ref, own_alt = truth_alleles_by_span[span_key]
            for list_name in ("candidate_sites", "het_sites"):
                for site in d.get(list_name, []):
                    if (
                        int(site["pos"]) == int(d["start"])
                        and site["ref_allele"] == own_ref
                        and site["alt_allele"] == own_alt
                    ):
                        leaked_own_record.append(
                            {
                                "mode": mode_name,
                                "list": list_name,
                                "chrom": d["chrom"],
                                "start": d["start"],
                                "ref": own_ref,
                                "alt": own_alt,
                            }
                        )
                    elif (
                        mode_name == "find"
                        and list_name == "candidate_sites"
                        and (int(d["end"]) - int(d["start"])) >= 20
                        and int(d["start"]) <= int(site["pos"]) < int(d["end"])
                    ):
                        interior_snv_in_long_del += 1

    if leaked_own_record:
        raise AssertionError(
            f"Self-exclusion violated for {len(leaked_own_record)} records: {leaked_own_record[:3]}"
        )

    return {
        "n_checked_dnms": len(dnms_find),
        "modes_verified": ["find", "find_many"],
        "n_own_record_leaks": len(leaked_own_record),
        "self_exclusion_proven": True,
        "n_interior_snvs_in_ge20bp_deletions": interior_snv_in_long_del,
    }


def build_pseudo_dnms(
    sites_vcf_path: Path,
    proxy_dnms_vcf_path: Path,
    ped_path: Path,
    blocks_data: Dict,
    out_vcf_gz: Path,
    out_tsv: Path,
    out_summary_json: Path,
    run_self_exclusion_proof: bool = True,
) -> Dict:
    kid_id, dad_id, mom_id = parse_single_trio_ped(ped_path)
    blocks = blocks_data["blocks"]
    m_edge = int(blocks_data["m_edge"])
    block_index = BlockIndex(blocks)

    proxy_spans_by_chrom: Dict[str, List[Tuple[int, int]]] = {}
    for pv in VCF(str(proxy_dnms_vcf_path)):
        c = strip_chr(str(pv.CHROM))
        proxy_spans_by_chrom.setdefault(c, []).append((int(pv.start), int(pv.end)))

    # Pass 1: collect coordinates of all records in sites_vcf for +-1 bp check
    vcf_pass1 = VCF(str(sites_vcf_path))
    samples = list(vcf_pass1.samples)
    kid_idx = samples.index(kid_id)
    dad_idx = samples.index(dad_id)
    mom_idx = samples.index(mom_id)

    all_spans: List[Tuple[str, int, int]] = []
    for v in vcf_pass1:
        all_spans.append((strip_chr(str(v.CHROM)), int(v.start), int(v.end)))

    has_neighbor_within_1bp = flag_records_with_neighbor_within_1bp(all_spans)

    # Pass 2: apply selection filters and copy surviving records verbatim (all three
    # trio genotypes kept). Unfazed phases only samples that have a BAM in
    # --bam-pairs, so parents carrying the allele are not phased themselves.
    stage_counts = Counter()
    selected_rows: List[Dict] = []

    out_vcf_gz.parent.mkdir(parents=True, exist_ok=True)
    raw_out_vcf = out_vcf_gz.with_suffix("")  # .vcf before bgzip
    vcf_pass2 = VCF(str(sites_vcf_path))
    writer = Writer(str(raw_out_vcf), vcf_pass2)

    try:
        for idx, variant in enumerate(vcf_pass2):
            stage_counts["total_records"] += 1
            alts = list(variant.ALT)
            if len(alts) != 1 or alts[0] in ("*", "<NON_REF>"):
                stage_counts["dropped_non_biallelic"] += 1
                continue
            ref = str(variant.REF)
            alt = str(alts[0])
            if len(ref) == 1 and len(alt) == 1:
                stratum = "snv"
            elif len(ref) != len(alt):
                stratum = "indel"
            else:
                stage_counts["dropped_mnv"] += 1
                continue

            gts = variant.gt_types
            k_gt, d_gt, m_gt = int(gts[kid_idx]), int(gts[dad_idx]), int(gts[mom_idx])
            truth_parent, gt_cat = infer_pseudo_dnm_origin(
                k_gt, d_gt, m_gt, dad_id, mom_id
            )
            if truth_parent is None:
                stage_counts["dropped_non_informative_gt"] += 1
                continue

            gqs = variant.gt_quals
            ref_d = variant.gt_ref_depths
            alt_d = variant.gt_alt_depths
            ok_qc, qc_reason = snv_indel_passes_truth_qc(
                kid_gt=k_gt,
                dad_gt=d_gt,
                mom_gt=m_gt,
                kid_gq=float(gqs[kid_idx]),
                dad_gq=float(gqs[dad_idx]),
                mom_gq=float(gqs[mom_idx]),
                kid_ref_ad=int(ref_d[kid_idx]),
                kid_alt_ad=int(alt_d[kid_idx]),
                dad_ref_ad=int(ref_d[dad_idx]),
                dad_alt_ad=int(alt_d[dad_idx]),
                mom_ref_ad=int(ref_d[mom_idx]),
                mom_alt_ad=int(alt_d[mom_idx]),
            )
            if not ok_qc:
                stage_counts[f"dropped_qc_{qc_reason}"] += 1
                continue

            chrom = strip_chr(str(variant.CHROM))
            st, en = int(variant.start), int(variant.end)

            # > 10 bp from proxy DNMs
            too_close = False
            for pst, pen in proxy_spans_by_chrom.get(chrom, []):
                if not (en + 10 <= pst or pen + 10 <= st):
                    too_close = True
                    break
            if too_close:
                stage_counts["dropped_near_proxy_dnm"] += 1
                continue

            if has_neighbor_within_1bp[idx]:
                stage_counts["dropped_neighbor_within_1bp"] += 1
                continue

            stage_counts[f"surviving_before_island_{stratum}"] += 1

            blk_inside_0 = block_index.find_interior_block(chrom, st, en, m_edge=0)
            if blk_inside_0 is None:
                stage_counts["dropped_outside_islands"] += 1
                continue
            stage_counts[f"inside_island_0bp_{stratum}"] += 1

            blk = block_index.find_interior_block(chrom, st, en, m_edge=m_edge)
            if blk is None:
                stage_counts["dropped_within_m_edge"] += 1
                continue

            other_parent = mom_id if truth_parent == dad_id else dad_id
            item_id = f"pseudo_{stratum}_{len(selected_rows):04d}"
            writer.write_record(variant)

            selected_rows.append(
                {
                    "item_id": item_id,
                    "stratum": stratum,
                    "chrom": str(variant.CHROM),
                    "start": st,
                    "end": en,
                    "ref": ref,
                    "alt": alt,
                    "kid": kid_id,
                    "truth_parent": truth_parent,
                    "other_parent": other_parent,
                    "parental_gt_category": gt_cat,
                    "kid_gt": k_gt,
                    "dad_gt": d_gt,
                    "mom_gt": m_gt,
                    "kid_gq": float(gqs[kid_idx]),
                    "dad_gq": float(gqs[dad_idx]),
                    "mom_gq": float(gqs[mom_idx]),
                    "kid_ref_ad": int(ref_d[kid_idx]),
                    "kid_alt_ad": int(alt_d[kid_idx]),
                    "dad_ref_ad": int(ref_d[dad_idx]),
                    "dad_alt_ad": int(alt_d[dad_idx]),
                    "mom_ref_ad": int(ref_d[mom_idx]),
                    "mom_alt_ad": int(alt_d[mom_idx]),
                    "block_id": int(blk["block_id"]),
                    "split": blk["split"],
                }
            )
    finally:
        writer.close()

    try:
        pysam.tabix_compress(str(raw_out_vcf), str(out_vcf_gz), force=True)
        pysam.tabix_index(str(out_vcf_gz), preset="vcf", force=True)
    finally:
        if raw_out_vcf.exists():
            os.remove(raw_out_vcf)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(selected_rows[0].keys()) if selected_rows else []
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in selected_rows:
            w.writerow(r)

    n_snv = sum(1 for r in selected_rows if r["stratum"] == "snv")
    n_indel = sum(1 for r in selected_rows if r["stratum"] == "indel")
    by_split_stratum = Counter((r["split"], r["stratum"]) for r in selected_rows)
    by_gt_stratum = Counter(
        (r["stratum"], r["parental_gt_category"]) for r in selected_rows
    )

    self_excl = None
    if run_self_exclusion_proof:
        self_excl = verify_pseudo_dnm_self_exclusion(
            out_vcf_gz, sites_vcf_path, ped_path, selected_rows
        )

    summary = {
        "sites_vcf_path": str(sites_vcf_path),
        "proxy_dnms_vcf_path": str(proxy_dnms_vcf_path),
        "ped_path": str(ped_path),
        "m_edge": m_edge,
        "legacy_concordant_upper_len": blocks_data["legacy_concordant_upper_len"],
        "readlen": blocks_data["readlen"],
        "n_snv_selected": n_snv,
        "n_indel_selected": n_indel,
        "n_total_selected": len(selected_rows),
        "counts_by_split": {
            "tune": {
                "snv": by_split_stratum[("tune", "snv")],
                "indel": by_split_stratum[("tune", "indel")],
            },
            "holdout": {
                "snv": by_split_stratum[("holdout", "snv")],
                "indel": by_split_stratum[("holdout", "indel")],
            },
        },
        "counts_by_parental_gt": {
            s: {
                gt: by_gt_stratum[(s, gt)]
                for gt in ("(0/1,0/0)", "(1/1,0/0)", "(1/1,0/1)")
            }
            for s in ("snv", "indel")
        },
        "filter_stage_counts": dict(stage_counts),
        "self_exclusion_proof": self_excl,
    }
    out_summary_json.parent.mkdir(parents=True, exist_ok=True)
    out_summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sites-vcf", type=Path, default=Path("test/data/trio_snvs_chr22.vcf.gz")
    )
    parser.add_argument(
        "--proxy-vcf",
        type=Path,
        default=Path("test/data/trio_hets_snvs_chr22.vcf.gz"),
    )
    parser.add_argument("--ped", type=Path, default=Path("test/data/trio.ped"))
    parser.add_argument(
        "--blocks", type=Path, default=Path("bench/truth/data/blocks.json")
    )
    parser.add_argument(
        "--out-vcf", type=Path, default=Path("bench/truth/data/pseudo_dnms.vcf.gz")
    )
    parser.add_argument(
        "--out-tsv", type=Path, default=Path("bench/truth/data/pseudo_dnms_truth.tsv")
    )
    parser.add_argument(
        "--out-summary",
        type=Path,
        default=Path("bench/truth/data/pseudo_dnms_summary.json"),
    )
    args = parser.parse_args()

    blocks_data = json.loads(args.blocks.read_text(encoding="utf-8"))
    summary = build_pseudo_dnms(
        sites_vcf_path=args.sites_vcf,
        proxy_dnms_vcf_path=args.proxy_vcf,
        ped_path=args.ped,
        blocks_data=blocks_data,
        out_vcf_gz=args.out_vcf,
        out_tsv=args.out_tsv,
        out_summary_json=args.out_summary,
    )
    print(
        f"Built pseudo-DNMs (M_edge={summary['m_edge']}): "
        f"SNV={summary['n_snv_selected']}, INDEL={summary['n_indel_selected']}, "
        f"total={summary['n_total_selected']}, "
        f"self_exclusion_proven={summary['self_exclusion_proof']['self_exclusion_proven']}"
    )


if __name__ == "__main__":
    main()
