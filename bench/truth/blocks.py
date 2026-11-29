#!/usr/bin/env python3
"""Derive BAM coverage islands (blocks) and tune/hold-out parity assignments.

Islands are covered intervals (depth > 0) merged when separated by < 15,000 bp.
Blocks alternate tune/holdout by parity (even -> tune, odd -> holdout) jointly
for all truth strata.
"""

import argparse
import bisect
import json
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pysam


# Standard samtools depth filter mask: UNMAP (0x4) | SECONDARY (0x100) | QCFAIL (0x200) | DUP (0x400)
SAMTOOLS_DEPTH_EXCLUDE_MASK = 0x704


def strip_chr(chrom: str) -> str:
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


def estimate_legacy_concordant_upper_len(
    bam_path: Path,
    readlen: int = 151,
    insert_size_max_sample: int = 1000000,
    stdevs: int = 3,
) -> float:
    """Measure Step 1 insert-size upper bound using Unfazed v1.0.3's exact formula."""
    insert_sizes = []
    with pysam.AlignmentFile(str(bam_path), "rb") as bamfile:
        for i, read in enumerate(bamfile):
            insert_sizes.append(abs(read.template_length - (readlen * 2)))
            if i >= insert_size_max_sample:
                break
    if not insert_sizes:
        return 0.0
    p995 = np.percentile(np.asarray(insert_sizes, dtype=np.float64), 99.5)
    frag_len = int(np.mean(p995))
    stdev = float(np.std(p995))
    return float(frag_len + (stdev * stdevs))


def compute_bam_coverage_and_blocks(
    bam_path: Path,
    gap_threshold: int = 15000,
    readlen: int = 151,
    insert_size_max_sample: int = 1000000,
    stdevs: int = 3,
) -> Dict:
    bam_path = Path(bam_path)
    total_records = 0
    unmapped_placed_records = 0

    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        # First count total / placed-unmapped records and find active contigs
        contig_ReadCounts: Dict[str, int] = {}
        for rec in bam.fetch(until_eof=True):
            total_records += 1
            if rec.is_unmapped:
                if rec.reference_id >= 0:
                    unmapped_placed_records += 1
                continue
            if rec.flag & SAMTOOLS_DEPTH_EXCLUDE_MASK:
                continue
            cname = bam.get_reference_name(rec.reference_id)
            contig_ReadCounts[cname] = contig_ReadCounts.get(cname, 0) + 1

        raw_islands: List[Tuple[str, int, int]] = []
        covered_bp_total = 0
        aligned_m_bases_total = 0
        depth_hist: Dict[int, int] = {}

        # Preserve header contig order
        for cname in bam.references:
            if cname not in contig_ReadCounts:
                continue
            clen = bam.get_reference_length(cname)
            # Span depth (M/=/X/D, matching samtools depth -J covered bases) and M/=/X base depth
            diff_span = np.zeros(clen + 1, dtype=np.int32)
            diff_m = np.zeros(clen + 1, dtype=np.int32)

            for rec in bam.fetch(cname):
                if rec.flag & SAMTOOLS_DEPTH_EXCLUDE_MASK:
                    continue
                if not rec.cigartuples:
                    continue
                pos = rec.reference_start
                for op, length in rec.cigartuples:
                    if op in (0, 7, 8):  # M, =, X
                        end_p = min(clen, pos + length)
                        if pos < end_p:
                            diff_span[pos] += 1
                            diff_span[end_p] -= 1
                            diff_m[pos] += 1
                            diff_m[end_p] -= 1
                        pos += length
                    elif op == 2:  # D
                        end_p = min(clen, pos + length)
                        if pos < end_p:
                            diff_span[pos] += 1
                            diff_span[end_p] -= 1
                        pos += length
                    elif op == 3:  # N
                        pos += length

            depth_span = np.cumsum(diff_span[:-1])
            depth_m = np.cumsum(diff_m[:-1])
            is_cov = depth_span > 0
            cov_indices = np.flatnonzero(is_cov)
            if cov_indices.size == 0:
                continue

            covered_bp_total += int(cov_indices.size)
            aligned_m_bases_total += int(np.sum(depth_m[is_cov], dtype=np.int64))

            # Histogram on M/=/X depth over covered bases for exact median
            vals, counts = np.unique(depth_m[is_cov], return_counts=True)
            for v, c in zip(vals.tolist(), counts.tolist()):
                depth_hist[int(v)] = depth_hist.get(int(v), 0) + int(c)

            padded = np.empty(clen + 2, dtype=bool)
            padded[0] = False
            padded[-1] = False
            padded[1:-1] = is_cov
            run_starts = np.flatnonzero(padded[1:] & ~padded[:-1])
            run_ends = np.flatnonzero(~padded[1:] & padded[:-1])

            contig_islands: List[Tuple[str, int, int]] = []
            for s, e in zip(run_starts.tolist(), run_ends.tolist()):
                if contig_islands and (s - contig_islands[-1][2]) < gap_threshold:
                    prev_c, prev_s, _ = contig_islands[-1]
                    contig_islands[-1] = (prev_c, prev_s, int(e))
                else:
                    contig_islands.append((strip_chr(cname), int(s), int(e)))
            raw_islands.extend(contig_islands)

    mean_depth = (
        float(aligned_m_bases_total) / float(covered_bp_total)
        if covered_bp_total > 0
        else 0.0
    )

    # Compute exact median over covered bases
    median_depth = 0.0
    if covered_bp_total > 0:
        mid1 = (covered_bp_total - 1) // 2
        mid2 = covered_bp_total // 2
        cum = 0
        v1 = None
        v2 = None
        for val in sorted(depth_hist):
            cum += depth_hist[val]
            if v1 is None and cum > mid1:
                v1 = val
            if v2 is None and cum > mid2:
                v2 = val
                break
        median_depth = 0.5 * float((v1 or 0) + (v2 or 0))

    legacy_L = estimate_legacy_concordant_upper_len(
        bam_path,
        readlen=readlen,
        insert_size_max_sample=insert_size_max_sample,
        stdevs=stdevs,
    )
    m_edge = int(math.ceil(legacy_L)) + 2 * int(readlen)

    blocks = []
    for block_id, (chrom, start, end) in enumerate(raw_islands):
        split = "tune" if (block_id % 2 == 0) else "holdout"
        blocks.append(
            {
                "block_id": block_id,
                "chrom": chrom,
                "start": start,
                "end": end,
                "length": end - start,
                "split": split,
            }
        )

    n_tune = sum(1 for b in blocks if b["split"] == "tune")
    n_holdout = sum(1 for b in blocks if b["split"] == "holdout")

    return {
        "bam_path": str(bam_path),
        "gap_threshold": int(gap_threshold),
        "covered_bp": covered_bp_total,
        "aligned_m_bases": aligned_m_bases_total,
        "mean_depth": round(mean_depth, 6),
        "median_depth": round(median_depth, 2),
        "total_records": total_records,
        "unmapped_placed_records": unmapped_placed_records,
        "legacy_concordant_upper_len": legacy_L,
        "readlen": int(readlen),
        "m_edge": m_edge,
        "n_blocks": len(blocks),
        "n_tune_blocks": n_tune,
        "n_holdout_blocks": n_holdout,
        "blocks": blocks,
    }


class BlockIndex:
    """Fast interval lookup for assigning variants to derived coverage blocks."""

    def __init__(self, blocks: List[Dict]):
        self.by_chrom: Dict[str, List[Dict]] = {}
        self.starts_by_chrom: Dict[str, List[int]] = {}
        for blk in blocks:
            c = strip_chr(str(blk["chrom"]))
            self.by_chrom.setdefault(c, []).append(blk)
        for c, blks in self.by_chrom.items():
            blks.sort(key=lambda b: (b["start"], b["end"]))
            self.starts_by_chrom[c] = [b["start"] for b in blks]

    def find_interior_block(
        self, chrom: str, start: int, end: int, m_edge: int
    ) -> Optional[Dict]:
        """Return block if [start, end) lies at least m_edge inside [block.start, block.end)."""
        c = strip_chr(chrom)
        starts = self.starts_by_chrom.get(c)
        if not starts:
            return None
        idx = bisect.bisect_right(starts, start) - 1
        if idx < 0:
            return None
        blk = self.by_chrom[c][idx]
        if start >= blk["start"] + m_edge and end <= blk["end"] - m_edge:
            return blk
        return None

    def assign_overlapping_block(
        self, chrom: str, start: int, end: int
    ) -> Optional[Dict]:
        """Assign an interval (such as an SV) to the block with largest overlap (tie-break: earliest)."""
        c = strip_chr(chrom)
        blks = self.by_chrom.get(c)
        if not blks:
            return None
        best_blk = None
        best_ov = 0
        for blk in blks:
            if blk["end"] <= start:
                continue
            if blk["start"] >= end:
                break
            ov = min(end, blk["end"]) - max(start, blk["start"])
            if ov > best_ov:
                best_ov = ov
                best_blk = blk
        if best_blk is not None:
            return best_blk
        # Fallback: nearest block by midpoint
        mid = (start + end) // 2
        return min(blks, key=lambda b: min(abs(mid - b["start"]), abs(mid - b["end"])))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bam",
        type=Path,
        default=Path("test/data/NA12878.bam"),
        help="Input BAM path",
    )
    parser.add_argument(
        "--gap-threshold",
        type=int,
        default=15000,
        help="Merge covered intervals separated by fewer than this many bp (default: 15000)",
    )
    parser.add_argument(
        "--readlen",
        type=int,
        default=151,
        help="Expected read length for M_edge = L + 2*READLEN (default: 151)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("bench/truth/data/blocks.json"),
        help="Output JSON path",
    )
    args = parser.parse_args()
    data = compute_bam_coverage_and_blocks(
        args.bam, gap_threshold=args.gap_threshold, readlen=args.readlen
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(
        f"Derived {data['n_blocks']} blocks ({data['n_tune_blocks']} tune, "
        f"{data['n_holdout_blocks']} holdout), covered_bp={data['covered_bp']}, "
        f"mean_depth={data['mean_depth']:.2f}x, median={data['median_depth']:.1f}x, "
        f"L={data['legacy_concordant_upper_len']:.0f}, M_edge={data['m_edge']}"
    )


if __name__ == "__main__":
    main()
