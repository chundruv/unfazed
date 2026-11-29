"""Unit tests for Step 4: CIGAR arithmetic helpers, ReadWindowPool mate() replication, synthetic BAM edge fixtures, and S1 I/O limits."""

from collections import defaultdict
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any, List, Optional, Tuple

import cyvcf2
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import unfazed.__main__ as u_main
import unfazed.informative_site_finder as u_isf
import unfazed.read_collector as u_rc
import unfazed.snv_phaser as u_snv
import unfazed.sv_phaser as u_sv
import unfazed.unfazed as u_unf
from unfazed.read_collector import ReadWindowPool, merge_bam_windows
from unfazed.utils import (
    CIGAR_MAP,
    PhasingConfig,
    cigar_slice_has_indel,
    clamp_bam_interval,
    count_edge_cigar_matches,
    count_unaligned_query_bases,
    query_pos_length,
    ref_to_query_pos,
    sv_clipped_at_breakpoint,
)


def _legacy_ref_to_query_pos(read: pysam.AlignedSegment, target_ref_pos: int) -> Optional[int]:
    ref_positions = read.get_reference_positions(full_length=True)
    if target_ref_pos in ref_positions:
        return ref_positions.index(target_ref_pos)
    return None


def _legacy_expanded_ops(read: pysam.AlignedSegment) -> List[str]:
    if not read.cigartuples:
        return []
    operations: List[str] = []
    for op, length in read.cigartuples:
        operations += [CIGAR_MAP[op] for _ in range(length)]
    return operations


def _legacy_cigar_slice_has_indel(read: pysam.AlignedSegment, start_idx: int, end_idx: int) -> bool:
    ops = _legacy_expanded_ops(read)[start_idx:end_idx]
    return ("I" in ops) or ("D" in ops)


def _legacy_count_edge_cigar_matches(read: pysam.AlignedSegment, window: int = 10) -> Tuple[int, int]:
    ops = _legacy_expanded_ops(read)
    start_m = ops[:window].count("M") + ops[:window].count("=")
    end_m = ops[-window:].count("M") + ops[-window:].count("=")
    return (start_m, end_m)


def _legacy_sv_clipped_at_breakpoint(read: pysam.AlignedSegment, position: int) -> bool:
    ref_positions = read.get_reference_positions(full_length=True)
    if position in ref_positions:
        region_pos = ref_positions.index(position)
    elif position - 1 in ref_positions:
        region_pos = ref_positions.index(position - 1)
    elif position + 1 in ref_positions:
        region_pos = ref_positions.index(position + 1)
    else:
        return False
    if (region_pos < 2) or (region_pos > (len(ref_positions) - 4)):
        return False
    before_positions = list(set(ref_positions[: region_pos - 1]))
    after_positions = list(set(ref_positions[region_pos + 1 :]))
    return bool(
        (len(before_positions) == 1 and before_positions[0] is None)
        or (len(after_positions) == 1 and after_positions[0] is None)
    )


def _make_segment(
    header: pysam.AlignmentHeader,
    qname: str,
    flag: int,
    pos: int,
    cigar: Optional[Tuple[Tuple[int, int], ...]],
    mpos: int = 0,
    mtid: int = 0,
    tid: int = 0,
    seq: Optional[str] = None,
    mapq: int = 60,
    tlen: int = 300,
) -> pysam.AlignedSegment:
    seg = pysam.AlignedSegment(header)
    seg.query_name = qname
    seg.flag = flag
    seg.reference_id = tid
    seg.reference_start = pos
    seg.mapping_quality = mapq
    if cigar is not None:
        seg.cigartuples = list(cigar)
        qlen = sum(l for op, l in cigar if op in (0, 1, 4, 7, 8))
    else:
        qlen = len(seq) if seq is not None else 100
    if seq is None:
        seq = "A" * max(1, qlen) if qlen > 0 else "A"
    if qlen > 0:
        seg.query_sequence = seq
        seg.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
    seg.next_reference_id = mtid
    seg.next_reference_start = mpos
    seg.template_length = tlen
    return seg


def _mate_outcome(fn, read: pysam.AlignedSegment) -> Tuple[str, Any]:
    try:
        m = fn(read)
        return (
            "OK",
            (
                m.query_name,
                m.flag,
                m.reference_id,
                m.reference_start,
                m.reference_end,
                m.cigarstring,
                m.query_sequence,
            ),
        )
    except ValueError as exc:
        return ("ERR", str(exc))


def test_ref_to_query_pos_and_cigar_helpers_synthetic_edge_cases():
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 50000}]}
    )

    cigar_cases = [
        None,
        ((0, 151),),
        ((7, 50), (8, 3), (7, 98)),  # = and X opcodes
        ((5, 10), (4, 15), (0, 40), (1, 4), (0, 30), (2, 6), (0, 25), (4, 12), (5, 8)),
        ((0, 45), (3, 2000), (0, 55)),  # N reference skip
        ((0, 20), (6, 3), (0, 20)),  # P pad opcode
        ((4, 25), (0, 126)),  # left soft-clipped SV breakpoint read
        ((0, 126), (4, 25)),  # right soft-clipped SV breakpoint read
        ((0, 120), (1, 5), (4, 26)),  # insertion + soft clip at right end
        ((4, 20), (1, 4), (0, 127)),  # soft clip + insertion at left end
        ((4, 2), (0, 149)),  # boundary region_pos == 2
        ((4, 1), (0, 150)),  # boundary region_pos == 1 (< 2)
        ((0, 148), (4, 3)),  # boundary region_pos == len - 4
        ((0, 149), (4, 2)),  # boundary region_pos == len - 3 (> len - 4)
        ((0, 4),),  # total expanded CIGAR length < 10
        ((4, 2), (0, 3), (7, 2), (4, 1)),  # short mixed CIGAR < 10
    ]

    for idx, cigar in enumerate(cigar_cases):
        flag = 4 if cigar is None else 99
        seg = _make_segment(hdr, f"syn_{idx}", flag, 1000, cigar)
        ref_positions = seg.get_reference_positions(full_length=True)

        assert count_unaligned_query_bases(seg) == ref_positions.count(None)
        assert query_pos_length(seg) == len(ref_positions)
        assert count_edge_cigar_matches(seg, 10) == _legacy_count_edge_cigar_matches(seg, 10)

        # Probe reference coordinates around start, interior gaps, and end
        probe_positions = {998, 999, 1000, 1001, 1015, 1039, 1040, 1041, 1070, 1075, 1076, 1125, 1126, 1127, 3045, 3100}
        if seg.reference_end is not None:
            probe_positions.update({seg.reference_end - 2, seg.reference_end - 1, seg.reference_end, seg.reference_end + 1})
        for rp in sorted(probe_positions):
            assert ref_to_query_pos(seg, rp) == _legacy_ref_to_query_pos(seg, rp)
            assert sv_clipped_at_breakpoint(seg, rp) == _legacy_sv_clipped_at_breakpoint(seg, rp)

        # Probe CIGAR slice indel checks across start/middle/end slices
        max_len = max(len(_legacy_expanded_ops(seg)), len(ref_positions)) + 5
        for s in range(0, max_len, 7):
            for width in (1, 2, 5, 12):
                assert cigar_slice_has_indel(seg, s, s + width) == _legacy_cigar_slice_has_indel(
                    seg, s, s + width
                )


def test_ref_to_query_pos_and_cigar_helpers_across_na12878_bam():
    bam_path = REPO_ROOT / "test/data/NA12878.bam"
    checked = 0
    seen_ops = set()

    with pysam.AlignmentFile(str(bam_path), "rb") as bf:
        for idx, read in enumerate(bf.fetch("22")):
            # Check every 200th read plus any read with non-trivial CIGAR or unmapped status
            tuples = read.cigartuples
            has_nontrivial = (not tuples) or len(tuples) > 1 or (tuples[0][0] != 0)
            if idx % 200 != 0 and not has_nontrivial:
                continue
            if has_nontrivial and checked > 6000 and idx % 50 != 0:
                continue

            checked += 1
            if tuples:
                for op, _ in tuples:
                    seen_ops.add(op)

            ref_positions = read.get_reference_positions(full_length=True)
            assert count_unaligned_query_bases(read) == ref_positions.count(None)
            assert query_pos_length(read) == len(ref_positions)
            assert count_edge_cigar_matches(read, 10) == _legacy_count_edge_cigar_matches(read, 10)

            r_start = read.reference_start
            r_end = read.reference_end if read.reference_end is not None else r_start + 1
            mid = (r_start + r_end) // 2
            for probe in (r_start - 1, r_start, r_start + 1, mid, r_end - 1, r_end):
                assert ref_to_query_pos(read, probe) == _legacy_ref_to_query_pos(read, probe)
                assert sv_clipped_at_breakpoint(read, probe) == _legacy_sv_clipped_at_breakpoint(
                    read, probe
                )

            qlen = len(ref_positions)
            if qlen > 0:
                for s in (0, qlen // 3, max(0, qlen - 6)):
                    assert cigar_slice_has_indel(read, s, s + 5) == _legacy_cigar_slice_has_indel(
                        read, s, s + 5
                    )

    assert checked >= 5000
    # NA12878.bam exercises M(0), I(1), D(2), S(4), H(5) plus unmapped records
    assert {0, 1, 2, 4, 5}.issubset(seen_ops)


def test_pooled_mate_placed_unmapped_fixture(tmp_path):
    bam_p = tmp_path / "placed_unmapped.bam"
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 20000}]}
    )

    records = [
        # 1) Standard SAM placed-unmapped pair (matches all 1,653 pairs in NA12878.bam):
        #    r1 mapped with MUNMAP (73), u unmapped placed at 1000 without MUNMAP (133)
        _make_segment(hdr, "pair_std", 73, 1000, ((0, 100),), mpos=1000),
        _make_segment(hdr, "pair_std", 133, 1000, None, mpos=1000),
        # 2) Quirky SAM where mapped r1 lacks MUNMAP (99, mpos=2000) and unmapped mate sits at 2005
        _make_segment(hdr, "pair_unmap_after", 99, 2000, ((0, 100),), mpos=2000),
        _make_segment(hdr, "pair_unmap_after", 149, 2005, None, mpos=2000),
        # 3) Quirky SAM where mapped r1 lacks MUNMAP (99, mpos=3000) and unmapped mate sits at 3000
        _make_segment(hdr, "pair_unmap_exact", 99, 3000, ((0, 100),), mpos=3000),
        _make_segment(hdr, "pair_unmap_exact", 149, 3000, None, mpos=3000),
        # 4) Unpaired read
        _make_segment(hdr, "single_read", 0, 3500, ((0, 100),), mpos=0),
    ]
    records.sort(key=lambda r: r.reference_start)

    with pysam.AlignmentFile(str(bam_p), "wb", header=hdr) as out:
        for rec in records:
            out.write(rec)
    pysam.index(str(bam_p))

    with pysam.AlignmentFile(str(bam_p), "rb") as bf:
        pool = ReadWindowPool.from_intervals(
            bf,
            "22",
            [(1000, 1001), (2000, 2010), (3000, 3005), (3500, 3510)],
            pad=500,
        )

        # Sub-interval fetch boundaries around placed-unmapped records match bamfile.fetch exactly
        for sub_s, sub_e in [(999, 1000), (1000, 1001), (1001, 1002), (2005, 2006), (950, 3600)]:
            got = [(r.query_name, r.flag, r.reference_start, r.reference_end) for r in pool.fetch("22", sub_s, sub_e)]
            exp = [(r.query_name, r.flag, r.reference_start, r.reference_end) for r in bf.fetch("22", sub_s, sub_e)]
            assert got == exp

        # Record-by-record mate() agreement with zero fallback seeks
        all_fetched = list(bf.fetch("22"))
        assert any(r.reference_end is None for r in all_fetched)
        for rec in all_fetched:
            assert _mate_outcome(pool.mate, rec) == _mate_outcome(bf.mate, rec)
        assert pool.fallback_mate_calls == 0


def test_pooled_mate_secondary_and_supplementary_before_primary_fixture(tmp_path):
    bam_p = tmp_path / "sec_supp_first.bam"
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 20000}]}
    )

    pos_dnm_a = 1450
    pos_dnm_b = 2450
    seq_alt = "A" * 50 + "G" + "A" * 99  # 'G' at qpos=50 -> ref pos 1450 / 2450

    records = [
        # Pair A: secondary mate (flag=403) starts at 980 and spans mpos=1000 ([980, 1040)) BEFORE primary mate (147) at 1000
        _make_segment(hdr, "q_sec_first", 403, 980, ((0, 60), (4, 90)), mpos=1400, tlen=-470),
        _make_segment(hdr, "q_sec_first", 147, 1000, ((0, 150),), mpos=1400, tlen=-550),
        _make_segment(hdr, "q_sec_first", 99, 1400, ((0, 150),), mpos=1000, seq=seq_alt, tlen=550),
        # Pair B: supplementary mate (flag=2195) starts at 1970 and spans mpos=2000 ([1970, 2040)) BEFORE primary mate (147) at 2000
        _make_segment(hdr, "q_supp_first", 2195, 1970, ((0, 70), (5, 80)), mpos=2400, seq="A" * 70, tlen=-480),
        _make_segment(hdr, "q_supp_first", 147, 2000, ((0, 150),), mpos=2400, tlen=-550),
        _make_segment(hdr, "q_supp_first", 99, 2400, ((0, 150),), mpos=2000, seq=seq_alt, tlen=550),
        # Pair C: supplementary mate (flag=2131) ends at 3001 == mpos + 1 ([2964, 3001)) BEFORE primary mate (83) at 3000
        #         (reproduces NA12878.bam read E00334:153:HNYCJCCXX:7:2210:21531:17588)
        _make_segment(hdr, "q_edge_mpos_plus_1", 2131, 2964, ((0, 37), (5, 114)), mpos=3001, seq="A" * 37, tlen=-39),
        _make_segment(hdr, "q_edge_mpos_plus_1", 83, 3000, ((4, 108), (0, 43)), mpos=3001, tlen=-43),
        _make_segment(hdr, "q_edge_mpos_plus_1", 163, 3001, ((0, 42), (4, 109)), mpos=3000, tlen=43),
        # Clean control pair at pos_dnm_a so we confirm primary-only pairs ARE kept
        _make_segment(hdr, "q_clean_ctrl", 147, 1100, ((0, 150),), mpos=1400, tlen=-450),
        _make_segment(hdr, "q_clean_ctrl", 99, 1400, ((0, 150),), mpos=1100, seq=seq_alt, tlen=450),
    ]
    records.sort(key=lambda r: r.reference_start)

    with pysam.AlignmentFile(str(bam_p), "wb", header=hdr) as out:
        for rec in records:
            out.write(rec)
    pysam.index(str(bam_p))

    with pysam.AlignmentFile(str(bam_p), "rb") as bf:
        pool = ReadWindowPool.from_intervals(bf, "22", [(950, 3100)], pad=300)
        by_key = {(r.query_name, r.flag): r for r in bf.fetch("22")}

        # Secondary-first and supplementary-first return the non-primary record, matching bamfile.mate()
        m_sec = pool.mate(by_key[("q_sec_first", 99)])
        assert m_sec.flag == 403 and m_sec.reference_start == 980
        assert _mate_outcome(pool.mate, by_key[("q_sec_first", 99)]) == _mate_outcome(
            bf.mate, by_key[("q_sec_first", 99)]
        )

        m_supp = pool.mate(by_key[("q_supp_first", 99)])
        assert m_supp.flag == 2195 and m_supp.reference_start == 1970
        assert _mate_outcome(pool.mate, by_key[("q_supp_first", 99)]) == _mate_outcome(
            bf.mate, by_key[("q_supp_first", 99)]
        )

        # Edge case where supplementary ends at mpos + 1 returns primary mate (flag=83), matching bamfile.mate()
        m_edge = pool.mate(by_key[("q_edge_mpos_plus_1", 163)])
        assert m_edge.flag == 83 and m_edge.reference_start == 3000
        assert _mate_outcome(pool.mate, by_key[("q_edge_mpos_plus_1", 163)]) == _mate_outcome(
            bf.mate, by_key[("q_edge_mpos_plus_1", 163)]
        )

        for rec in bf.fetch("22"):
            assert _mate_outcome(pool.mate, rec) == _mate_outcome(bf.mate, rec)
        assert pool.fallback_mate_calls == 0

    # End-to-end check: collect_reads_snv drops q_sec_first and q_supp_first via goodread(mate), keeping only q_clean_ctrl
    reads_a, _ = u_rc.collect_reads_snv(
        str(bam_p),
        {"chrom": "22", "start": pos_dnm_a, "end": pos_dnm_a + 1},
        [],
        "A",
        "G",
        None,
        True,
        600.0,
        1000,
        3,
        1,
        20,
        150,
        5,
    )
    assert {r.query_name for r in reads_a["alt"]} == {"q_clean_ctrl"}

    reads_b, _ = u_rc.collect_reads_snv(
        str(bam_p),
        {"chrom": "22", "start": pos_dnm_b, "end": pos_dnm_b + 1},
        [],
        "A",
        "G",
        None,
        True,
        600.0,
        1000,
        3,
        1,
        20,
        150,
        5,
    )
    assert reads_b["alt"] == []


def test_pooled_window_long_cigar_duplicate_record_dedup_fixture(tmp_path):
    bam_p = tmp_path / "long_cigar_dedup.bam"
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 20000}]}
    )

    records = [
        # Spliced 100M5000N100M read spanning [1000, 6200) across both disjoint windows [500, 2000) and [5500, 7000)
        _make_segment(hdr, "q_long_skip", 99, 1000, ((0, 100), (3, 5000), (0, 100)), mpos=6300, seq="A" * 200),
        # Long-deletion 80M5000D70M read spanning [1050, 6200) across both disjoint windows
        _make_segment(hdr, "q_long_del", 99, 1050, ((0, 80), (2, 5000), (0, 70)), mpos=1400, seq="C" * 150),
        _make_segment(hdr, "q_long_del", 147, 1400, ((0, 150),), mpos=1050, seq="G" * 150),
        # Two identical records in the SAME window (optical/PCR dup pair) to verify mate-bucket dedup
        _make_segment(hdr, "q_same_win_dup", 99, 1200, ((0, 150),), mpos=1500),
        _make_segment(hdr, "q_same_win_dup", 99, 1200, ((0, 150),), mpos=1500),
        _make_segment(hdr, "q_same_win_dup", 147, 1500, ((0, 150),), mpos=1200),
        # Mate of q_long_skip in second window [5500, 7000)
        _make_segment(hdr, "q_long_skip", 147, 6300, ((0, 150),), mpos=1000, seq="T" * 150),
    ]
    records.sort(key=lambda r: r.reference_start)

    with pysam.AlignmentFile(str(bam_p), "wb", header=hdr) as out:
        for rec in records:
            out.write(rec)
    pysam.index(str(bam_p))

    with pysam.AlignmentFile(str(bam_p), "rb") as bf:
        # Confirm raw pysam fetch yields both long-CIGAR reads in BOTH windows
        w0_names = [r.query_name for r in bf.fetch("22", 500, 2000)]
        w1_names = [r.query_name for r in bf.fetch("22", 5500, 7000)]
        assert "q_long_skip" in w0_names and "q_long_skip" in w1_names
        assert "q_long_del" in w0_names and "q_long_del" in w1_names

        pool = ReadWindowPool.from_intervals(bf, "22", [(500, 2000), (5500, 7000)], pad=0)
        assert len(pool.windows) == 2

        # Mate buckets deduplicate by (flag, reference_id, reference_start, cigarstring)
        assert len(pool.records_by_qname_bit[("q_long_skip", 0x40)]) == 1
        assert len(pool.records_by_qname_bit[("q_long_del", 0x40)]) == 1
        assert len(pool.records_by_qname_bit[("q_same_win_dup", 0x40)]) == 1

        # Sub-interval replay in both windows matches bamfile.fetch record-for-record in BAM order
        for sub_s, sub_e in [(950, 1300), (1150, 1250), (5800, 6500), (6199, 6201)]:
            got = [(r.query_name, r.flag, r.reference_start, r.cigarstring) for r in pool.fetch("22", sub_s, sub_e)]
            exp = [(r.query_name, r.flag, r.reference_start, r.cigarstring) for r in bf.fetch("22", sub_s, sub_e)]
            assert got == exp

        # Record-by-record mate() agreement with zero fallback seeks
        for rec in bf.fetch("22"):
            assert _mate_outcome(pool.mate, rec) == _mate_outcome(bf.mate, rec)
        assert pool.fallback_mate_calls == 0


def test_pooled_mate_agrees_record_by_record_on_na12878_bam():
    bam_path = REPO_ROOT / "test/data/NA12878.bam"
    with pysam.AlignmentFile(str(bam_path), "rb") as bf:
        # 1) Full-contig pool covering all 969,535 reads (including all 1,653 placed-unmapped records)
        chr22_len = bf.lengths[bf.get_tid("22")]
        full_pool = ReadWindowPool.from_intervals(bf, "22", [(0, chr22_len)], pad=0)

        by_qname = defaultdict(list)
        unmapped_qnames = set()
        for r in full_pool._reads:
            by_qname[r.query_name].append(r)
            if r.is_unmapped:
                unmapped_qnames.add(r.query_name)

        assert sum(1 for r in full_pool._reads if r.is_unmapped) == 1653

        # Check every placed-unmapped record and its peer(s), plus known tricky supplementary/gap qnames
        must_check_qnames = set(unmapped_qnames) | {
            "E00334:153:HNYCJCCXX:7:2210:21531:17588",
            "E00334:153:HNYCJCCXX:1:2120:17706:58637",
            "ST-E00297:174:HNW5WCCXX:6:1113:19644:53381",
            "E00286:178:HNWF2CCXX:4:2209:16478:5950",
            "E00286:178:HNWF2CCXX:3:2203:26920:60325",
            "ST-E00297:174:HNW5WCCXX:6:1221:7212:39264",
        }
        checked_records = []
        for qn in sorted(must_check_qnames):
            checked_records.extend(by_qname[qn])
        # Plus a uniform stride across the BAM
        checked_records.extend(full_pool._reads[::500])

        tid_22 = bf.get_tid("22")
        same_contig_fallbacks = 0
        other_contig_fallbacks = 0
        for rec in checked_records:
            before = full_pool.fallback_mate_calls
            assert _mate_outcome(full_pool.mate, rec) == _mate_outcome(bf.mate, rec)
            delta = full_pool.fallback_mate_calls - before
            if rec.next_reference_id == tid_22:
                same_contig_fallbacks += delta
            else:
                other_contig_fallbacks += delta
        assert same_contig_fallbacks == 0
        assert other_contig_fallbacks == full_pool.fallback_mate_calls

        # 2) Realistic multi-window padded pool across SNV, SV, and island-edge regions
        local_pool = ReadWindowPool.from_intervals(
            bf,
            "22",
            [
                (16251800, 16251810),  # placed-unmapped locus + island edge
                (17770349, 17770350),  # SV left breakpoint
                (17779108, 17779109),  # SV right breakpoint
                (18844941, 18844942),  # SNV locus
                (19189960, 19189962),  # supplementary-ending-at-mpos+1 locus
            ],
            pad=1500,
        )
        sample_local = local_pool._reads[::10] + by_qname["E00334:153:HNYCJCCXX:7:2210:21531:17588"]
        for rec in sample_local:
            assert _mate_outcome(local_pool.mate, rec) == _mate_outcome(bf.mate, rec)


def _measure_s1_run(dnm_vcf: Path) -> dict:
    counts = {
        "alignment_file_opens": 0,
        "sites_vcf_opens": 0,
        "bam_fetch_calls": 0,
        "bam_mate_calls": 0,
        "insert_size_scans": 0,
        "snv_calls": 0,
        "sv_calls": 0,
        "per_snv_fetch_violations": [],
        "per_sv_fetch_violations": [],
    }
    orig_af = pysam.AlignmentFile
    orig_vcf = cyvcf2.VCF
    orig_est = u_rc.estimate_concordant_insert_len
    orig_snv = u_rc.collect_reads_snv
    orig_sv = u_rc.collect_reads_sv

    class CountingAF:
        def __init__(self, *args, **kwargs):
            counts["alignment_file_opens"] += 1
            self._inner = orig_af(*args, **kwargs)

        def fetch(self, *args, **kwargs):
            counts["bam_fetch_calls"] += 1
            return self._inner.fetch(*args, **kwargs)

        def mate(self, *args, **kwargs):
            counts["bam_mate_calls"] += 1
            return self._inner.mate(*args, **kwargs)

        def __iter__(self):
            return iter(self._inner)

        def __enter__(self):
            self._inner.__enter__()
            return self

        def __exit__(self, *exc):
            return self._inner.__exit__(*exc)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    def counting_vcf(path, *args, **kwargs):
        if Path(str(path)).name == "trio_snvs_chr22.vcf.gz":
            counts["sites_vcf_opens"] += 1
        return orig_vcf(path, *args, **kwargs)

    def counting_est(*args, **kwargs):
        counts["insert_size_scans"] += 1
        return orig_est(*args, **kwargs)

    def wrapped_snv(bam_name, region, het_sites, *args, **kwargs):
        before = counts["bam_fetch_calls"]
        res, upper = orig_snv(bam_name, region, het_sites, *args, **kwargs)
        used = counts["bam_fetch_calls"] - before
        cfg = kwargs.get("config")
        rlen = cfg.readlen if cfg is not None else args[8]
        no_ext = cfg.no_extended if cfg is not None else args[3]
        pad = max(0, int(upper) + 2 * int(rlen))
        het_iv = (
            [clamp_bam_interval(h["pos"], h["pos"] + 1) for h in het_sites]
            if (not no_ext and het_sites)
            else []
        )
        n_het_clusters = len(merge_bam_windows(het_iv, pad=pad))
        counts["snv_calls"] += 1
        if used > 1 + n_het_clusters:
            counts["per_snv_fetch_violations"].append((region, used, n_het_clusters))
        return res, upper

    def wrapped_sv(bam_name, region, het_sites, *args, **kwargs):
        before = counts["bam_fetch_calls"]
        res, upper = orig_sv(bam_name, region, het_sites, *args, **kwargs)
        used = counts["bam_fetch_calls"] - before
        cfg = kwargs.get("config")
        rlen = cfg.readlen if cfg is not None else args[7]
        no_ext = cfg.no_extended if cfg is not None else args[1]
        pad = max(0, int(upper) + 2 * int(rlen))
        het_iv = (
            [clamp_bam_interval(h["pos"], h["pos"] + 1) for h in het_sites]
            if (not no_ext and het_sites)
            else []
        )
        n_het_clusters = len(merge_bam_windows(het_iv, pad=pad))
        counts["sv_calls"] += 1
        if used > 2 + n_het_clusters:
            counts["per_sv_fetch_violations"].append((region, used, n_het_clusters))
        return res, upper

    pysam.AlignmentFile = CountingAF
    cyvcf2.VCF = counting_vcf
    u_isf.VCF = counting_vcf
    u_unf.VCF = counting_vcf
    u_rc.estimate_concordant_insert_len = counting_est
    u_rc.collect_reads_snv = wrapped_snv
    u_snv.collect_reads_snv = wrapped_snv
    u_rc.collect_reads_sv = wrapped_sv
    u_sv.collect_reads_sv = wrapped_sv

    old_argv = sys.argv[:]
    try:
        with tempfile.NamedTemporaryFile(suffix=".bed") as tf:
            sys.argv = [
                "unfazed",
                "-d",
                str(dnm_vcf),
                "-s",
                str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
                "-p",
                str(REPO_ROOT / "test/data/trio.ped"),
                "-g",
                "37",
                "-t",
                "1",
                "-o",
                "bed",
                "--quiet",
                "--bam-pairs",
                f"NA12878:{REPO_ROOT / 'test/data/NA12878.bam'}",
                "--outfile",
                tf.name,
            ]
            u_main.main()
    finally:
        sys.argv = old_argv
        pysam.AlignmentFile = orig_af
        cyvcf2.VCF = orig_vcf
        u_isf.VCF = orig_vcf
        u_unf.VCF = orig_vcf
        u_rc.estimate_concordant_insert_len = orig_est
        u_rc.collect_reads_snv = orig_snv
        u_snv.collect_reads_snv = orig_snv
        u_rc.collect_reads_sv = orig_sv
        u_sv.collect_reads_sv = orig_sv

    return counts


def test_s1_io_operation_limits_in_repo_snv_and_sv():
    baseline = json.loads(
        (REPO_ROOT / "bench/results/v1.0.3_profile.json").read_text(encoding="utf-8")
    )
    legacy_snv_mate_calls = baseline["s1_io_and_cprofile_t1"]["snv_82"]["io_counts"]["bam_mate_calls"]
    legacy_sv_mate_calls = baseline["s1_io_and_cprofile_t1"]["sv_51"]["io_counts"]["bam_mate_calls"]

    snv_counts = _measure_s1_run(REPO_ROOT / "test/data/trio_hets_snvs_chr22.vcf.gz")
    assert snv_counts["alignment_file_opens"] == 1
    assert snv_counts["sites_vcf_opens"] <= 1
    assert snv_counts["insert_size_scans"] == 1
    assert snv_counts["snv_calls"] == 65
    assert snv_counts["per_snv_fetch_violations"] == []
    assert snv_counts["bam_mate_calls"] <= int(0.01 * legacy_snv_mate_calls)

    sv_counts = _measure_s1_run(REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz")
    assert sv_counts["alignment_file_opens"] == 1
    # SV runs 2 site-finding passes (CNV allele-balance + read-backed), <= 1 open per pass
    assert sv_counts["sites_vcf_opens"] <= 2
    assert sv_counts["insert_size_scans"] == 1
    assert sv_counts["sv_calls"] == 48
    assert sv_counts["per_sv_fetch_violations"] == []
    assert sv_counts["bam_mate_calls"] <= int(0.01 * legacy_sv_mate_calls)


def test_step4_raw_goldens_t1_t2_and_bench_artifact(tmp_path):
    manifest = json.loads(
        (REPO_ROOT / "test/golden/expected/capture_manifest.json").read_text(
            encoding="utf-8"
        )
    )
    raw_det = json.loads(
        (REPO_ROOT / "test/golden/expected/step2_raw_determinism.json").read_text(
            encoding="utf-8"
        )
    )
    cells_by_id = {c["id"]: c for c in manifest["cells"] if c.get("frozen")}
    raw_hash_by_id = {c["id"]: c["expected_raw_sha256"] for c in raw_det["cells"]}

    for cell_id in (
        "snv_vcf_to_bed_ambig",
        "snv_vcf_to_vcf_ambig",
        "sv_vcf_to_bed_ambig",
        "sv_vcf_to_vcf_ambig",
    ):
        cell = cells_by_id[cell_id]
        exp_hash = raw_hash_by_id[cell_id]
        for threads in (1, 2):
            out_path = tmp_path / f"{cell_id}_t{threads}.out"
            cmd = (
                [sys.executable, "-m", "unfazed"]
                + list(cell["args"])
                + ["-t", str(threads), "--outfile", str(out_path)]
            )
            subprocess.run(
                cmd, cwd=str(REPO_ROOT), check=True, capture_output=True, text=True
            )
            assert hashlib.sha256(out_path.read_bytes()).hexdigest() == exp_hash

    bench_path = REPO_ROOT / "bench/results/step4_read_io_bench.json"
    assert bench_path.exists(), f"Missing Step 4 benchmark artifact: {bench_path}"
    bench = json.loads(bench_path.read_text(encoding="utf-8"))
    assert bench["s1_io_counts_t1"]["snv_82"]["alignment_file_opens"] == 1
    assert bench["s1_io_counts_t1"]["snv_82"]["bam_mate_calls"] <= 342
    assert bench["s1_io_counts_t1"]["sv_51"]["alignment_file_opens"] == 1
    assert bench["s1_io_counts_t1"]["sv_51"]["bam_mate_calls"] <= 600
    assert bench["synthetic_cohorts"]["snv_1230_600samples"]["cpu_speedup_vs_v1_0_3_t1"] >= 3.0
    assert bench["synthetic_cohorts"]["sv_1020_t1_full"]["equals_step3_raw_sha256"] is True
