"""Unit tests for Step 5 (A1 & A3): wrong-call and lost-call defect fixes.

Every expected oracle in this file is derived independently outside ``unfazed``:
  - A3.1: NCBI GRC PAR1/PAR2 boundaries (±1 bp and spanning SVs) on GRCh37 & GRCh38 X/Y.
  - A3.2: Male non-PAR X/Y SV autophasing (return True, skip merge, UET=6 / SEX-CHROM).
  - A3.3: Complete 4x4 summarize_record state-machine matrix, union UOPS on UET=2, float ratio.
  - A3.4: Genotype (GT) preservation (diploid HET rewritten; haploid 1 & diploid 1/1 kept) + ##unfazedDeps=.
  - A3.5: Discrete parental-genotype DUP matrix ({HOM_REF,HOM_ALT}, {HET,HOM_REF}, {HET,HOM_ALT}).
  - A3.6: VCF (ref, alt) record-key collision disambiguation, duplicate BED keys, exact-start BED lookup.
  - A3.7: INDEL BED convention (start = variant.start, end = start + len(REF)), full-span [start, end)
          self-exclusion for >=20 bp INDELs, .bed.gz text-mode input, and unsupported BED SV types.
  - A1:   Tune-block truth evaluation check_a1_gate(Step 5, v1.0.3) and audited golden diff verification.
"""

import gzip
import json
from pathlib import Path
import sys
from typing import Dict, List, Optional, Set, Tuple

from cyvcf2 import VCF
import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from bench.truth.eval_truth import GATED_STRATA, check_a1_gate
from unfazed.__main__ import setup_args
import unfazed.informative_site_finder as u_isf
import unfazed.snv_phaser as u_snv
import unfazed.sv_phaser as u_sv
from unfazed.unfazed import (
    read_vars_bed,
    read_vars_bedzip,
    read_vars_vcf,
    summarize_record,
    unfazed,
    write_vcf_output,
)
from unfazed.utils import (
    DEFAULT_FIXES,
    DEFAULT_HEURISTICS,
    HET,
    HOM_ALT,
    HOM_REF,
    PhasingConfig,
    SkipRecorder,
    build_record_key,
    is_autophaseable,
)


# ---------------------------------------------------------------------------
# Independent external GRC PAR specifications (1-based closed VCF coordinates
# and chromosome lengths from NCBI Assembly GRCh37.p13 and GRCh38.p14).
# ---------------------------------------------------------------------------
GRC_SPEC_1BASED_CLOSED = {
    "37": {
        "x": {"len": 155_270_560, "par1": (60_001, 2_699_520), "par2": (154_931_044, 155_260_560)},
        "y": {"len": 59_373_566, "par1": (10_001, 2_649_520), "par2": (59_034_050, 59_363_566)},
    },
    "38": {
        "x": {"len": 156_040_895, "par1": (10_001, 2_781_479), "par2": (155_701_383, 156_030_895)},
        "y": {"len": 57_227_415, "par1": (10_001, 2_781_479), "par2": (56_887_903, 57_217_415)},
    },
}


def _external_is_autophaseable(
    chrom: str, start0: int, end0: int, is_male: bool, build: str
) -> bool:
    """Independent reference oracle for male non-PAR X/Y autophasing."""
    if not is_male or build not in GRC_SPEC_1BASED_CLOSED:
        return False
    c = chrom[3:].lower() if chrom.lower().startswith("chr") else chrom.lower()
    if c not in ("x", "y"):
        return False
    spec = GRC_SPEC_1BASED_CLOSED[build][c]
    for p1_start, p1_end in (spec["par1"], spec["par2"]):
        par0_start = p1_start - 1
        par0_end = p1_end
        if start0 < par0_end and end0 > par0_start:
            return False
    return True


def _make_pair(
    hdr: pysam.AlignmentHeader,
    qname: str,
    tid: int,
    r1_pos: int,
    r1_cigar: List[Tuple[int, int]],
    r1_seq: str,
    r2_pos: int,
    r2_cigar: List[Tuple[int, int]],
    r2_seq: str,
) -> List[pysam.AlignedSegment]:
    r1_ref_len = sum(l for op, l in r1_cigar if op in (0, 2, 3, 7, 8))
    r2_ref_len = sum(l for op, l in r2_cigar if op in (0, 2, 3, 7, 8))
    left = min(r1_pos, r2_pos)
    right = max(r1_pos + r1_ref_len, r2_pos + r2_ref_len)
    span = right - left

    r1 = pysam.AlignedSegment(hdr)
    r1.query_name = qname
    r1.flag = 99  # paired, proper_pair, mate_reverse, read1
    r1.reference_id = tid
    r1.reference_start = r1_pos
    r1.mapping_quality = 60
    r1.cigartuples = r1_cigar
    r1.query_sequence = r1_seq
    r1.query_qualities = pysam.qualitystring_to_array("I" * len(r1_seq))
    r1.next_reference_id = tid
    r1.next_reference_start = r2_pos
    r1.template_length = span if r1_pos <= r2_pos else -span

    r2 = pysam.AlignedSegment(hdr)
    r2.query_name = qname
    r2.flag = 147  # paired, proper_pair, reverse, read2
    r2.reference_id = tid
    r2.reference_start = r2_pos
    r2.mapping_quality = 60
    r2.cigartuples = r2_cigar
    r2.query_sequence = r2_seq
    r2.query_qualities = pysam.qualitystring_to_array("I" * len(r2_seq))
    r2.next_reference_id = tid
    r2.next_reference_start = r1_pos
    r2.template_length = -r1.template_length
    return [r1, r2]


def _write_indexed_vcf(path_gz: Path, text: str) -> str:
    raw = path_gz.with_suffix("")
    raw.write_text(text, encoding="utf-8")
    pysam.tabix_compress(str(raw), str(path_gz), force=True)
    pysam.tabix_index(str(path_gz), preset="vcf", force=True)
    return str(path_gz)


# ===========================================================================
# A3.1 — PAR ±1 bp boundaries and spanning SVs across GRCh37 & GRCh38 X/Y
# ===========================================================================
def test_par_boundaries_grch37_and_grch38_and_spanning_svs():
    # Sanity-check our independent GRC constants against telomere geometry:
    # PAR2 ends exactly 10,000 bp before the q-arm chromosome end in every build/sex chrom,
    # and PAR1 has identical length on X and Y within each build.
    for b, chroms in GRC_SPEC_1BASED_CLOSED.items():
        x_p1_len = chroms["x"]["par1"][1] - chroms["x"]["par1"][0] + 1
        y_p1_len = chroms["y"]["par1"][1] - chroms["y"]["par1"][0] + 1
        assert x_p1_len == y_p1_len, f"Build {b} PAR1 length mismatch"
        for c, info in chroms.items():
            assert info["len"] - info["par2"][1] == 10_000, f"Build {b} {c} PAR2 telomere offset != 10kb"

    ped = {
        "MALE_KID": {"kid": "MALE_KID", "dad": "DAD", "mom": "MOM", "sex": 1},
        "FEM_KID": {"kid": "FEM_KID", "dad": "DAD", "mom": "MOM", "sex": 2},
    }
    cfg_on = PhasingConfig()
    assert all(cfg_on.fix_enabled(k) for k in DEFAULT_FIXES)
    assert dict(cfg_on.heuristics) == DEFAULT_HEURISTICS  # PAR logic uses no heuristic switch

    for build, chroms in GRC_SPEC_1BASED_CLOSED.items():
        for base_c, info in chroms.items():
            for chrom_label in (base_c.upper(), f"chr{base_c.upper()}", base_c):
                for par_name in ("par1", "par2"):
                    p0_start = info[par_name][0] - 1
                    p0_end = info[par_name][1]

                    # Point variants at exact +-1 bp 0-based boundaries around PAR start & end
                    boundary_points = [
                        (p0_start - 1, p0_start, True),   # 1 bp upstream of PAR -> autophaseable
                        (p0_start, p0_start + 1, False),  # first base inside PAR -> blocked
                        (p0_end - 1, p0_end, False),      # last base inside PAR -> blocked
                        (p0_end, p0_end + 1, True),       # 1 bp downstream of PAR -> autophaseable
                    ]
                    # SVs touching, straddling, or strictly flanking the PAR interval
                    sv_intervals = [
                        (p0_start - 500, p0_start, True),        # ends right at PAR start (disjoint)
                        (p0_start - 500, p0_start + 1, False),   # 1 bp overlap into PAR start
                        (p0_end - 1, p0_end + 500, False),       # 1 bp overlap into PAR end
                        (p0_end, p0_end + 500, True),            # starts right at PAR end (disjoint)
                        (p0_start - 500, p0_end + 500, False),   # completely spans PAR
                    ]

                    for s0, e0, want in boundary_points + sv_intervals:
                        assert _external_is_autophaseable(chrom_label, s0, e0, True, build) is want
                        dnm_m = {"chrom": chrom_label, "start": s0, "end": e0, "kid": "MALE_KID", "vartype": "DEL"}
                        assert is_autophaseable(dnm_m, ped, build, fix_par=True) is want
                        assert u_isf.autophaseable(dnm_m, ped, build, config=cfg_on) is want

                        rec_snv: Dict = {}
                        assert u_snv.autophase(
                            dict(dnm_m, vartype="POINT"), ped, rec_snv, "DAD", "MOM", build, config=cfg_on
                        ) is want
                        assert bool(rec_snv) is want

                        rec_sv: Dict = {}
                        assert u_sv.autophase(
                            dnm_m, ped, rec_sv, "DAD", "MOM", build, config=cfg_on
                        ) is want
                        assert bool(rec_sv) is want

                        # Female kid and build='na' are never autophaseable
                        dnm_f = dict(dnm_m, kid="FEM_KID")
                        assert is_autophaseable(dnm_f, ped, build, fix_par=True) is False
                        assert is_autophaseable(dnm_m, ped, "na", fix_par=True) is False

    # Regression check on the exact swapped-build zones from Audit A.1:
    # 1) GRCh37 chrX pos 30,000 is non-PAR on GRCh37 (PAR1 starts at 60,000),
    #    but v1.0.3 used GRCh38's 10,001..2,781,479 table and falsely blocked it.
    dnm_b37_x30k = {"chrom": "X", "start": 30_000, "end": 30_001, "kid": "MALE_KID", "vartype": "POINT"}
    assert is_autophaseable(dnm_b37_x30k, ped, "37", fix_par=True) is True
    assert is_autophaseable(dnm_b37_x30k, ped, "37", fix_par=False) is False

    # 2) GRCh38 chrX pos 2,750,000 is INSIDE GRCh38 PAR1 (ends at 2,781,479),
    #    but v1.0.3 used GRCh37's 2,699,520 end and falsely autophased it to MOM!
    dnm_b38_par = {"chrom": "chrX", "start": 2_750_000, "end": 2_750_001, "kid": "MALE_KID", "vartype": "POINT"}
    assert is_autophaseable(dnm_b38_par, ped, "38", fix_par=True) is False
    assert is_autophaseable(dnm_b38_par, ped, "38", fix_par=False) is True


# ===========================================================================
# A3.2 — Male non-PAR X/Y SV autophasing end-to-end (VCF & BED)
# ===========================================================================
def test_male_xy_sv_autophasing_vcf_and_bed(tmp_path):
    # Dummy BAM & sites VCF carry ONLY contig '22' — proving autophased X/Y SVs
    # return True in sv_phaser.autophase, skip BAM/sites sweeps, and skip the
    # cnv+read merge so evidence_type stays 'SEX-CHROM' (UET=6) instead of 'SEX-CHROM,SEX-CHROM'.
    bam_path = str(REPO_ROOT / "test/data/NA12878.bam")
    sites_path = str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz")

    ped_path = tmp_path / "xy_sv.ped"
    ped_path.write_text(
        "FAM1\tSON\tFATHER\tMOTHER\t1\n"
        "FAM1\tDAUGHTER\tFATHER\tMOTHER\t2\n",
        encoding="utf-8",
    )

    sv_vcf_text = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chrX,length=155270560>\n"
        "##contig=<ID=chrY,length=59373566>\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSON\tDAUGHTER\tFATHER\tMOTHER\n"
        # 0) Male chrX DEL overlapping GRCh37 PAR1 [60000, 2699520): [59500, 60500) -> blocked from autophase!
        "chrX\t59501\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=60500\tGT\t0/1\t0/0\t0/0\t0/0\n"
        # 1) Male non-PAR chrX DEL (diploid-called 0/1 in SON, 0/1 in DAUGHTER): SON -> 0|1 (MOM), UOPS=1, UET=6; DAUGHTER -> unphased
        "chrX\t5000000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=5005000\tGT\t0/1\t0/1\t0/0\t0/0\n"
        # 2) Male non-PAR chrX DUP (haploid GT '1' in SON): SON GT stays '1', UOPS=1, UET=6
        "chrX\t6000000\t.\tN\t<DUP>\t99\tPASS\tSVTYPE=DUP;END=6010000\tGT\t1\t0/0\t0/0\t0/0\n"
        # 3) Male non-PAR chrX INV (0/1 in SON): SON -> 0|1 (MOM), UOPS=1, UET=6
        "chrX\t7000000\t.\tN\t<INV>\t99\tPASS\tSVTYPE=INV;END=7002000\tGT\t0/1\t0/0\t0/0\t0/0\n"
        # 4) Male non-PAR chrY DEL (0/1 in SON): SON -> 1|0 (DAD), UOPS=1, UET=6
        "chrY\t5000000\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=5004000\tGT\t0/1\t0/0\t0/0\t0/0\n"
    )
    sv_vcf_gz = _write_indexed_vcf(tmp_path / "xy_svs.vcf.gz", sv_vcf_text)

    out_vcf = tmp_path / "xy_phased.vcf"
    out_bed = tmp_path / "xy_phased.bed"
    common = dict(
        dnms=sv_vcf_gz,
        sites=sites_path,
        ped=str(ped_path),
        bam_pairs=[("SON", bam_path), ("DAUGHTER", bam_path)],
        build="37",
        threads=2,
        quiet=True,
    )
    unfazed(PhasingConfig(**common, output_type="vcf", outfile=str(out_vcf)))
    unfazed(PhasingConfig(**common, output_type="bed", verbose=True, outfile=str(out_bed)))

    # Check BED output: exactly the 4 non-PAR male SVs appear, all SEX-CHROM with evidence_count=1
    bed_rows = [l.split("\t") for l in out_bed.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    assert [(r[0], int(r[1]), int(r[2]), r[3], r[4], r[5], r[6], int(r[7]), r[8], r[9]) for r in bed_rows] == [
        ("chrX", 4999999, 5005000, "DEL", "SON", "MOTHER", "FATHER", 1, "SEX-CHROM", "NA"),
        ("chrX", 5999999, 6010000, "DUP", "SON", "MOTHER", "FATHER", 1, "SEX-CHROM", "NA"),
        ("chrX", 6999999, 7002000, "INV", "SON", "MOTHER", "FATHER", 1, "SEX-CHROM", "NA"),
        ("chrY", 4999999, 5004000, "DEL", "SON", "FATHER", "MOTHER", 1, "SEX-CHROM", "NA"),
    ]

    # Check VCF output: GTs, UOPS, and UET=6
    v = VCF(str(out_vcf))
    recs = list(v)
    v.close()
    assert len(recs) == 5
    son_col = 0
    dau_col = 1
    # Row 0: chrX PAR1-spanning DEL -> unphased 0/1:-1:-1
    assert str(recs[0]).split("\t")[9 + son_col] == "0/1:-1:-1"
    # Row 1: chrX DEL -> SON 0|1, UOPS=1, UET=6; DAUGHTER 0/1, -1, -1
    assert str(recs[1]).split("\t")[9 + son_col] == "0|1:1:6"
    assert str(recs[1]).split("\t")[9 + dau_col] == "0/1:-1:-1"
    # Row 2: chrX DUP haploid '1' -> preserved as '1:1:6' (no IndexError!)
    assert str(recs[2]).split("\t")[9 + son_col] == "1:1:6"
    # Row 3: chrX INV -> SON 0|1:1:6
    assert str(recs[3]).split("\t")[9 + son_col] == "0|1:1:6"
    # Row 4: chrY DEL -> SON 1|0:1:6 (paternal!)
    assert str(recs[4]).split("\t")[9 + son_col] == "1|0:1:6"


# ===========================================================================
# A3.3 — Complete 4x4 summarize_record matrix + union UOPS + float ratio
# ===========================================================================
def test_summarize_record_full_4x4_matrix_and_float_ratio(tmp_path):
    # Construct canonical RB and AB inputs for each state in {NONE, DAD, MOM, AMBIG}.
    # Notice DAD/MOM states overlap site '200' between RB ('100','200') and AB ('200','300','400'),
    # and duplicate read 'r_dup' in RB reads so UET=2 deduplication & union UOPS=4 are tested directly!
    rb_cases = {
        "NONE": ([], [], [], []),
        "DAD": (["200", "100"], [], ["r_dup", "r_dad2", "r_dup"], []),
        "MOM": ([], ["200", "100"], [], ["r_dup", "r_mom2", "r_dup"]),
        "AMBIG": (["110"], ["120"], ["r_ad1", "r_ad2"], ["r_am1"]),  # 2 vs 1 (< 10x) -> AMBIG
    }
    ab_cases = {
        "NONE": ([], []),
        "DAD": (["400", "200", "300"], []),
        "MOM": ([], ["400", "200", "300"]),
        "AMBIG": (["510", "520"], ["530"]),  # 2 vs 1 (< 10x) -> AMBIG
    }

    # Independent 16-cell specification derived directly from Design §5:
    # (origin, other, is_ambig, evidence_types, uet_code, expected_count, exp_orig_sites, exp_orig_reads, exp_other_sites, exp_other_reads)
    expected_matrix = {
        ("NONE", "NONE"): None,
        ("DAD", "NONE"): ("DAD", "MOM", False, ["READBACKED"], 0, 2, "100,200", "r_dad2,r_dup", "-", "-"),
        ("MOM", "NONE"): ("MOM", "DAD", False, ["READBACKED"], 0, 2, "100,200", "r_dup,r_mom2", "-", "-"),
        ("AMBIG", "NONE"): ("DAD|MOM", None, True, ["AMBIGUOUS_READBACKED"], 3, 3, "110", "r_ad1,r_ad2", "120", "r_am1"),
        ("NONE", "DAD"): ("DAD", "MOM", False, ["ALLELE-BALANCE"], 1, 3, "200,300,400", "-", "-", "-"),
        ("NONE", "MOM"): ("MOM", "DAD", False, ["ALLELE-BALANCE"], 1, 3, "200,300,400", "-", "-", "-"),
        ("NONE", "AMBIG"): ("DAD|MOM", None, True, ["AMBIGUOUS_ALLELE-BALANCE"], 4, 3, "510,520", "-", "530", "-"),
        # Agreement -> UET=2, union of {'100','200'} U {'200','300','400'} = 4 sites, deduped reads!
        ("DAD", "DAD"): ("DAD", "MOM", False, ["READBACKED", "ALLELE-BALANCE"], 2, 4, "100,200,300,400", "r_dad2,r_dup", "-", "-"),
        ("MOM", "MOM"): ("MOM", "DAD", False, ["READBACKED", "ALLELE-BALANCE"], 2, 4, "100,200,300,400", "r_dup,r_mom2", "-", "-"),
        # Unambiguous + ambiguous -> unambiguous modality ALONE with ONLY its own evidence!
        # Specifically note ("AMBIG", "MOM"): v1.0.3 forgot ambig=False here and dropped maternal AB calls!
        ("DAD", "AMBIG"): ("DAD", "MOM", False, ["READBACKED"], 0, 2, "100,200", "r_dad2,r_dup", "-", "-"),
        ("MOM", "AMBIG"): ("MOM", "DAD", False, ["READBACKED"], 0, 2, "100,200", "r_dup,r_mom2", "-", "-"),
        ("AMBIG", "DAD"): ("DAD", "MOM", False, ["ALLELE-BALANCE"], 1, 3, "200,300,400", "-", "-", "-"),
        ("AMBIG", "MOM"): ("MOM", "DAD", False, ["ALLELE-BALANCE"], 1, 3, "200,300,400", "-", "-", "-"),
        # Contradiction or dual-ambiguous -> AMBIGUOUS_BOTH (UET=5), origin DAD|MOM
        ("DAD", "MOM"): ("DAD|MOM", None, True, ["AMBIGUOUS_BOTH"], 5, 5, "100,200", "r_dad2,r_dup", "200,300,400", "-"),
        ("MOM", "DAD"): ("DAD|MOM", None, True, ["AMBIGUOUS_BOTH"], 5, 5, "200,300,400", "-", "100,200", "r_dup,r_mom2"),
        ("AMBIG", "AMBIG"): ("DAD|MOM", None, True, ["AMBIGUOUS_BOTH"], 5, 6, "110,510,520", "r_ad1,r_ad2", "120,530", "r_am1"),
    }
    assert len(expected_matrix) == 16

    cfg = PhasingConfig()
    vcf_rows = []
    phased_for_vcf = {}
    ordered_cells = list(expected_matrix.keys())

    for idx, (rb_s, ab_s) in enumerate(ordered_cells):
        pos0 = 10_000 + idx * 100
        end0 = pos0 + 50
        rb_ds, rb_ms, rb_dr, rb_mr = rb_cases[rb_s]
        ab_ds, ab_ms = ab_cases[ab_s]
        rec = {
            "region": {"chrom": "22", "start": pos0, "end": end0},
            "vartype": "DEL",
            "kid": "KID",
            "dad": "DAD",
            "mom": "MOM",
            "dad_sites": list(rb_ds),
            "mom_sites": list(rb_ms),
            "dad_reads": list(rb_dr),
            "mom_reads": list(rb_mr),
            "evidence_type": "readbacked,ALLELE-BALANCE",
            "cnv_dad_sites": list(ab_ds),
            "cnv_mom_sites": list(ab_ms),
            "cnv_evidence_type": "ALLELE-BALANCE",
        }
        exp = expected_matrix[(rb_s, ab_s)]
        got_no_ambig = summarize_record(rec, include_ambiguous=False, verbose=True, evidence_min_ratio=10.0, config=cfg)
        got_ambig = summarize_record(rec, include_ambiguous=True, verbose=True, evidence_min_ratio=10.0, config=cfg)

        if exp is None:
            assert got_no_ambig is None
            assert got_ambig is None
        else:
            orig, other, is_ambig, ev_types, _, ev_cnt, o_sites, o_reads, x_sites, x_reads = exp
            if is_ambig:
                assert got_no_ambig is None, f"Cell {(rb_s, ab_s)} must be hidden when include_ambiguous=False"
            else:
                assert got_no_ambig == got_ambig, f"Cell {(rb_s, ab_s)} must match regardless of include_ambiguous"
            assert got_ambig is not None
            assert got_ambig["origin_parent"] == orig
            assert got_ambig["other_parent"] == other
            assert got_ambig["evidence_types"] == ev_types
            assert got_ambig["evidence_count"] == ev_cnt
            assert got_ambig["origin_parent_sites"] == o_sites
            assert got_ambig["origin_parent_reads"] == o_reads
            assert got_ambig["other_parent_sites"] == x_sites
            assert got_ambig["other_parent_reads"] == x_reads

        key = build_record_key("22", pos0, end0, "KID", "DEL", ref="N", alt="<DEL>", fix_refalt=True)
        phased_for_vcf[key] = rec
        vcf_rows.append(
            f"22\t{pos0 + 1}\t.\tN\t<DEL>\t99\tPASS\tSVTYPE=DEL;END={end0}\tGT\t0/1\t0/0\t0/0\n"
        )

    # Verify write_vcf_output assigns exact GT, UOPS, and UET across all 16 cells
    in_vcf = tmp_path / "matrix16.vcf"
    out_vcf = tmp_path / "matrix16_out.vcf"
    in_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=100000>\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SVTYPE\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"END\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        + "".join(vcf_rows),
        encoding="utf-8",
    )
    write_vcf_output(str(in_vcf), phased_for_vcf, include_ambiguous=True, verbose=False, outfile=str(out_vcf), evidence_min_ratio=10.0, config=cfg)
    body = [l.split("\t")[9] for l in out_vcf.read_text(encoding="utf-8").splitlines() if not l.startswith("#")]
    for idx, (rb_s, ab_s) in enumerate(ordered_cells):
        exp = expected_matrix[(rb_s, ab_s)]
        if exp is None:
            assert body[idx] == "0/1:-1:-1"
        else:
            orig, _, is_ambig, _, uet_code, ev_cnt, *_ = exp
            want_gt = "0/1" if is_ambig else ("1|0" if orig == "DAD" else "0|1")
            assert body[idx] == f"{want_gt}:{ev_cnt}:{uet_code}", f"VCF mismatch on {(rb_s, ab_s)}"

    # Verify float --evidence-min-ratio CLI parsing and threshold boundary (5 vs 2 reads -> ratio 2.5)
    ns = setup_args().parse_args(
        ["-d", "d.vcf", "-s", "s.vcf.gz", "-p", "p.ped", "-g", "37", "--bam-pairs", "K:k.bam", "--evidence-min-ratio", "2.5"]
    )
    cfg_25 = PhasingConfig.from_args(ns)
    assert isinstance(cfg_25.evidence_min_ratio, float) and cfg_25.evidence_min_ratio == 2.5

    rec_5v2 = {
        "region": {"chrom": "22", "start": 500, "end": 501},
        "vartype": "POINT",
        "kid": "KID",
        "dad": "DAD",
        "mom": "MOM",
        "dad_sites": ["450"],
        "mom_sites": ["460"],
        "dad_reads": ["d1", "d2", "d3", "d4", "d5"],
        "mom_reads": ["m1", "m2"],
        "evidence_type": "readbacked",
        "cnv_dad_sites": [],
        "cnv_mom_sites": [],
        "cnv_evidence_type": "",
    }
    assert summarize_record(rec_5v2, False, False, 2.5, config=cfg_25)["evidence_types"] == ["READBACKED"]
    assert summarize_record(rec_5v2, False, False, 2.51, config=cfg_25) is None
    assert summarize_record(rec_5v2, True, False, 2.51, config=cfg_25)["evidence_types"] == ["AMBIGUOUS_READBACKED"]


# ===========================================================================
# A3.4 — Genotype (GT) preservation & ##unfazedDeps= header
# ===========================================================================
def test_vcf_gt_preservation_haploid_homalt_and_diploid_het(tmp_path):
    in_vcf = tmp_path / "gt_cases.vcf"
    out_vcf = tmp_path / "gt_cases_out.vcf"
    in_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=50000>\n"
        "##contig=<ID=X,length=155270560>\n"
        "##contig=<ID=Y,length=59373566>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        # 0) Diploid HET 0/1 phased to DAD -> rewritten to 1|0:2:0
        "22\t1001\t.\tA\tG\t99\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        # 1) Diploid HOM_ALT 1/1 phased to MOM -> GT preserved as 1/1 (NOT overwritten to 0|1!), UOPS=3, UET=0
        "22\t2001\t.\tC\tT\t99\tPASS\t.\tGT\t1/1\t0/0\t0/0\n"
        # 2) Haploid male X GT '1' autophased to MOM -> GT preserved as '1', UOPS=1, UET=6 (no IndexError!)
        "X\t5000001\t.\tG\tA\t99\tPASS\t.\tGT\t1\t0\t0/0\n"
        # 3) Haploid male Y GT '1' autophased to DAD -> GT preserved as '1', UOPS=1, UET=6
        "Y\t5000001\t.\tT\tC\t99\tPASS\t.\tGT\t1\t0\t0/0\n"
        # 4) Multiallelic VCF record ALT=G,T -> untouched 1/2:-1:-1
        "22\t3001\t.\tA\tG,T\t99\tPASS\t.\tGT\t1/2\t0/0\t0/0\n",
        encoding="utf-8",
    )

    def _rec(chrom, s0, e0, ev_type, dad_sites, mom_sites, dad_reads, mom_reads):
        return {
            "region": {"chrom": chrom, "start": s0, "end": e0},
            "vartype": "POINT",
            "kid": "KID",
            "dad": "DAD",
            "mom": "MOM",
            "dad_sites": dad_sites,
            "mom_sites": mom_sites,
            "dad_reads": dad_reads,
            "mom_reads": mom_reads,
            "evidence_type": ev_type,
            "cnv_dad_sites": [],
            "cnv_mom_sites": [],
            "cnv_evidence_type": "",
        }

    records = {
        build_record_key("22", 1000, 1001, "KID", "POINT", ref="A", alt="G"): _rec(
            "22", 1000, 1001, "readbacked", ["900", "950"], [], ["r1", "r2"], []
        ),
        build_record_key("22", 2000, 2001, "KID", "POINT", ref="C", alt="T"): _rec(
            "22", 2000, 2001, "readbacked", [], ["1900", "1920", "1950"], [], ["r3", "r4"]
        ),
        build_record_key("X", 5000000, 5000001, "KID", "POINT", ref="G", alt="A"): _rec(
            "X", 5000000, 5000001, "SEX-CHROM", "", "", [], []
        ),
        build_record_key("Y", 5000000, 5000001, "KID", "POINT", ref="T", alt="C"): _rec(
            "Y", 5000000, 5000001, "SEX-CHROM", "", "", [], []
        ),
    }

    write_vcf_output(str(in_vcf), records, False, False, str(out_vcf), 10.0, config=PhasingConfig())
    lines = out_vcf.read_text(encoding="utf-8").splitlines()
    deps_lines = [l for l in lines if l.startswith("##unfazedDeps=")]
    assert len(deps_lines) == 1
    assert "pysam=" in deps_lines[0] and "cyvcf2=" in deps_lines[0] and "numpy=" in deps_lines[0]

    kid_fields = [l.split("\t")[9] for l in lines if not l.startswith("#")]
    assert kid_fields == [
        "1|0:2:0",   # diploid HET -> phased
        "1/1:3:0",   # diploid HOM_ALT -> GT preserved as 1/1, UOPS/UET populated!
        "1:1:6",     # haploid X -> GT preserved as 1, UOPS=1, UET=6!
        "1:1:6",     # haploid Y -> GT preserved as 1, UOPS=1, UET=6!
        "1/2:-1:-1", # multiallelic -> untouched
    ]


# ===========================================================================
# A3.5 — Discrete parental-genotype DUP allele-balance matrix
# ===========================================================================
def _external_dup_expected_origin(
    dad_gt: int, mom_gt: int, kid_ab: float
) -> Optional[str]:
    """Independent biological oracle for de novo tandem duplication allele balance.

    Inside a single-copy tandem duplication (3 copies in kid: 2 from duplicating
    parent, 1 from other parent):
      - Parents (0/0, 1/1): kid is HET (AAB -> AB~0.33 -> 0/0 parent duplicated;
        ABB -> AB~0.67 -> 1/1 parent duplicated). Both directions informative!
      - Parents (0/1, 0/0): only ABB (AB >= 0.67) can arise from duplicating the
        0/1 parent's B allele; AAB (AB <= 0.33) is ambiguous because A exists in
        BOTH parents (either parent could have duplicated an A)!
      - Parents (0/1, 1/1): symmetrically, only AAB (AB <= 0.33) can arise from
        duplicating the 0/1 parent's A allele; ABB (AB >= 0.67) is ambiguous
        because B exists in BOTH parents!
    """
    if dad_gt == mom_gt:
        return None
    s = {dad_gt, mom_gt}
    if s == {HOM_REF, HOM_ALT}:
        if kid_ab >= 0.67:
            return "DAD" if dad_gt == HOM_ALT else "MOM"
        if kid_ab <= 0.33:
            return "DAD" if dad_gt == HOM_REF else "MOM"
        return None
    if s == {HET, HOM_REF}:
        if kid_ab >= 0.67:
            return "DAD" if dad_gt == HET else "MOM"
        return None
    if s == {HET, HOM_ALT}:
        if kid_ab <= 0.33:
            return "DAD" if dad_gt == HET else "MOM"
        return None
    return None


def test_dup_discrete_parental_genotype_matrix(tmp_path):
    gt_str_and_ad = {
        HOM_REF: ("0/0", "30,0"),
        HET: ("0/1", "15,15"),
        HOM_ALT: ("1/1", "0,30"),
    }
    kid_ab_cases = [
        (10, 30, 0.75),  # >= 0.67
        (20, 20, 0.50),  # balanced -> None
        (30, 10, 0.25),  # <= 0.33
    ]

    vcf_rows = []
    expected_by_pos0: Dict[int, str] = {}
    pos1 = 1100

    for dad_gt in (HOM_REF, HET, HOM_ALT):
        for mom_gt in (HOM_REF, HET, HOM_ALT):
            for kid_rd, kid_ad, kid_ab in kid_ab_cases:
                exp_parent = _external_dup_expected_origin(dad_gt, mom_gt, kid_ab)
                pos0 = pos1 - 1
                if exp_parent is not None:
                    expected_by_pos0[pos0] = exp_parent
                d_gt, d_ad = gt_str_and_ad[dad_gt]
                m_gt, m_ad = gt_str_and_ad[mom_gt]
                vcf_rows.append(
                    f"22\t{pos1}\t.\tA\tG\t99\tPASS\t.\tGT:AD:GQ\t"
                    f"0/1:{kid_rd},{kid_ad}:99\t{d_gt}:{d_ad}:99\t{m_gt}:{m_ad}:99\n"
                )
                pos1 += 10

    sites_gz = _write_indexed_vcf(
        tmp_path / "dup_matrix_sites.vcf.gz",
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=50000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        + "".join(vcf_rows),
    )

    ped = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": 2}}
    dup_dnm = [{"chrom": "22", "start": 1000, "end": 3000, "kid": "KID", "vartype": "DUP"}]
    cfg = PhasingConfig(sites=sites_gz, search_dist=0, threads=1, build="37")
    res = u_isf.find(
        dup_dnm, ped, sites_gz, 0, 1, "37", 1000, True,
        cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
        whole_region=True, config=cfg,
    )
    got_by_pos0 = {
        c["pos"]: c[c["kid_allele"]]
        for c in res[0]["candidate_sites"]
    }
    # Every single combination in the 3x3x3 = 27-row truth table matches the external oracle!
    assert len(expected_by_pos0) == 8  # 4 from {0/0,1/1}, 2 from {0/1,0/0}, 2 from {0/1,1/1}
    assert got_by_pos0 == expected_by_pos0


# ===========================================================================
# A3.6 — Decomposed VCF (ref, alt) key disambiguation, duplicate BED keys,
#         and exact-start BED lookup in --sites
# ===========================================================================
def test_decomposed_vcf_record_key_disambiguation_and_bed_exact_start_lookup(tmp_path):
    # Build synthetic BAM on contig '22' with:
    # - Baseline concordant pairs at 100..900 so concordant_upper_len ~ 200
    # - Locus 1 (0-based 4999, POS 5000, REF='C'):
    #     decomposed record 1: C>T linked on reads to paternal SNP at POS 4960 (0-based 4959, A>G, DAD=0/1, MOM=0/0)
    #     decomposed record 2: C>G linked on reads to maternal SNP at POS 4970 (0-based 4969, T>C, DAD=0/0, MOM=0/1)
    # - Locus 2 (0-based 6999, POS 7000, REF='A'):
    #     decomposed record 1: A>C linked on reads to paternal SNP at POS 6960 (0-based 6959, G>T, DAD=0/1, MOM=0/0)
    #     decomposed record 2: A>T with NO supporting reads -> must stay 0/1:-1:-1 without clobbering A>C!
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 20000}]}
    )
    segs: List[pysam.AlignedSegment] = []
    base_seq = "A" * 100
    for idx, tspan in enumerate((320, 340, 360, 350, 330)):
        p = 200 + idx * 30
        segs.extend(_make_pair(hdr, f"cal_{idx}", 0, p, [(0, 100)], base_seq, p + tspan - 100, [(0, 100)], base_seq))

    # Locus 1 (0-based 4999, POS 5000, REF='C'):
    # - dnm_ct spans [4940, 5040): covers upstream paternal SNP at 4959 ('G', offset 19) and DNM 'T' at 4999 (offset 59)
    # - dnm_cg spans [4980, 5080): covers DNM 'G' at 4999 (offset 19) and downstream maternal SNP at 5049 ('C', offset 69)
    s_ct = list("A" * 100)
    s_ct[19] = "G"
    s_ct[59] = "T"
    s_cg = list("A" * 100)
    s_cg[19] = "G"
    s_cg[69] = "C"
    for i in range(3):
        segs.extend(_make_pair(hdr, f"dnm_ct_{i}", 0, 4940, [(0, 100)], "".join(s_ct), 5160, [(0, 100)], base_seq))
        segs.extend(_make_pair(hdr, f"dnm_cg_{i}", 0, 4980, [(0, 100)], "".join(s_cg), 5200, [(0, 100)], base_seq))

    # Locus 2 reads spanning [6940, 7040): offset 19 -> 6959 (paternal G>T), offset 59 -> 6999 (DNM A>C)
    s_l2 = list("A" * 100)
    s_l2[19] = "T"
    s_l2[59] = "C"
    for i in range(3):
        segs.extend(_make_pair(hdr, f"dnm_ac_{i}", 0, 6940, [(0, 100)], "".join(s_l2), 7160, [(0, 100)], base_seq))

    # Locus 3 (0-based 8999, POS 9000, REF='G', ALT='C') for BED exact-start test:
    # Span [8940, 9040): offset 19 -> 8959 (paternal C>A), offset 59 -> 8999 (DNM G>C)
    s_l3 = list("A" * 100)
    s_l3[19] = "A"
    s_l3[59] = "C"
    for i in range(3):
        segs.extend(_make_pair(hdr, f"dnm_bed_{i}", 0, 8940, [(0, 100)], "".join(s_l3), 9160, [(0, 100)], base_seq))

    segs.sort(key=lambda r: r.reference_start)
    bam_p = tmp_path / "decomp.bam"
    with pysam.AlignmentFile(str(bam_p), "wb", header=hdr) as out_b:
        for r in segs:
            out_b.write(r)
    pysam.index(str(bam_p))

    ped_p = tmp_path / "decomp.ped"
    ped_p.write_text("F1\tKID\tDAD\tMOM\t2\n", encoding="utf-8")

    # --sites VCF includes:
    # - Informative SNPs at 4960 (DAD), 4970 (MOM), 6960 (DAD), 8960 (DAD)
    # - At Locus 3 (POS 9000, start0=8999):
    #     * An adjacent SNP at POS 8999 (start0=8998, 1 bp upstream — broke v1.0.3 get_refalt!)
    #     * An upstream deletion at POS 8995 REF=ACGTGA ALT=A spanning [8994, 9000) (overlaps POS 9000!)
    #     * A HOM_REF record at POS 9000 (0/0 in KID — ignored by fix-refalt!)
    #     * The true KID 0/1 DNM record at POS 9000 G>C!
    # - At POS 9500: KID is 0/0 (HOM_REF) -> BED DNM must skip with no_usable_dnm_genotype
    # - At POS 9600: KID is 0/1 on TWO decomposed records -> BED DNM must skip with multiallelic_dnm_genotype
    sites_gz = _write_indexed_vcf(
        tmp_path / "decomp_sites.vcf.gz",
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=20000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        "22\t4960\t.\tA\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n"
        "22\t5050\t.\tT\tC\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/1:15,15:99\n"
        "22\t6960\t.\tG\tT\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n"
        "22\t8960\t.\tC\tA\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n"
        "22\t8995\t.\tACGTGA\tA\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/0:30,0:99\n"
        "22\t8999\t.\tT\tA\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n"
        "22\t9000\t.\tG\tT\t99\tPASS\t.\tGT:AD:GQ\t0/0:30,0:99\t0/1:15,15:99\t0/0:30,0:99\n"
        "22\t9000\t.\tG\tC\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/0:30,0:99\n"
        "22\t9500\t.\tA\tG\t99\tPASS\t.\tGT:AD:GQ\t0/0:30,0:99\t0/1:15,15:99\t0/0:30,0:99\n"
        "22\t9600\t.\tC\tT\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/0:30,0:99\n"
        "22\t9600\t.\tC\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/0:30,0:99\n",
    )

    # 1) Decomposed VCF DNMs + multiallelic VCF DNM skip
    dnm_vcf_gz = _write_indexed_vcf(
        tmp_path / "decomp_dnms.vcf.gz",
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=20000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        "22\t5000\t.\tC\tT\t99\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        "22\t5000\t.\tC\tG\t99\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        "22\t7000\t.\tA\tC\t99\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        "22\t7000\t.\tA\tT\t99\tPASS\t.\tGT\t0/1\t0/0\t0/0\n"
        "22\t8000\t.\tG\tA,T\t99\tPASS\t.\tGT\t1/2\t0/0\t0/0\n",
    )
    out_vcf = tmp_path / "decomp_out.vcf"
    out_bed = tmp_path / "decomp_out.bed"
    unfazed(
        PhasingConfig(
            dnms=dnm_vcf_gz, sites=sites_gz, ped=str(ped_p), bam_pairs=[("KID", str(bam_p))],
            readlen=100, threads=2, output_type="vcf", quiet=True, outfile=str(out_vcf), build="37",
        )
    )
    unfazed(
        PhasingConfig(
            dnms=dnm_vcf_gz, sites=sites_gz, ped=str(ped_p), bam_pairs=[("KID", str(bam_p))],
            readlen=100, threads=2, output_type="bed", quiet=True, outfile=str(out_bed), build="37",
        )
    )

    vcf_body = [(l.split("\t")[1], l.split("\t")[3], l.split("\t")[4], l.split("\t")[9]) for l in out_vcf.read_text().splitlines() if not l.startswith("#")]
    assert vcf_body == [
        ("5000", "C", "T", "1|0:1:0"),   # C>T phased to DAD
        ("5000", "C", "G", "0|1:1:0"),   # C>G phased to MOM (not overwritten!)
        ("7000", "A", "C", "1|0:1:0"),   # A>C phased to DAD (not clobbered by unphased A>T!)
        ("7000", "A", "T", "0/1:-1:-1"), # A>T stays unphased
        ("8000", "G", "A,T", "1/2:-1:-1"),
    ]
    bed_body = [l.split("\t")[:9] for l in out_bed.read_text().splitlines() if not l.startswith("#")]
    # Key '22_4999_5000_KID_POINT_C_G' sorts before '22_4999_5000_KID_POINT_C_T' deterministically!
    assert bed_body == [
        ["22", "4999", "5000", "POINT", "KID", "MOM", "DAD", "1", "READBACKED"],
        ["22", "4999", "5000", "POINT", "KID", "DAD", "MOM", "1", "READBACKED"],
        ["22", "6999", "7000", "POINT", "KID", "DAD", "MOM", "1", "READBACKED"],
    ]

    # 2) BED exact-start lookup + duplicate_bed_key + no_usable_dnm_genotype + multiallelic_dnm_genotype
    bed_in = tmp_path / "lookup_and_dups.bed"
    bed_in.write_text(
        "#chrom\tstart\tend\tkid\tvartype\n"
        # Valid exact-start DNM at 8999 (POS 9000 G>C) despite POS 8999 SNP & POS 8995 spanning DEL!
        "22\t8999\t9000\tKID\tPOINT\n"
        # Duplicate BED key (two rows at 4999..5000) -> both skipped as duplicate_bed_key!
        "22\t4999\t5000\tKID\tPOINT\n"
        "22\t4999\t5000\tKID\tSNV\n"
        # Kid is 0/0 at POS 9500 (start0=9499) -> no_usable_dnm_genotype
        "22\t9499\t9500\tKID\tPOINT\n"
        # Kid is 0/1 on two decomposed rows at POS 9600 (start0=9599) -> multiallelic_dnm_genotype
        "22\t9599\t9600\tKID\tPOINT\n",
        encoding="utf-8",
    )
    bed_out = tmp_path / "lookup_out.bed"
    # Verify legacy get_refalt (fix-refalt=False) FAILS on 8999 due to adjacent POS 8999 + spanning DEL
    v_handle = VCF(sites_gz)
    try:
        _, legacy_alts = u_snv.get_refalt("22", 8999, v_handle, 0, fix_refalt=False)
        assert len(legacy_alts) > 1
        fixed_ref, fixed_alts = u_snv.get_refalt("22", 8999, v_handle, 0, fix_refalt=True)
        assert (fixed_ref, fixed_alts) == ("G", ["C"])
    finally:
        v_handle.close()

    import io
    from contextlib import redirect_stderr

    err_buf = io.StringIO()
    with redirect_stderr(err_buf):
        unfazed(
            PhasingConfig(
                dnms=str(bed_in), sites=sites_gz, ped=str(ped_p), bam_pairs=[("KID", str(bam_p))],
                readlen=100, threads=1, output_type="bed", quiet=False, outfile=str(bed_out), build="37",
            )
        )
    stderr_txt = err_buf.getvalue()
    assert "duplicate_bed_key=1" in stderr_txt
    assert "multiallelic_dnm_genotype=1" in stderr_txt
    assert "no_usable_dnm_genotype=1" in stderr_txt

    lookup_rows = [l.split("\t")[:9] for l in bed_out.read_text().splitlines() if not l.startswith("#")]
    assert lookup_rows == [
        # Note: POS 8999 (0-based 8998) and POS 8960 (0-based 8959) are both paternal informative SNPs on the alt read!
        ["22", "8999", "9000", "POINT", "KID", "DAD", "MOM", "2", "READBACKED"],
    ]


# ===========================================================================
# A3.7 — INDEL BED convention, full-span [start, end) self-exclusion (>=20 bp),
#         .bed.gz text-mode input, and unsupported BED SV types
# ===========================================================================
def test_indel_bed_convention_full_span_self_exclusion_and_bed_gz(tmp_path):
    # Synthetic BAM on contig '22' (readlen=150):
    # 1) Synthetic insertion at VCF POS=2001 (0-based start=2000), REF='A', ALT='ACGT'
    #    INDEL BED convention -> start = 2000, end = 2000 + len('A') = 2001.
    #    Alt read starts at 1950, CIGAR 51M3I96M (qlen=150, 3 'I' <= 5), linked to paternal SNP at POS=1970 (0-based 1969, A>G).
    # 2) Synthetic 25 bp deletion (>=20 bp!) at VCF POS=4001 (0-based start=4000), REF='A' + 'C'*24 (len=25), ALT='A'
    #    INDEL BED convention -> start = 4000, end = 4000 + len(REF) = 4025.
    #    Alt read starts at 3950, CIGAR 51M24D99M (qlen=150), linked to maternal SNP at POS=3970 (0-based 3969, T>G).
    #     ALSO place a spurious paternal-looking SNP INSIDE the 25 bp deletion at POS=4015 (0-based 4014):
    #    In v1.0.3 (end - start = 25 >= 20), 4014 was NOT self-excluded! Under fix-refalt, full [4000, 4025) is excluded!
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 30000}]}
    )
    segs: List[pysam.AlignedSegment] = []
    seq150 = "A" * 150
    for idx, tspan in enumerate((430, 450, 470, 440, 460)):
        p = 200 + idx * 40
        segs.extend(_make_pair(hdr, f"cal_i_{idx}", 0, p, [(0, 150)], seq150, p + tspan - 150, [(0, 150)], seq150))

    # Insertion alt reads: start=1950, 51M3I96M -> qpos 19 aligns to ref 1969 ('G'), qpos 50 aligns to ref 2000 ('A'), qpos 51..53 is 'CGT'
    ins_seq = list("A" * 150)
    ins_seq[19] = "G"
    ins_seq[50:54] = list("ACGT")
    for i in range(3):
        segs.extend(
            _make_pair(hdr, f"ins_alt_{i}", 0, 1950, [(0, 51), (1, 3), (0, 96)], "".join(ins_seq), 2250, [(0, 150)], seq150)
        )

    # 25 bp deletion alt reads: start=3950, 51M24D99M ->
    #   qpos 19 -> ref 3969 ('G', maternal), qpos 49 -> ref 3999 ('T', maternal left boundary),
    #   qpos 50 -> ref 4000 ('A'), ref 4001..4024 deleted (24D), qpos 51 -> ref 4025 ('G', maternal right boundary).
    del_seq = list("A" * 150)
    del_seq[19] = "G"
    del_seq[49] = "T"
    del_seq[51] = "G"
    for i in range(3):
        segs.extend(
            _make_pair(hdr, f"del25_alt_{i}", 0, 3950, [(0, 51), (2, 24), (0, 99)], "".join(del_seq), 4280, [(0, 150)], seq150)
        )

    segs.sort(key=lambda r: r.reference_start)
    bam_p = tmp_path / "indel_conv.bam"
    with pysam.AlignmentFile(str(bam_p), "wb", header=hdr) as out_b:
        for r in segs:
            out_b.write(r)
    pysam.index(str(bam_p))

    ped_p = tmp_path / "indel.ped"
    ped_p.write_text("F1\tKID\tDAD\tMOM\t2\n", encoding="utf-8")
    ped_dict = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": 2}}

    del_ref = "A" + "C" * 24
    assert len(del_ref) == 25
    sites_gz = _write_indexed_vcf(
        tmp_path / "indel_sites.vcf.gz",
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=30000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        # Paternal SNP for insertion (0-based 1969)
        "22\t1970\t.\tA\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n"
        # Insertion DNM record at POS=2001 (0-based start=2000)
        "22\t2001\t.\tA\tACGT\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/0:30,0:99\n"
        # Maternal SNP for 25 bp deletion (0-based 3969)
        "22\t3970\t.\tT\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/1:15,15:99\n"
        # Left boundary SNP at 0-based 3999 (POS=4000, 1 bp before [4000, 4025)) -> MUST BE KEPT
        "22\t4000\t.\tC\tT\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/1:15,15:99\n"
        # 25 bp deletion DNM record at POS=4001 (0-based start=4000, end=4025)
        f"22\t4001\t.\t{del_ref}\tA\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/0:30,0:99\n"
        # Interior artifactual SNP at 0-based 4014 (POS=4015, strictly inside [4000, 4025)) -> MUST BE EXCLUDED for INDEL!
        "22\t4015\t.\tA\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n"
        # Interior homozygous SNP at 0-based 4018 (POS=4019, KID=1/1) -> MUST BE KEPT for CNV DEL allele-balance!
        "22\t4019\t.\tG\tC\t99\tPASS\t.\tGT:AD:GQ\t1/1:0,20:99\t0/0:30,0:99\t0/1:15,15:99\n"
        # Right boundary SNP at 0-based 4025 (POS=4026, first base after [4000, 4025)) -> MUST BE KEPT
        "22\t4026\t.\tC\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/1:15,15:99\n",
    )

    # 1) Direct full-span self-exclusion check on 25 bp INDEL vs CNV DEL
    indel_target = [{"chrom": "22", "start": 4000, "end": 4025, "kid": "KID", "vartype": "INDEL"}]
    cfg_fixed = PhasingConfig(sites=sites_gz, search_dist=5000, threads=1, build="37")
    cfg_legacy = PhasingConfig(sites=sites_gz, search_dist=5000, threads=1, build="37", fixes={"fix-refalt": False})

    swept_fixed = u_isf.find(
        indel_target, ped_dict, sites_gz, 5000, 1, "37", 1000, True,
        cfg_fixed.ab_homref, cfg_fixed.ab_homalt, cfg_fixed.ab_het, cfg_fixed.min_gt_qual, cfg_fixed.min_depth,
        whole_region=False, config=cfg_fixed,
    )
    swept_legacy = u_isf.find(
        [{"chrom": "22", "start": 4000, "end": 4025, "kid": "KID", "vartype": "INDEL"}],
        ped_dict, sites_gz, 5000, 1, "37", 1000, True,
        cfg_legacy.ab_homref, cfg_legacy.ab_homalt, cfg_legacy.ab_het, cfg_legacy.min_gt_qual, cfg_legacy.min_depth,
        whole_region=False, config=cfg_legacy,
    )
    # Fixed excludes 4014 inside [4000, 4025), keeping 3969, 3999 (left boundary), and 4025 (right boundary)!
    assert [c["pos"] for c in swept_fixed[0]["candidate_sites"] if 3960 <= c["pos"] <= 4030] == [3969, 3999, 4025]
    assert [h["pos"] for h in swept_fixed[0]["het_sites"] if 3960 <= h["pos"] <= 4030] == [3969, 3999, 4025]
    # Legacy (<20 bp rule) leaked 4014!
    assert 4014 in [c["pos"] for c in swept_legacy[0]["candidate_sites"]]

    # Meanwhile, a DEL SV [3900, 4100) STILL retains interior site 4018 for CNV allele-balance phasing!
    cnv_sv = [{"chrom": "22", "start": 3900, "end": 4100, "kid": "KID", "vartype": "DEL"}]
    swept_cnv = u_isf.find(
        cnv_sv, ped_dict, sites_gz, 0, 1, "37", 1000, True,
        cfg_fixed.ab_homref, cfg_fixed.ab_homalt, cfg_fixed.ab_het, cfg_fixed.min_gt_qual, cfg_fixed.min_depth,
        whole_region=True, config=cfg_fixed,
    )
    assert [c["pos"] for c in swept_cnv[0]["candidate_sites"]] == [4018]

    # 2) End-to-end phasing from BOTH .bed and .bed.gz (including unsupported BED SV types INS/BND/MEI)
    bed_content = (
        "#chrom\tstart\tend\tkid\tvartype\n"
        "22\t2000\t2001\tKID\tINDEL\n"
        "22\t4000\t4025\tKID\tINDEL\n"
        "22\t5000\t5500\tKID\tINS\n"
        "22\t6000\t6001\tKID\tBND\n"
        "22\t7000\t7300\tKID\tMEI\n"
    )
    bed_plain = tmp_path / "indels.bed"
    bed_gz = tmp_path / "indels.bed.gz"
    bed_plain.write_text(bed_content, encoding="utf-8")
    with gzip.open(str(bed_gz), "wt", encoding="utf-8") as gz_fh:
        gz_fh.write(bed_content)

    # Direct reader parity between read_vars_bed and read_vars_bedzip ("rt" text mode)
    parsed_plain = list(read_vars_bed(str(bed_plain)))
    parsed_gz = list(read_vars_bedzip(str(bed_gz)))
    assert parsed_plain == parsed_gz
    assert sum(1 for r in parsed_gz if r["_unsupported_bed_vartype"]) == 3

    import io
    from contextlib import redirect_stderr

    out_plain = tmp_path / "out_plain.bed"
    out_gz = tmp_path / "out_gz.bed"
    err_buf = io.StringIO()
    with redirect_stderr(err_buf):
        unfazed(
            PhasingConfig(
                dnms=str(bed_gz), sites=sites_gz, ped=str(ped_p), bam_pairs=[("KID", str(bam_p))],
                readlen=150, threads=2, output_type="bed", quiet=False, outfile=str(out_gz), build="37",
            )
        )
    assert "unsupported_bed_vartype=3" in err_buf.getvalue()

    unfazed(
        PhasingConfig(
            dnms=str(bed_plain), sites=sites_gz, ped=str(ped_p), bam_pairs=[("KID", str(bam_p))],
            readlen=150, threads=1, output_type="bed", quiet=True, outfile=str(out_plain), build="37",
        )
    )
    assert out_gz.read_bytes() == out_plain.read_bytes()

    phased_rows = [l.split("\t")[:9] for l in out_gz.read_text().splitlines() if not l.startswith("#")]
    assert phased_rows == [
        # Insertion [2000, 2001) phased to DAD via 1969
        ["22", "2000", "2001", "POINT", "KID", "DAD", "MOM", "1", "READBACKED"],
        # 25 bp deletion [4000, 4025) phased to MOM via 3969 + 3999 + 4025 (interior 4014 cleanly self-excluded!)
        ["22", "4000", "4025", "POINT", "KID", "MOM", "DAD", "3", "READBACKED"],
    ]


# ===========================================================================
# A1 — Tune-block truth evaluation gate and audited row-by-row golden diff
# ===========================================================================
def test_step5_a1_gate_and_golden_diff_artifacts():
    v103_path = REPO_ROOT / "bench/results/v1.0.3_truth_full.json"
    step5_path = REPO_ROOT / "bench/results/step5_truth_full.json"
    step5_15x_path = REPO_ROOT / "bench/results/step5_truth_15x.json"
    diff_path = REPO_ROOT / "test/golden/expected/step5_golden_diff.json"

    assert step5_path.exists(), f"Missing Step 5 full-depth truth artifact: {step5_path}"
    assert step5_15x_path.exists(), f"Missing Step 5 15x truth artifact: {step5_15x_path}"
    assert diff_path.exists(), f"Missing Step 5 row-by-row golden diff artifact: {diff_path}"

    v103_eval = json.loads(v103_path.read_text(encoding="utf-8"))
    step5_eval = json.loads(step5_path.read_text(encoding="utf-8"))
    step5_15x = json.loads(step5_15x_path.read_text(encoding="utf-8"))

    # Hold-out blocks must remain strictly sealed in Step 5
    for ev in (step5_eval, step5_15x):
        assert ev["splits_computed"] == ["tune"]
        assert "holdout" not in ev["splits"]
        assert "holdout_unsealed" not in (ev.get("meta") or {})
        for st in GATED_STRATA:
            gs = ev["splits"]["tune"]["gated_strata"][st]
            assert len(gs["yield_wilson_95_ci"]) == 2
            assert len(gs["yield_block_bootstrap_95_ci"]) == 2
            assert len(gs["accuracy_wilson_95_ci"]) == 2
            assert len(gs["accuracy_block_bootstrap_95_ci"]) == 2

    gate = check_a1_gate(step5_eval, v103_eval, split="tune")
    assert gate["passed"] is True, f"Step 5 failed A1 gate on tune blocks: {gate}"
    assert gate["failures"] == []

    # Verify audited golden diff structure
    diff_doc = json.loads(diff_path.read_text(encoding="utf-8"))
    assert diff_doc["n_frozen_cells"] == 16
    assert diff_doc["all_cells_raw_deterministic_9runs"] is True
    assert diff_doc["all_cells_raw_equals_normalized"] is True
    assert len(diff_doc["cells"]) == 16
