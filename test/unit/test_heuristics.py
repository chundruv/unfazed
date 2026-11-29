"""Step 6: read-selection and heuristic switches.

Expected values are worked out by hand on synthetic reads and sites, not taken
from unfazed output. Each switch is tested against the all-off (Step 5)
baseline: ``_pc`` builds configs in which every switch not listed is off, since
Step 8 turned four switches on by default (covered in test_release.py).
"""

import copy
import hashlib
import sys
from pathlib import Path

import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import unfazed.informative_site_finder as u_isf
import unfazed.read_collector as u_rc
from unfazed.read_collector import (
    FragmentStats,
    ReadWindowPool,
    chain_templates,
    collect_reads_snv,
    collect_reads_sv,
    del_pair_fits,
    estimate_fragment_stats,
    estimate_insert_stats,
    goodread,
    insert_metric,
    primary_mate,
    repeat_tract,
    _indel_segment_call,
)
from unfazed.site_searcher import match_informative_sites, sites_in_span
from unfazed.unfazed import summarize_record, unfazed
from unfazed.utils import (
    ALL_HEURISTICS_OFF,
    DEFAULT_HEURISTICS,
    PhasingConfig,
    cap_templates,
    heuristic_on,
    minimal_period,
    normalize_alleles,
    observe_base,
    rotate_left,
    template_crc32,
)

HDR = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 100000}]}


def _seg(header, qname, flag, pos, seq, cigar=None, quals=None, mpos=0, tlen=0, mapq=60, tags=None):
    s = pysam.AlignedSegment(header)
    s.query_name = qname
    s.flag = flag
    s.reference_id = 0
    s.reference_start = pos
    s.mapping_quality = mapq
    s.query_sequence = seq
    s.cigartuples = list(cigar) if cigar is not None else [(0, len(seq))]
    s.query_qualities = pysam.qualitystring_to_array(
        quals if quals is not None else "I" * len(seq)
    )
    s.next_reference_id = 0
    s.next_reference_start = mpos
    s.template_length = tlen
    for k, v in (tags or {}).items():
        s.set_tag(k, v)
    return s


def _write_bam(path, records, header=HDR):
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for r in sorted(records, key=lambda r: (r.reference_start, r.query_name, r.flag)):
            out.write(r)
    pysam.index(str(path))
    return str(path)


def _hdr():
    return pysam.AlignmentHeader.from_dict(HDR)


def _pc(**kw):
    """PhasingConfig on the all-off baseline: switches not listed in ``heuristics`` are off."""
    kw["heuristics"] = {**ALL_HEURISTICS_OFF, **dict(kw.get("heuristics") or {})}
    return PhasingConfig(**kw)


def _cfg(**kw):
    """Config for collect_reads_* tests: ``config`` overrides the positional
    ``no_extended``, so set it here to test the read model without haplotype grouping."""
    return _pc(no_extended=True, **kw)


def _base_seq(n, pos_bases):
    seq = ["A"] * n
    for q, b in pos_bases.items():
        seq[q] = b
    return "".join(seq)


def test_all_off_baseline_shipped_defaults_and_config_roundtrip():
    cfg = _pc()
    assert cfg.enabled_heuristics == ()
    assert dict(PhasingConfig(heuristics=ALL_HEURISTICS_OFF).heuristics) == ALL_HEURISTICS_OFF
    # Shipped (Step 8) defaults: exactly the four switches the tune ablation accepted.
    assert sorted(PhasingConfig().enabled_heuristics) == [
        "cigar-qc", "indel-cigar", "max-reads", "primary-mate"]
    # A partial mapping overrides the defaults key by key.
    assert sorted(PhasingConfig(heuristics={"cigar-qc": False}).enabled_heuristics) == [
        "indel-cigar", "max-reads", "primary-mate"]
    assert not heuristic_on(None, "cigar-qc")  # legacy API calls without a config: all off
    on = _pc(
        heuristics={"template-chaining": True, "max-reads": True},
        bridge_min_mapq=1, chain_min_support=1, chain_max_hops=2,
    )
    assert on.enabled_heuristics == ("max-reads", "template-chaining")
    again = _pc(**on.to_dict())
    assert again == on
    assert (again.bridge_min_mapq, again.chain_min_support, again.chain_max_hops) == (1, 1, 2)


def test_allele_helpers():
    assert normalize_alleles(100, "ATG", "A") == (101, "TG", "", "del")
    assert normalize_alleles(100, "A", "AT") == (101, "", "T", "ins")
    assert normalize_alleles(100, "CAA", "CA") == (101, "A", "", "del")
    assert normalize_alleles(100, "AC", "GT") == (100, "AC", "GT", "mnv")
    assert normalize_alleles(100, "CA", "CT") == (101, "A", "T", "snv")
    assert normalize_alleles(100, "ACG", "AT") == (101, "CG", "T", "complex")
    assert rotate_left("CA", 1) == "AC" and rotate_left("CA", -1) == "AC"
    assert rotate_left("ACG", 4) == "CGA"
    assert minimal_period("ACAC") == 2 and minimal_period("AAA") == 1 and minimal_period("ACG") == 3
    names = [f"t{i}" for i in range(10)]
    kept = cap_templates(names + names, 3)
    assert kept == frozenset(sorted(names, key=lambda q: (template_crc32(q), q))[:3])


# ---------------------------------------------------------------- observe_base
def test_observe_base_quality_margins_mnv_and_consensus():
    h = _hdr()
    cfg_q = _pc(heuristics={"site-base-quality": True})
    cfg_c = _pc(heuristics={"overlapping-pairs": True})
    cfg_qc = _pc(heuristics={"site-base-quality": True, "overlapping-pairs": True})

    read = _seg(h, "r", 99, 1000, _base_seq(100, {50: "G", 2: "C", 97: "T"}),
                quals="I" * 50 + "+" + "I" * 49)  # BQ 10 at qpos 50
    assert observe_base(read, None, 1050) == "G"            # legacy: no BQ check
    assert observe_base(read, None, 1050, config=cfg_q) is None  # BQ 10 < 20
    assert observe_base(read, None, 1002) is None            # qpos 2 < 4 in both modes
    assert observe_base(read, None, 1002, config=cfg_q) is None
    # qpos 97 of a 100 bp read: legacy margin uses readlen 151 and accepts;
    # site-base-quality needs qpos + 1 <= len - 4 and rejects.
    assert observe_base(read, None, 1097) == "T"
    assert observe_base(read, None, 1097, config=cfg_q) is None

    gap = _seg(h, "g", 99, 1000, "A" * 100, cigar=[(0, 50), (2, 1), (0, 50)])
    assert observe_base(gap, None, 1049, length=2) is None   # MNV across a deletion
    assert observe_base(gap, None, 1051, length=2) == "AA"

    r_g = _seg(h, "p", 99, 1000, _base_seq(100, {75: "G"}), mpos=1050, tlen=150)
    m_g = _seg(h, "p", 147, 1050, _base_seq(100, {25: "G"}), mpos=1000, tlen=-150)
    m_a = _seg(h, "p", 147, 1050, "A" * 100, mpos=1000, tlen=-150)
    m_lowq = _seg(h, "p", 147, 1050, _base_seq(100, {25: "C"}), quals="I" * 25 + "+" + "I" * 74)
    assert observe_base(r_g, m_g, 1075, config=cfg_c) == "G"
    assert observe_base(r_g, m_a, 1075, config=cfg_c) is None     # mates disagree
    assert observe_base(r_g, m_a, 1075) == "G"                    # legacy: read first
    assert observe_base(r_g, m_lowq, 1075, config=cfg_qc) == "G"  # low-BQ mate does not veto
    r_lowq = _seg(h, "p", 99, 1000, _base_seq(100, {75: "G"}), quals="I" * 75 + "+" + "I" * 24)
    assert observe_base(r_lowq, m_g, 1075, config=cfg_q) is None   # legacy order: read covers
    assert observe_base(r_lowq, m_g, 1075, config=cfg_qc) == "G"   # consensus uses the mate


# ---------------------------------------------------------------- read filters
def test_cigar_qc_counts_non_match_operations():
    h = _hdr()
    many_m = [(0, 5), (7, 5)] * 6  # 12 operations, all M/=
    r = _seg(h, "r", 99, 1000, "A" * 60, cigar=many_m, mpos=1300, tlen=360)
    assert goodread(r) is False                 # legacy counts every operation (12 > 10)
    assert goodread(r, cigar_qc=True) is True
    many_i = [(0, 4), (1, 1)] * 11 + [(0, 4)]   # 11 insertion operations
    r2 = _seg(h, "r2", 99, 1000, "A" * 59, cigar=many_i, mpos=1300, tlen=360)
    assert goodread(r2, cigar_qc=True) is False


def test_primary_mate_skips_supplementary_in_pool_and_fallback(tmp_path):
    h = _hdr()
    read1 = _seg(h, "q", 99, 1000, "A" * 100, mpos=1300, tlen=400)
    supp = _seg(h, "q", 0x1 | 0x2 | 0x80 | 0x800, 1250, "A" * 100, mpos=1000)
    prim = _seg(h, "q", 147, 1300, "A" * 100, mpos=1000, tlen=-400)
    bam = _write_bam(tmp_path / "pm.bam", [read1, supp, prim])
    with pysam.AlignmentFile(bam) as bf:
        r1 = next(r for r in bf.fetch("22", 1000, 1001) if r.flag == 99)
        assert bf.mate(r1).flag & 0x800                       # pysam returns the supplementary
        pool = ReadWindowPool.from_intervals(bf, "22", [(999, 1001)], pad=600)
        assert pool.mate(r1).flag & 0x800                     # pooled lookup replicates it
        got = pool.mate(r1, primary_only=True)
        assert got.flag == 147 and got.reference_start == 1300
        assert primary_mate(bf, r1).flag == 147               # fallback lookup
        far = ReadWindowPool.from_intervals(bf, "22", [(10, 11)], pad=0)
        assert far.mate(r1, primary_only=True).flag == 147    # mpos outside windows


# ------------------------------------------------------------- SV read model
def _sv_pair(h, qname, left_pos, right_pos, left_reverse, tlen):
    lf = (0x1 | (0x10 if left_reverse else 0x20) | 0x40)
    rf = (0x1 | (0x20 if left_reverse else 0x10) | 0x80)
    left = _seg(h, qname, lf, left_pos, "A" * 100, mpos=right_pos, tlen=tlen)
    right = _seg(h, qname, rf, right_pos, "A" * 100, mpos=left_pos, tlen=-tlen)
    return left, right


def test_del_pair_model_orientation_and_length():
    h = _hdr()
    stats = FragmentStats(500, mean=400, sd=50)
    fr_l, fr_r = _sv_pair(h, "fr", 1000, 3500, False, 2600)
    assert del_pair_fits(fr_l, fr_r, 2200, stats, 3)          # implied 2200
    assert not del_pair_fits(fr_l, fr_r, 1000, stats, 3)      # |2200 - 1000| > max(300, 150)
    rf_l, rf_r = _sv_pair(h, "rf", 1000, 3500, True, 2600)
    assert not del_pair_fits(rf_l, rf_r, 2200, stats, 3)      # RF orientation


def test_sv_pair_model_applies_to_del_only(tmp_path):
    h = _hdr()
    # DEL 2000-4200 (var_len 2200); RF discordant pair near both breakpoints.
    left, right = _sv_pair(h, "rf", 1850, 4250, True, 2500)
    bam = _write_bam(tmp_path / "rf.bam", [left, right])
    stats = FragmentStats(500, mean=400, sd=50)
    region = {"chrom": "22", "start": 2000, "end": 4200}
    args = (bam, region, [], None, True, stats, 1000, 3, 1, 20, 151, 5)
    legacy, _ = collect_reads_sv(*args, config=_cfg(), vartype="DEL")
    # Ratio rule passes at both breakpoints (2200/2198 and 2200/2802): read+mate twice.
    assert sorted(r.query_name for r in legacy["alt"]) == ["rf"] * 4
    cfg = _cfg(heuristics={"sv-pair-model": True})
    model_del, _ = collect_reads_sv(*args, config=cfg, vartype="DEL")
    assert model_del["alt"] == []                                     # RF rejected
    model_dup, _ = collect_reads_sv(*args, config=cfg, vartype="DUP")
    assert len(model_dup["alt"]) == 4                                 # DUP keeps legacy rule


def test_sv_banned_reads_accumulate_across_breakpoints(tmp_path):
    h = _hdr()
    # read1 at breakpoint 1 is mostly clipped (banned); its mate at breakpoint 2 is a
    # split read (SA) starting at the breakpoint and would support the SV.
    clipped = _seg(h, "t", 0x1 | 0x20 | 0x40, 2000, "A" * 100,
                   cigar=[(4, 20), (0, 60), (4, 20)], mpos=4200, tlen=2300)
    split = _seg(h, "t", 0x1 | 0x10 | 0x80, 4200, "A" * 100, mpos=2000, tlen=-2300,
                 tags={"SA": "22,100,+,50M50S,60,0;"})
    bam = _write_bam(tmp_path / "ban.bam", [clipped, split])
    region = {"chrom": "22", "start": 2000, "end": 4200}
    args = (bam, region, [], None, True, 500.0, 1000, 3, 1, 20, 151, 5)
    legacy, _ = collect_reads_sv(*args, config=_cfg())
    assert len(legacy["alt"]) == 2                 # bans reset at breakpoint 2
    acc, _ = collect_reads_sv(*args, config=_cfg(heuristics={"sv-banned-reads": True}))
    assert acc["alt"] == []


def test_sv_max_reads_cap_applies_after_filtering(tmp_path):
    h = _hdr()
    recs = []
    names = [f"split{i}" for i in range(5)]
    for i, q in enumerate(names):
        recs.append(_seg(h, q, 0x1 | 0x10 | 0x80, 4200 + i, "A" * 100, mpos=200 + i, tlen=-4000,
                         tags={"SA": "22,100,+,50M50S,60,0;"}))
        recs.append(_seg(h, q, 0x1 | 0x20 | 0x40, 200 + i, "A" * 100, mpos=4200 + i, tlen=4000))
    bam = _write_bam(tmp_path / "cap.bam", recs)
    region = {"chrom": "22", "start": 2000, "end": 4200}
    args = (bam, region, [], None, True, 500.0, 1000, 3, 1, 20, 151, 5)
    legacy, _ = collect_reads_sv(*args, config=_cfg())
    assert sorted({r.query_name for r in legacy["alt"]}) == names
    cfg = _cfg(heuristics={"max-reads": True}, max_reads=2)
    capped, _ = collect_reads_sv(*args, config=cfg)
    assert {r.query_name for r in capped["alt"]} == set(cap_templates(names, 2))
    assert len(capped["alt"]) == 4


# ------------------------------------------------------------- DNM read model
def test_overlapping_pairs_counted_once_with_consensus(tmp_path):
    h = _hdr()
    r = _seg(h, "ov", 99, 1000, _base_seq(100, {75: "G"}), mpos=1050, tlen=150)
    m = _seg(h, "ov", 147, 1050, _base_seq(100, {25: "G"}), mpos=1000, tlen=-150)
    rd = _seg(h, "dis", 99, 1001, _base_seq(100, {74: "G"}), mpos=1051, tlen=150)
    md = _seg(h, "dis", 147, 1051, "A" * 100, mpos=1001, tlen=-150)
    bam = _write_bam(tmp_path / "ov.bam", [r, m, rd, md])
    region = {"chrom": "22", "start": 1075, "end": 1076}
    args = (bam, region, [], "A", "G", None, True, 500.0, 1000, 3, 1, 20, 151, 5)
    legacy, _ = collect_reads_snv(*args, config=_cfg())
    assert legacy == {"alt": [], "ref": []}                    # overlapping mates rejected
    on, _ = collect_reads_snv(*args, config=_cfg(heuristics={"overlapping-pairs": True}))
    assert [x.query_name for x in on["alt"]] == ["ov", "ov"]   # one template, once
    assert on["ref"] == []                                     # "dis" mates disagree


def test_site_base_quality_at_dnm(tmp_path):
    h = _hdr()
    r = _seg(h, "lq", 99, 1000, _base_seq(100, {75: "G"}), quals="I" * 75 + "+" + "I" * 24,
             mpos=1300, tlen=400)
    m = _seg(h, "lq", 147, 1300, "A" * 100, mpos=1000, tlen=-400)
    bam = _write_bam(tmp_path / "lq.bam", [r, m])
    region = {"chrom": "22", "start": 1075, "end": 1076}
    args = (bam, region, [], "A", "G", None, True, 500.0, 1000, 3, 1, 20, 151, 5)
    legacy, _ = collect_reads_snv(*args, config=_cfg())
    assert len(legacy["alt"]) == 2
    q, _ = collect_reads_snv(*args, config=_cfg(heuristics={"site-base-quality": True}))
    assert q == {"alt": [], "ref": []}


# ------------------------------------------------------------- site selection
SITES_HDR = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=22,length=100000>\n"
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
    "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
    "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
)
G = {"het": "0/1:15,15:99", "ref": "0/0:30,0:99", "alt": "1/1:0,30:99",
     "lowgq_het": "0/1:15,15:5", "skewed_het": "0/1:19,1:99", "nogt": "./.:15,15:99"}
PED = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": "2"}}


def _sites_vcf(tmp_path, rows, name="s"):
    raw = tmp_path / f"{name}.vcf"
    gz = tmp_path / f"{name}.vcf.gz"
    body = "".join(
        f"22\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:AD:GQ\t{G[k]}\t{G[d]}\t{G[m]}\n"
        for pos, ref, alt, k, d, m in rows
    )
    raw.write_text(SITES_HDR + body, encoding="utf-8")
    pysam.tabix_compress(str(raw), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    return str(gz)


def _find(dnms, sites, search_dist, whole_region, heuristics=None):
    cfg = _pc(sites=sites, search_dist=search_dist, threads=1,
                        heuristics=heuristics or {})
    return u_isf.find(copy.deepcopy(dnms), PED, sites, search_dist, 1, "37", 1000, True,
                      cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
                      whole_region=whole_region, config=cfg)


def test_sv_site_windows_union_and_del_interior(tmp_path):
    assert u_isf.compute_dnm_tabix_windows({"start": 10000, "end": 10800}, 1000, False) == [(9000, 11000)]
    assert u_isf.compute_dnm_tabix_windows(
        {"start": 10000, "end": 10800}, 1000, False, union_windows=True
    ) == [(9000, 11000), (9800, 11800)]
    sites = _sites_vcf(tmp_path, [
        (9500, "A", "G", "het", "het", "ref"),
        (10400, "C", "T", "het", "het", "ref"),   # inside the deletion
        (10600, "G", "A", "alt", "het", "ref"),   # hemizygous kid: CNV allele-balance site
        (11500, "T", "C", "het", "het", "ref"),   # reached only by the end window
    ])
    dnm = [{"chrom": "22", "start": 10000, "end": 10800, "kid": "KID", "vartype": "DEL"}]
    sw = {"sv-site-windows": True}
    assert [c["pos"] for c in _find(dnm, sites, 1000, False)[0]["candidate_sites"]] == [9499, 10399]
    on = _find(dnm, sites, 1000, False, sw)[0]
    assert [c["pos"] for c in on["candidate_sites"]] == [9499, 11499]
    assert [c["pos"] for c in on["het_sites"]] == [9499, 11499]
    # The CNV (whole-region) pass keeps interior sites.
    assert [c["pos"] for c in _find(dnm, sites, 0, True, sw)[0]["candidate_sites"]] == [10599]
    assert [c["pos"] for c in _find(dnm, sites, 0, True)[0]["candidate_sites"]] == [10599]


def test_cnv_kid_quality():
    cfg = _pc()
    q = _pc(heuristics={"cnv-kid-quality": True})
    dele = {"vartype": "DEL"}
    dup = {"vartype": "DUP"}
    # kid HOM_ALT (3) with GQ 10
    args = (dele, [3, 1, 0], [0, 15, 30], [30, 15, 0], 0, 1, 2)
    assert u_isf.get_kid_allele(*args, cfg, gt_quals=[10, 99, 99]) == "ref_parent"
    assert u_isf.get_kid_allele(*args, q, gt_quals=[10, 99, 99]) is None
    assert u_isf.get_kid_allele(*args, q, gt_quals=[99, 99, 99]) == "ref_parent"
    # kid called HOM_ALT but AB 0.5: legacy uses it, cnv-kid-quality does not
    args_ab = (dele, [3, 1, 0], [10, 15, 30], [10, 15, 0], 0, 1, 2)
    assert u_isf.get_kid_allele(*args_ab, cfg, gt_quals=[99, 99, 99]) == "ref_parent"
    assert u_isf.get_kid_allele(*args_ab, q, gt_quals=[99, 99, 99]) is None
    # DUP: kid HET AB 0.73, parents {HOM_REF, HOM_ALT}; low kid GQ blocks it
    args_dup = (dup, [1, 3, 0], [8, 0, 30], [22, 30, 0], 0, 1, 2)
    assert u_isf.get_kid_allele(*args_dup, cfg, gt_quals=[5, 99, 99]) == "alt_parent"
    assert u_isf.get_kid_allele(*args_dup, q, gt_quals=[5, 99, 99]) is None


def test_het_site_kid_quality_and_mendelian_exclusion(tmp_path):
    sites = _sites_vcf(tmp_path, [
        (9000, "A", "G", "het", "lowgq_het", "ref"),   # poor parent, good kid
        (9500, "C", "T", "skewed_het", "het", "ref"),  # good parents, poor kid
        (9800, "G", "T", "het", "nogt", "ref"),        # parent genotype missing
        (10500, "T", "G", "het", "ref", "ref"),        # Mendelian violation
        (11000, "A", "C", "het", "het", "ref"),        # clean
    ], name="het")
    dnm = [{"chrom": "22", "start": 10000, "end": 10001, "kid": "KID", "vartype": "POINT"}]
    legacy = _find(dnm, sites, 5000, False)[0]
    assert [s["pos"] for s in legacy["het_sites"]] == [9499, 10499, 10999]
    kq = _find(dnm, sites, 5000, False, {"het-site-kid-quality": True})[0]
    assert [s["pos"] for s in kq["het_sites"]] == [8999, 9799, 10499, 10999]
    assert kq["candidate_sites"] == legacy["candidate_sites"]   # candidates unchanged
    ch = _find(dnm, sites, 5000, False, {"template-chaining": True})[0]
    assert [s["pos"] for s in ch["het_sites"]] == [9499, 10999]
    assert set(ch["het_sites"][0]) == {"pos", "ref_allele", "alt_allele"}


# ------------------------------------------------------------- multi-SNP check
def test_bisect_multisnp_allele_check():
    h = _hdr()
    sites = [
        {"pos": 1020, "ref_allele": "A", "alt_allele": "G", "alt_parent": "DAD", "ref_parent": "MOM"},
        {"pos": 1060, "ref_allele": "A", "alt_allele": "T", "alt_parent": "MOM", "ref_parent": "DAD"},
    ]
    # ALT at 1020 (-> DAD) and REF at 1060 (-> DAD): consistent, although the two
    # sites disagree on which parent carries the alt allele.
    consistent = _seg(h, "c", 99, 1000, _base_seq(100, {20: "G"}))
    both_alt = _seg(h, "b", 99, 1000, _base_seq(100, {20: "G", 60: "T"}))
    reads = {"alt": [consistent, both_alt], "ref": []}
    legacy = match_informative_sites(reads, sites)
    assert legacy["alt"] == []
    cfg = _pc(heuristics={"multisnp-allele-check": True})
    got = match_informative_sites(reads, sites, config=cfg)
    assert [m["read"].query_name for m in got["alt"]] == ["c"]
    assert [s["pos"] for s in got["alt"][0]["matches"]] == [1020, 1060]
    span_sites = [{"pos": p} for p in (99, 100, 150, 200, 201)]
    assert [s["pos"] for s in sites_in_span(100, 200, span_sites)] == [100, 150]


# ------------------------------------------------------------- template chaining
def _tmpl(h, q, read_pos, read_bases, mate_pos, mate_bases=None, mapq=60):
    read = _seg(h, q, 99, read_pos, _base_seq(151, read_bases), mpos=mate_pos, mapq=mapq)
    mate = _seg(h, q, 147, mate_pos, _base_seq(151, mate_bases or {}), mpos=read_pos, mapq=mapq)
    return read, mate


CHAIN_SITES = [
    {"pos": 1100, "ref_allele": "A", "alt_allele": "G"},  # S1
    {"pos": 1120, "ref_allele": "C", "alt_allele": "T"},  # S4
    {"pos": 1600, "ref_allele": "C", "alt_allele": "T"},  # S2
    {"pos": 2100, "ref_allele": "A", "alt_allele": "G"},  # S3 (homozygous in the pileup)
]


def _chain_templates():
    h = _hdr()
    alt14 = {50: "G", 70: "T"}       # S1 alt, S4 alt (read at 1050)
    ref14 = {50: "A", 70: "C"}
    t = {
        "a1": _tmpl(h, "a1", 1050, alt14, 3000),
        "a2": _tmpl(h, "a2", 1050, alt14, 3000),
        "b1": _tmpl(h, "b1", 1050, alt14, 1550, {50: "T"}),
        "b2": _tmpl(h, "b2", 1050, alt14, 1550, {50: "T"}),
        "b3": _tmpl(h, "b3", 1050, ref14, 1550, {50: "C"}),
        "r1": _tmpl(h, "r1", 1050, ref14, 3000),
        "r2": _tmpl(h, "r2", 1050, ref14, 3000),
        "x": _tmpl(h, "x", 1050, {50: "G", 70: "C"}, 3000),      # conflicting alleles
        "m": _tmpl(h, "m", 1050, alt14, 3000, mapq=5),           # below bridge MAPQ
        "c1": _tmpl(h, "c1", 1550, {50: "T"}, 4000),
        "c2": _tmpl(h, "c2", 1550, {50: "C"}, 4000),
        "h1": _tmpl(h, "h1", 2050, {50: "A"}, 4500),
        "h2": _tmpl(h, "h2", 2050, {50: "A"}, 4500),
    }
    return t


def _names(out):
    return {hap: sorted({r.query_name for r in out[hap]}) for hap in ("alt", "ref")}


def test_template_chaining_waves_conflicts_het_check_and_mapq():
    t = _chain_templates()
    cfg = _pc(heuristics={"template-chaining": True})
    out = chain_templates({"a1", "a2"}, set(), t, CHAIN_SITES, cfg)
    assert _names(out) == {"alt": ["a1", "a2", "b1", "b2", "c1"], "ref": ["b3", "c2", "r1", "r2"]}
    assert len(out["alt"]) == 10                     # both mates of every template
    # bridge MAPQ: m (MAPQ 5) joins only when the threshold is lowered
    low = _pc(heuristics={"template-chaining": True}, bridge_min_mapq=1)
    assert "m" in _names(chain_templates({"a1", "a2"}, set(), t, CHAIN_SITES, low))["alt"]
    # hop limit: wave 2 (via S2) is not reached
    one_hop = _pc(heuristics={"template-chaining": True}, chain_max_hops=1)
    assert _names(chain_templates({"a1", "a2"}, set(), t, CHAIN_SITES, one_hop)) == {
        "alt": ["a1", "a2", "b1", "b2"], "ref": ["b3", "r1", "r2"]
    }


def test_template_chaining_min_support_and_sv_seeds():
    t = _chain_templates()
    cfg = _pc(heuristics={"template-chaining": True})
    # One seed gives S1/S4 support 1 < 2: nothing anchors.
    assert _names(chain_templates({"a1"}, set(), t, CHAIN_SITES, cfg)) == {"alt": ["a1"], "ref": []}
    sup1 = _pc(heuristics={"template-chaining": True}, chain_min_support=1)
    assert "b1" in _names(chain_templates({"a1"}, set(), t, CHAIN_SITES, sup1))["alt"]
    # SVs need two seed templates.
    assert chain_templates({"a1"}, set(), t, CHAIN_SITES, sup1, is_sv=True) == {"alt": [], "ref": []}
    assert _names(chain_templates({"a1", "a2"}, set(), t, CHAIN_SITES, cfg, is_sv=True))["alt"][:2] == ["a1", "a2"]


def test_pileup_het_check_rejects_shared_allele_site():
    h = _hdr()
    # Bridge site where every template shows the alt allele (a shared/homozygous
    # allele): joint polarity alone would anchor it, the pileup check refuses.
    t = {q: _tmpl(h, q, 1050, {50: "G"}, 3000) for q in ("s1", "s2", "s3", "s4")}
    site = [{"pos": 1100, "ref_allele": "A", "alt_allele": "G"}]
    cfg = _pc(heuristics={"template-chaining": True})
    assert _names(chain_templates({"s1", "s2"}, set(), t, site, cfg)) == {"alt": ["s1", "s2"], "ref": []}


# ------------------------------------------------------------- indel-cigar
LEFT = "GATTCCGATGCATGCGTACG"   # 20 bp flank without AC repeats at its end
STR = "AC" * 6                  # 12 bp dinucleotide tract
RIGHT = "TTGCAGGCTAATCGGATCCA"
REF_SEQ = LEFT + STR + RIGHT    # tract at 0-based [20, 32)


def _ref_map(seq=REF_SEQ, offset=1000):
    return {offset + i: b for i, b in enumerate(seq)}


def test_repeat_tract_homopolymer_and_str():
    homo = {i: b for i, b in enumerate("GGGG" + "A" * 20 + "TTTT")}
    assert repeat_tract(homo, 10, "A", "del") == (4, 24)
    assert repeat_tract(homo, 10, "A", "ins") == (4, 24)
    ref = _ref_map()
    assert repeat_tract(ref, 1025, "CA", "ins") == (1020, 1032)
    assert repeat_tract(ref, 1024, "AC", "del") == (1020, 1032)


def _indel_read(h, ins_at=None, ins_seq="", del_at=None, del_len=0, start=1000, end=1052, q="r"):
    """Read over REF_SEQ (placed at 1000) with one insertion or deletion."""
    off = 1000
    seq_ref = REF_SEQ[start - off : end - off]
    if ins_at is not None:
        i = ins_at - start
        seq = seq_ref[:i] + ins_seq + seq_ref[i:]
        cigar = [(0, i), (1, len(ins_seq)), (0, len(seq_ref) - i)]
    elif del_at is not None:
        i = del_at - start
        seq = seq_ref[:i] + seq_ref[i + del_len :]
        cigar = [(0, i), (2, del_len), (0, len(seq_ref) - i - del_len)]
    else:
        seq, cigar = seq_ref, [(0, len(seq_ref))]
    return _seg(h, q, 99, start, seq, cigar=cigar)


def test_indel_cigar_shifted_insertion_rotation_and_ref_spanning():
    h = _hdr()
    ref = _ref_map()
    # VCF-style insertion of "CA" anchored before 1025 -> pos_t 1025.
    norm = (1025, "", "CA", "ins")
    tract = repeat_tract(ref, 1025, "CA", "ins")
    assert tract == (1020, 1032)
    assert _indel_segment_call(_indel_read(h, 1025, "CA"), norm, tract, ref, 20) == "alt"
    # placed one base right: the inserted bases must be rotated by the shift
    assert _indel_segment_call(_indel_read(h, 1026, "AC"), norm, tract, ref, 20) == "alt"
    assert _indel_segment_call(_indel_read(h, 1026, "CA"), norm, tract, ref, 20) == "other"
    assert _indel_segment_call(_indel_read(h, 1025, "CACA"), norm, tract, ref, 20) == "other"
    # no indel: ref only when the read spans the tract plus 7 bp each side
    assert _indel_segment_call(_indel_read(h), norm, tract, ref, 20) == "ref"
    ends_in_tract = _indel_read(h, start=1000, end=1030)
    assert _indel_segment_call(ends_in_tract, norm, tract, ref, 20) is None
    # a 2 bp deletion where an insertion is expected is a different indel
    assert _indel_segment_call(_indel_read(h, del_at=1022, del_len=2), norm, tract, ref, 20) == "other"


def test_indel_cigar_deletion_checked_against_reference():
    h = _hdr()
    ref = _ref_map()
    norm = (1024, "AC", "", "del")
    tract = repeat_tract(ref, 1024, "AC", "del")
    assert _indel_segment_call(_indel_read(h, del_at=1024, del_len=2), norm, tract, ref, 20) == "alt"
    assert _indel_segment_call(_indel_read(h, del_at=1027, del_len=2), norm, tract, ref, 20) == "alt"
    assert _indel_segment_call(_indel_read(h, del_at=1024, del_len=4), norm, tract, ref, 20) == "other"
    # Outside the repeat the deleted bases differ from the rotated allele.
    wrong = dict(ref)
    wrong[1028], wrong[1029] = "G", "G"
    assert _indel_segment_call(_indel_read(h, del_at=1028, del_len=2), norm, tract, wrong, 20) == "other"


def test_indel_cigar_end_to_end_with_reference_fasta(tmp_path):
    h = _hdr()
    fasta = tmp_path / "ref.fa"
    contig = "N" * 1000 + REF_SEQ + "N" * 2000
    fasta.write_text(">22\n" + contig + "\n", encoding="utf-8")
    pysam.faidx(str(fasta))
    recs = []
    for i, (kind, place) in enumerate((("ins", 1026), ("ins", 1025), ("ref", None))):
        q = f"t{i}"
        read = _indel_read(h, ins_at=place, ins_seq=("AC" if place == 1026 else "CA"), q=q) if kind == "ins" else _indel_read(h, q=q)
        read.next_reference_start = 1300
        read.template_length = 400
        recs.append(read)
        recs.append(_seg(h, q, 147, 1300, "N" * 100, mpos=1000, tlen=-400))
    bam = _write_bam(tmp_path / "ins.bam", recs)
    # VCF record: REF "C" (1023, 0-based) ALT "CAC": the shared suffix trims to an
    # insertion of "CA" before 1023 (an AC-repeat expansion, tract [1020, 1032)).
    # t0 places "AC" at 1026 (shift 3 -> rotate("CA", 3) == "AC"), t1 "CA" at 1025.
    region = {"chrom": "22", "start": 1023, "end": 1024}
    cfg = _cfg(heuristics={"indel-cigar": True}, reference=str(fasta))
    out, _ = collect_reads_snv(bam, region, [], "C", "CAC", str(fasta), True, 500.0, 1000, 3, 1, 20, 151, 5,
                               config=cfg)
    assert sorted({r.query_name for r in out["alt"]}) == ["t0", "t1"]
    assert sorted({r.query_name for r in out["ref"]}) == ["t2"]


def _md_read(h, q, start=1000, end=1052, ins_at=None, ins_seq="", del_at=None, del_len=0):
    """``_indel_read`` plus an MD tag, so reference bases come from the read itself."""
    read = _indel_read(h, ins_at=ins_at, ins_seq=ins_seq, del_at=del_at, del_len=del_len,
                       start=start, end=end, q=q)
    span = end - start
    if del_at is not None:
        i = del_at - start
        deleted = REF_SEQ[del_at - 1000 : del_at - 1000 + del_len]
        read.set_tag("MD", f"{i}^{deleted}{span - i - del_len}")
    else:
        read.set_tag("MD", str(span))
    read.next_reference_start = 1300
    read.template_length = 400
    return read


def test_indel_cigar_end_to_end_with_md_tags_only(tmp_path):
    """No --reference: tract and deleted-sequence checks use reference bases from MD."""
    h = _hdr()
    mates = lambda q: _seg(h, q, 147, 1300, "A" * 100, mpos=1000, tlen=-400, tags={"MD": "100"})
    ins_recs = [
        _md_read(h, "i0", ins_at=1026, ins_seq="AC"), mates("i0"),   # shift 3, rotated
        _md_read(h, "i1", ins_at=1025, ins_seq="CA"), mates("i1"),
        _md_read(h, "i2", ins_at=1025, ins_seq="GG"), mates("i2"),   # different insertion
        _md_read(h, "i3"), mates("i3"),                              # spans tract +- 7
        _md_read(h, "i4", end=1030), mates("i4"),                    # ends inside the tract
    ]
    bam = _write_bam(tmp_path / "md_ins.bam", ins_recs)
    region = {"chrom": "22", "start": 1023, "end": 1024}
    cfg = _cfg(heuristics={"indel-cigar": True})
    out, _ = collect_reads_snv(bam, region, [], "C", "CAC", None, True, 500.0, 1000, 3, 1, 20, 151, 5,
                               config=cfg)
    assert sorted({r.query_name for r in out["alt"]}) == ["i0", "i1"]
    assert sorted({r.query_name for r in out["ref"]}) == ["i3"]

    del_recs = [
        _md_read(h, "d0", del_at=1027, del_len=2), mates("d0"),     # deleted "CA", shift 4
        _md_read(h, "d1", del_at=1026, del_len=2), mates("d1"),     # deleted "AC", shift 3
        _md_read(h, "d2", del_at=1024, del_len=4), mates("d2"),     # wrong length
        _md_read(h, "d3"), mates("d3"),
    ]
    bam_d = _write_bam(tmp_path / "md_del.bam", del_recs)
    # REF "CAC" ALT "C": shared suffix trims to a deletion of "CA" at 1023.
    out_d, _ = collect_reads_snv(bam_d, region, [], "CAC", "C", None, True, 500.0, 1000, 3, 1, 20, 151, 5,
                                 config=cfg)
    assert sorted({r.query_name for r in out_d["alt"]}) == ["d0", "d1"]
    assert sorted({r.query_name for r in out_d["ref"]}) == ["d3"]


HOMO_REF = "GATTCCGATGCATGCGTACG" + "A" * 20 + "TTGCAGGCTCATCGGTCCAG"   # run at [1020, 1040)


def _homo_read(h, start=1000, end=1060, ins_at=None, del_at=None, del_len=1):
    seq_ref = HOMO_REF[start - 1000 : end - 1000]
    if ins_at is not None:
        i = ins_at - start
        seq, cigar = seq_ref[:i] + "A" + seq_ref[i:], [(0, i), (1, 1), (0, len(seq_ref) - i)]
    elif del_at is not None:
        i = del_at - start
        seq = seq_ref[:i] + seq_ref[i + del_len :]
        cigar = [(0, i), (2, del_len), (0, len(seq_ref) - i - del_len)]
    else:
        seq, cigar = seq_ref, [(0, len(seq_ref))]
    return _seg(h, "h", 99, start, seq, cigar=cigar)


def test_indel_cigar_20bp_homopolymer_reads():
    h = _hdr()
    ref = {1000 + i: b for i, b in enumerate(HOMO_REF)}
    norm_del = (1030, "A", "", "del")
    tract = repeat_tract(ref, 1030, "A", "del")
    assert tract == (1020, 1040)
    for d in (1020, 1030, 1039):               # aligner may place it anywhere in the run
        assert _indel_segment_call(_homo_read(h, del_at=d), norm_del, tract, ref, 20) == "alt"
    assert _indel_segment_call(_homo_read(h, del_at=1030, del_len=2), norm_del, tract, ref, 20) == "other"
    assert _indel_segment_call(_homo_read(h), norm_del, tract, ref, 20) == "ref"
    assert _indel_segment_call(_homo_read(h, end=1035), norm_del, tract, ref, 20) is None  # ends in run
    assert _indel_segment_call(_homo_read(h, start=1025), norm_del, tract, ref, 20) is None  # starts in run
    norm_ins = (1030, "", "A", "ins")
    assert _indel_segment_call(_homo_read(h, ins_at=1036), norm_ins, tract, ref, 20) == "alt"


def test_phase_by_reads_site_base_quality_in_both_phasers():
    import unfazed.snv_phaser as u_snv
    import unfazed.sv_phaser as u_sv

    h = _hdr()
    site = {"pos": 1050, "ref_allele": "A", "alt_allele": "G", "alt_parent": "DAD", "ref_parent": "MOM"}
    good = _seg(h, "good", 99, 1000, _base_seq(100, {50: "G"}))
    lowq = _seg(h, "lowq", 99, 1000, _base_seq(100, {50: "G"}), quals="I" * 50 + "+" + "I" * 49)
    matches = {"alt": [{"read": good, "matches": [site]}, {"read": lowq, "matches": [site]}], "ref": []}
    cfg = _pc(heuristics={"site-base-quality": True})
    for mod in (u_snv, u_sv):
        legacy = mod.phase_by_reads(matches)
        assert sorted(r.query_name for r, _ in legacy["DAD"]) == ["good", "lowq"]
        strict = mod.phase_by_reads(matches, config=cfg)
        assert [r.query_name for r, _ in strict["DAD"]] == ["good"]
        assert strict["MOM"] == []


def test_connect_reads_observe_fn_checks_finder_quality():
    h = _hdr()
    site = {"pos": 1050, "ref_allele": "A", "alt_allele": "G"}
    finder = _seg(h, "f", 99, 1000, _base_seq(100, {50: "G"}), quals="I" * 50 + "+" + "I" * 49)
    newr = _seg(h, "n", 99, 1010, _base_seq(100, {40: "G"}))
    mate = lambda q: _seg(h, q, 147, 3000, "A" * 100)
    fetched = {"f": [finder, mate("f")], "n": [newr, mate("n")]}

    def run(**kw):
        grouped = {"alt": {"f"}, "ref": set()}
        return u_rc.connect_reads(grouped, {"f": [site]}, {1050: ["f", "n"]},
                                  {"alt": [["f", -1]], "ref": []}, fetched, 20, 151, **kw)

    assert run()["alt"] == {"f", "n"}     # legacy: finder base used without a BQ check
    cfg = _pc(heuristics={"site-base-quality": True})
    observed = run(observe_fn=lambda r, m, p: observe_base(r, m, p, 1, cfg), legacy_bq_check=False)
    assert observed["alt"] == {"f"}       # finder's BQ 10 base is unusable


def test_joint_polarity_ratio_rejects_split_site():
    h = _hdr()
    site = [{"pos": 1100, "ref_allele": "A", "alt_allele": "G"}]
    t = {
        "a1": _tmpl(h, "a1", 1050, {50: "G"}, 3000),
        "a2": _tmpl(h, "a2", 1050, {50: "G"}, 3000),
        "a3": _tmpl(h, "a3", 1050, {50: "A"}, 3000),   # alt seed showing the ref allele
        "u1": _tmpl(h, "u1", 1050, {50: "G"}, 3000),
        "u2": _tmpl(h, "u2", 1050, {50: "A"}, 3000),
    }
    cfg = _pc(heuristics={"template-chaining": True})
    # Pileup het check passes (2 A of 5), but polarity is S1=2, S2=1: 2/3 < 0.9.
    assert _names(chain_templates({"a1", "a2", "a3"}, set(), t, site, cfg)) == {
        "alt": ["a1", "a2", "a3"], "ref": []
    }
    # With only the two consistent seeds the site anchors and u1/u2 are assigned.
    assert _names(chain_templates({"a1", "a2"}, set(), t, site, cfg)) == {
        "alt": ["a1", "a2", "u1"], "ref": ["a3", "u2"]
    }


# ------------------------------------------------------------- review round: template-level fixes
SITE = {"pos": 1075, "ref_allele": "A", "alt_allele": "G", "alt_parent": "DAD", "ref_parent": "MOM"}


def _ov_pair(h, q, r_base, m_base, r_flag=99, m_flag=147, r_pos=1000, m_pos=1050):
    """Overlapping pair covering 1075 (read qpos 75, mate qpos 25)."""
    r = _seg(h, q, r_flag, r_pos, _base_seq(100, {1075 - r_pos: r_base}), mpos=m_pos, tlen=150)
    m = _seg(h, q, m_flag, m_pos, _base_seq(100, {1075 - m_pos: m_base}), mpos=r_pos, tlen=-150)
    return r, m


def test_informative_site_consensus_for_overlapping_mates():
    import unfazed.snv_phaser as u_snv
    import unfazed.sv_phaser as u_sv

    h = _hdr()
    disc_r, disc_m = _ov_pair(h, "disc", "G", "A")   # mates disagree at the informative site
    agree_r, agree_m = _ov_pair(h, "agree", "G", "G")
    reads = {"alt": [disc_r, disc_m, agree_r, agree_m], "ref": []}
    matches = match_informative_sites(reads, [SITE])   # legacy: one match per segment
    ov = _pc(heuristics={"overlapping-pairs": True})
    for mod in (u_snv, u_sv):
        legacy = mod.phase_by_reads(matches)
        assert {r.query_name for r, _ in legacy["DAD"]} == {"disc", "agree"}
        assert {r.query_name for r, _ in legacy["MOM"]} == {"disc"}   # votes for both parents
        got = mod.phase_by_reads(matches, config=ov, reads=reads)
        assert [r.query_name for r, _ in got["DAD"]] == ["agree"]       # credited once
        assert got["MOM"] == []


def test_overlapping_pairs_require_fr_at_het_sites_and_dnm(tmp_path):
    h = _hdr()
    seed_r = _seg(h, "seed", 99, 1000, _base_seq(100, {75: "G"}), mpos=1400, tlen=500)
    seed_m = _seg(h, "seed", 147, 1400, "A" * 100, mpos=1000, tlen=-500)
    fr_r, fr_m = _ov_pair(h, "fr", "G", "G", r_pos=1020, m_pos=1050)
    ff_r, ff_m = _ov_pair(h, "ff", "G", "G", r_flag=0x1 | 0x40, m_flag=0x1 | 0x80, r_pos=1030, m_pos=1060)
    bam = _write_bam(tmp_path / "ovhet.bam", [seed_r, seed_m, fr_r, fr_m, ff_r, ff_m])
    het = [{"pos": 1075, "ref_allele": "A", "alt_allele": "G"}]
    region = {"chrom": "22", "start": 2000, "end": 2001}
    with pysam.AlignmentFile(bam) as bf:
        seeds = [r for r in bf.fetch("22", 999, 1001) if r.query_name == "seed"]
        seeds.append(bf.mate(seeds[0]))
        legacy = u_rc.group_reads_by_haplotype(bf, region, {"alt": seeds, "ref": []}, het, 0, 500.0,
                                               config=_pc())
        assert {r.query_name for r in legacy["alt"]} == {"seed"}     # overlapping pairs rejected
        on = u_rc.group_reads_by_haplotype(bf, region, {"alt": seeds, "ref": []}, het, 0, 500.0,
                                           config=_pc(heuristics={"overlapping-pairs": True}))
        # FR pair joins once (both mates listed once); the tandem FF pair is rejected.
        assert sorted(r.query_name for r in on["alt"]) == ["fr", "fr", "seed", "seed"]

    # At the DNM: an overlapping FF pair showing the alt allele is not accepted.
    ff_bam = _write_bam(tmp_path / "ffdnm.bam", list(_ov_pair(h, "ff2", "G", "G", r_flag=0x1 | 0x40,
                                                                 m_flag=0x1 | 0x80)))
    dnm = {"chrom": "22", "start": 1075, "end": 1076}
    out, _ = collect_reads_snv(ff_bam, dnm, [], "A", "G", None, True, 500.0, 1000, 3, 1, 20, 151, 5,
                               config=_cfg(heuristics={"overlapping-pairs": True}))
    assert out == {"alt": [], "ref": []}


def test_connect_reads_checks_quality_on_the_covering_mate():
    h = _hdr()
    site = {"pos": 1050, "ref_allele": "A", "alt_allele": "G"}
    finder = _seg(h, "f", 99, 1000, _base_seq(100, {50: "G"}))
    # Template stored as [R2, R1] where only R1 covers the site.
    r1 = _seg(h, "n", 99, 1010, _base_seq(100, {40: "G"}))
    r2 = _seg(h, "n", 147, 2000, "A" * 100)
    fetched = {"f": [finder, _seg(h, "f", 147, 3000, "A" * 100)], "n": [r2, r1]}
    cfg = _pc(heuristics={"overlapping-pairs": True})
    grouped = u_rc.connect_reads({"alt": {"f"}, "ref": set()}, {"f": [site]}, {1050: ["f", "n"]},
                                 {"alt": [["f", -1]], "ref": []}, fetched, 20, 151,
                                 observe_fn=lambda r, m, p: observe_base(r, m, p, 1, cfg),
                                 legacy_bq_check=True)
    assert grouped["alt"] == {"f", "n"}
    disc = {"f": fetched["f"], "n": list(_ov_pair(h, "n", "G", "A", r_pos=1000, m_pos=1025))}
    grouped2 = u_rc.connect_reads({"alt": {"f"}, "ref": set()}, {"f": [site]}, {1050: ["f", "n"]},
                                  {"alt": [["f", -1]], "ref": []}, disc, 20, 151,
                                  observe_fn=lambda r, m, p: observe_base(r, m, p, 1, cfg),
                                  legacy_bq_check=True)
    assert grouped2["alt"] == {"f"}    # mates disagree at the bridging site


def test_multisnp_is_template_level_and_drops_unusable_sites():
    h = _hdr()
    s1 = {"pos": 1020, "ref_allele": "A", "alt_allele": "G", "alt_parent": "DAD", "ref_parent": "MOM"}
    s2 = {"pos": 1320, "ref_allele": "A", "alt_allele": "T", "alt_parent": "DAD", "ref_parent": "MOM"}
    cfg = _pc(heuristics={"multisnp-allele-check": True})
    # R1 shows ALT at s1 (DAD); R2 shows REF at s2 (MOM): the template is on both.
    r1 = _seg(h, "x", 99, 1000, _base_seq(100, {20: "G"}), mpos=1300)
    r2 = _seg(h, "x", 147, 1300, _base_seq(100, {20: "A"}), mpos=1000)
    assert match_informative_sites({"alt": [r1, r2], "ref": []}, [s1, s2], config=cfg)["alt"] == []
    # s2 at qpos 2 of the mate fails the margin rule: not emitted, so never credited.
    m2 = _seg(h, "y", 147, 1318, _base_seq(100, {2: "T"}), mpos=1000)
    y1 = _seg(h, "y", 99, 1000, _base_seq(100, {20: "G"}), mpos=1318)
    got = match_informative_sites({"alt": [y1, m2], "ref": []}, [s1, s2], config=cfg)["alt"]
    assert len(got) == 1 and [s["pos"] for s in got[0]["matches"]] == [1020]


def test_indel_cigar_template_rules_and_shifted_snv_window(tmp_path):
    h = _hdr()
    ref = _ref_map()
    norm = (1025, "", "CA", "ins")
    tract = repeat_tract(ref, 1025, "CA", "ins")
    alt_short = _indel_read(h, ins_at=1025, ins_seq="CA", start=1000, end=1030, q="t")
    other = _indel_read(h, del_at=1035, del_len=2, start=1031, end=1080, q="t")
    span_ref = _indel_read(h, start=1000, end=1052, q="t")
    beyond = _seg(h, "t", 147, 1300, "A" * 100)
    assert _indel_segment_call(alt_short, norm, tract, ref, 20) == "alt"
    assert _indel_segment_call(other, norm, tract, ref, 20) == "other"
    assert u_rc.indel_cigar_call(alt_short, other, norm, tract, ref, None) is None   # other indel
    assert u_rc.indel_cigar_call(alt_short, beyond, norm, tract, ref, None) == "alt"
    assert u_rc.indel_cigar_call(alt_short, span_ref, norm, tract, ref, None) is None  # conflict

    # Shared prefix trimmed from an SNV: AAAAAT>AAAAAG at 1000 is T>G at 1005. A read
    # starting at 1001 covers 1005 at qpos 4 but misses the anchor window [999, 1001).
    r = _seg(h, "s", 99, 1001, _base_seq(100, {4: "G"}), mpos=1400, tlen=500)
    m = _seg(h, "s", 147, 1400, "A" * 100, mpos=1001, tlen=-500)
    bam = _write_bam(tmp_path / "pref.bam", [r, m])
    region = {"chrom": "22", "start": 1000, "end": 1006}
    args = (bam, region, [], "AAAAAT", "AAAAAG", None, True, 500.0, 1000, 3, 1, 20, 151, 5)
    out, _ = collect_reads_snv(*args, config=_cfg(heuristics={"indel-cigar": True}))
    assert [x.query_name for x in out["alt"]] == ["s", "s"]


def test_minimal_period_needs_whole_units_and_del_tract_without_inner_bases():
    assert minimal_period("ACA") == 3 and minimal_period("ACAC") == 2 and minimal_period("AAAA") == 1
    ref = _ref_map()
    gapped = {k: v for k, v in ref.items() if not 1024 <= k < 1026}   # deleted bases unknown
    assert repeat_tract(gapped, 1024, "AC", "del") == (1020, 1032)


def test_primary_mate_pool_and_fallback_agree_on_overlap(tmp_path):
    h = _hdr()
    read = _seg(h, "q", 99, 1000, "A" * 100, mpos=1300, tlen=301)
    one_bp = _seg(h, "q", 147, 1300, "A", cigar=[(0, 1)], mpos=1000, tlen=-301)
    bam = _write_bam(tmp_path / "onebp.bam", [read, one_bp])
    with pysam.AlignmentFile(bam) as bf:
        r1 = next(r for r in bf.fetch("22", 1000, 1001) if r.flag == 99)
        pool = ReadWindowPool.from_intervals(bf, "22", [(999, 1001)], pad=600)
        assert pool.mate(r1, primary_only=True).reference_start == 1300   # 1 bp record at mpos
        assert primary_mate(bf, r1).reference_start == 1300
    # A primary mate record that starts after mpos does not overlap it: both refuse.
    read2 = _seg(h, "z", 99, 1000, "A" * 100, mpos=1290, tlen=400)
    late = _seg(h, "z", 147, 1300, "A" * 100, mpos=1000, tlen=-400)
    bam2 = _write_bam(tmp_path / "late.bam", [read2, late])
    with pysam.AlignmentFile(bam2) as bf:
        z1 = next(r for r in bf.fetch("22", 1000, 1001) if r.flag == 99)
        pool = ReadWindowPool.from_intervals(bf, "22", [(999, 1001)], pad=600)
        with pytest.raises(ValueError):
            pool.mate(z1, primary_only=True)
        with pytest.raises(ValueError):
            primary_mate(bf, z1)
        assert pool.mate(z1).reference_start == 1300                       # legacy semantics


# ------------------------------------------------------------- reporting
def test_strict_ambig_both():
    rec = {
        "region": {"chrom": "22", "start": 100, "end": 200}, "vartype": "DEL", "kid": "K",
        "dad": "D", "mom": "M", "dad_sites": ["10"], "mom_sites": [], "evidence_type": "readbacked",
        "dad_reads": ["r1", "r2"], "mom_reads": [], "cnv_dad_sites": ["5"], "cnv_mom_sites": ["6"],
        "cnv_evidence_type": "ALLELE-BALANCE",
    }
    strict = _pc(heuristics={"strict-ambig-both": True})
    assert summarize_record(rec, True, False, 10)["evidence_types"] == ["READBACKED"]
    assert summarize_record(rec, True, False, 10, config=strict)["evidence_types"] == ["AMBIGUOUS_BOTH"]
    assert summarize_record(rec, False, False, 10, config=strict) is None
    no_ab = dict(rec, cnv_dad_sites=[], cnv_mom_sites=[])
    assert summarize_record(no_ab, True, False, 10, config=strict)["evidence_types"] == ["READBACKED"]
    ab_only = dict(rec, dad_reads=["r1"], mom_reads=["r2"], cnv_dad_sites=["5", "6"], cnv_mom_sites=[])
    assert summarize_record(ab_only, True, False, 10)["evidence_types"] == ["ALLELE-BALANCE"]
    assert summarize_record(ab_only, True, False, 10, config=strict)["evidence_types"] == ["AMBIGUOUS_BOTH"]


# ------------------------------------------------------------- fragment length
def _pairs_bam(tmp_path, tlens, header=None):
    hdr = header or {"HD": {"VN": "1.6", "SO": "coordinate"},
                     "SQ": [{"SN": "1", "LN": 100000}, {"SN": "22", "LN": 100000}]}
    h = pysam.AlignmentHeader.from_dict(hdr)
    recs = []
    for i, t in enumerate(tlens):
        s = pysam.AlignedSegment(h)
        s.query_name, s.flag, s.reference_id = f"p{i}", 99, 1
        s.reference_start, s.mapping_quality = 1000 + 37 * i, 60
        s.query_sequence = "A" * 100
        s.cigartuples = [(0, 100)]
        s.query_qualities = pysam.qualitystring_to_array("I" * 100)
        s.next_reference_id, s.next_reference_start, s.template_length = 1, 1000 + 37 * i + t - 100, t
        recs.append(s)
    return _write_bam(tmp_path / "pairs.bam", recs, header=hdr)


def test_fragment_length_estimator_and_insert_metric(tmp_path):
    tlens = list(range(300, 400))
    bam = _pairs_bam(tmp_path, tlens)
    with pysam.AlignmentFile(bam) as bf:
        # 1600 / 16 streams = 100 templates per stream; all reads sit in the first
        # stream's span. Reads exist only on "22", so streams start there, not on "1".
        stats = estimate_fragment_stats(bf, 1600, 3, 5000)
        capped = estimate_fragment_stats(bf, 1000, 3, 5000)
        assert capped.n == 62                      # 63 per stream, then the 99.5% trim
        import numpy as np
        arr = np.array(tlens, dtype=float)
        kept = arr[arr <= np.percentile(arr, 99.5)]
        assert stats.n == len(kept) == 99
        assert stats.mean == pytest.approx(kept.mean())
        assert float(stats) == pytest.approx(kept.mean() + 3 * kept.std())
        legacy = estimate_insert_stats(bf, _pc(insert_size_max_sample=1000))
        assert not isinstance(legacy, FragmentStats)   # legacy value, unchanged
        pm = estimate_insert_stats(bf, _pc(insert_size_max_sample=1000,
                                                     heuristics={"sv-pair-model": True}))
        assert isinstance(pm, FragmentStats) and float(pm) == legacy
        assert pm.mean == pytest.approx(kept.mean())
        fl = estimate_insert_stats(bf, _pc(insert_size_max_sample=1600,
                                                     heuristics={"fragment-length": True}))
        assert float(fl) == pytest.approx(float(stats))
    empty = _pairs_bam(tmp_path / "e", []) if (tmp_path / "e").mkdir() is None else None
    with pysam.AlignmentFile(empty) as bf:
        fb = estimate_fragment_stats(bf, 1000, 3, 5000)
        assert float(fb) == 5000 and fb.source == "fallback_search_dist"
    h = _hdr()
    r = _seg(h, "r", 99, 1000, "A" * 100, tlen=-250)
    assert insert_metric(r, 151, None) == abs(-250 - 302)
    assert insert_metric(r, 151, _pc(heuristics={"fragment-length": True})) == 250


def test_insert_scan_once_per_bam_under_every_read_selection_combo(tmp_path, monkeypatch):
    bam = _pairs_bam(tmp_path, list(range(300, 400)))
    calls = {"legacy": 0, "streams": 0}
    orig_legacy = u_rc.estimate_concordant_insert_len
    orig_streams = u_rc.estimate_fragment_stats

    def count_legacy(*a, **k):
        calls["legacy"] += 1
        return orig_legacy(*a, **k)

    def count_streams(*a, **k):
        calls["streams"] += 1
        return orig_streams(*a, **k)

    monkeypatch.setattr(u_rc, "estimate_concordant_insert_len", count_legacy)
    monkeypatch.setattr(u_rc, "estimate_fragment_stats", count_streams)
    dnms = [{"chrom": "22", "start": 1, "end": 2, "kid": "K", "vartype": "POINT", "bam": bam, "cram_ref": None}]
    for heur in ({}, {"sv-pair-model": True}, {"fragment-length": True},
                 {"fragment-length": True, "sv-pair-model": True}):
        for threads in (1, 2):
            calls.update(legacy=0, streams=0)
            cfg = _pc(threads=threads, heuristics=heur, insert_size_max_sample=1000)
            with u_rc.ThreadLocalWorkerPool() as pool:
                u_rc.compute_concordant_upper_lens(dnms, {}, cfg, pool, lambda d, p, b: False)
            assert calls["legacy"] + calls["streams"] == 1, (heur, threads, calls)


# ------------------------------------------------------------- ablation rule
def _fake_eval(conc, disc):
    """Tune evaluation with ``conc``/``disc`` per stratum; concordant items spread over 4 blocks."""
    gs, items = {}, {}
    for s, prefix in (("snv_pseudo_dnms", "pseudo_snv_"), ("indel_pseudo_dnms", "pseudo_indel_"),
                      ("sv_events", "sv_event_")):
        c, d = conc[s], disc[s]
        gs[s] = {"n_total": 300, "n_phased": c + d, "n_concordant": c, "n_discordant": d,
                 "n_ambiguous": 0, "n_unphased": 0, "n_missing": 0,
                 "discordance_rate": (d / (c + d)) if c + d else None}
        for i in range(c):
            items[f"{prefix}{i:04d}"] = {"outcome": "concordant", "block_id": i % 4, "split": "tune"}
    return {"splits": {"tune": {"gated_strata": gs}}, "item_outcomes": items}


def test_ablation_constants_and_decision_rule():
    from bench.truth.ablate import ORDER, SAFETY, decide

    assert sorted(ORDER) == sorted(DEFAULT_HEURISTICS) and len(ORDER) == len(set(ORDER))
    assert SAFETY == {"cigar-qc", "max-reads", "primary-mate", "strict-ambig-both"}
    blocks = [0, 1, 2, 3]
    base_c = {"snv_pseudo_dnms": 100, "indel_pseudo_dnms": 50, "sv_events": 10}
    base_d = {"snv_pseudo_dnms": 1, "indel_pseudo_dnms": 1, "sv_events": 0}
    cur = _fake_eval(base_c, base_d)

    gain = decide("fragment-length", _fake_eval(dict(base_c, snv_pseudo_dnms=103), base_d), cur, blocks)
    # threshold max(2, ceil(1% of 101)) = 2; per-block deltas (1, 1, 1, 0) never negative
    assert gain["accepted"] and gain["reason"] == "gain"
    assert gain["per_stratum"]["snv_pseudo_dnms"]["threshold"] == 2
    assert gain["per_stratum"]["snv_pseudo_dnms"]["bootstrap_ci95"][0] >= 0

    small = decide("fragment-length", _fake_eval(dict(base_c, snv_pseudo_dnms=101), base_d), cur, blocks)
    assert not small["accepted"] and small["reason"] == "no qualifying gain"

    lost = decide("fragment-length", _fake_eval(dict(base_c, snv_pseudo_dnms=99), base_d), cur, blocks)
    assert not lost["accepted"] and lost["reason"].startswith("A2")

    neutral_safety = decide("cigar-qc", _fake_eval(base_c, base_d), cur, blocks)
    assert neutral_safety["accepted"] and neutral_safety["reason"].startswith("safety")
    neutral_other = decide("template-chaining", _fake_eval(base_c, base_d), cur, blocks)
    assert not neutral_other["accepted"]

    # +1 discordant INDEL (n_phased < 100 -> count rule) fails A2 even for a safety switch.
    worse = decide("max-reads", _fake_eval(base_c, dict(base_d, indel_pseudo_dnms=2)), cur, blocks)
    assert not worse["accepted"] and worse["worse_strata"] == ["indel_pseudo_dnms"]


def test_committed_tune_ablation_artifact():
    import json

    from bench.truth.ablate import ORDER

    path = REPO_ROOT / "bench/results/step6_ablation_tune.json"
    text = path.read_text(encoding="utf-8")
    data = json.loads(text)
    # Sealed: tune only, no per-item outcomes, nothing from the hold-out blocks.
    assert data["meta"]["splits_computed"] == ["tune"]
    assert "item_outcomes" not in text and "holdout" not in text
    # The all-off run reproduced Step 5 item for item before any decision.
    assert data["step5_parity"]["passed"] is True and data["step5_parity"]["n_mismatched"] == 0
    assert [d["switch"] for d in data["cumulative"]] == list(ORDER)
    accepted = sorted(d["switch"] for d in data["cumulative"] if d["accepted"])
    assert data["selected_switches"] == accepted
    for d in data["cumulative"]:
        assert d["accepted"] == (d["a2"]["passed"] and (
            any(g["gain"] for g in d["per_stratum"].values())
            or (d["is_safety_switch"] and not d["worse_strata"])
        ))
    for counts in [data["baseline_counts"], data["selected_counts"]] + [
        d["candidate_counts"] for d in data["cumulative"]
    ]:
        assert all(counts[s]["n_missing"] == 0 for s in counts)
    assert data["selected_a2_vs_step5"]["passed"] is True
    # Step 8 froze the shipped defaults to exactly this selection.
    assert sorted(k for k, v in DEFAULT_HEURISTICS.items() if v) == data["selected_switches"]


# ------------------------------------------------------------- whole-run checks
def test_all_switches_on_runs_and_is_deterministic_across_threads(tmp_path):
    bed = tmp_path / "subset.bed"
    bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n"
        "22\t21088145\t21088146\tNA12878\tPOINT\n"
        "22\t43101462\t43102189\tNA12878\tDEL\n"
        "22\t36088019\t36094371\tNA12878\tDEL\n",
        encoding="utf-8",
    )
    hashes = set()
    for threads in (1, 2, 4):
        out = tmp_path / f"all_on_t{threads}.bed"
        unfazed(_pc(
            dnms=str(bed), sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"),
            bam_pairs=[("NA12878", str(REPO_ROOT / "test/data/NA12878.bam"))],
            threads=threads, output_type="bed", verbose=True, include_ambiguous=True,
            quiet=True, outfile=str(out), build="37",
            heuristics={k: True for k in DEFAULT_HEURISTICS},
        ))
        hashes.add(hashlib.sha256(out.read_bytes()).hexdigest())
        assert out.read_text().startswith("#chrom")
    assert len(hashes) == 1
