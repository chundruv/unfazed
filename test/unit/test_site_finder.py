"""Unit tests for Step 3: unified interval-merged site sweep, binary_search boundary, sentinel guards, 1,020-SV cohort, and loud failures."""

import copy
import json
import os
from pathlib import Path
import subprocess
import sys

import pysam
import pytest
from cyvcf2 import VCF

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from bench.make_synthetic_cohort import (
    build_sv_cohort,
    make_sample_names,
    write_ped_file,
)
import unfazed.informative_site_finder as u_isf
import unfazed.read_collector as u_rc
import unfazed.site_searcher as u_ss
import unfazed.snv_phaser as u_snv
import unfazed.sv_phaser as u_sv
from unfazed.unfazed import parse_ped, read_vars_vcf, unfazed
from unfazed.utils import (
    ContigResolver,
    PhasingConfig,
    SkipRecorder,
    ThreadLocalWorkerPool,
    VariantProcessingError,
)


def _legacy_per_dnm_reference_find(dnms, pedigrees, vcf_path: str, extra: int, whole_region: bool, cfg: PhasingConfig):
    """Reference per-DNM site finder calling get_position directly (deduplicated by pos)."""
    vcf = VCF(vcf_path)
    try:
        sample_dict = {name: i for i, name in enumerate(vcf.samples)}
        resolver = ContigResolver.from_vcf(vcf, path=vcf_path)
        out = []
        for orig in dnms:
            d = dict(orig)
            d.pop("candidate_sites", None)
            d.pop("het_sites", None)
            if u_isf.autophaseable(d, pedigrees, cfg.build):
                out.append(d)
                continue
            kid = d["kid"]
            dad = pedigrees[kid]["dad"]
            mom = pedigrees[kid]["mom"]
            if any(s not in sample_dict for s in (kid, dad, mom)):
                out.append(d)
                continue
            kid_idx, dad_idx, mom_idx = sample_dict[kid], sample_dict[dad], sample_dict[mom]
            cands = {}
            hets = {}
            for var in u_isf.get_position(vcf, d, extra, whole_region, resolver=resolver):
                if len(var.ALT) != 1 or len(var.REF) > 1 or ("*" in var.ALT or len(var.ALT[0]) > 1):
                    continue
                if var.CHROM == "X" and pedigrees[kid]["sex"] == 1:
                    continue
                if (d["end"] - d["start"]) < 20 and var.start in range(d["start"], d["end"]):
                    continue
                gts = var.gt_types
                rds = var.gt_ref_depths
                ads = var.gt_alt_depths
                gqs = var.gt_quals
                if (
                    gts[kid_idx] == 1
                    and u_isf.is_high_quality_site(dad_idx, rds, ads, gts, gqs, cfg)
                    and u_isf.is_high_quality_site(mom_idx, rds, ads, gts, gqs, cfg)
                ):
                    hets.setdefault(
                        var.start,
                        {"pos": var.start, "ref_allele": var.REF, "alt_allele": var.ALT[0]},
                    )
                cand = {"pos": var.start, "ref_allele": var.REF, "alt_allele": var.ALT[0]}
                if whole_region and "vartype" in d:
                    cand["kid_allele"] = u_isf.get_kid_allele(
                        d, gts, rds, ads, kid_idx, dad_idx, mom_idx, cfg
                    )
                    if not cand["kid_allele"]:
                        continue
                elif gts[kid_idx] != 1 or not u_isf.is_high_quality_site(
                    kid_idx, rds, ads, gts, gqs, cfg
                ):
                    continue
                if not (
                    u_isf.is_high_quality_site(dad_idx, rds, ads, gts, gqs, cfg)
                    and u_isf.is_high_quality_site(mom_idx, rds, ads, gts, gqs, cfg)
                ):
                    continue
                parents = u_isf._assign_mendelian_parents(gts[dad_idx], gts[mom_idx], dad, mom)
                if parents is None:
                    continue
                cand["alt_parent"], cand["ref_parent"] = parents
                if gts[kid_idx] in (3, 0):
                    parent_gts = [gts[dad_idx], gts[mom_idx]]
                    if 1 in parent_gts and (3 in parent_gts or 0 in parent_gts):
                        if any(pg in (3, 0) and gts[kid_idx] == pg for pg in parent_gts):
                            continue
                cands.setdefault(var.start, cand)
            d["candidate_sites"] = [cands[p] for p in sorted(cands)]
            d["het_sites"] = [hets[p] for p in sorted(hets)]
            out.append(d)
        return out
    finally:
        vcf.close()


def test_unified_sweep_matches_per_dnm_get_position_for_snvs_and_svs():
    sites_path = str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz")
    ped = parse_ped(str(REPO_ROOT / "test/data/trio.ped"), {"NA12878"}, quiet=True)
    snvs = [
        d
        for d in read_vars_vcf(str(REPO_ROOT / "test/data/trio_hets_snvs_chr22.vcf.gz"))
        if d["kid"] == "NA12878"
    ]
    svs = [
        d
        for d in read_vars_vcf(str(REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz"))
        if d["kid"] == "NA12878"
    ]

    for threads in (1, 2, 4):
        cfg = PhasingConfig(sites=sites_path, threads=threads, search_dist=5000, build="37")
        ref_snvs = _legacy_per_dnm_reference_find(snvs, ped, sites_path, 5000, False, cfg)
        got_snvs_sub = u_isf.find(
            copy.deepcopy(snvs), ped, sites_path, 5000, threads, "37", 1000, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=False, config=cfg, use_sample_subset=True,
        )
        got_snvs_full = u_isf.find_many(
            copy.deepcopy(snvs), ped, sites_path, 5000, threads, "37",
            whole_region=False, config=cfg, use_sample_subset=False,
        )
        assert got_snvs_sub == ref_snvs
        assert got_snvs_full == ref_snvs

        # SV whole_region=True (search_dist=0) AND whole_region=False (search_dist=5000) on the SAME list
        sv_list = copy.deepcopy(svs)
        cfg_cnv = PhasingConfig(sites=sites_path, threads=threads, search_dist=0, build="37")
        ref_sv_cnv = _legacy_per_dnm_reference_find(svs, ped, sites_path, 0, True, cfg_cnv)
        got_sv_cnv = u_isf.find(
            sv_list, ped, sites_path, 0, threads, "37", 1, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=True, config=cfg_cnv,
        )
        assert got_sv_cnv == ref_sv_cnv

        # Second pass on the exact same sv_list gets fresh lists (no stale CNV sites leaked)
        ref_sv_rb = _legacy_per_dnm_reference_find(svs, ped, sites_path, 5000, False, cfg)
        got_sv_rb = u_isf.find(
            sv_list, ped, sites_path, 5000, threads, "37", 1, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=False, config=cfg,
        )
        assert got_sv_rb == ref_sv_rb


def test_get_position_line32_quirk_and_position_deduplication(tmp_path):
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=100000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
    )
    # Sites at 1-based POS:
    # - 9000 (near start=10000)
    # - 12500 (in overlap zone [10001, 15000] when start=10000, end=15001, extra=5000; also duplicated as decomposed row!)
    # - 17000 (near end=15000/15001: outside start+5000=15000, inside end+5000=20001 ONLY if end-start > 5000!)
    rows = [
        "22\t9000\t.\tA\tG\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n",
        "22\t12500\t.\tC\tT\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/1:15,15:99\n",
        "22\t12500\t.\tC\tA\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/0:30,0:99\t0/1:15,15:99\n",
        "22\t17000\t.\tG\tC\t99\tPASS\t.\tGT:AD:GQ\t0/1:15,15:99\t0/1:15,15:99\t0/0:30,0:99\n",
    ]
    raw_vcf = tmp_path / "quirk.vcf"
    gz_vcf = tmp_path / "quirk.vcf.gz"
    raw_vcf.write_text(hdr + "".join(rows), encoding="utf-8")
    pysam.tabix_compress(str(raw_vcf), str(gz_vcf), force=True)
    pysam.tabix_index(str(gz_vcf), preset="vcf", force=True)

    ped = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": "2"}}
    dnms = [
        # Exact boundary: end - start == 5000 (NOT > 5000) -> only [5000, 15000] queried -> POS 17000 excluded!
        {"chrom": "22", "start": 10000, "end": 15000, "kid": "KID", "vartype": "DEL"},
        # 1 bp larger: end - start == 5001 (> 5000) -> [5000, 15000] U [10001, 20001] -> POS 17000 included!
        {"chrom": "chr22", "start": 10000, "end": 15001, "kid": "KID", "vartype": "DEL"},
    ]
    cfg = PhasingConfig(sites=str(gz_vcf), search_dist=5000, threads=1, build="37")
    res = u_isf.find(
        dnms, ped, str(gz_vcf), 5000, 1, "37", 1, True,
        cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
        whole_region=False, config=cfg,
    )
    # 0-based start coordinates are POS - 1: 8999, 12499, 16999; POS 12500 deduplicated to a single entry!
    assert [c["pos"] for c in res[0]["candidate_sites"]] == [8999, 12499]
    assert [c["pos"] for c in res[1]["candidate_sites"]] == [8999, 12499, 16999]
    assert [h["pos"] for h in res[1]["het_sites"]] == [8999, 12499, 16999]


def test_binary_search_boundary_and_order_regression():
    # 1) Only site at pos == end -> pivot rule (start <= pos < end) fails -> returns []
    assert u_ss.binary_search(100, 200, [{"pos": 200}]) == []
    assert u_ss.binary_search(100, 200, [{"pos": 99}, {"pos": 200}, {"pos": 201}]) == []
    assert u_ss.binary_search(100, 200, []) == []

    # 2) Pivot strictly inside [start, end) -> right walk (start <= pos <= end) DOES include pos == end,
    #    left walk includes pos == start, and returned order is [pivot, right..., left...]!
    sites = [
        {"pos": 99, "id": "before"},
        {"pos": 100, "id": "at_start"},
        {"pos": 130, "id": "left_mid"},
        {"pos": 150, "id": "pivot"},
        {"pos": 180, "id": "right_mid"},
        {"pos": 200, "id": "at_end"},
        {"pos": 201, "id": "after"},
    ]
    matched = u_ss.binary_search(100, 200, sites)
    assert [m["id"] for m in matched] == [
        "pivot",
        "right_mid",
        "at_end",
        "left_mid",
        "at_start",
    ]


def test_lazy_gt_decoding_and_cyvcf2_sentinel_guards(tmp_path):
    # 1) Prove AD and GQ are never decoded when GT alone rules out all overlapping DNMs
    class _TrapHomozygousVariant:
        CHROM = "22"
        POS = 1050
        start = 1049
        REF = "A"
        ALT = ["G"]
        gt_types = [0, 1, 0]  # kid is HOM_REF (0) in SNV mode -> ineligible by GT alone

        @property
        def gt_ref_depths(self):
            raise AssertionError("gt_ref_depths must not be decoded when kid GT is ineligible")

        @property
        def gt_alt_depths(self):
            raise AssertionError("gt_alt_depths must not be decoded when kid GT is ineligible")

        @property
        def gt_quals(self):
            raise AssertionError("gt_quals must not be decoded when kid GT is ineligible")

    class _FakeVCF:
        samples = ["KID", "DAD", "MOM"]
        seqnames = ["22"]

        def __call__(self, region):
            return [_TrapHomozygousVariant()]

        def close(self):
            pass

    pool = ThreadLocalWorkerPool()
    try:
        ctx = pool.get_context()
        fake = _FakeVCF()
        ctx._vcfs[("fake.vcf.gz", frozenset({"KID", "DAD", "MOM"}))] = (
            fake,
            {"KID": 0, "DAD": 1, "MOM": 2},
            ContigResolver(["22"]),
        )
        ped = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": "2"}}
        dnms = [{"chrom": "22", "start": 1000, "end": 1001, "kid": "KID", "vartype": "POINT"}]
        cfg = PhasingConfig(sites="fake.vcf.gz", threads=1)
        out = u_isf.find(
            dnms, ped, "fake.vcf.gz", 5000, 1, "37", 1000, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=False, config=cfg, worker_pool=pool,
        )
        assert out[0]["candidate_sites"] == []
        assert out[0]["het_sites"] == []
    finally:
        pool.close_all()

    # 2) Sentinel values (-1 for missing AD/GQ, GT_UNKNOWN=2 for ./., and 0,0 depths on DUP with min_depth=0)
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=50000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
    )
    records = [
        # Missing AD (.,.) -> -1 sentinel
        "22\t1100\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ\t0/1:.,.:99\t0/1:15,15:99\t0/0:30,0:99\n",
        # Missing GQ (.) -> -1.0 sentinel
        "22\t1200\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ\t0/1:10,25:.\t0/1:15,15:99\t0/0:30,0:99\n",
        # Missing FORMAT/AD and FORMAT/GQ tags altogether
        "22\t1300\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/1\t0/0\n",
        # DUP site where kid has valid 0/1:10,25:99 but DAD has 0,0 depth (previously ZeroDivisionError!)
        "22\t1400\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ\t0/1:10,25:99\t0/1:0,0:99\t0/0:30,0:99\n",
        # Missing GT (./.) in parent
        "22\t1500\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ\t0/1:10,25:99\t./.:15,15:99\t0/0:30,0:99\n",
        # One clean valid DUP site (DAD 1/1, MOM 0/0, KID 0/1 with 25/35 = 0.71 >= 0.67 -> wait: legacy DUP rule
        # rejects dad_ab+mom_ab < 1 when kid_ab > 0.5, so use DAD 1/1 (ab=1.0) + MOM 0/1 (ab=0.5) -> sum=1.5 > 1, kid_ab=0.71 >= 0.67!)
        "22\t1600\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ\t0/1:10,25:99\t1/1:0,30:99\t0/1:15,15:99\n",
    ]
    raw_v = tmp_path / "sentinels.vcf"
    gz_v = tmp_path / "sentinels.vcf.gz"
    raw_v.write_text(hdr + "".join(records), encoding="utf-8")
    pysam.tabix_compress(str(raw_v), str(gz_v), force=True)
    pysam.tabix_index(str(gz_v), preset="vcf", force=True)

    ped = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": "2"}}
    dup_dnm = [{"chrom": "22", "start": 1000, "end": 2000, "kid": "KID", "vartype": "DUP"}]
    cfg0 = PhasingConfig(sites=str(gz_v), min_depth=0, min_gt_qual=0, search_dist=0)
    res = u_isf.find(
        dup_dnm, ped, str(gz_v), 0, 1, "37", 1, True,
        cfg0.ab_homref, cfg0.ab_homalt, cfg0.ab_het, 0, 0,
        whole_region=True, config=cfg0,
    )
    assert [c["pos"] for c in res[0]["candidate_sites"]] == [1599]


def test_multiread_proc_min_1_equals_default_for_snv_and_sv(tmp_path):
    # Verify --multiread-proc-min 1 produces byte-identical output to default (1000) for both SNVs and SVs
    for label, dnm_vcf, expected_file in [
        ("snv", "test/data/trio_hets_snvs_chr22.vcf.gz", "snv_vcf_to_bed.bed"),
        ("sv", "test/data/trio_hets_svs_chr22.vcf.gz", "sv_vcf_to_bed.bed"),
    ]:
        out_def = tmp_path / f"{label}_def.bed"
        out_mr1_t1 = tmp_path / f"{label}_mr1_t1.bed"
        out_mr1_t2 = tmp_path / f"{label}_mr1_t2.bed"

        common = dict(
            dnms=str(REPO_ROOT / dnm_vcf),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"),
            bam_pairs=[("NA12878", str(REPO_ROOT / "test/data/NA12878.bam"))],
            output_type="bed",
            verbose=True,
            quiet=True,
            build="38",
        )
        unfazed(PhasingConfig(**common, threads=2, multiread_proc_min=1000, outfile=str(out_def)))
        unfazed(PhasingConfig(**common, threads=1, multiread_proc_min=1, outfile=str(out_mr1_t1)))
        unfazed(PhasingConfig(**common, threads=2, multiread_proc_min=1, outfile=str(out_mr1_t2)))

        expected_bytes = (REPO_ROOT / "test/golden/expected" / expected_file).read_bytes()
        assert out_def.read_bytes() == expected_bytes
        assert out_mr1_t1.read_bytes() == expected_bytes
        assert out_mr1_t2.read_bytes() == expected_bytes


def test_1020_sv_cohort_site_finding_and_cnv_phasing(tmp_path):
    # Build the 20-kid x 51 = 1,020 SV cohort (which previously crashed with KeyError: 17779108 in find_many)
    sample_names, trios = make_sample_names(n_trios=20, total_samples=60)
    ped_path = tmp_path / "cohort20.ped"
    write_ped_file(ped_path, trios)
    sv1020 = build_sv_cohort(
        source_sv_vcf=REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz",
        trios=trios,
        n_kids=20,
        out_vcf_gz=tmp_path / "sv_1020.vcf.gz",
        out_bed=tmp_path / "sv_1020.bed",
    )
    assert sv1020["n_total_svs"] == 1020

    # Build a compact 60-sample sites VCF covering two SV islands so all 1,020 SVs sweep fast in unit tests
    src_sites = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"
    sites60_raw = tmp_path / "sites60.vcf"
    sites60_gz = tmp_path / "sites60.vcf.gz"
    with pysam.TabixFile(str(src_sites)) as tbx:
        hdr_lines = []
        for h in tbx.header:
            if h.startswith("#CHROM\t"):
                hdr_lines.append("\t".join(h.split("\t")[:9] + sample_names))
            else:
                hdr_lines.append(h)
        body = []
        for s, e in ((17765000, 17785000), (25795000, 25805000), (43096000, 43108000)):
            for row in tbx.fetch("22", s, e):
                parts = row.split("\t")
                trio_str = "\t".join(parts[9:12])
                body.append((int(parts[1]), "\t".join(parts[:9]) + ("\t" + trio_str) * 20))
    # Deduplicate and sort
    by_pos = {}
    for pos1, line in body:
        by_pos.setdefault(pos1, line)
    sites60_raw.write_text(
        "\n".join(hdr_lines + [by_pos[p] for p in sorted(by_pos)]) + "\n",
        encoding="utf-8",
    )
    pysam.tabix_compress(str(sites60_raw), str(sites60_gz), force=True)
    pysam.tabix_index(str(sites60_gz), preset="vcf", force=True)

    kids = {k for k, _, _ in trios}
    ped = parse_ped(str(ped_path), kids, quiet=True)
    dnms_1020 = list(read_vars_vcf(sv1020["vcf"]))
    assert len(dnms_1020) == 1020

    for threads in (1, 2):
        cfg = PhasingConfig(sites=str(sites60_gz), threads=threads, build="37", quiet=True)
        cnv_recs = u_sv.run_cnv_phasing(
            dnms_1020, ped, str(sites60_gz), threads, "37", 1000,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            config=cfg,
        )
        # 4 CNV-phased DEL rows in those windows (17770349, 25692160, 43101462, 43101463) x 20 kids = 80 records!
        assert len(cnv_recs) == 80
        rb_annotated = u_isf.find(
            copy.deepcopy(dnms_1020), ped, str(sites60_gz), 5000, threads, "37", 1000, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=False, config=cfg,
        )
        assert len(rb_annotated) == 1020


def test_injected_errors_exit_nonzero_name_variant_and_keep_outputs_clean(tmp_path, monkeypatch, capsys):
    ped_path = str(REPO_ROOT / "test/data/trio.ped")
    sites_path = str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz")
    bam_path = str(REPO_ROOT / "test/data/NA12878.bam")

    dnm_bed = tmp_path / "two_snvs.bed"
    dnm_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n"
        "22\t21088145\t21088146\tNA12878\tPOINT\n",
        encoding="utf-8",
    )

    # 1) In-process injected failure in snv_phaser worker at -t 1 and -t 2 names the failing variant key
    orig_collect = u_snv.collect_reads_snv

    def boom_collect(bam_name, region, *args, **kwargs):
        if int(region["start"]) == 21088145:
            raise RuntimeError("injected_bam_corruption")
        return orig_collect(bam_name, region, *args, **kwargs)

    monkeypatch.setattr(u_snv, "collect_reads_snv", boom_collect)
    for threads in (1, 2):
        out_f = tmp_path / f"should_not_exist_t{threads}.bed"
        cfg = PhasingConfig(
            dnms=str(dnm_bed),
            sites=sites_path,
            ped=ped_path,
            bam_pairs=[("NA12878", bam_path)],
            threads=threads,
            output_type="bed",
            quiet=False,
            outfile=str(out_f),
            build="37",
        )
        with pytest.raises(VariantProcessingError) as exc_info:
            unfazed(cfg)
        err_msg = str(exc_info.value)
        assert "22_21088145_21088146_NA12878_POINT" in err_msg
        assert "22:21088145-21088146" in err_msg
        assert "injected_bam_corruption" in err_msg
        assert not out_f.exists(), "Output file must not be written when phasing aborts"
    monkeypatch.setattr(u_snv, "collect_reads_snv", orig_collect)

    # 2) In-process injected failure during site finding at -t 2 names the variant key
    orig_hq = u_isf.is_high_quality_site

    def boom_hq(*args, **kwargs):
        raise ZeroDivisionError("injected_site_error")

    monkeypatch.setattr(u_isf, "is_high_quality_site", boom_hq)
    with pytest.raises(VariantProcessingError) as exc_site:
        unfazed(
            PhasingConfig(
                dnms=str(dnm_bed),
                sites=sites_path,
                ped=ped_path,
                bam_pairs=[("NA12878", bam_path)],
                threads=2,
                output_type="bed",
                quiet=True,
                outfile=str(tmp_path / "never.bed"),
                build="37",
            )
        )
    assert "NA12878_POINT" in str(exc_site.value)
    assert "injected_site_error" in str(exc_site.value)
    monkeypatch.setattr(u_isf, "is_high_quality_site", orig_hq)
    _ = capsys.readouterr()

    # 3) Subprocess CLI check: injected error exits non-zero, stderr names variant, stdout (VCF and BED) is empty!
    subset_vcf_raw = tmp_path / "err_dnm.vcf"
    subset_vcf_gz = tmp_path / "err_dnm.vcf.gz"
    with pysam.TabixFile(str(REPO_ROOT / "test/data/trio_hets_snvs_chr22.vcf.gz")) as tbx:
        hdr_lines = list(tbx.header)
        rec_line = next(tbx.fetch("22", 18844940, 18844945))
    subset_vcf_raw.write_text("\n".join(hdr_lines + [rec_line]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(subset_vcf_raw), str(subset_vcf_gz), force=True)
    pysam.tabix_index(str(subset_vcf_gz), preset="vcf", force=True)

    driver = tmp_path / "inject_cli_error.py"
    driver.write_text(
        "import sys\n"
        f"sys.path.insert(0, {str(REPO_ROOT)!r})\n"
        "import unfazed.snv_phaser as u_snv\n"
        "from unfazed.__main__ import main\n"
        "def _boom(*a, **kw): raise RuntimeError('cli_injected_boom')\n"
        "u_snv.collect_reads_snv = _boom\n"
        "sys.exit(main() or 0)\n",
        encoding="utf-8",
    )
    for out_fmt in ("vcf", "bed"):
        out_file = tmp_path / f"cli_fail.{out_fmt}"
        proc_stdout = subprocess.run(
            [
                sys.executable,
                str(driver),
                "-d",
                str(subset_vcf_gz),
                "-s",
                sites_path,
                "-p",
                ped_path,
                "-g",
                "37",
                "-t",
                "2",
                "-o",
                out_fmt,
                "--bam-pairs",
                f"NA12878:{bam_path}",
            ],
            capture_output=True,
            text=True,
        )
        assert proc_stdout.returncode != 0
        assert proc_stdout.stdout == ""
        assert "22_18844941_18844942_NA12878_POINT" in proc_stdout.stderr
        assert "cli_injected_boom" in proc_stdout.stderr

        proc_file = subprocess.run(
            [
                sys.executable,
                str(driver),
                "-d",
                str(subset_vcf_gz),
                "-s",
                sites_path,
                "-p",
                ped_path,
                "-g",
                "37",
                "-t",
                "2",
                "-o",
                out_fmt,
                "--bam-pairs",
                f"NA12878:{bam_path}",
                "--outfile",
                str(out_file),
            ],
            capture_output=True,
            text=True,
        )
        assert proc_file.returncode != 0
        assert proc_file.stdout == ""
        assert not out_file.exists()


def test_skip_summary_goes_only_to_stderr_unless_quiet(tmp_path):
    # 3 DNMs: 1 with 0 informative sites (22:100-101), 1 with 0 overlapping reads (22:16050035-16050036), 1 phaseable (18844941)
    dnm_bed = tmp_path / "skip_test.bed"
    dnm_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t100\t101\tNA12878\tPOINT\n"
        "22\t16050035\t16050036\tNA12878\tPOINT\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n",
        encoding="utf-8",
    )
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO_ROOT) + (
        os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
    )
    base_cmd = [
        sys.executable,
        "-m",
        "unfazed",
        "-d",
        str(dnm_bed),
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
        "--bam-pairs",
        f"NA12878:{REPO_ROOT / 'test/data/NA12878.bam'}",
    ]

    proc_loud = subprocess.run(base_cmd, env=env, capture_output=True, text=True, check=True)
    proc_quiet = subprocess.run(base_cmd + ["--quiet"], env=env, capture_output=True, text=True, check=True)

    # BED stdout is 100% identical between default and --quiet; skip summary is ONLY on stderr when not --quiet
    assert proc_loud.stdout == proc_quiet.stdout
    assert "Skip summary" not in proc_loud.stdout
    assert "Skip summary: no_informative_sites=1, no_overlapping_reads=1" in proc_loud.stderr
    assert "Skip summary" not in proc_quiet.stderr


def test_step3_recorded_samples_timings_and_sv1020_benchmark():
    bench_path = REPO_ROOT / "bench/results/step3_site_finder_bench.json"
    assert bench_path.exists(), f"Missing Step 3 benchmark record: {bench_path}"
    data = json.loads(bench_path.read_text(encoding="utf-8"))
    assert "cyvcf2_samples_subset_timings" in data
    st = data["cyvcf2_samples_subset_timings"]
    assert st["outputs_identical"] is True
    assert st["snv_1230_bcf_600_full"]["all_600_sec"] > 0
    assert st["snv_1230_bcf_600_full"]["subset_45_sec"] > 0
    assert st["snv_82_bcf_600_full"]["all_600_sec"] > 0
    assert st["snv_82_bcf_600_full"]["subset_3_sec"] > 0
    assert st["snv_82_vcf_gz_600_islands"]["all_600_sec"] > 0
    assert st["snv_82_vcf_gz_600_islands"]["subset_3_sec"] > 0

    sv1020 = data["sv_1020_cohort"]
    assert sv1020["t1_full_default"]["exit_code"] == 0
    assert sv1020["t1_full_default"]["phased_bed_rows"] == 540
    assert sv1020["t1_vs_t2_no_extended"]["t1_equals_t2_raw_sha256"] is True
