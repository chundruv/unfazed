"""Unit tests for Step 3: unified interval-merged site sweep, binary_search boundary, sentinel guards, 1,020-SV cohort, and loud failures."""

import copy
import hashlib
import importlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import warnings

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
    DEFAULT_FIXES,
    ContigResolver,
    PhasingConfig,
    SkipRecorder,
    ThreadLocalWorkerPool,
    VariantProcessingError,
)


LEGACY_REV = "2d5c57c"  # v1.0.3 (last commit before this branch touched unfazed/)

# Intended differences between the sweep and v1.0.3 find(), none of which occur in
# the inputs compared below unless a test says so:
# 1. Exact repeats are dropped. v1.0.3 queried an SV's start and end windows
#    separately, so a record inside both windows was emitted twice. The sweep
#    merges the windows and keeps each (pos, ref, alt) once. _legacy_dedup()
#    applies the same reduction to v1.0.3's lists before comparing.
# 2. cyvcf2 sentinel guards. Same outcome as v1.0.3 where exercised: fully
#    missing AD/GQ and "./." (parity fixture rows 9500/12000), and a DUP site
#    whose parent has zero AD depth (v1.0.3 computes a NaN allele balance from
#    numpy scalars, then rejects the site on parental quality; see
#    test_zero_depth_dup_parent_rejected_by_v103_and_sweep). Read from code, not
#    exercised: a kid with exactly one missing AD value (e.g. "AD=.,12") at a DEL
#    site was usable in v1.0.3 and is rejected now.
# 3. Read from code, not exercised: tabix windows are clamped to start >= 1
#    (v1.0.3 built negative regions for DNMs within search_dist of the contig start).
# 4. Contig names resolve against the sites header (Step 2 ContigResolver)
#    instead of v1.0.3's get_prefix() + str.strip("chr"); see
#    test_config_and_contigs.py::test_chr_prefix_mismatch_legacy_window_and_invalid_contig.
LEGACY_INTENDED_DIFFERENCES = (
    "exact_repeat_dedup",
    "sentinel_guards",
    "window_clamp",
    "contig_resolution",
)


@pytest.fixture(scope="module")
def legacy_isf(tmp_path_factory):
    """v1.0.3 informative_site_finder loaded from git into a throwaway package."""
    pkg_name = "unfazed_v103_legacy"
    pkg_dir = tmp_path_factory.mktemp("legacy") / pkg_name
    pkg_dir.mkdir()
    for name in ("utils.py", "informative_site_finder.py"):
        proc = subprocess.run(
            ["git", "show", f"{LEGACY_REV}:unfazed/{name}"],
            cwd=str(REPO_ROOT),
            capture_output=True,
        )
        if proc.returncode != 0:
            pytest.skip(f"v1.0.3 source unavailable from git ({LEGACY_REV}): {proc.stderr!r}")
        (pkg_dir / name).write_bytes(proc.stdout)
    (pkg_dir / "__init__.py").write_text("", encoding="utf-8")
    spec = importlib.util.spec_from_file_location(
        pkg_name, pkg_dir / "__init__.py", submodule_search_locations=[str(pkg_dir)]
    )
    pkg = importlib.util.module_from_spec(spec)
    sys.modules[pkg_name] = pkg
    spec.loader.exec_module(pkg)
    try:
        yield importlib.import_module(f"{pkg_name}.informative_site_finder")
    finally:
        for mod in [m for m in sys.modules if m == pkg_name or m.startswith(pkg_name + ".")]:
            del sys.modules[mod]


def _legacy_dedup(sites):
    """Drop exact repeats (intended difference 1), keeping first occurrences in order."""
    out = []
    for s in sites:
        if s not in out:
            out.append(s)
    return out


def _run_legacy_find(legacy_isf, dnms, ped, sites_path, search_dist, whole_region, cfg):
    # multithread_proc_min above len(dnms) selects v1.0.3's per-variant find() path.
    res = legacy_isf.find(
        copy.deepcopy(dnms), ped, sites_path, search_dist, 1, cfg.build, 10**9, True,
        cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
        whole_region=whole_region,
    )
    return res or []


def _assert_matches_legacy(got, legacy, label):
    """Per-DNM site lists equal v1.0.3's after exact-repeat removal; return #repeats removed."""
    assert len(got) == len(legacy), label
    removed = 0
    for i, (g, l) in enumerate(zip(got, legacy)):
        for key in ("candidate_sites", "het_sites"):
            if key not in l:
                assert key not in g, f"{label} dnm#{i} {key}: legacy skipped this DNM"
                continue
            want = _legacy_dedup(l[key])
            removed += len(l[key]) - len(want)
            assert g.get(key) == want, f"{label} dnm#{i} {key} differs from v1.0.3"
    return removed


def _new_find(dnms, ped, sites_path, search_dist, threads, whole_region, cfg, **kw):
    kw.setdefault("config", cfg)
    return u_isf.find(
        copy.deepcopy(dnms), ped, sites_path, search_dist, threads, cfg.build, 1000, True,
        cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
        whole_region=whole_region, **kw,
    )


def test_unified_sweep_matches_v103_find_on_in_repo_snvs_and_svs(legacy_isf):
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
    legacy_fixes = {k: False for k in DEFAULT_FIXES}
    cfg = PhasingConfig(sites=sites_path, search_dist=5000, build="37", fixes=legacy_fixes)
    legacy_snv = _run_legacy_find(legacy_isf, snvs, ped, sites_path, 5000, False, cfg)
    legacy_sv_cnv = _run_legacy_find(legacy_isf, svs, ped, sites_path, 0, True, cfg)
    legacy_sv_rb = _run_legacy_find(legacy_isf, svs, ped, sites_path, 5000, False, cfg)
    assert sum(len(d.get("candidate_sites", [])) for d in legacy_snv) > 0

    for threads in (1, 2, 4):
        _assert_matches_legacy(
            _new_find(snvs, ped, sites_path, 5000, threads, False, cfg, use_sample_subset=True),
            legacy_snv, f"snv t{threads} subset",
        )
        _assert_matches_legacy(
            _new_find(snvs, ped, sites_path, 5000, threads, False, cfg, use_sample_subset=False),
            legacy_snv, f"snv t{threads} full",
        )
        # CNV pass then read pass on the SAME list: each pass gets fresh site lists.
        sv_list = copy.deepcopy(svs)
        got_cnv = u_isf.find(
            sv_list, ped, sites_path, 0, threads, "37", 1, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=True,
            config=PhasingConfig(sites=sites_path, search_dist=0, threads=threads, build="37", quiet=True, fixes=legacy_fixes),
        )
        _assert_matches_legacy(got_cnv, legacy_sv_cnv, f"sv cnv t{threads}")
        got_rb = u_isf.find(
            sv_list, ped, sites_path, 5000, threads, "37", 1, True,
            cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            whole_region=False,
            config=PhasingConfig(sites=sites_path, search_dist=5000, threads=threads, build="37", quiet=True, fixes=legacy_fixes),
        )
        _assert_matches_legacy(got_rb, legacy_sv_rb, f"sv reads t{threads}")


# Two interleaved trios: subset handles keep header order, so a trio-2-only handle
# has different column indices from the 6-sample handle.
PARITY_SAMPLES = ["DAD1", "KID1", "MOM1", "DAD2", "KID2", "MOM2"]
PARITY_PED = {
    "KID1": {"kid": "KID1", "dad": "DAD1", "mom": "MOM1", "sex": "2"},
    "KID2": {"kid": "KID2", "dad": "DAD2", "mom": "MOM2", "sex": "1"},
}
_G = {
    "het": "0/1:15,15:99",
    "ref": "0/0:30,0:99",
    "alt": "1/1:0,30:99",
    "missAD": "0/1:.,.:99",
    "missGQ": "0/1:15,15:.",
    "nogt": "./.:15,15:99",
    "dupkid": "0/1:8,22:99",
}
# (POS, REF, ALT, {sample: genotype key}); unspecified samples are "ref".
PARITY_ROWS = [
    # Cluster A: SNV DNMs at 0-based 10000 for both kids.
    (8000, "A", "G", {"KID1": "het", "DAD1": "het"}),
    (8500, "C", "T", {"KID2": "het", "MOM2": "alt"}),
    (9000, "G", "A", {s: "het" for s in PARITY_SAMPLES}),
    (9500, "T", "C", {"KID1": "missAD", "DAD1": "het", "KID2": "het", "DAD2": "missGQ"}),
    (10001, "A", "T", {s: "het" for s in PARITY_SAMPLES}),  # the DNM position itself
    (11000, "C", "T", {"KID1": "het", "DAD1": "het", "KID2": "het", "MOM2": "het"}),
    (11000, "C", "A", {"KID1": "het", "DAD1": "het", "KID2": "het", "MOM2": "het"}),
    (11500, "A", "G,T", {"KID1": "het", "DAD1": "het"}),  # multiallelic: ignored
    (12000, "A", "G", {"KID1": "het", "DAD1": "nogt", "KID2": "het", "DAD2": "alt", "MOM2": "het"}),
    # Cluster B: 7,000 bp DELs (start and end windows overlap on [42000, 45000]).
    (36000, "A", "G", {"KID1": "het", "DAD1": "het", "KID2": "het", "MOM2": "het"}),
    (43000, "C", "T", {"KID1": "het", "DAD1": "het", "KID2": "het", "DAD2": "het"}),
    (44000, "G", "A", {"KID1": "alt", "DAD1": "het", "KID2": "alt", "MOM2": "het"}),
    (44000, "G", "C", {"KID1": "alt", "DAD1": "het", "KID2": "alt", "MOM2": "het"}),
    (50000, "T", "C", {"KID2": "het", "DAD2": "het"}),
    # Cluster C: DUP for KID1 (kid AB 0.73, dad 1/1, mom 0/1).
    (71000, "A", "G", {"KID1": "dupkid", "DAD1": "alt", "MOM1": "het"}),
]
PARITY_DNMS = [
    {"chrom": "22", "start": 10000, "end": 10001, "kid": "KID1", "vartype": "POINT"},
    {"chrom": "22", "start": 10000, "end": 10001, "kid": "KID2", "vartype": "POINT"},
    {"chrom": "22", "start": 40000, "end": 47000, "kid": "KID1", "vartype": "DEL"},
    {"chrom": "22", "start": 40000, "end": 47000, "kid": "KID2", "vartype": "DEL"},
    {"chrom": "22", "start": 70000, "end": 72000, "kid": "KID1", "vartype": "DUP"},
]


def _write_parity_vcf(tmp_path):
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=100000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(PARITY_SAMPLES) + "\n"
    )
    lines = []
    for pos, ref, alt, gts in PARITY_ROWS:
        cols = []
        for s in PARITY_SAMPLES:
            g = _G[gts.get(s, "ref")]
            if "," in alt:  # multiallelic row needs Number=R AD with three values
                g = g.replace("15,15", "15,15,0").replace("30,0", "30,0,0")
            cols.append(g)
        lines.append(f"22\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:AD:GQ\t" + "\t".join(cols) + "\n")
    raw = tmp_path / "parity.vcf"
    gz = tmp_path / "parity.vcf.gz"
    raw.write_text(hdr + "".join(lines), encoding="utf-8")
    pysam.tabix_compress(str(raw), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    return str(gz)


def test_sweep_matches_v103_on_multi_trio_sentinel_overlap_and_decomposed_fixture(legacy_isf, tmp_path):
    sites = _write_parity_vcf(tmp_path)
    cfg = PhasingConfig(sites=sites, build="37", fixes={k: False for k in DEFAULT_FIXES})
    legacy_rb = _run_legacy_find(legacy_isf, PARITY_DNMS, PARITY_PED, sites, 5000, False, cfg)
    legacy_cnv = _run_legacy_find(legacy_isf, PARITY_DNMS, PARITY_PED, sites, 0, True, cfg)

    # The fixture exercises what it claims to: v1.0.3 emits the overlap-zone record
    # twice for each 7 kb DEL, and keeps both decomposed records at POS 11000/44000.
    del_kid1_hets = [s["pos"] for s in legacy_rb[2]["het_sites"]]
    assert del_kid1_hets.count(42999) == 2
    assert [(s["pos"], s["alt_allele"]) for s in legacy_rb[0]["candidate_sites"] if s["pos"] == 10999] == [
        (10999, "T"), (10999, "A"),
    ]
    assert [(s["pos"], s["alt_allele"]) for s in legacy_cnv[2]["candidate_sites"] if s["pos"] == 43999] == [
        (43999, "A"), (43999, "C"),
    ]
    assert legacy_cnv[4]["candidate_sites"][0]["kid_allele"] == "alt_parent"

    for threads in (1, 2, 4):
        for subset in (True, False):
            label = f"t{threads} subset={subset}"
            removed = _assert_matches_legacy(
                _new_find(PARITY_DNMS, PARITY_PED, sites, 5000, threads, False, cfg, use_sample_subset=subset),
                legacy_rb, f"reads {label}",
            )
            assert removed == 4  # 42999 repeated in het_sites and candidate_sites of both DELs
            _assert_matches_legacy(
                _new_find(PARITY_DNMS, PARITY_PED, sites, 0, threads, True, cfg, use_sample_subset=subset),
                legacy_cnv, f"cnv {label}",
            )


def test_zero_depth_dup_parent_rejected_by_v103_and_sweep(legacy_isf, tmp_path):
    """A DUP site whose parent has zero AD depth: v1.0.3 divides 0 by 0.0 on numpy
    scalars (NaN + RuntimeWarning, not ZeroDivisionError) and then rejects the site
    on parental quality; the sweep's guard rejects it directly. Same result."""
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=22,length=50000>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
        "22\t1400\t.\tA\tG\t50\tPASS\t.\tGT:AD:GQ\t0/1:10,25:99\t0/1:0,0:99\t0/0:30,0:99\n"
    )
    raw = tmp_path / "zero_dup.vcf"
    gz = tmp_path / "zero_dup.vcf.gz"
    raw.write_text(hdr, encoding="utf-8")
    pysam.tabix_compress(str(raw), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)
    ped = {"KID": {"kid": "KID", "dad": "DAD", "mom": "MOM", "sex": "2"}}
    dup = [{"chrom": "22", "start": 1000, "end": 2000, "kid": "KID", "vartype": "DUP"}]
    for min_depth in (10, 0):
        cfg = PhasingConfig(sites=str(gz), build="37", min_depth=min_depth)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            legacy = _run_legacy_find(legacy_isf, dup, ped, str(gz), 0, True, cfg)
        got = _new_find(dup, ped, str(gz), 0, 1, True, cfg)
        assert legacy[0]["candidate_sites"] == [] == got[0]["candidate_sites"]
        _assert_matches_legacy(got, legacy, f"zero-depth DUP min_depth={min_depth}")


def test_superset_handle_reuse_resolves_indices_per_worker_handle(tmp_path):
    """Regression: a cached 6-sample handle in the main context must not leak its
    column indices into worker threads that open a trio-2-only subset handle.
    (Needs no git history: the reference is a fresh single-threaded run.)"""
    sites = _write_parity_vcf(tmp_path)
    cfg = PhasingConfig(sites=sites, build="37")
    kid2_dnms = [d for d in PARITY_DNMS if d["kid"] == "KID2"]
    expected = _new_find(kid2_dnms, PARITY_PED, sites, 5000, 1, False, cfg)
    assert [s["pos"] for s in expected[0]["candidate_sites"]] == [8499, 10999, 10999, 11999]

    pool = ThreadLocalWorkerPool()
    try:
        # 1) Single-threaded pass over both trios caches the 6-sample handle in the main context.
        _new_find(PARITY_DNMS, PARITY_PED, sites, 5000, 1, False, cfg, worker_pool=pool)
        main_ctx = pool.get_context()
        assert any(k[1] is not None and len(k[1]) == 6 for k in main_ctx._vcfs)
        # 2) Trio-2-only pass at -t 2: the main context hands back the superset handle,
        #    the two workers (one per cluster) open the 3-sample subset.
        for threads in (2, 4):
            got = _new_find(kid2_dnms, PARITY_PED, sites, 5000, threads, False, cfg, worker_pool=pool)
            assert got == expected, f"kid2 after superset t{threads}"
    finally:
        pool.close_all()


def test_get_position_line32_quirk_and_decomposed_records_kept(tmp_path):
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
    # 0-based start coordinates are POS - 1: 8999, 12499, 16999. The decomposed C>T and
    # C>A records at POS 12500 are distinct sites and are both kept (as in v1.0.3), in
    # VCF order; only exact (pos, ref, alt) repeats would be dropped.
    assert [(c["pos"], c["alt_allele"]) for c in res[0]["candidate_sites"]] == [
        (8999, "G"), (12499, "T"), (12499, "A"),
    ]
    assert [(c["pos"], c["alt_allele"]) for c in res[1]["candidate_sites"]] == [
        (8999, "G"), (12499, "T"), (12499, "A"), (16999, "C"),
    ]
    assert [h["pos"] for h in res[1]["het_sites"]] == [8999, 12499, 12499, 16999]

    # The dedup guard drops exact repeats only.
    rep = {"pos": 5, "ref_allele": "C", "alt_allele": "T"}
    assert u_isf._dedup_and_sort_sites(
        [dict(rep), {"pos": 5, "ref_allele": "C", "alt_allele": "A"}, dict(rep), {"pos": 1, "ref_allele": "G", "alt_allele": "A"}]
    ) == [
        {"pos": 1, "ref_allele": "G", "alt_allele": "A"},
        rep,
        {"pos": 5, "ref_allele": "C", "alt_allele": "A"},
    ]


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
        # DUP site where kid has valid 0/1:10,25:99 but DAD has 0,0 depth (v1.0.3 computed a NaN AB here)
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
    cfg0 = PhasingConfig(
        sites=str(gz_v),
        min_depth=0,
        min_gt_qual=0,
        search_dist=0,
        fixes={k: False for k in DEFAULT_FIXES},
    )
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
        # executor="thread": monkeypatches are invisible to spawned process workers
        # (process-mode failures are covered in test_parallel_and_resume.py).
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
            executor="thread",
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
                executor="thread",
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
        "import unfazed.unfazed as u_unf\n"
        "from unfazed.__main__ import main\n"
        "def _boom(*a, **kw): raise RuntimeError('cli_injected_boom')\n"
        "u_snv.collect_reads_snv = _boom\n"
        "# The patch above lives in this process only: keep -t 2 on thread workers.\n"
        "u_unf.GATE_DECISION_EXECUTOR = 'thread'\n"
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
    assert "Skip summary: no_informative_sites=1, no_usable_dnm_genotype=1" in proc_loud.stderr
    assert "Skip summary" not in proc_quiet.stderr


QUARTET_SNVS = [(18844941, 18844942), (21088145, 21088146)]  # two SNV clusters
QUARTET_SVS = [(43101462, 43102189), (36088019, 36094371)]


def _write_quartet_inputs(tmp_path):
    """Sites VCF whose header lists an SV-only sib before the SNV kid, plus PED and BED."""
    src = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"
    with pysam.TabixFile(str(src)) as tbx:
        header = list(tbx.header)
        chrom_line = header[-1].split("\t")
        col = {name: i for i, name in enumerate(chrom_line)}
        trio_cols = [col["NA12878"], col["NA12878"], col["NA12891"], col["NA12892"]]
        out_header = header[:-1] + ["\t".join(chrom_line[:9] + ["SIB_SV", "NA12878", "NA12891", "NA12892"])]
        rows = {}
        for s, e in QUARTET_SNVS + QUARTET_SVS:
            for row in tbx.fetch("22", max(0, s - 6000), e + 6000):
                parts = row.split("\t")
                key = (int(parts[1]), parts[3], parts[4])
                rows[key] = "\t".join(parts[:9] + [parts[i] for i in trio_cols])
    raw = tmp_path / "quartet_sites.vcf"
    gz = tmp_path / "quartet_sites.vcf.gz"
    raw.write_text("\n".join(out_header + [rows[k] for k in sorted(rows)]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(gz), force=True)
    pysam.tabix_index(str(gz), preset="vcf", force=True)

    ped = tmp_path / "quartet.ped"
    ped.write_text(
        "#Family-ID\tIndividual-ID\tPaternal-ID\tMaternal-ID\tGender\n"
        "1463\tSIB_SV\tNA12891\tNA12892\t2\n"
        "1463\tNA12878\tNA12891\tNA12892\t2\n"
        "1463\tNA12891\t0\t0\t1\n"
        "1463\tNA12892\t0\t0\t2\n",
        encoding="utf-8",
    )
    bed = tmp_path / "quartet_dnms.bed"
    lines = ["#chrom\tstart\tend\tkid_id\tvar_type"]
    lines += [f"22\t{s}\t{e}\tNA12878\tPOINT" for s, e in QUARTET_SNVS]
    lines += [f"22\t{s}\t{e}\tNA12878\tDEL" for s, e in QUARTET_SVS[:1]]
    lines += [f"22\t{s}\t{e}\tSIB_SV\tDEL" for s, e in QUARTET_SVS]
    bed.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(gz), str(ped), str(bed)


def test_mixed_sv_snv_quartet_identical_across_threads(tmp_path):
    """Regression for the superset-handle index bug: SVs (both sibs) are swept first
    and cache a 4-sample handle; the SNV pass (NA12878's trio only, 2 clusters) must
    not apply that handle's indices to the workers' 3-sample handles."""
    sites, ped, bed = _write_quartet_inputs(tmp_path)
    bam = str(REPO_ROOT / "test/data/NA12878.bam")
    outputs = {}
    for threads in (1, 2, 4):
        out = tmp_path / f"quartet_t{threads}.bed"
        unfazed(
            PhasingConfig(
                dnms=bed, sites=sites, ped=ped,
                bam_pairs=[("NA12878", bam), ("SIB_SV", bam)],
                threads=threads, output_type="bed", verbose=True, include_ambiguous=True,
                quiet=True, outfile=str(out), build="37",
            )
        )
        outputs[threads] = out.read_bytes()
    assert outputs[1] == outputs[2] == outputs[4]

    # NA12878's SNV rows match a single-trio run on the original inputs, so the
    # quartet run used NA12878's trio genotypes, not a shifted column.
    single_bed = tmp_path / "single.bed"
    single_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        + "".join(f"22\t{s}\t{e}\tNA12878\tPOINT\n" for s, e in QUARTET_SNVS),
        encoding="utf-8",
    )
    single_out = tmp_path / "single_out.bed"
    unfazed(
        PhasingConfig(
            dnms=str(single_bed), sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"), bam_pairs=[("NA12878", bam)],
            threads=1, output_type="bed", verbose=True, include_ambiguous=True,
            quiet=True, outfile=str(single_out), build="37",
        )
    )
    want = [ln for ln in single_out.read_text().splitlines()[1:]]
    got = [
        ln for ln in outputs[2].decode().splitlines()[1:]
        if ln.split("\t")[3] == "POINT" and ln.split("\t")[4] == "NA12878"
    ]
    assert len(want) >= 1 and got == want
    sib_rows = [ln for ln in outputs[2].decode().splitlines()[1:] if ln.split("\t")[4] == "SIB_SV"]
    assert len(sib_rows) >= 1


def _write_contig21_bam(tmp_path):
    bam = tmp_path / "chr21_only.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "21", "LN": 50000}]}
    with pysam.AlignmentFile(str(bam), "wb", header=hdr) as out:
        for i, (flag, pos, mpos, tlen) in enumerate(((99, 1000, 1300, 400), (147, 1300, 1000, -400))):
            r = pysam.AlignedSegment()
            r.query_name = "q0"
            r.query_sequence = "A" * 100
            r.flag = flag
            r.reference_id = 0
            r.reference_start = pos
            r.mapping_quality = 60
            r.cigar = ((0, 100),)
            r.next_reference_id = 0
            r.next_reference_start = mpos
            r.template_length = tlen
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(r)
    pysam.index(str(bam))
    return str(bam)


def test_dnm_on_contig_missing_from_bam_is_an_expected_skip(tmp_path, capsys):
    bam = _write_contig21_bam(tmp_path)
    sites = str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz")
    ped = parse_ped(str(REPO_ROOT / "test/data/trio.ped"), {"NA12878"}, quiet=True)
    cfg = PhasingConfig(sites=sites, build="37", quiet=True)
    site = {"pos": 18844297, "ref_allele": "A", "alt_allele": "G", "alt_parent": "NA12892", "ref_parent": "NA12891"}
    snv = {"chrom": "22", "start": 18844941, "end": 18844942, "kid": "NA12878", "vartype": "POINT",
           "bam": bam, "cram_ref": None, "candidate_sites": [site], "het_sites": [site]}
    sv = dict(snv, start=43101462, end=43102189, vartype="DEL")

    pool = ThreadLocalWorkerPool()
    skips = SkipRecorder()
    try:
        assert u_snv._phase_one_snv(snv, sites, "NA12891", "NA12892", cfg, {}, pool, skips) is None
        assert u_sv._phase_one_sv_reads(sv, "NA12891", "NA12892", cfg, {}, pool, skips) is None
    finally:
        pool.close_all()
    assert skips.to_dict() == {"unresolvable_bam_contig": 2}

    # End to end at -t 1 and -t 2: the run completes, writes the header-only BED and
    # reports the skip on stderr instead of aborting.
    dnm_bed = tmp_path / "chr22_dnm.bed"
    dnm_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n22\t18844941\t18844942\tNA12878\tPOINT\n",
        encoding="utf-8",
    )
    for threads in (1, 2):
        out = tmp_path / f"skip_t{threads}.bed"
        unfazed(
            PhasingConfig(
                dnms=str(dnm_bed), sites=sites, ped=str(REPO_ROOT / "test/data/trio.ped"),
                bam_pairs=[("NA12878", bam)], threads=threads, output_type="bed",
                quiet=False, outfile=str(out), build="37",
            )
        )
        assert len(out.read_text().strip().splitlines()) == 1
        err = capsys.readouterr().err
        assert "Skip summary: unresolvable_bam_contig=1" in err


def test_skip_recorder_counts_each_reason_once_per_variant():
    rec = SkipRecorder()
    rec.record("no_overlapping_reads", variant_key="v1")
    rec.record("no_overlapping_reads", variant_key="v1")
    rec.record("no_overlapping_reads", variant_key="v2")
    rec.record("missing_sample_in_sites", variant_key="v1")
    rec.record("legacy_unkeyed")
    rec.record("legacy_unkeyed")
    assert rec.to_dict() == {
        "legacy_unkeyed": 2,
        "missing_sample_in_sites": 1,
        "no_overlapping_reads": 2,
    }
    assert rec.has_any("v1", u_isf.SITE_FINDING_SKIP_REASONS)
    assert not rec.has_any("v2", u_isf.SITE_FINDING_SKIP_REASONS)


def test_sv_site_finding_skips_not_double_counted_across_cnv_and_read_passes():
    sites = str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz")
    bam = str(REPO_ROOT / "test/data/NA12878.bam")
    ped = {"GHOST": {"kid": "GHOST", "dad": "GHOST_DAD", "mom": "GHOST_MOM", "sex": "2"}}
    svs = [
        {"chrom": "22", "start": 43101462, "end": 43102189, "kid": "GHOST", "vartype": "DEL",
         "bam": bam, "cram_ref": None},
        {"chrom": "22", "start": 36088019, "end": 36094371, "kid": "GHOST", "vartype": "INV",
         "bam": bam, "cram_ref": None},
    ]
    cfg = PhasingConfig(sites=sites, build="37", threads=1, quiet=True)
    skips = SkipRecorder()
    recs = u_sv.phase_svs(
        svs, {"GHOST"}, ped, sites, 1, "37", False, 1000, True,
        cfg.ab_homref, cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
        cfg.search_dist, cfg.insert_size_max_sample, cfg.stdevs, cfg.min_map_qual,
        cfg.readlen, cfg.split_error_margin, config=cfg, skip_recorder=skips,
    )
    assert recs == {}
    # Each SV is counted once for the missing trio (the INV only reaches the read
    # pass), with no extra "no informative sites" reason on top.
    assert skips.to_dict() == {"missing_sample_in_sites": 2}


def test_step3_tune_truth_outcomes_equal_v103():
    """Step 3 is output-neutral: the recorded tune evaluation of this step's code
    (-t 2, PYTHONHASHSEED=0) matches v1.0.3 item for item on the frozen truth."""
    step3 = json.loads((REPO_ROOT / "bench/results/step3_truth_full.json").read_text(encoding="utf-8"))
    v103 = json.loads((REPO_ROOT / "bench/results/v1.0.3_truth_full.json").read_text(encoding="utf-8"))
    assert step3["splits_computed"] == ["tune"] and "holdout_unsealed" not in step3["meta"]
    assert step3["truth_manifest_sha256"] == v103["truth_manifest_sha256"]
    assert step3["meta"]["threads"] == 2 and step3["meta"]["pythonhashseed"] == 0
    fields = ("outcome", "called_parent", "uet", "uops")

    def _proj(ev):
        # SV event records carry no "uops" (events aggregate rows), hence .get().
        return {k: tuple(v.get(f) for f in fields) for k, v in ev["item_outcomes"].items()}

    assert _proj(step3) == _proj(v103)
    assert step3["splits"]["tune"] == v103["splits"]["tune"]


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
