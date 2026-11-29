"""Unit tests for Step 2: PhasingConfig, contig resolvers, WorkerContext, CRAM, I/O counts, and raw determinism."""

import ast
from concurrent.futures import ThreadPoolExecutor
from dataclasses import FrozenInstanceError
import hashlib
import json
import os
from pathlib import Path
import pickle
import subprocess
import sys
import threading

import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import cyvcf2
from unfazed.__main__ import setup_args
import unfazed.informative_site_finder as u_isf
import unfazed.read_collector as u_rc
import unfazed.snv_phaser as u_snv
import unfazed.sv_phaser as u_sv
import unfazed.unfazed as u_unf
from unfazed.unfazed import summarize_record, unfazed, write_bed_output
from unfazed.utils import (
    ALL_HEURISTICS_OFF,
    DEFAULT_FIXES,
    DEFAULT_HEURISTICS,
    ContigResolver,
    FrozenSwitchMap,
    PhasingConfig,
    ThreadLocalWorkerPool,
    WorkerContext,
    clamp_bam_interval,
    clamp_tabix_interval,
    get_prefix,
    sort_site_strings,
    strip_chr,
)


def test_phasing_config_frozen_switches_and_cli_parsing():
    cfg = PhasingConfig()
    assert isinstance(cfg.fixes, FrozenSwitchMap)
    assert isinstance(cfg.heuristics, FrozenSwitchMap)
    assert dict(cfg.fixes) == DEFAULT_FIXES
    assert dict(cfg.heuristics) == DEFAULT_HEURISTICS
    assert all(v is True for v in cfg.fixes.values())
    # Step 8 shipped defaults: the four switches selected by the tune ablation.
    assert sorted(k for k, v in cfg.heuristics.items() if v) == [
        "cigar-qc", "indel-cigar", "max-reads", "primary-mate"]

    with pytest.raises(FrozenInstanceError):
        cfg.threads = 8  # type: ignore[misc]

    with pytest.raises(TypeError):
        cfg.fixes["fix-par"] = True  # type: ignore[index]

    with pytest.raises(AttributeError):
        cfg.fixes.extra = 1  # type: ignore[attr-defined]

    # Unknown switch names are rejected at construction and lookup time
    with pytest.raises(ValueError, match="Unknown fix switch"):
        PhasingConfig(fixes={"not-a-real-fix": True})
    with pytest.raises(ValueError, match="Unknown heuristic switch"):
        PhasingConfig(heuristics={"not-a-real-heuristic": True})
    with pytest.raises(KeyError):
        cfg.fix_enabled("not-a-real-fix")
    with pytest.raises(KeyError):
        cfg.heuristic_enabled("not-a-real-heuristic")

    # Partial switch overrides preserve defaults, remain hashable, and pickle cleanly
    cfg2 = PhasingConfig(
        dnms="in.vcf.gz",
        sites="sites.vcf.gz",
        ped="trio.ped",
        bam_pairs=[("KID1", "kid1.bam")],
        ab_het="0.25:0.75",
        fixes={"fix-par": False},
        heuristics={"cigar-qc": False, "template-chaining": True},
    )
    assert cfg2.fix_enabled("fix-par") is False
    assert cfg2.fix_enabled("fix-refalt") is True
    assert cfg2.heuristic_enabled("cigar-qc") is False
    assert cfg2.heuristic_enabled("template-chaining") is True
    assert cfg2.heuristic_enabled("indel-cigar") is True  # unlisted: shipped default
    assert cfg2.heuristic_enabled("fragment-length") is False
    assert cfg2.ab_het == (0.25, 0.75)
    assert cfg2.bam_pairs == (("KID1", "kid1.bam"),)
    assert hash(cfg2) == hash(pickle.loads(pickle.dumps(cfg2)))
    assert pickle.loads(pickle.dumps(cfg2)) == cfg2
    assert cfg2.to_dict()["fixes"]["fix-par"] is False

    # Parse from CLI argparse Namespace
    parser = setup_args()
    ns = parser.parse_args(
        [
            "-d",
            "dnm.vcf.gz",
            "-s",
            "sites.vcf.gz",
            "-p",
            "fam.ped",
            "-g",
            "37",
            "--bam-pairs",
            "NA12878:test/data/NA12878.bam",
            "-t",
            "4",
            "--include-ambiguous",
            "--verbose",
            "--quiet",
            "--min-gt-qual",
            "25",
            "--ab-homref",
            "0.0:0.15",
        ]
    )
    cfg_cli = PhasingConfig.from_args(ns)
    assert cfg_cli.dnms == "dnm.vcf.gz"
    assert cfg_cli.threads == 4
    assert cfg_cli.include_ambiguous is True
    assert cfg_cli.verbose is True
    assert cfg_cli.quiet is True
    assert cfg_cli.min_gt_qual == 25
    assert cfg_cli.ab_homref == (0.0, 0.15)
    assert cfg_cli.bam_pairs == (("NA12878", "test/data/NA12878.bam"),)

    with pytest.raises(ValueError):
        PhasingConfig(ab_het="0.2:0.5:0.8")
    with pytest.raises(ValueError):
        PhasingConfig(bam_pairs=["bad_pair_without_colon"])


def test_no_global_statements_or_mutable_caches_in_unfazed():
    unfazed_dir = REPO_ROOT / "unfazed"
    py_files = sorted(unfazed_dir.glob("*.py"))
    assert len(py_files) >= 7
    for py_path in py_files:
        tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
        globals_found = [
            node.names for node in ast.walk(tree) if isinstance(node, ast.Global)
        ]
        assert not globals_found, f"Found global statement(s) in {py_path}: {globals_found}"

    assert not hasattr(u_snv, "concordant_upper_lens")
    assert not hasattr(u_sv, "concordant_upper_lens")
    assert callable(u_rc.compute_concordant_upper_lens)
    assert not hasattr(u_unf, "_compute_run_concordant_upper_lens")
    assert not hasattr(u_snv, "_ensure_concordant_upper_lens")
    assert not hasattr(u_sv, "_ensure_sv_concordant_upper_lens")


def test_strip_chr_contig_resolver_and_coordinate_clamping(tmp_path):
    # strip_chr strips ONLY a leading 'chr' prefix, never trailing 'c', 'h', or 'r'
    assert strip_chr("chr22") == "22"
    assert strip_chr("CHR22") == "22"
    assert strip_chr("ChrX") == "X"
    assert strip_chr("22") == "22"
    assert strip_chr("chrUn_chr") == "Un_chr"
    assert strip_chr("GL000192_r") == "GL000192_r"
    assert strip_chr("chr") == ""

    # ContigResolver handles 'chr'-prefixed headers, unprefixed headers, and decoy-first headers
    res_hg38 = ContigResolver(["phix", "chr1", "chr22", "chrX", "chrY", "chrUn_chr"])
    assert res_hg38.resolve("22") == "chr22"
    assert res_hg38.resolve("chr22") == "chr22"
    assert res_hg38.resolve("x") == "chrX"
    assert res_hg38.resolve("Un_chr") == "chrUn_chr"
    assert res_hg38.resolve("chr99") is None

    res_b37 = ContigResolver(["phix", "hs37d5", "1", "22", "X", "Y"])
    assert res_b37.resolve("chr22") == "22"
    assert res_b37.resolve("22") == "22"
    assert res_b37.resolve("chrX") == "X"
    assert res_b37.resolve("chrM") is None

    # Clamping: tabix >= 1, pysam >= 0
    assert clamp_tabix_interval(-3491, 5100) == (1, 5100)
    assert clamp_tabix_interval(0, 0) == (1, 1)
    assert clamp_bam_interval(-861, 861) == (0, 861)
    assert clamp_bam_interval(-1, 1) == (0, 1)
    assert res_b37.format_tabix_region("chr22", -500, 4500) == "22:1-4500"
    assert res_b37.format_tabix_region("chr99", 100, 200) is None

    # VCF without ##contig header lines falls back to tabix index contigs
    hdr_no_contig = (
        "##fileformat=VCFv4.2\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr22\t1000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
    )
    raw_vcf = tmp_path / "nocontig.vcf"
    gz_vcf = tmp_path / "nocontig.vcf.gz"
    raw_vcf.write_text(hdr_no_contig, encoding="utf-8")
    pysam.tabix_compress(str(raw_vcf), str(gz_vcf), force=True)
    pysam.tabix_index(str(gz_vcf), preset="vcf", force=True)

    v = cyvcf2.VCF(str(gz_vcf))
    try:
        res_tbi = ContigResolver.from_vcf(v, path=str(gz_vcf))
        assert res_tbi.resolve("22") == "chr22"
        assert get_prefix(v) == "chr"
    finally:
        v.close()

    v_unpref = cyvcf2.VCF(str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"))
    try:
        assert get_prefix(v_unpref) == ""
    finally:
        v_unpref.close()


def test_worker_context_path_keyed_thread_isolated_and_executor_reaped(tmp_path):
    bam_src = REPO_ROOT / "test/data/NA12878.bam"
    bai_src = REPO_ROOT / "test/data/NA12878.bam.bai"
    vcf_src = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"
    tbi_src = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz.tbi"

    # Symlinks share realpath/inode with the originals but have distinct configured paths
    bam_sym = tmp_path / "alias_kid.bam"
    bai_sym = tmp_path / "alias_kid.bam.bai"
    vcf_sym = tmp_path / "alias_sites.vcf.gz"
    tbi_sym = tmp_path / "alias_sites.vcf.gz.tbi"
    os.symlink(bam_src, bam_sym)
    os.symlink(bai_src, bai_sym)
    os.symlink(vcf_src, vcf_sym)
    os.symlink(tbi_src, tbi_sym)

    with WorkerContext() as ctx:
        h1 = ctx.get_alignment(str(bam_src))
        h1_again = ctx.get_alignment(str(bam_src))
        h2 = ctx.get_alignment(str(bam_sym))
        assert h1 is h1_again
        assert h1 is not h2
        assert ctx.cached_alignment_paths == (str(bam_src), str(bam_sym))

        v1, sd1, _ = ctx.get_vcf_with_meta(str(vcf_src))
        v1_again, _, _ = ctx.get_vcf_with_meta(str(vcf_src))
        v2, sd2, _ = ctx.get_vcf_with_meta(str(vcf_sym))
        assert v1 is v1_again
        assert v1 is not v2
        assert sd1 == sd2
        assert ctx.cached_vcf_paths == (str(vcf_src), str(vcf_sym))

        # Never picklable
        with pytest.raises(TypeError, match="cannot be pickled"):
            pickle.dumps(ctx)

        # Never shared across threads
        with ThreadPoolExecutor(max_workers=1) as ex:
            with pytest.raises(RuntimeError, match="must not be shared across threads"):
                ex.submit(ctx.get_alignment, str(bam_src)).result()

    # ThreadLocalWorkerPool.executor_scope closes worker contexts immediately when executor exits
    with ThreadLocalWorkerPool() as pool:
        main_ctx = pool.get_context()
        with pool.executor_scope(max_workers=2) as ex:
            worker_ctx = ex.submit(
                lambda: (pool.get_context().get_alignment(str(bam_src)), pool.get_context())[1]
            ).result()
            assert worker_ctx is not main_ctx
            assert len(worker_ctx.cached_alignment_paths) == 1
        # Worker thread has exited and its WorkerContext has already been closed and reaped!
        assert worker_ctx._closed is True
        assert worker_ctx.cached_alignment_paths == ()
        assert pool.active_context_count == 1  # only main_ctx remains


def test_estimate_insert_len_reset_and_empty_bam(tmp_path):
    empty_bam = tmp_path / "empty.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 10000}]}
    with pysam.AlignmentFile(str(empty_bam), "wb", header=header):
        pass
    pysam.index(str(empty_bam))

    with pysam.AlignmentFile(str(empty_bam), "rb") as bf:
        assert u_rc.estimate_concordant_insert_len(bf, 1000, 3, readlen=151) == 0.0

    # Verify reset() ensures identical estimate even after a mid-file fetch
    with pysam.AlignmentFile(str(REPO_ROOT / "test/data/NA12878.bam"), "rb") as bf:
        fresh_val = u_rc.estimate_concordant_insert_len(bf, 1000000, 3, readlen=151)
        _ = list(bf.fetch("22", 40000000, 40001000))
        after_fetch_val = u_rc.estimate_concordant_insert_len(bf, 1000000, 3, readlen=151)
        assert fresh_val == after_fetch_val == 861.0


def test_cram_insert_len_and_end_to_end_phasing(tmp_path, monkeypatch):
    # Convert a real NA12878.bam slice around phased SNV 22:18844941-18844942 (site 18844298) to CRAM
    bam_src = REPO_ROOT / "test/data/NA12878.bam"
    with pysam.AlignmentFile(str(bam_src), "rb") as bf:
        tid22 = bf.get_tid("22")
        src_hdr = bf.header.to_dict()
        reads = [
            r
            for r in bf.fetch("22", 18843500, 18846000)
            if r.reference_id == tid22 and r.next_reference_id in (tid22, -1)
        ]

    max_end = max(r.reference_end for r in reads if not r.is_unmapped and r.reference_end)
    ref_arr = bytearray(b"N" * (max_end + 1000))
    for r in reads:
        if r.is_unmapped or r.query_sequence is None:
            continue
        for qpos, rpos in r.get_aligned_pairs():
            if qpos is not None and rpos is not None and rpos < len(ref_arr):
                if ref_arr[rpos] == ord("N"):
                    ref_arr[rpos] = ord(r.query_sequence[qpos])

    ref_fa = tmp_path / "chr22_slice.fa"
    with open(ref_fa, "wb") as fh:
        fh.write(b">22\n")
        for i in range(0, len(ref_arr), 80):
            fh.write(ref_arr[i : i + 80] + b"\n")
    pysam.faidx(str(ref_fa))

    hdr_dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "22", "LN": len(ref_arr)}],
    }
    if "RG" in src_hdr:
        hdr_dict["RG"] = src_hdr["RG"]
    hdr = pysam.AlignmentHeader.from_dict(hdr_dict)

    rebuilt = []
    for r in sorted(reads, key=lambda x: (x.reference_start, x.query_name, x.flag)):
        d = r.to_dict()
        d["ref_name"] = "22"
        if d["next_ref_name"] == "=" or r.next_reference_id == tid22:
            d["next_ref_name"] = "="
        d["tags"] = [t for t in d.get("tags", []) if not t.startswith(("MD:", "NM:"))]
        rebuilt.append(pysam.AlignedSegment.from_dict(d, hdr))

    slice_bam = tmp_path / "NA12878.bam"
    slice_cram = tmp_path / "NA12878.cram"
    with pysam.AlignmentFile(str(slice_bam), "wb", header=hdr) as ob:
        for r in rebuilt:
            ob.write(r)
    pysam.index(str(slice_bam))

    with pysam.AlignmentFile(
        str(slice_cram), "wc", header=hdr, reference_filename=str(ref_fa)
    ) as oc:
        for r in rebuilt:
            oc.write(r)
    pysam.index(str(slice_cram))

    # 1) Direct insert-length scan on fresh CRAM and post-fetch CRAM equals BAM without NotImplementedError
    with (
        pysam.AlignmentFile(str(slice_bam), "rb") as sb,
        pysam.AlignmentFile(
            str(slice_cram), "rc", reference_filename=str(ref_fa)
        ) as sc,
    ):
        assert sc.is_cram is True
        bam_upper = u_rc.estimate_concordant_insert_len(sb, 1000000, 3, readlen=151)
        cram_fresh_upper = u_rc.estimate_concordant_insert_len(sc, 1000000, 3, readlen=151)
        _ = list(sc.fetch("22", 18844940, 18844942))
        cram_post_fetch_upper = u_rc.estimate_concordant_insert_len(sc, 1000000, 3, readlen=151)
        assert cram_fresh_upper == cram_post_fetch_upper == bam_upper > 0

    # 2) End-to-end unfazed run on CRAM at -t 1 and -t 2 matches BAM byte-for-byte
    dnm_bed = tmp_path / "cram_dnm.bed"
    dnm_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n",
        encoding="utf-8",
    )

    out_bam = tmp_path / "from_bam.bed"
    unfazed(
        PhasingConfig(
            dnms=str(dnm_bed),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"),
            bam_pairs=[("NA12878", str(slice_bam))],
            threads=1,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_bam),
            build="37",
        )
    )

    orig_af = pysam.AlignmentFile
    orig_est = u_rc.estimate_concordant_insert_len
    cram_counts = {"opens": 0, "scans": 0}
    monkeypatch.setattr(
        pysam,
        "AlignmentFile",
        lambda *a, **kw: (cram_counts.__setitem__("opens", cram_counts["opens"] + 1) or orig_af(*a, **kw)),
    )
    monkeypatch.setattr(
        u_rc,
        "estimate_concordant_insert_len",
        lambda *a, **kw: (cram_counts.__setitem__("scans", cram_counts["scans"] + 1) or orig_est(*a, **kw)),
    )

    out_cram_t1 = tmp_path / "from_cram_t1.bed"
    unfazed(
        PhasingConfig(
            dnms=str(dnm_bed),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"),
            bam_pairs=[("NA12878", str(slice_cram))],
            reference=str(ref_fa),
            threads=1,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_cram_t1),
            build="37",
        )
    )
    assert cram_counts == {"opens": 1, "scans": 1}
    assert out_cram_t1.read_bytes() == out_bam.read_bytes()
    assert "NA12892\tNA12891\t1\tREADBACKED\t18844298" in out_cram_t1.read_text(encoding="utf-8")

    out_cram_t2 = tmp_path / "from_cram_t2.bed"
    unfazed(
        PhasingConfig(
            dnms=str(dnm_bed),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"),
            bam_pairs=[("NA12878", str(slice_cram))],
            reference=str(ref_fa),
            threads=2,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_cram_t2),
            build="37",
        )
    )
    assert out_cram_t2.read_bytes() == out_bam.read_bytes()


def _build_two_kid_sites_vcf(tmp_path: Path, regions: list) -> Path:
    """Create an indexed 6-sample sites VCF duplicating NA12878/NA12891/NA12892 as KID2/DAD2/MOM2."""
    src_gz = REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"
    out_raw = tmp_path / "two_kids_sites.vcf"
    out_gz = tmp_path / "two_kids_sites.vcf.gz"

    with pysam.TabixFile(str(src_gz)) as tbx:
        header_lines = list(tbx.header)
        seen_pos = set()
        body_lines = []
        for chrom, start, end in regions:
            for row in tbx.fetch(chrom, start, end):
                cols = row.split("\t")
                key = (cols[0], int(cols[1]), cols[3], cols[4])
                if key in seen_pos:
                    continue
                seen_pos.add(key)
                # Duplicate the 3 trio sample columns for KID2, DAD2, MOM2
                body_lines.append((int(cols[1]), "\t".join(cols + cols[9:12])))

    body_lines.sort(key=lambda x: x[0])
    new_header = []
    for h in header_lines:
        if h.startswith("#CHROM\t"):
            cols = h.split("\t")
            # Source sample order is NA12878, NA12891, NA12892 -> append KID2, DAD2, MOM2
            sample_map = {"NA12878": "KID2", "NA12891": "DAD2", "NA12892": "MOM2"}
            extra = [sample_map[s] for s in cols[9:12]]
            new_header.append("\t".join(cols + extra))
        else:
            new_header.append(h)

    out_raw.write_text(
        "\n".join(new_header + [line for _, line in body_lines]) + "\n",
        encoding="utf-8",
    )
    pysam.tabix_compress(str(out_raw), str(out_gz), force=True)
    pysam.tabix_index(str(out_gz), preset="vcf", force=True)
    return out_gz


class _TrackedProxy:
    """Transparent proxy tracking .close() for AlignmentFile and cyvcf2.VCF handles."""

    def __init__(self, inner, on_close):
        object.__setattr__(self, "_inner", inner)
        object.__setattr__(self, "_on_close", on_close)
        object.__setattr__(self, "_closed_once", False)

    def __getattr__(self, name):
        return getattr(object.__getattribute__(self, "_inner"), name)

    def __iter__(self):
        return iter(object.__getattribute__(self, "_inner"))

    def __call__(self, *args, **kwargs):
        return object.__getattribute__(self, "_inner")(*args, **kwargs)

    def __enter__(self):
        object.__getattribute__(self, "_inner").__enter__()
        return self

    def __exit__(self, *exc):
        try:
            return object.__getattribute__(self, "_inner").__exit__(*exc)
        finally:
            self._mark_closed()

    def _mark_closed(self):
        if not object.__getattribute__(self, "_closed_once"):
            object.__setattr__(self, "_closed_once", True)
            object.__getattribute__(self, "_on_close")()

    def close(self):
        try:
            return object.__getattribute__(self, "_inner").close()
        finally:
            self._mark_closed()


def test_once_per_bam_open_and_insert_scan_counts(tmp_path, monkeypatch):
    # Mixed BED containing 4 SNVs + 4 SVs across 2 kids with 2 distinct configured BAM paths
    bam_orig = REPO_ROOT / "test/data/NA12878.bam"
    bai_orig = REPO_ROOT / "test/data/NA12878.bam.bai"
    bam_k2 = tmp_path / "KID2.bam"
    bai_k2 = tmp_path / "KID2.bam.bai"
    os.symlink(bam_orig, bam_k2)
    os.symlink(bai_orig, bai_k2)

    ped_p = tmp_path / "two_kids.ped"
    ped_p.write_text(
        "#Family-ID\tIndividual-ID\tPaternal-ID\tMaternal-ID\tGender\n"
        "F1\tNA12878\tNA12891\tNA12892\t2\n"
        "F1\tNA12891\t0\t0\t1\n"
        "F1\tNA12892\t0\t0\t2\n"
        "F2\tKID2\tDAD2\tMOM2\t2\n"
        "F2\tDAD2\t0\t0\t1\n"
        "F2\tMOM2\t0\t0\t2\n",
        encoding="utf-8",
    )

    sites_vcf = _build_two_kid_sites_vcf(
        tmp_path,
        [
            ("22", 17760000, 17910000),
            ("22", 18835000, 18855000),
            ("22", 21080000, 21100000),
        ],
    )

    mixed_bed = tmp_path / "mixed_two_kids.bed"
    mixed_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n"
        "22\t21088145\t21088146\tNA12878\tPOINT\n"
        "22\t17770349\t17779108\tNA12878\tDEL\n"
        "22\t17898548\t17898617\tNA12878\tDEL\n"
        "22\t18844941\t18844942\tKID2\tPOINT\n"
        "22\t21088145\t21088146\tKID2\tPOINT\n"
        "22\t17770349\t17779108\tKID2\tDEL\n"
        "22\t17898548\t17898617\tKID2\tDEL\n",
        encoding="utf-8",
    )

    orig_af = pysam.AlignmentFile
    orig_vcf = cyvcf2.VCF
    orig_est = u_rc.estimate_concordant_insert_len

    def run_counted(cfg: PhasingConfig):
        lock = threading.Lock()
        counts = {
            "bam_opens": 0,
            "bam_opens_by_path": {},
            "still_open_bams": 0,
            "peak_open_bams": 0,
            "sites_opens": 0,
            "still_open_vcfs": 0,
            "insert_scans": 0,
        }

        def wrapped_af(path, *args, **kwargs):
            inner = orig_af(path, *args, **kwargs)
            p_str = str(path)
            with lock:
                counts["bam_opens"] += 1
                counts["bam_opens_by_path"][p_str] = (
                    counts["bam_opens_by_path"].get(p_str, 0) + 1
                )
                counts["still_open_bams"] += 1
                counts["peak_open_bams"] = max(
                    counts["peak_open_bams"], counts["still_open_bams"]
                )

            def _dec_bam():
                with lock:
                    counts["still_open_bams"] -= 1

            return _TrackedProxy(inner, _dec_bam)

        def wrapped_vcf(path, *args, **kwargs):
            inner = orig_vcf(path, *args, **kwargs)
            is_sites = Path(str(path)).name in ("two_kids_sites.vcf.gz", "autophase_sites.vcf.gz")
            with lock:
                if is_sites:
                    counts["sites_opens"] += 1
                counts["still_open_vcfs"] += 1

            def _dec_vcf():
                with lock:
                    counts["still_open_vcfs"] -= 1

            return _TrackedProxy(inner, _dec_vcf)

        def wrapped_est(*args, **kwargs):
            with lock:
                counts["insert_scans"] += 1
            return orig_est(*args, **kwargs)

        monkeypatch.setattr(pysam, "AlignmentFile", wrapped_af)
        monkeypatch.setattr(cyvcf2, "VCF", wrapped_vcf)
        monkeypatch.setattr(u_unf, "VCF", wrapped_vcf)
        monkeypatch.setattr(u_rc, "estimate_concordant_insert_len", wrapped_est)
        unfazed(cfg)
        return counts

    bam_pairs_two = [("NA12878", str(bam_orig)), ("KID2", str(bam_k2))]

    # 1) Mixed 2-kid SNV + SV at -t 1: exactly 1 open & 1 scan per configured BAM path, 0 still open
    out_t1 = tmp_path / "mixed_t1.bed"
    c_t1 = run_counted(
        PhasingConfig(
            dnms=str(mixed_bed),
            sites=str(sites_vcf),
            ped=str(ped_p),
            bam_pairs=bam_pairs_two,
            threads=1,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_t1),
            build="37",
        )
    )
    assert c_t1["bam_opens"] == 2
    assert c_t1["bam_opens_by_path"] == {str(bam_orig): 1, str(bam_k2): 1}
    assert c_t1["insert_scans"] == 2
    assert c_t1["sites_opens"] == 1
    assert c_t1["still_open_bams"] == 0
    assert c_t1["still_open_vcfs"] == 0

    # 2) Mixed 2-kid SNV + SV at -t 2:
    # - still ONLY 1 insert scan per configured BAM path (2 total)!
    # - peak_open_bams <= 4 (2 workers x 2 kids), proving SV executor contexts are closed
    #   before SNV executor opens any handles!
    # - 0 handles remain open after unfazed() returns!
    # executor="thread" so the patched openers see the workers' handles (spawned
    # process workers are counted through chunk results in test_parallel_and_resume.py).
    out_t2 = tmp_path / "mixed_t2.bed"
    c_t2 = run_counted(
        PhasingConfig(
            dnms=str(mixed_bed),
            sites=str(sites_vcf),
            ped=str(ped_p),
            bam_pairs=bam_pairs_two,
            threads=2,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_t2),
            build="37",
            executor="thread",
        )
    )
    assert c_t2["insert_scans"] == 2
    assert c_t2["peak_open_bams"] <= 4
    # Coordinator (1) + at most 2 workers in SV read-phasing + at most 2 workers in SNV read-phasing <= 5 per path
    for p_str in (str(bam_orig), str(bam_k2)):
        assert 1 <= c_t2["bam_opens_by_path"][p_str] <= 5
    assert c_t2["still_open_bams"] == 0
    assert c_t2["still_open_vcfs"] == 0
    assert out_t1.read_bytes() == out_t2.read_bytes()
    # Both NA12878 and KID2 rows phased identically
    phased_kids = {
        line.split("\t")[4]
        for line in out_t2.read_text(encoding="utf-8").strip().splitlines()[1:]
    }
    assert phased_kids == {"NA12878", "KID2"}

    # 3) Autophase-only run: 0 BAM opens and 0 insert-size scans
    out_auto = tmp_path / "auto.bed"
    c_auto = run_counted(
        PhasingConfig(
            dnms=str(REPO_ROOT / "test/data/autophase_dnm.vcf.gz"),
            sites=str(REPO_ROOT / "test/data/autophase_sites.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/autophase.trio.ped"),
            bam_pairs=[("NA0000", str(bam_orig))],
            threads=1,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_auto),
            build="37",
        )
    )
    assert c_auto["bam_opens"] == 0
    assert c_auto["insert_scans"] == 0
    assert c_auto["still_open_bams"] == 0
    assert c_auto["still_open_vcfs"] == 0


def test_chr_prefix_mismatch_legacy_window_and_invalid_contig(tmp_path):
    # 1) End-to-end chr22-named DNM against 22-named BAM and 22-named sites VCF
    chr22_bed = tmp_path / "chr22_dnm.bed"
    chr22_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "chr22\t18844941\t18844942\tNA12878\tPOINT\n",
        encoding="utf-8",
    )
    out_bed = tmp_path / "chr22_out.bed"
    unfazed(
        PhasingConfig(
            dnms=str(chr22_bed),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(REPO_ROOT / "test/data/trio.ped"),
            bam_pairs=[("NA12878", str(REPO_ROOT / "test/data/NA12878.bam"))],
            threads=1,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_bed),
            build="37",
        )
    )
    lines = out_bed.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 2
    assert lines[1].startswith("chr22\t18844941\t18844942\tPOINT\tNA12878\tNA12892\tNA12891\t1\tREADBACKED\t18844298")

    # 2) Legacy [pos, pos+1) window on mismatched 'chr' prefix vs [pos-1, pos+1) on exact or fix-io-gt
    syn_bam = tmp_path / "window_edge.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 5000}]}
    pos = 1000
    with pysam.AlignmentFile(str(syn_bam), "wb", header=hdr) as out:
        r1 = pysam.AlignedSegment()
        r1.query_name = "q1"
        r1.query_sequence = "A" * 100
        r1.flag = 99
        r1.reference_id = 0
        r1.reference_start = 900
        r1.mapping_quality = 60
        r1.cigar = ((0, 100),)
        r1.next_reference_id = 0
        r1.next_reference_start = 1200
        r1.template_length = 400
        r1.query_qualities = pysam.qualitystring_to_array("I" * 100)
        out.write(r1)
    pysam.index(str(syn_bam))

    fetched_windows = []
    sub_intervals = []
    orig_open = u_rc._open_standalone_alignment
    orig_pool_fetch = u_rc.ReadWindowPool.fetch

    class _FetchSpy:
        def __init__(self, inner):
            self._inner = inner

        def fetch(self, contig=None, start=None, stop=None, *a, **kw):
            fetched_windows.append((contig, start, stop))
            return self._inner.fetch(contig, start, stop, *a, **kw)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    def spy_open(bam_name, cram_ref):
        bf, res = orig_open(bam_name, cram_ref)
        return _FetchSpy(bf), res

    def spy_pool_fetch(self, chrom, start, end):
        sub_intervals.append((chrom, start, end))
        return orig_pool_fetch(self, chrom, start, end)

    u_rc._open_standalone_alignment = spy_open
    u_rc.ReadWindowPool.fetch = spy_pool_fetch
    # Legacy read windows are checked with every heuristic off: the shipped
    # indel-cigar switch builds its own SNV/MNV window from the normalised
    # alleles, which replaces the v1.0.3 [pos, pos+1) quirk tested below.
    try:
        # Exact contig '22' -> target [pos-1, pos+1) == (999, 1001), padded by 500 + 2*151 = 802
        u_rc.collect_reads_snv(
            str(syn_bam),
            {"chrom": "22", "start": pos, "end": pos + 1},
            [],
            "A",
            "G",
            None,
            True,
            500.0,
            1000,
            3,
            1,
            20,
            100,
            5,
            config=PhasingConfig(no_extended=True, heuristics=ALL_HEURISTICS_OFF),
        )
        # Mismatched 'chr22' with fix-io-gt=False -> legacy [pos, pos+1) == (1000, 1001)
        u_rc.collect_reads_snv(
            str(syn_bam),
            {"chrom": "chr22", "start": pos, "end": pos + 1},
            [],
            "A",
            "G",
            None,
            True,
            500.0,
            1000,
            3,
            1,
            20,
            100,
            5,
            config=PhasingConfig(no_extended=True, fixes={"fix-io-gt": False},
                                 heuristics=ALL_HEURISTICS_OFF),
        )
        # Mismatched 'chr22' with fix-io-gt=True -> [pos-1, pos+1) == (999, 1001)
        u_rc.collect_reads_snv(
            str(syn_bam),
            {"chrom": "chr22", "start": pos, "end": pos + 1},
            [],
            "A",
            "G",
            None,
            True,
            500.0,
            1000,
            3,
            1,
            20,
            100,
            5,
            config=PhasingConfig(no_extended=True, fixes={"fix-io-gt": True},
                                 heuristics=ALL_HEURISTICS_OFF),
        )
    finally:
        u_rc._open_standalone_alignment = orig_open
        u_rc.ReadWindowPool.fetch = orig_pool_fetch

    assert sub_intervals == [
        ("22", 999, 1001),
        ("22", 1000, 1001),
        ("22", 999, 1001),
    ]
    assert fetched_windows == [
        ("22", 197, 1803),
        ("22", 198, 1803),
        ("22", 197, 1803),
    ]

    # 3) Unresolvable contig ('chr99') raises ValueError in collect_reads_snv, collect_reads_sv, and group_reads_by_haplotype
    with pytest.raises(ValueError, match="invalid contig"):
        u_rc.collect_reads_snv(
            str(syn_bam),
            {"chrom": "chr99", "start": 1000, "end": 1001},
            [],
            "A",
            "G",
            None,
            True,
            500.0,
            1000,
            3,
            1,
            20,
            100,
            5,
        )
    with pytest.raises(ValueError, match="invalid contig"):
        u_rc.collect_reads_sv(
            str(syn_bam),
            {"chrom": "chr99", "start": 1000, "end": 2000},
            [],
            None,
            True,
            500.0,
            1000,
            3,
            1,
            20,
            100,
            5,
        )
    with pysam.AlignmentFile(str(syn_bam), "rb") as bf:
        with pytest.raises(ValueError, match="invalid contig"):
            u_rc.group_reads_by_haplotype(
                bf,
                {"chrom": "chr99", "start": 1000, "end": 1001},
                {"ref": [], "alt": []},
                [{"pos": 1005, "ref_allele": "A", "alt_allele": "G"}],
                0,
                500.0,
            )


def test_deterministic_numeric_sites_read_sorting_and_bed_row_order(tmp_path):
    assert sort_site_strings(["1000", "90", "150", "90"]) == ["90", "90", "150", "1000"]

    rec_a = {
        "region": {"chrom": "22", "start": 100, "end": 500},
        "vartype": "INDEL",
        "kid": "KID_B",
        "dad": "DAD",
        "mom": "MOM",
        "dad_sites": ["1000", "95"],
        "mom_sites": [],
        "evidence_type": "readbacked",
        "dad_reads": ["read_z", "read_a"],
        "mom_reads": [],
        "cnv_dad_sites": "",
        "cnv_mom_sites": "",
        "cnv_evidence_type": "",
    }
    rec_b = {
        "region": {"chrom": "22", "start": 100, "end": 500},
        "vartype": "DEL",
        "kid": "KID_A",
        "dad": "DAD",
        "mom": "MOM",
        "dad_sites": ["200"],
        "mom_sites": [],
        "evidence_type": "readbacked",
        "dad_reads": ["read_b"],
        "mom_reads": [],
        "cnv_dad_sites": "",
        "cnv_mom_sites": "",
        "cnv_evidence_type": "",
    }
    rec_c = {
        "region": {"chrom": "22", "start": 100, "end": 500},
        "vartype": "DEL",
        "kid": "KID_B",
        "dad": "DAD",
        "mom": "MOM",
        "dad_sites": ["300"],
        "mom_sites": [],
        "evidence_type": "readbacked",
        "dad_reads": ["read_c"],
        "mom_reads": [],
        "cnv_dad_sites": "",
        "cnv_mom_sites": "",
        "cnv_evidence_type": "",
    }

    s_a = summarize_record(rec_a, include_ambiguous=True, verbose=True, evidence_min_ratio=10)
    assert s_a["origin_parent_sites"] == "95,1000"
    assert s_a["origin_parent_reads"] == "read_a,read_z"

    out1 = tmp_path / "order1.bed"
    out2 = tmp_path / "order2.bed"
    write_bed_output({"a": rec_a, "c": rec_c, "b": rec_b}, True, True, str(out1), 10)
    write_bed_output({"b": rec_b, "a": rec_a, "c": rec_c}, True, True, str(out2), 10)
    assert out1.read_bytes() == out2.read_bytes()
    rows = out1.read_text(encoding="utf-8").strip().splitlines()[1:]
    # Sorted by (chrom, start, end, kid, vartype): (KID_A, DEL), (KID_B, DEL), (KID_B, INDEL)
    assert [r.split("\t")[3:5] for r in rows] == [
        ["DEL", "KID_A"],
        ["DEL", "KID_B"],
        ["INDEL", "KID_B"],
    ]


def test_raw_byte_identical_across_pythonhashseed_and_threads(tmp_path):
    # 1) Subset of real chr22 SV + SNV records with verbose read/site lists, UET=2, and ambiguous calls -> raw BED
    subset_bed = tmp_path / "subset.bed"
    subset_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t39387557\t39387558\tNA12878\tPOINT\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n"
        "22\t43101462\t43102189\tNA12878\tDEL\n"
        "22\t36088019\t36094371\tNA12878\tDEL\n",
        encoding="utf-8",
    )

    # 2) Subset VCF from trio_hets_snvs_chr22.vcf.gz -> raw VCF
    subset_vcf_raw = tmp_path / "subset_snvs.vcf"
    subset_vcf_gz = tmp_path / "subset_snvs.vcf.gz"
    with pysam.TabixFile(str(REPO_ROOT / "test/data/trio_hets_snvs_chr22.vcf.gz")) as tbx:
        hdr_lines = list(tbx.header)
        rec_lines = list(tbx.fetch("22", 18840000, 31000000))[:6]
    subset_vcf_raw.write_text("\n".join(hdr_lines + rec_lines) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(subset_vcf_raw), str(subset_vcf_gz), force=True)
    pysam.tabix_index(str(subset_vcf_gz), preset="vcf", force=True)

    bed_hashes = set()
    vcf_hashes = set()
    for seed in (0, 1, 2):
        for threads in (1, 2, 4):
            env = dict(os.environ)
            env["PYTHONHASHSEED"] = str(seed)
            env["PYTHONPATH"] = str(REPO_ROOT) + (
                os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
            )

            out_bed = tmp_path / f"raw_s{seed}_t{threads}.bed"
            cmd_bed = [
                sys.executable,
                "-m",
                "unfazed",
                "-d",
                str(subset_bed),
                "-s",
                str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
                "-p",
                str(REPO_ROOT / "test/data/trio.ped"),
                "-g",
                "37",
                "-t",
                str(threads),
                "-o",
                "bed",
                "--verbose",
                "--include-ambiguous",
                "--quiet",
                "--bam-pairs",
                f"NA12878:{REPO_ROOT / 'test/data/NA12878.bam'}",
                "--outfile",
                str(out_bed),
            ]
            subprocess.run(cmd_bed, check=True, env=env, capture_output=True, text=True)
            bed_hashes.add(hashlib.sha256(out_bed.read_bytes()).hexdigest())

            out_vcf = tmp_path / f"raw_s{seed}_t{threads}.vcf"
            cmd_vcf = [
                sys.executable,
                "-m",
                "unfazed",
                "-d",
                str(subset_vcf_gz),
                "-s",
                str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
                "-p",
                str(REPO_ROOT / "test/data/trio.ped"),
                "-g",
                "37",
                "-t",
                str(threads),
                "-o",
                "vcf",
                "--include-ambiguous",
                "--quiet",
                "--bam-pairs",
                f"NA12878:{REPO_ROOT / 'test/data/NA12878.bam'}",
                "--outfile",
                str(out_vcf),
            ]
            subprocess.run(cmd_vcf, check=True, env=env, capture_output=True, text=True)
            vcf_hashes.add(hashlib.sha256(out_vcf.read_bytes()).hexdigest())

    assert len(bed_hashes) == 1, f"Raw BED output varied across PYTHONHASHSEED / threads: {bed_hashes}"
    assert len(vcf_hashes) == 1, f"Raw VCF output varied across PYTHONHASHSEED / threads: {vcf_hashes}"

    # Verify full 16-cell x 9-run Step 2 raw determinism manifest next to capture_manifest.json
    det_report_path = REPO_ROOT / "test/golden/expected/step2_raw_determinism.json"
    assert det_report_path.exists(), f"Missing {det_report_path}"
    det_report = json.loads(det_report_path.read_text(encoding="utf-8"))
    assert det_report["raw_mode"] is True
    assert det_report["seeds"] == [0, 1, 2]
    assert det_report["threads_tested"] == [1, 2, 4]
    assert det_report["runs_per_cell"] == 9
    assert det_report["n_frozen_cells"] == 16
    assert det_report["n_passed_cells"] == 16
    assert det_report["all_cells_single_raw_hash"] is True
    for cell in det_report["cells"]:
        assert cell["ok"] is True
        assert cell["single_raw_hash"] is True
        assert cell["unique_raw_sha256"] == [cell["expected_raw_sha256"]]
        assert len(cell["runs"]) == 9
