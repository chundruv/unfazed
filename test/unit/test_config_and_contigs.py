"""Unit tests for Step 2: PhasingConfig, contig resolvers, WorkerContext, I/O counts, and raw determinism."""

import ast
from concurrent.futures import ThreadPoolExecutor
from dataclasses import FrozenInstanceError
import hashlib
import os
from pathlib import Path
import pickle
import subprocess
import sys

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
    assert all(v is False for v in cfg.fixes.values())
    assert all(v is False for v in cfg.heuristics.values())

    with pytest.raises(FrozenInstanceError):
        cfg.threads = 8  # type: ignore[misc]

    with pytest.raises(TypeError):
        cfg.fixes["fix-par"] = True  # type: ignore[index]

    with pytest.raises(AttributeError):
        cfg.fixes.extra = 1  # type: ignore[attr-defined]

    # Partial switch overrides preserve defaults, remain hashable, and pickle cleanly
    cfg2 = PhasingConfig(
        dnms="in.vcf.gz",
        sites="sites.vcf.gz",
        ped="trio.ped",
        bam_pairs=[("KID1", "kid1.bam")],
        ab_het="0.25:0.75",
        fixes={"fix-par": True},
        heuristics={"cigar-qc": True},
    )
    assert cfg2.fix_enabled("fix-par") is True
    assert cfg2.fix_enabled("fix-refalt") is False
    assert cfg2.heuristic_enabled("cigar-qc") is True
    assert cfg2.heuristic_enabled("indel-cigar") is False
    assert cfg2.ab_het == (0.25, 0.75)
    assert cfg2.bam_pairs == (("KID1", "kid1.bam"),)
    assert hash(cfg2) == hash(pickle.loads(pickle.dumps(cfg2)))
    assert pickle.loads(pickle.dumps(cfg2)) == cfg2
    assert cfg2.to_dict()["fixes"]["fix-par"] is True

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
        assert get_prefix(
            type("DummyVCF", (), {"seqnames": ["phix", "chr1", "chr22"]})()
        ) == "chr"
    finally:
        v.close()


def test_worker_context_path_keyed_thread_isolated_and_unpicklable(tmp_path):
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

    # ThreadLocalWorkerPool creates distinct contexts per worker thread
    with ThreadLocalWorkerPool() as pool:
        main_ctx = pool.get_context()
        with ThreadPoolExecutor(max_workers=2) as ex:
            worker_ctx = ex.submit(pool.get_context).result()
        assert worker_ctx is not main_ctx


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


def test_once_per_bam_open_and_insert_scan_counts(tmp_path, monkeypatch):
    # Mixed BED containing 2 SNVs + 2 SVs across 2 kids with 2 distinct configured BAM paths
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
        "F1\tNA12892\t0\t0\t2\n",
        encoding="utf-8",
    )
    # Create a sites symlink? No, both kids need to exist in sites VCF; let's test 1 kid mixed SNV+SV
    # AND test autophase-only (0 opens, 0 scans).
    mixed_bed = tmp_path / "mixed.bed"
    mixed_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n"
        "22\t21088145\t21088146\tNA12878\tPOINT\n"
        "22\t17770349\t17779108\tNA12878\tDEL\n"
        "22\t17898548\t17898617\tNA12878\tDEL\n",
        encoding="utf-8",
    )

    orig_af = pysam.AlignmentFile
    orig_vcf = cyvcf2.VCF
    orig_est = u_rc.estimate_concordant_insert_len

    def run_counted(cfg: PhasingConfig):
        counts = {"bam_opens": 0, "sites_opens": 0, "insert_scans": 0}

        def wrapped_af(*args, **kwargs):
            counts["bam_opens"] += 1
            return orig_af(*args, **kwargs)

        def wrapped_vcf(path, *args, **kwargs):
            if "sites" in str(path) or "trio_snvs" in str(path):
                counts["sites_opens"] += 1
            return orig_vcf(path, *args, **kwargs)

        def wrapped_est(*args, **kwargs):
            counts["insert_scans"] += 1
            return orig_est(*args, **kwargs)

        monkeypatch.setattr(pysam, "AlignmentFile", wrapped_af)
        monkeypatch.setattr(cyvcf2, "VCF", wrapped_vcf)
        monkeypatch.setattr(u_unf, "VCF", wrapped_vcf)
        monkeypatch.setattr(u_rc, "estimate_concordant_insert_len", wrapped_est)
        unfazed(cfg)
        return counts

    # 1) Mixed SNV + SV at -t 1: 1 BAM open total, 1 insert scan total, 1 sites VCF open total
    out_t1 = tmp_path / "mixed_t1.bed"
    c_t1 = run_counted(
        PhasingConfig(
            dnms=str(mixed_bed),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(ped_p),
            bam_pairs=[("NA12878", str(bam_orig))],
            threads=1,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_t1),
            build="37",
        )
    )
    assert c_t1["bam_opens"] == 1
    assert c_t1["insert_scans"] == 1
    assert c_t1["sites_opens"] == 1

    # 2) Mixed SNV + SV at -t 2: still ONLY 1 insert scan total across the entire run!
    out_t2 = tmp_path / "mixed_t2.bed"
    c_t2 = run_counted(
        PhasingConfig(
            dnms=str(mixed_bed),
            sites=str(REPO_ROOT / "test/data/trio_snvs_chr22.vcf.gz"),
            ped=str(ped_p),
            bam_pairs=[("NA12878", str(bam_orig))],
            threads=2,
            output_type="bed",
            verbose=True,
            quiet=True,
            outfile=str(out_t2),
            build="37",
        )
    )
    assert c_t2["insert_scans"] == 1
    assert out_t1.read_bytes() == out_t2.read_bytes()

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
    # Subset of real chr22 SV + SNV records with verbose read/site lists, UET=2, and ambiguous calls
    subset_bed = tmp_path / "subset.bed"
    subset_bed.write_text(
        "#chrom\tstart\tend\tkid_id\tvar_type\n"
        "22\t39387557\t39387558\tNA12878\tPOINT\n"
        "22\t18844941\t18844942\tNA12878\tPOINT\n"
        "22\t43101462\t43102189\tNA12878\tDEL\n"
        "22\t36088019\t36094371\tNA12878\tDEL\n",
        encoding="utf-8",
    )

    unfazed_bin = str(Path(sys.executable).parent / "unfazed")
    hashes = set()
    for seed in (0, 1, 2):
        for threads in (1, 2, 4):
            out_bed = tmp_path / f"raw_s{seed}_t{threads}.bed"
            env = dict(os.environ)
            env["PYTHONHASHSEED"] = str(seed)
            cmd = [
                unfazed_bin,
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
            subprocess.run(cmd, check=True, env=env, capture_output=True, text=True)
            hashes.add(hashlib.sha256(out_bed.read_bytes()).hexdigest())

    assert len(hashes) == 1, f"Raw BED output varied across PYTHONHASHSEED / threads: {hashes}"
