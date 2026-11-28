"""Unit tests for the Step 1 golden, block-split truth, 15x, and cohort harness."""

import csv
import importlib.util
import json
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pysam
import pytest
from cyvcf2 import VCF

from bench.make_synthetic_cohort import (
    build_600_sample_sites_bcf,
    build_snv_cohort,
    build_sv_cohort,
    make_sample_names,
    write_ped_file,
)
from bench.truth.blocks import (
    BlockIndex,
    compute_bam_coverage_and_blocks,
)
from bench.truth.build_pseudo_dnms import (
    build_pseudo_dnms,
    infer_pseudo_dnm_origin,
)
from bench.truth.downsample_bam import (
    downsample_bam,
    keep_qname,
)
from bench.truth.eval_truth import (
    block_bootstrap_ratio_ci_95,
    check_a1_gate,
    check_a2_or_a4_gate,
    exclusion_rules_sha256,
    file_sha256,
    paired_block_bootstrap_delta_ci_95,
    snv_indel_passes_truth_qc,
    sv_passes_truth_qc,
    wilson_ci_95,
)
from bench.truth.sv_truth import (
    build_sv_truth,
    group_sv_rows_into_events,
    infer_sv_mendelian_parent,
    reciprocal_overlap,
)

TRUTH_DIR = REPO_ROOT / "bench" / "truth" / "data"


def _load_module(name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(name, REPO_ROOT / rel_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_golden_normalize_bed_and_vcf():
    norm = _load_module("golden_normalize", "test/golden/normalize.py")
    # Permuted read lists, unsorted numeric sites, unsorted rows, and duplicate UET=2 reads
    bed_a = (
        "#chrom\tstart\tend\tvartype\tkid\torigin_parent\tother_parent\tevidence_count\tevidence_types\t"
        "origin_parent_sites\torigin_parent_reads\tother_parent_sites\tother_parent_reads\n"
        "22\t200\t201\tPOINT\tK1\tDAD\tMOM\t2\tREADBACKED\t1000,999\tr_b,r_a\t-\t-\n"
        "22\t100\t500\tDEL\tK1\tMOM\tDAD\t3\tREADBACKED,ALLELE-BALANCE\t150,90\tr_z,r_a,r_z,r_a\t-\t-\n"
    )
    bed_b = (
        "#chrom\tstart\tend\tvartype\tkid\torigin_parent\tother_parent\tevidence_count\tevidence_types\t"
        "origin_parent_sites\torigin_parent_reads\tother_parent_sites\tother_parent_reads\n"
        "22\t100\t500\tDEL\tK1\tMOM\tDAD\t3\tREADBACKED,ALLELE-BALANCE\t90,150\tr_a,r_z,r_a,r_z\t-\t-\n"
        "22\t200\t201\tPOINT\tK1\tDAD\tMOM\t2\tREADBACKED\t999,1000\tr_a,r_b\t-\t-\n"
    )
    na = norm.normalize_text(bed_a, fmt="auto")
    nb = norm.normalize_text(bed_b, fmt="auto")
    assert na == nb
    lines = na.strip().splitlines()
    assert lines[1].startswith("22\t100\t500\t")
    # Numeric sort (90 before 150) and duplicate reads preserved (r_a,r_a,r_z,r_z)
    assert "\t90,150\tr_a,r_a,r_z,r_z\t" in lines[1]
    assert "\t999,1000\tr_a,r_b\t" in lines[2]

    vcf_in = (
        "##fileformat=VCFv4.2\n"
        "##unfazedDeps=pysam=0.22.1;cyvcf2=0.31.0\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "22\t101\t.\tA\tG\t50\tPASS\t.\tGT:UOPS:UET\t1|0:2:0\n"
    )
    assert "##unfazedDeps=" in norm.normalize_text(vcf_in, fmt="auto", strip_deps_header=False)
    assert "##unfazedDeps=" not in norm.normalize_text(vcf_in, fmt="auto", strip_deps_header=True)

    # Edge cases: empty input, 9-column non-verbose BED, NA / '-' site tokens
    assert norm.normalize_text("", fmt="auto") == ""
    bed_9col = (
        "#chrom\tstart\tend\tvartype\tkid\torigin_parent\tother_parent\tevidence_count\tevidence_types\n"
        "22\t500\t501\tPOINT\tK1\tDAD\tMOM\t1\tREADBACKED\n"
        "22\t100\t101\tPOINT\tK1\tMOM\tDAD\t1\tSEX-CHROM\n"
    )
    norm_9 = norm.normalize_text(bed_9col, fmt="bed").strip().splitlines()
    assert norm_9[1].startswith("22\t100\t101\t")
    assert norm_9[2].startswith("22\t500\t501\t")


def test_autophase_fixtures_builder(tmp_path):
    mod = _load_module("make_autophase_fixtures", "test/data/make_autophase_fixtures.py")
    paths = mod.build_autophase_fixtures(tmp_path)
    for key, p in paths.items():
        assert Path(p).exists(), f"Missing generated fixture {key}: {p}"
    vcf = VCF(paths["dnm_vcf"])
    recs = list(vcf)
    assert len(recs) == 1
    assert recs[0].CHROM == "X"
    assert recs[0].start == 82552997
    assert recs[0].end == 82552998


def test_synthetic_bam_block_merging_and_edge_margins(tmp_path):
    bam_path = tmp_path / "mini.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 200000}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        # Two intervals separated by 14,999 bp -> MUST merge into Block 0 (tune)
        # [1000, 1100) and [16099, 16199) -> gap = 16099 - 1100 = 14999 < 15000
        # Third interval separated by 15,000 bp -> MUST split into Block 1 (holdout)
        # [31199, 31299) -> gap = 31199 - 16199 = 15000 >= 15000
        for idx, start in enumerate((1000, 16099, 31199)):
            a = pysam.AlignedSegment()
            a.query_name = f"r{idx}"
            a.query_sequence = "A" * 100
            a.flag = 0
            a.reference_id = 0
            a.reference_start = start
            a.mapping_quality = 60
            a.cigar = ((0, 100),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(a)
    pysam.index(str(bam_path))

    res = compute_bam_coverage_and_blocks(bam_path, gap_threshold=15000, readlen=100)
    assert res["n_blocks"] == 2
    assert res["blocks"][0]["start"] == 1000
    assert res["blocks"][0]["end"] == 16199
    assert res["blocks"][0]["split"] == "tune"
    assert res["blocks"][1]["start"] == 31199
    assert res["blocks"][1]["end"] == 31299
    assert res["blocks"][1]["split"] == "holdout"

    bi = BlockIndex(res["blocks"])
    # Exact boundary check on [1000, 16199) with m_edge = 500
    assert bi.find_interior_block("chr22", 1500, 1501, m_edge=500) is not None
    assert bi.find_interior_block("22", 1499, 1500, m_edge=500) is None
    assert bi.find_interior_block("22", 15698, 15699, m_edge=500) is not None
    assert bi.find_interior_block("22", 15699, 15700, m_edge=500) is None
    assert bi.find_interior_block("chrX", 1500, 1501, m_edge=0) is None

    # assign_overlapping_block: largest overlap wins, tie-breaks earliest, fallback nearest, unknown contig None
    assert bi.assign_overlapping_block("chrX", 1000, 2000) is None
    assert bi.assign_overlapping_block("22", 16000, 31250)["block_id"] == 0  # 199 bp in blk0 vs 51 bp in blk1
    assert bi.assign_overlapping_block("22", 16150, 31290)["block_id"] == 1  # 49 bp in blk0 vs 91 bp in blk1
    assert bi.assign_overlapping_block("22", 16150, 31248)["block_id"] == 0  # 49 bp tie -> earliest block
    assert bi.assign_overlapping_block("22", 30000, 30500)["block_id"] == 1  # gap fallback -> nearer to blk1


def test_in_repo_blocks_and_frozen_manifest():
    manifest = json.loads((TRUTH_DIR / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["exclusion_rules_sha256"] == exclusion_rules_sha256()
    for rel_name, sha in manifest["file_sha256"].items():
        assert file_sha256(TRUTH_DIR / rel_name) == sha

    blocks_data = json.loads((TRUTH_DIR / "blocks.json").read_text(encoding="utf-8"))
    assert blocks_data["n_blocks"] == 81
    assert blocks_data["n_tune_blocks"] == 41
    assert blocks_data["n_holdout_blocks"] == 40
    assert blocks_data["covered_bp"] == 4058430
    assert 32.40 <= blocks_data["mean_depth"] <= 32.50
    assert blocks_data["median_depth"] == 32.0
    assert blocks_data["unmapped_placed_records"] == 1653
    assert blocks_data["m_edge"] == 1163


def test_frozen_qc_rules_and_mendelian_attribution():
    # Valid HET kid with clean HOM_REF dad and HET mom
    ok, _ = snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 15, 15, 30, 0, 15, 15)
    assert ok

    # GQ < 20 rejected
    ok, reason = snv_indel_passes_truth_qc(1, 0, 1, 99, 19, 99, 15, 15, 30, 0, 15, 15)
    assert not ok and reason == "trio_gq_lt_20"

    # HOM_REF dad with 2 ALT reads (even if AB < 0.05, e.g. 2/60 = 0.033) -> rejected
    ok, reason = snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 15, 15, 58, 2, 15, 15)
    assert not ok and "homref_alt_leakage" in reason

    # HOM_REF dad with 1 ALT read and AB >= 0.05 (1/20 = 0.05) -> rejected
    ok, reason = snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 15, 15, 19, 1, 15, 15)
    assert not ok and "homref_alt_leakage" in reason

    # HOM_REF dad with 1 ALT read and AB < 0.05 (1/25 = 0.04) -> accepted
    ok, _ = snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 15, 15, 24, 1, 15, 15)
    assert ok

    # HOM_ALT mom with 2 REF reads -> rejected
    ok, reason = snv_indel_passes_truth_qc(1, 1, 3, 99, 99, 99, 15, 15, 15, 15, 2, 58)
    assert not ok and "homalt_ref_leakage" in reason

    # Kid AB outside [0.2, 0.8] -> rejected; exact boundary 0.2 and 0.8 -> accepted
    assert not snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 17, 4, 30, 0, 15, 15)[0]
    assert snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 16, 4, 30, 0, 15, 15)[0]
    assert snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, 4, 16, 30, 0, 15, 15)[0]

    # SV QC only checks GQ >= 20
    assert sv_passes_truth_qc(20.0, 20.0, 20.0)[0]
    assert not sv_passes_truth_qc(20.0, 19.9, 20.0)[0]

    # 0/1 x 1/1 attributes ALT to the 1/1 parent in both SV and pseudo-DNM rules
    assert infer_sv_mendelian_parent(1, 1, 3, "DAD", "MOM") == ("MOM", "(1/1,0/1)")
    assert infer_sv_mendelian_parent(1, 3, 1, "DAD", "MOM") == ("DAD", "(1/1,0/1)")
    assert infer_pseudo_dnm_origin(1, 1, 3, "DAD", "MOM") == ("MOM", "(1/1,0/1)")
    assert infer_pseudo_dnm_origin(1, 3, 1, "DAD", "MOM") == ("DAD", "(1/1,0/1)")


def test_sv_truth_31_events_and_in_trans_separation():
    blocks_data = json.loads((TRUTH_DIR / "blocks.json").read_text(encoding="utf-8"))
    sv_data = build_sv_truth(
        REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz",
        REPO_ROOT / "test/data/trio.ped",
        blocks_data["blocks"],
    )
    assert sv_data["n_total_vcf_rows"] == 51
    assert sv_data["n_informative_rows"] == 38
    assert sv_data["n_excluded_gq_rows"] == 0
    assert sv_data["n_events"] == 31
    assert sv_data["events_by_svtype"] == {"DEL": 30, "DUP": 1}
    assert sv_data["rows_by_parental_gt"]["(1/1,0/1)"] == 6

    # Verify in-trans overlapping deletions (opposite truth_parent) stay separate
    bi = BlockIndex(blocks_data["blocks"])
    base_start = blocks_data["blocks"][0]["start"] + 100
    synthetic_rows = [
        {"row_index": 0, "chrom": "22", "start": base_start, "end": base_start + 1000,
         "svtype": "DEL", "kid": "K", "truth_parent": "DAD", "other_parent": "MOM", "parental_gt_category": "(0/1,0/0)"},
        {"row_index": 1, "chrom": "22", "start": base_start + 10, "end": base_start + 990,
         "svtype": "DEL", "kid": "K", "truth_parent": "MOM", "other_parent": "DAD", "parental_gt_category": "(0/1,0/0)"},
        {"row_index": 2, "chrom": "22", "start": base_start + 20, "end": base_start + 980,
         "svtype": "DEL", "kid": "K", "truth_parent": "DAD", "other_parent": "MOM", "parental_gt_category": "(0/1,0/0)"},
    ]
    assert reciprocal_overlap(base_start, base_start + 1000, base_start + 10, base_start + 990) > 0.9
    grouped = group_sv_rows_into_events(synthetic_rows, bi)
    assert len(grouped) == 2
    dad_ev = [e for e in grouped if e["truth_parent"] == "DAD"][0]
    mom_ev = [e for e in grouped if e["truth_parent"] == "MOM"][0]
    assert dad_ev["n_rows"] == 2
    assert mom_ev["n_rows"] == 1

    # Verify every (1/1,0/1) row in sv_truth attributes ALT to the HOM_ALT (gt==3) parent
    for ev in sv_data["events"]:
        for r in ev["rows"]:
            if r["parental_gt_category"] == "(1/1,0/1)":
                if r["dad_gt"] == 3:
                    assert r["truth_parent"] == "NA12891"
                else:
                    assert r["mom_gt"] == 3 and r["truth_parent"] == "NA12892"


def test_pseudo_dnms_margins_and_self_exclusion_proof():
    blocks_data = json.loads((TRUTH_DIR / "blocks.json").read_text(encoding="utf-8"))
    summary = json.loads((TRUTH_DIR / "pseudo_dnms_summary.json").read_text(encoding="utf-8"))
    assert summary["self_exclusion_proof"]["self_exclusion_proven"] is True
    assert summary["self_exclusion_proof"]["n_own_record_leaks"] == 0
    assert summary["n_total_selected"] == summary["n_snv_selected"] + summary["n_indel_selected"]
    assert summary["n_snv_selected"] > 2000
    assert summary["n_indel_selected"] > 200

    bi = BlockIndex(blocks_data["blocks"])
    m_edge = blocks_data["m_edge"]
    with open(TRUTH_DIR / "pseudo_dnms_truth.tsv", "r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == summary["n_total_selected"]
    for r in rows:
        blk = bi.find_interior_block(r["chrom"], int(r["start"]), int(r["end"]), m_edge=m_edge)
        assert blk is not None
        assert int(blk["block_id"]) == int(r["block_id"])
        assert blk["split"] == r["split"]


def test_15x_downsampling_keeps_mates_together(tmp_path):
    in_bam = tmp_path / "pairs.bam"
    out_bam = tmp_path / "pairs_15x.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "22", "LN": 50000}]}
    recs = []
    for i in range(200):
        for is_read2, pos in ((False, 1000 + i * 10), (True, 1300 + i * 10)):
            a = pysam.AlignedSegment()
            a.query_name = f"template_{i:04d}"
            a.query_sequence = "A" * 100
            a.flag = 1 | 2 | (128 if is_read2 else 64)
            a.reference_id = 0
            a.reference_start = pos
            a.next_reference_id = 0
            a.next_reference_start = (1000 + i * 10) if is_read2 else (1300 + i * 10)
            a.mapping_quality = 60
            a.cigar = ((0, 100),)
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            recs.append(a)
    recs.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(str(in_bam), "wb", header=header) as writer:
        for r in recs:
            writer.write(r)
    pysam.index(str(in_bam))

    meta = downsample_bam(in_bam, out_bam, target_depth=15.0, measured_depth=32.45)
    assert math.isclose(meta["fraction"], 15.0 / 32.45, rel_tol=1e-6)
    counts_by_qname = {}
    with pysam.AlignmentFile(str(out_bam), "rb") as reader:
        for rec in reader.fetch(until_eof=True):
            assert keep_qname(rec.query_name, meta["fraction"])
            counts_by_qname[rec.query_name] = counts_by_qname.get(rec.query_name, 0) + 1
    assert len(counts_by_qname) > 0
    assert all(c == 2 for c in counts_by_qname.values()), "Mates were separated during downsampling!"

    # When measured_depth <= target_depth, fraction clamps to 1.0 and keeps 100% of reads
    out_bam_cap = tmp_path / "pairs_capped.bam"
    meta_cap = downsample_bam(in_bam, out_bam_cap, target_depth=15.0, measured_depth=10.0)
    assert meta_cap["fraction"] == 1.0
    assert meta_cap["kept_records"] == meta_cap["total_records"] == 400

    # Verify in-repo 15x metadata matches blocks.json mean_depth
    ds_meta = json.loads((TRUTH_DIR / "downsample_15x_meta.json").read_text(encoding="utf-8"))
    blocks_data = json.loads((TRUTH_DIR / "blocks.json").read_text(encoding="utf-8"))
    assert math.isclose(
        ds_meta["fraction"], min(1.0, 15.0 / blocks_data["mean_depth"]), rel_tol=1e-6
    )


def test_wilson_bootstrap_and_gate_evaluators():
    lo, hi = wilson_ci_95(50, 100)
    assert 0.40 < lo < 0.41 and 0.59 < hi < 0.60
    assert wilson_ci_95(0, 0) == [None, None]
    lo0, hi0 = wilson_ci_95(0, 100)
    assert lo0 == 0.0 and 0.03 < hi0 < 0.04

    b_ci = block_bootstrap_ratio_ci_95([0, 1, 2, 3], {0: 8, 1: 9, 2: 7, 3: 8}, {0: 10, 1: 10, 2: 10, 3: 10})
    assert 0.70 <= b_ci[0] <= 0.85 <= b_ci[1] <= 0.90

    d_ci = paired_block_bootstrap_delta_ci_95([0, 1, 2, 3], {0: 5, 1: 5, 2: 5, 3: 5}, {0: 3, 1: 3, 2: 3, 3: 3})
    assert d_ci == [8.0, 8.0]

    # Gate A1: lost concordant call must become UET in {3, 4, 5}
    ref_eval = {
        "splits": {"tune": {"gated_strata": {
            "snv_pseudo_dnms": {"n_phased": 120, "n_concordant": 119, "n_discordant": 1, "discordance_rate": 1 / 120},
            "indel_pseudo_dnms": {"n_phased": 20, "n_concordant": 20, "n_discordant": 0, "discordance_rate": 0.0},
            "sv_events": {"n_phased": 15, "n_concordant": 15, "n_discordant": 0, "discordance_rate": 0.0},
        }}},
        "item_outcomes": {
            "it1": {"split": "tune", "outcome": "concordant", "uet": 2},
        },
    }
    step5_ok = {
        "splits": {"tune": {"gated_strata": {
            "snv_pseudo_dnms": {"n_phased": 120, "n_concordant": 119, "n_discordant": 1, "discordance_rate": 1 / 120},
            "indel_pseudo_dnms": {"n_phased": 20, "n_concordant": 20, "n_discordant": 0, "discordance_rate": 0.0},
            "sv_events": {"n_phased": 14, "n_concordant": 14, "n_discordant": 0, "discordance_rate": 0.0},
        }}},
        "item_outcomes": {
            "it1": {"split": "tune", "outcome": "ambiguous", "uet": 5},
        },
    }
    assert check_a1_gate(step5_ok, ref_eval, split="tune")["passed"] is True

    step5_bad = json.loads(json.dumps(step5_ok))
    step5_bad["item_outcomes"]["it1"] = {"split": "tune", "outcome": "unphased", "uet": -1}
    assert check_a1_gate(step5_bad, ref_eval, split="tune")["passed"] is False

    # Gate A2/A4: +1pp allowed when n_phased >= 100, strict n_discordant <= ref when n_phased < 100
    cand_a4 = json.loads(json.dumps(ref_eval))
    cand_a4["splits"]["tune"]["gated_strata"]["snv_pseudo_dnms"] = {
        "n_phased": 120, "n_concordant": 118, "n_discordant": 2, "discordance_rate": 2 / 120
    }
    assert check_a2_or_a4_gate(cand_a4, ref_eval, split="tune")["passed"] is False  # 118 < 119 fails n_concordant >= ref
    cand_a4["splits"]["tune"]["gated_strata"]["snv_pseudo_dnms"] = {
        "n_phased": 122, "n_concordant": 120, "n_discordant": 2, "discordance_rate": 2 / 122
    }
    assert check_a2_or_a4_gate(cand_a4, ref_eval, split="tune")["passed"] is True


def test_synthetic_cohort_sample_and_ped_builder(tmp_path):
    names, trios = make_sample_names(n_trios=20, total_samples=600)
    assert len(names) == 600
    assert len(set(names)) == 600
    ped_p = tmp_path / "cohort.ped"
    write_ped_file(ped_p, trios)
    text = ped_p.read_text(encoding="utf-8").strip().splitlines()
    assert len(text) == 1 + 20 * 3

    snv_meta = build_snv_cohort(
        proxy_vcf=REPO_ROOT / "test/data/trio_hets_snvs_chr22.vcf.gz",
        pseudo_vcf=TRUTH_DIR / "pseudo_dnms.vcf.gz",
        trios=trios,
        out_vcf_gz=tmp_path / "snv_1230.vcf.gz",
        out_bed=tmp_path / "snv_1230.bed",
    )
    assert snv_meta["n_kids"] == 15
    assert snv_meta["n_total_dnms"] == 1230
    assert snv_meta["n_distinct_positions"] == 1230

    sv408 = build_sv_cohort(
        source_sv_vcf=REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz",
        trios=trios,
        n_kids=8,
        out_vcf_gz=tmp_path / "sv_408.vcf.gz",
        out_bed=tmp_path / "sv_408.bed",
    )
    sv1020 = build_sv_cohort(
        source_sv_vcf=REPO_ROOT / "test/data/trio_hets_svs_chr22.vcf.gz",
        trios=trios,
        n_kids=20,
        out_vcf_gz=tmp_path / "sv_1020.vcf.gz",
        out_bed=tmp_path / "sv_1020.bed",
    )
    assert sv408["n_total_svs"] == 408
    assert sv1020["n_total_svs"] == 1020


def test_golden_capture_manifest_stability():
    manifest_path = REPO_ROOT / "test/golden/expected/capture_manifest.json"
    if not manifest_path.exists():
        pytest.skip("capture_manifest.json not yet generated")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["seeds"] == [0, 1, 2]
    assert manifest["threads_tested"] == [1, 2]
    assert manifest["n_frozen_cells"] >= 16
    cells_by_id = {c["id"]: c for c in manifest["cells"]}
    # Core 12 cells + SNV multiread + autophase cells must all be frozen and 6-run stable
    for cid, cell in cells_by_id.items():
        if cid == "sv_vcf_to_bed_multiread":
            # Known v1.0.3 KeyError / swallowed-thread divergence documented in Audit A.6
            assert cell["frozen"] is False
            assert cell["variance_note"]
        else:
            assert cell["frozen"] is True, f"Expected {cid} to be frozen: {cell}"
            assert cell["normalized_deterministic"] is True
            assert (REPO_ROOT / "test/golden/expected" / cell["file"]).exists()


@pytest.mark.parametrize("script", ["bench/profile.sh", "test/golden/capture.sh", "test/golden/compare.sh"])
def test_embedded_python_in_shell_scripts_compiles(script):
    text = (REPO_ROOT / script).read_text(encoding="utf-8")
    start = text.index("<<'PY'\n") + len("<<'PY'\n")
    end = text.index("\nPY\n", start)
    compile(text[start:end], script, "exec")


def test_build_pseudo_dnms_filtering_edge_cases(tmp_path):
    ped_p = tmp_path / "trio.ped"
    ped_p.write_text(
        "#Family-ID\tIndividual-ID\tPaternal-ID\tMaternal-ID\tGender\n"
        "F1\tKID\tDAD\tMOM\t2\n"
        "F1\tDAD\t0\t0\t1\n"
        "F1\tMOM\t0\t0\t2\n",
        encoding="utf-8",
    )
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
        "##contig=<ID=22,length=51304566>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tDAD\tMOM\n"
    )
    # Proxies at 1-based POS 14000 ([13999, 14000)) and POS 15000 ([14999, 15000))
    proxy_raw = tmp_path / "proxy.vcf"
    proxy_gz = tmp_path / "proxy.vcf.gz"
    proxy_raw.write_text(
        hdr
        + "22\t14000\t.\tA\tG\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t0/0:30,0:30:99\n"
        + "22\t15000\t.\tA\tG\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t0/0:30,0:30:99\n",
        encoding="utf-8",
    )
    pysam.tabix_compress(str(proxy_raw), str(proxy_gz), force=True)
    pysam.tabix_index(str(proxy_gz), preset="vcf", force=True)

    # Block [11000, 20000), m_edge = 500 -> valid 0-based interior is [11500, 19500)
    sites_records = [
        # 1) Too close to block left edge: POS 11500 -> [11499, 11500), 11499 < 11500 -> dropped_within_m_edge
        "22\t11500\t.\tA\tC\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/1:15,15:30:99\t0/0:30,0:30:99\n",
        # 2) Valid SNV inside left interior boundary: POS 11510 -> [11509, 11510) -> SELECTED (DAD)
        "22\t11510\t.\tA\tC\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/1:15,15:30:99\t0/0:30,0:30:99\n",
        # 3) Adjacent +-1 bp pair at POS 12000 and 12001 -> BOTH dropped_neighbor_within_1bp
        "22\t12000\t.\tG\tT\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t0/1:15,15:30:99\n",
        "22\t12001\t.\tC\tA\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t0/1:15,15:30:99\n",
        # 4) Within 10 bp of proxy [13999, 14000): POS 14010 -> [14009, 14010), 14000 + 10 = 14010 > 14009 -> dropped
        "22\t14010\t.\tT\tC\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t1/1:0,30:30:99\n",
        # 5) >10 bp (11 bp) from proxy [14999, 15000): POS 15011 -> [15010, 15011) -> SELECTED (MOM, 1/1 x 0/1)
        "22\t15011\t.\tT\tC\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/1:15,15:30:99\t1/1:0,30:30:99\n",
        # 6) Valid INDEL: POS 16000 -> [15999, 16002) -> SELECTED (DAD)
        "22\t16000\t.\tATG\tA\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:14,16:30:99\t0/1:15,15:30:99\t0/0:30,0:30:99\n",
        # 7) Exact right interior boundary POS 19500 -> [19499, 19500), end=19500 <= 19500 -> SELECTED (MOM)
        "22\t19500\t.\tC\tG\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t0/1:15,15:30:99\n",
        # 8) Too close to right edge: POS 19510 -> [19509, 19510), end=19510 > 19500 -> dropped_within_m_edge
        "22\t19510\t.\tC\tG\t99\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:99\t0/0:30,0:30:99\t0/1:15,15:30:99\n",
    ]
    sites_raw = tmp_path / "sites.vcf"
    sites_gz = tmp_path / "sites.vcf.gz"
    sites_raw.write_text(hdr + "".join(sites_records), encoding="utf-8")
    pysam.tabix_compress(str(sites_raw), str(sites_gz), force=True)
    pysam.tabix_index(str(sites_gz), preset="vcf", force=True)

    blocks_data = {
        "m_edge": 500,
        "legacy_concordant_upper_len": 300.0,
        "readlen": 100,
        "blocks": [{"block_id": 0, "chrom": "22", "start": 11000, "end": 20000, "split": "tune"}],
    }
    summary = build_pseudo_dnms(
        sites_vcf_path=sites_gz,
        proxy_dnms_vcf_path=proxy_gz,
        ped_path=ped_p,
        blocks_data=blocks_data,
        out_vcf_gz=tmp_path / "out_pseudo.vcf.gz",
        out_tsv=tmp_path / "out_pseudo.tsv",
        out_summary_json=tmp_path / "out_summary.json",
        run_self_exclusion_proof=True,
    )
    assert summary["n_snv_selected"] == 3
    assert summary["n_indel_selected"] == 1
    assert summary["self_exclusion_proof"]["self_exclusion_proven"] is True
    assert summary["filter_stage_counts"]["dropped_within_m_edge"] == 2
    assert summary["filter_stage_counts"]["dropped_neighbor_within_1bp"] == 2
    assert summary["filter_stage_counts"]["dropped_near_proxy_dnm"] == 1


def test_600_sample_bcf_builder_and_truth_results_files(tmp_path):
    names, _ = make_sample_names(n_trios=20, total_samples=600)
    hdr = (
        "##fileformat=VCFv4.2\n"
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
        "##contig=<ID=22,length=51304566>\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
        "22\t1001\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/1\n"
        "22\t9001\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\t0/0\n"
    )
    src_raw = tmp_path / "src.vcf"
    src_gz = tmp_path / "src.vcf.gz"
    src_raw.write_text(hdr, encoding="utf-8")
    pysam.tabix_compress(str(src_raw), str(src_gz), force=True)

    full_bcf = tmp_path / "full_600.bcf"
    isl_bcf = tmp_path / "isl_600.bcf"
    assert build_600_sample_sites_bcf(src_gz, names, full_bcf, allowed_intervals=None) == 2
    assert build_600_sample_sites_bcf(src_gz, names, isl_bcf, allowed_intervals=[(500, 2000)]) == 1
    assert len(VCF(str(full_bcf)).samples) == 600
    assert len(list(VCF(str(isl_bcf)))) == 1

    # v1.0.3 full and 15x truth JSONs: tune-only (sealed), pinned run conditions, every
    # truth row matched, same frozen truth as the manifest, all strata and CIs present.
    manifest_sha = file_sha256(TRUTH_DIR / "manifest.json")
    for track, fname in (("full_32x", "v1.0.3_truth_full.json"), ("downsampled_15x", "v1.0.3_truth_15x.json")):
        res_path = REPO_ROOT / "bench" / "results" / fname
        assert res_path.exists(), f"Missing {res_path}"
        data = json.loads(res_path.read_text(encoding="utf-8"))
        assert data["track"] == track
        assert data["exclusion_rules_sha256"] == exclusion_rules_sha256()
        assert data["truth_manifest_sha256"] == manifest_sha
        assert data["splits_computed"] == ["tune"] and set(data["splits"]) == {"tune"}
        assert data["item_outcomes"] and all(r["split"] == "tune" for r in data["item_outcomes"].values())
        assert data["meta"]["threads"] == 1 and data["meta"]["pythonhashseed"] == 0
        # Gated reference: SVs at -t 1 too. 15x (descriptive): SVs at -t 2, see the probe below.
        assert data["meta"]["sv_threads"] == (1 if track == "full_32x" else 2)
        assert "holdout_unsealed" not in data["meta"]
        assert data["meta"]["provenance"]["unfazed_version"] == "1.0.3"
        assert data["meta"]["provenance"]["unfazed_dir_dirty"] is False
        gs = data["splits"]["tune"]["gated_strata"]
        for st in ("snv_pseudo_dnms", "indel_pseudo_dnms", "sv_events"):
            s = gs[st]
            assert s["n_total"] > 0
            assert s["n_missing"] == 0 and s["n_matched"] == s["n_total"]
            assert s["n_blocks"] > 0
            assert len(s["yield_wilson_95_ci"]) == 2 and s["yield_wilson_95_ci"][0] is not None
            assert len(s["yield_block_bootstrap_95_ci"]) == 2 and s["yield_block_bootstrap_95_ci"][0] is not None
            if s["n_phased"] > 0:
                assert s["accuracy_wilson_95_ci"][0] is not None
                assert s["accuracy_block_bootstrap_95_ci"][0] is not None

        # The A4 reference: aggregate hold-out counts plus a commitment, no per-item outcomes.
        sealed = json.loads(
            (REPO_ROOT / "bench/results/sealed" / fname.replace("truth", "holdout")).read_text(encoding="utf-8")
        )
        assert "item_outcomes" not in sealed
        assert set(sealed["splits"]) == {"holdout", "all"}
        assert len(sealed["holdout_item_outcomes_sha256"]) == 64
        assert sealed["truth_manifest_sha256"] == manifest_sha
        assert sealed["meta"]["holdout_unsealed"]["utc"]

    # The reference run reproduces at -t 2 with another seed and matches the previous freeze.
    repro = json.loads((REPO_ROOT / "bench/results/v1.0.3_baseline_repro.json").read_text(encoding="utf-8"))
    t2 = repro["t1_seed0_vs_t2_seed1"]
    assert t2["n_mismatched"] == {"tune": 0, "holdout": 0} and t2["n_unmapped"] == 0
    assert t2["holdout_commitment_equal"] is True and t2["tune_gated_summary_equal"] is True
    prev = repro["t1_seed0_vs_previous_committed_eval"]
    assert prev["n_mismatched"] == {"tune": 0, "holdout": 0}
    # v1.0.3 aborts on the 15x SV input at -t 1 (recorded evidence for the -t 2 15x SV run).
    probe = repro["x15_sv_t1_probe"]
    assert probe["exit_code"] != 0 and "KeyError" in probe["stderr_tail"]
    assert "/Users/" not in probe["stderr_tail"]

    # Verify baseline profile JSON and bench/README.md production disclaimer
    prof_path = REPO_ROOT / "bench" / "results" / "v1.0.3_profile.json"
    assert prof_path.exists()
    prof = json.loads(prof_path.read_text(encoding="utf-8"))
    assert prof["s1_io_and_cprofile_t1"]["snv_82"]["io_counts"]["bam_mate_calls"] > 1000
    assert prof["s1_io_and_cprofile_t1"]["sv_51"]["io_counts"]["bam_mate_calls"] > 1000
    assert prof["synthetic_cohorts"]["sv_1020_t1_check"]["exit_code"] != 0

    bench_readme = (REPO_ROOT / "bench" / "README.md").read_text(encoding="utf-8")
    assert "do not represent production" in bench_readme.lower()


