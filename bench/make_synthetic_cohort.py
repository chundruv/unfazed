#!/usr/bin/env python3
"""Generate deterministic synthetic multi-trio SNV and SV cohorts for speed & S1 testing.

Cohorts generated in --out-dir (default bench/work/synthetic_cohort):
- SNV cohort: 15 kids x 82 = 1,230 DNMs. Each kid draws a distinct deterministic
  82-variant slice from the chr22 proxy + pseudo-DNM pool.
- SNV sites BCFs (600 samples = 20 synthetic trios + 540 background samples):
  - sites_600_islands.bcf (+ .csi): chr22 sites overlapping the 81 BAM islands +-5 kb
    (fast CI S1 cohort).
  - sites_600_full.bcf (+ .csi): all 291,854 chr22 records (full local cohort;
    built when --include-full-bcf is set).
- SV cohorts:
  - 8 kids x 51 = 408 SVs (sv_dnms_408.vcf.gz, sv_dnms_408.bed).
  - 20 kids x 51 = 1,020 SVs (sv_dnms_1020.vcf.gz, sv_dnms_1020.bed).
  Positions are limited to the 51 in-repo chr22 SV calls; documented in bench/README.md.
- Per-kid BAM copies: bams/SYN_KID_00.bam .. bams/SYN_KID_19.bam (+ .bai), using APFS
  copy-on-write clonefile (`cp -c`) when available and `shutil.copyfile` fallback.
"""

import argparse
import bisect
import gzip
import json
import os
import random
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import pysam
from cyvcf2 import VCF

from bench.truth.blocks import compute_bam_coverage_and_blocks, strip_chr


N_SNV_KIDS = 15
DNMS_PER_SNV_KID = 82
N_SV_KIDS_SMALL = 8
N_SV_KIDS_LARGE = 20
TOTAL_BCF_SAMPLES = 600


def copy_file_distinct_inode(src: Path, dst: Path) -> None:
    """Create an independent file copy (uses macOS APFS `cp -c` clonefile if supported)."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        dst.unlink()
    if sys.platform == "darwin":
        res = subprocess.run(["cp", "-c", str(src), str(dst)], capture_output=True)
        if res.returncode == 0 and dst.exists():
            return
    shutil.copyfile(str(src), str(dst))


import sys


def make_sample_names(n_trios: int = 20, total_samples: int = TOTAL_BCF_SAMPLES) -> Tuple[List[str], List[Tuple[str, str, str]]]:
    trios = []
    names = []
    for k in range(n_trios):
        kid = f"SYN_KID_{k:02d}"
        dad = f"SYN_DAD_{k:02d}"
        mom = f"SYN_MOM_{k:02d}"
        trios.append((kid, dad, mom))
        names.extend([kid, dad, mom])
    n_bg = total_samples - len(names)
    for b in range(n_bg):
        names.append(f"SYN_BG_{b:03d}")
    assert len(names) == total_samples
    return names, trios


def write_ped_file(ped_path: Path, trios: List[Tuple[str, str, str]]) -> None:
    lines = ["#Family-ID\tIndividual-ID\tPaternal-ID\tMaternal-ID\tGender"]
    for idx, (kid, dad, mom) in enumerate(trios):
        fam = f"FAM{idx:02d}"
        lines.append(f"{fam}\t{kid}\t{dad}\t{mom}\t2")
        lines.append(f"{fam}\t{dad}\t0\t0\t1")
        lines.append(f"{fam}\t{mom}\t0\t0\t2")
    ped_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_bgzip_and_tbi(raw_vcf: Path, out_vcf_gz: Path) -> None:
    try:
        pysam.tabix_compress(str(raw_vcf), str(out_vcf_gz), force=True)
        pysam.tabix_index(str(out_vcf_gz), preset="vcf", force=True)
    finally:
        if raw_vcf.exists():
            raw_vcf.unlink()


def _convert_vcf_to_bcf(in_vcf_gz_or_vcf: Path, out_bcf: Path) -> None:
    bcftools_bin = shutil.which("bcftools")
    if bcftools_bin:
        subprocess.run(
            [bcftools_bin, "view", "-Ob", "--threads", "4", "-o", str(out_bcf), str(in_vcf_gz_or_vcf)],
            check=True,
        )
        subprocess.run([bcftools_bin, "index", "-f", str(out_bcf)], check=True)
    else:
        pysam.bcftools.view("-Ob", "-o", str(out_bcf), str(in_vcf_gz_or_vcf), catch_stdout=False)
        pysam.bcftools.index("-f", str(out_bcf), catch_stdout=False)


def build_600_sample_sites_bcf(
    source_sites_vcf: Path,
    sample_names: List[str],
    out_bcf: Path,
    allowed_intervals: List[Tuple[int, int]] = None,
) -> int:
    """Stream source 3-sample VCF into a 600-sample BCF (200x trio column replication)."""
    assert len(sample_names) % 3 == 0
    n_repeats = len(sample_names) // 3
    iv_starts = [s for s, _ in allowed_intervals] if allowed_intervals else None

    tmp_vcf = out_bcf.with_suffix(".tmp.vcf")
    n_written = 0
    with gzip.open(source_sites_vcf, "rt", encoding="utf-8") as fin, open(
        tmp_vcf, "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
            elif line.startswith("#CHROM"):
                fixed = line.rstrip("\r\n").split("\t")[:9]
                fout.write("\t".join(fixed + sample_names) + "\n")
            else:
                if iv_starts is not None:
                    tab1 = line.find("\t")
                    tab2 = line.find("\t", tab1 + 1)
                    pos0 = int(line[tab1 + 1 : tab2]) - 1
                    idx = bisect.bisect_right(iv_starts, pos0) - 1
                    if idx < 0 or pos0 >= allowed_intervals[idx][1]:
                        continue
                parts = line.rstrip("\r\n").split("\t")
                fixed_str = "\t".join(parts[:9])
                trio_str = "\t".join(parts[9:12])
                fout.write(fixed_str + ("\t" + trio_str) * n_repeats + "\n")
                n_written += 1

    try:
        _convert_vcf_to_bcf(tmp_vcf, out_bcf)
    finally:
        if tmp_vcf.exists():
            tmp_vcf.unlink()
    return n_written


def build_snv_cohort(
    proxy_vcf: Path,
    pseudo_vcf: Path,
    trios: List[Tuple[str, str, str]],
    out_vcf_gz: Path,
    out_bed: Path,
    seed: int = 20260101,
) -> Dict:
    # Collect distinct candidate records (chrom, pos1, id, ref, alt, qual, filter, info, fmt, kid_col)
    pool_by_pos: Dict[Tuple[str, int, str, str], List[str]] = {}
    header_lines: List[str] = []

    for idx_src, vcf_path in enumerate((proxy_vcf, pseudo_vcf)):
        with gzip.open(vcf_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("##"):
                    if idx_src == 0:
                        header_lines.append(line)
                elif line.startswith("#CHROM"):
                    continue
                else:
                    cols = line.rstrip("\r\n").split("\t")
                    key = (cols[0], int(cols[1]), cols[3], cols[4])
                    if key not in pool_by_pos:
                        pool_by_pos[key] = cols

    all_keys = sorted(pool_by_pos.keys(), key=lambda k: (k[0], k[1], k[2], k[3]))
    needed = N_SNV_KIDS * DNMS_PER_SNV_KID
    if len(all_keys) < needed:
        raise ValueError(f"Pool size {len(all_keys)} < needed {needed}")

    # Ensure all 82 proxy positions are included, plus deterministic draw of remaining from pseudo-DNMs
    proxy_keys = set()
    for v in VCF(str(proxy_vcf)):
        proxy_keys.add((str(v.CHROM), int(v.POS), str(v.REF), str(v.ALT[0])))
    ordered_proxy = [k for k in all_keys if k in proxy_keys]
    remaining_pool = [k for k in all_keys if k not in proxy_keys]

    rng = random.Random(seed)
    rng.shuffle(remaining_pool)
    chosen_keys = ordered_proxy + remaining_pool[: needed - len(ordered_proxy)]
    rng.shuffle(chosen_keys)

    snv_kids = [trios[k][0] for k in range(N_SNV_KIDS)]
    assignments: List[Tuple[Tuple[str, int, str, str], int]] = []
    per_kid_sets = {}
    for k_idx in range(N_SNV_KIDS):
        kid_slice = chosen_keys[k_idx * DNMS_PER_SNV_KID : (k_idx + 1) * DNMS_PER_SNV_KID]
        per_kid_sets[snv_kids[k_idx]] = len(kid_slice)
        for key in kid_slice:
            assignments.append((key, k_idx))

    # Sort globally by genomic coordinate
    assignments.sort(key=lambda item: (item[0][0], item[0][1], item[1]))

    raw_vcf = out_vcf_gz.with_suffix("")
    bed_lines = ["#chrom\tstart\tend\tkid_id\tvar_type"]
    with open(raw_vcf, "w", encoding="utf-8") as fout:
        for h in header_lines:
            fout.write(h)
        fout.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(snv_kids) + "\n")
        for key, active_kid_idx in assignments:
            cols = pool_by_pos[key]
            chrom, pos1, ref, alt = key
            start0 = pos1 - 1
            end0 = start0 + len(ref)
            vtype = "SNV" if (len(ref) == 1 and len(alt) == 1) else "INDEL"
            bed_lines.append(f"{chrom}\t{start0}\t{end0}\t{snv_kids[active_kid_idx]}\t{vtype}")

            # Build GT:AD:DP:GQ sample fields so only active_kid_idx is 0/1
            sample_fields = []
            for j in range(N_SNV_KIDS):
                if j == active_kid_idx:
                    sample_fields.append("0/1:15,15:30:99")
                else:
                    sample_fields.append("0/0:30,0:30:99")
            out_cols = cols[:8] + ["GT:AD:DP:GQ"] + sample_fields
            fout.write("\t".join(out_cols) + "\n")

    _write_bgzip_and_tbi(raw_vcf, out_vcf_gz)
    out_bed.write_text("\n".join(bed_lines) + "\n", encoding="utf-8")
    return {
        "n_kids": N_SNV_KIDS,
        "dnms_per_kid": DNMS_PER_SNV_KID,
        "n_total_dnms": len(assignments),
        "n_distinct_positions": len({a[0] for a in assignments}),
        "vcf": str(out_vcf_gz),
        "bed": str(out_bed),
    }


def build_sv_cohort(
    source_sv_vcf: Path,
    trios: List[Tuple[str, str, str]],
    n_kids: int,
    out_vcf_gz: Path,
    out_bed: Path,
) -> Dict:
    kids = [trios[k][0] for k in range(n_kids)]
    raw_vcf = out_vcf_gz.with_suffix("")
    bed_lines = ["#chrom\tstart\tend\tkid_id\tvar_type"]
    n_sv_loci = 0

    with gzip.open(source_sv_vcf, "rt", encoding="utf-8") as fin, open(
        raw_vcf, "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
            elif line.startswith("#CHROM"):
                fixed = line.rstrip("\r\n").split("\t")[:9]
                fout.write("\t".join(fixed + kids) + "\n")
            else:
                cols = line.rstrip("\r\n").split("\t")
                chrom = cols[0]
                start0 = int(cols[1]) - 1
                info_dict = {}
                for kv in cols[7].split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        info_dict[k] = v
                end0 = int(info_dict.get("END", start0 + 1))
                svtype = info_dict.get("SVTYPE", "DEL")
                kid_sample_col = cols[9]  # NA12878's heterozygous SV call
                fout.write("\t".join(cols[:9] + [kid_sample_col] * n_kids) + "\n")
                for kid in kids:
                    bed_lines.append(f"{chrom}\t{start0}\t{end0}\t{kid}\t{svtype}")
                n_sv_loci += 1

    _write_bgzip_and_tbi(raw_vcf, out_vcf_gz)
    out_bed.write_text("\n".join(bed_lines) + "\n", encoding="utf-8")
    return {
        "n_kids": n_kids,
        "sv_loci_per_kid": n_sv_loci,
        "n_total_svs": n_kids * n_sv_loci,
        "vcf": str(out_vcf_gz),
        "bed": str(out_bed),
    }


def build_all_synthetic_cohorts(
    out_dir: Path,
    bam_path: Path = Path("test/data/NA12878.bam"),
    sites_vcf: Path = Path("test/data/trio_snvs_chr22.vcf.gz"),
    proxy_snv_vcf: Path = Path("test/data/trio_hets_snvs_chr22.vcf.gz"),
    pseudo_snv_vcf: Path = Path("bench/truth/data/pseudo_dnms.vcf.gz"),
    sv_vcf: Path = Path("test/data/trio_hets_svs_chr22.vcf.gz"),
    blocks_json: Path = Path("bench/truth/data/blocks.json"),
    include_full_bcf: bool = True,
) -> Dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    bam_dir = out_dir / "bams"
    bam_dir.mkdir(parents=True, exist_ok=True)

    sample_names, trios = make_sample_names(n_trios=N_SV_KIDS_LARGE, total_samples=TOTAL_BCF_SAMPLES)
    ped_path = out_dir / "synthetic_cohort.ped"
    write_ped_file(ped_path, trios)

    # Create 20 per-kid BAM + BAI copies
    bai_src = Path(str(bam_path) + ".bai")
    for kid, _, _ in trios:
        copy_file_distinct_inode(bam_path, bam_dir / f"{kid}.bam")
        copy_file_distinct_inode(bai_src, bam_dir / f"{kid}.bam.bai")

    snv_meta = build_snv_cohort(
        proxy_vcf=proxy_snv_vcf,
        pseudo_vcf=pseudo_snv_vcf,
        trios=trios,
        out_vcf_gz=out_dir / "snv_dnms_1230.vcf.gz",
        out_bed=out_dir / "snv_dnms_1230.bed",
    )
    sv408_meta = build_sv_cohort(
        source_sv_vcf=sv_vcf,
        trios=trios,
        n_kids=N_SV_KIDS_SMALL,
        out_vcf_gz=out_dir / "sv_dnms_408.vcf.gz",
        out_bed=out_dir / "sv_dnms_408.bed",
    )
    sv1020_meta = build_sv_cohort(
        source_sv_vcf=sv_vcf,
        trios=trios,
        n_kids=N_SV_KIDS_LARGE,
        out_vcf_gz=out_dir / "sv_dnms_1020.vcf.gz",
        out_bed=out_dir / "sv_dnms_1020.bed",
    )

    if blocks_json.exists():
        blocks_data = json.loads(blocks_json.read_text(encoding="utf-8"))
    else:
        blocks_data = compute_bam_coverage_and_blocks(bam_path)

    # Merge islands padded by +-5000 bp for the CI islands-only 600-sample BCF
    padded_ivs: List[Tuple[int, int]] = []
    for b in blocks_data["blocks"]:
        s = max(0, int(b["start"]) - 5000)
        e = int(b["end"]) + 5000
        if padded_ivs and s <= padded_ivs[-1][1]:
            padded_ivs[-1] = (padded_ivs[-1][0], max(padded_ivs[-1][1], e))
        else:
            padded_ivs.append((s, e))

    islands_bcf = out_dir / "sites_600_islands.bcf"
    n_island_records = build_600_sample_sites_bcf(
        source_sites_vcf=sites_vcf,
        sample_names=sample_names,
        out_bcf=islands_bcf,
        allowed_intervals=padded_ivs,
    )

    full_bcf = out_dir / "sites_600_full.bcf"
    n_full_records = None
    if include_full_bcf:
        n_full_records = build_600_sample_sites_bcf(
            source_sites_vcf=sites_vcf,
            sample_names=sample_names,
            out_bcf=full_bcf,
            allowed_intervals=None,
        )

    manifest = {
        "out_dir": str(out_dir),
        "ped": str(ped_path),
        "bam_dir": str(bam_dir),
        "n_bam_copies": len(trios),
        "n_bcf_samples": len(sample_names),
        "sites_600_islands_bcf": str(islands_bcf),
        "n_sites_islands_records": n_island_records,
        "sites_600_full_bcf": str(full_bcf) if include_full_bcf else None,
        "n_sites_full_records": n_full_records,
        "snv_cohort": snv_meta,
        "sv_cohort_408": sv408_meta,
        "sv_cohort_1020": sv1020_meta,
    }
    (out_dir / "cohort_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir", type=Path, default=Path("bench/work/synthetic_cohort")
    )
    parser.add_argument(
        "--ci-only",
        action="store_true",
        help="Skip building the full 291k-record 600-sample BCF (build islands-only BCF)",
    )
    args = parser.parse_args()
    manifest = build_all_synthetic_cohorts(
        out_dir=args.out_dir, include_full_bcf=not args.ci_only
    )
    print(
        f"Built synthetic cohorts in {manifest['out_dir']}: "
        f"SNV={manifest['snv_cohort']['n_total_dnms']} ({manifest['snv_cohort']['n_distinct_positions']} distinct), "
        f"SV408={manifest['sv_cohort_408']['n_total_svs']}, "
        f"SV1020={manifest['sv_cohort_1020']['n_total_svs']}, "
        f"islands_bcf_records={manifest['n_sites_islands_records']}, "
        f"full_bcf_records={manifest['n_sites_full_records']}"
    )


if __name__ == "__main__":
    main()
