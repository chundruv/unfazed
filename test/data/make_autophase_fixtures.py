#!/usr/bin/env python3
"""Generate deterministic GRCh37 sex-chromosome autophase fixtures in test/data/."""

import argparse
import os
from pathlib import Path

import pysam


PED_CONTENT = """\
#Family-ID\tIndividual-ID\tPaternal-ID\tMaternal-ID\tGender
1\tNA0000\tNA0001\tNA0002\t1
1\tNA0001\t0\t0\t1
1\tNA0002\t0\t0\t2
"""

VCF_HEADER = """\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##contig=<ID=X,length=155270560>
##contig=<ID=Y,length=59373566>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA0000\tNA0001\tNA0002
"""

# 1-based POS 82552998 corresponds to 0-based [82552997, 82552998) on GRCh37 non-PAR X.
DNM_RECORDS = [
    "X\t82552998\t.\tA\tG\t100\tPASS\t.\tGT:AD:DP:GQ:PL\t0/1:15,15:30:99:450,0,450\t0/0:30,0:30:99:0,90,900\t0/0:30,0:30:99:0,90,900\n",
]

SITES_RECORDS = [
    "X\t82552900\t.\tC\tT\t100\tPASS\t.\tGT:AD:DP:GQ:PL\t0/1:15,15:30:99:450,0,450\t0/0:30,0:30:99:0,90,900\t1/1:0,30:30:99:900,90,0\n",
    "X\t82552998\t.\tA\tG\t100\tPASS\t.\tGT:AD:DP:GQ:PL\t0/1:15,15:30:99:450,0,450\t0/0:30,0:30:99:0,90,900\t0/0:30,0:30:99:0,90,900\n",
]


def _write_bgzip_vcf(vcf_gz_path: Path, text: str) -> None:
    raw_vcf = vcf_gz_path.with_suffix("")  # .vcf
    raw_vcf.write_text(text, encoding="utf-8")
    try:
        pysam.tabix_compress(str(raw_vcf), str(vcf_gz_path), force=True)
        pysam.tabix_index(str(vcf_gz_path), preset="vcf", force=True)
    finally:
        if raw_vcf.exists():
            os.remove(raw_vcf)


def build_autophase_fixtures(out_dir: Path) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ped_path = out_dir / "autophase.trio.ped"
    dnm_vcf_gz = out_dir / "autophase_dnm.vcf.gz"
    sites_vcf_gz = out_dir / "autophase_sites.vcf.gz"

    ped_path.write_text(PED_CONTENT, encoding="utf-8")
    _write_bgzip_vcf(dnm_vcf_gz, VCF_HEADER + "".join(DNM_RECORDS))
    _write_bgzip_vcf(sites_vcf_gz, VCF_HEADER + "".join(SITES_RECORDS))

    return {
        "ped": str(ped_path),
        "dnm_vcf": str(dnm_vcf_gz),
        "dnm_tbi": str(dnm_vcf_gz) + ".tbi",
        "sites_vcf": str(sites_vcf_gz),
        "sites_tbi": str(sites_vcf_gz) + ".tbi",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Output directory for autophase* fixtures",
    )
    args = parser.parse_args()
    paths = build_autophase_fixtures(args.out_dir)
    for name, path in sorted(paths.items()):
        print(f"{name}: {path}")


if __name__ == "__main__":
    main()
