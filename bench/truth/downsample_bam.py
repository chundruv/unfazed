#!/usr/bin/env python3
"""Deterministic ~15x BAM downsampling by template qname CRC32.

Rules:
- Measured depth = mean depth over covered bases.
- Fraction = min(1.0, target_depth / measured_depth).
- Keep a read iff (crc32(qname) & 0xffffffff) / 2**32 < fraction, so mates and
  supplementary records of the same template are always kept or dropped together.
"""

import argparse
import json
import zlib
from pathlib import Path
from typing import Dict, Optional

import pysam

from .blocks import compute_bam_coverage_and_blocks


UINT32_MOD = float(1 << 32)


def qname_hash_unit(qname: str) -> float:
    return float(zlib.crc32(qname.encode("utf-8")) & 0xFFFFFFFF) / UINT32_MOD


def keep_qname(qname: str, fraction: float) -> bool:
    if fraction >= 1.0:
        return True
    if fraction <= 0.0:
        return False
    return qname_hash_unit(qname) < fraction


def downsample_bam(
    in_bam: Path,
    out_bam: Path,
    target_depth: float = 15.0,
    measured_depth: Optional[float] = None,
) -> Dict:
    in_bam = Path(in_bam)
    out_bam = Path(out_bam)
    if measured_depth is None:
        cov = compute_bam_coverage_and_blocks(in_bam)
        measured_depth = float(cov["mean_depth"])

    fraction = min(1.0, float(target_depth) / float(measured_depth))
    out_bam.parent.mkdir(parents=True, exist_ok=True)

    total_records = 0
    kept_records = 0
    with pysam.AlignmentFile(str(in_bam), "rb") as reader:
        with pysam.AlignmentFile(str(out_bam), "wb", template=reader) as writer:
            for rec in reader.fetch(until_eof=True):
                total_records += 1
                if keep_qname(rec.query_name, fraction):
                    writer.write(rec)
                    kept_records += 1

    pysam.index(str(out_bam))
    realized = float(kept_records) / float(total_records) if total_records > 0 else 0.0
    return {
        "in_bam": str(in_bam),
        "out_bam": str(out_bam),
        "target_depth": float(target_depth),
        "measured_depth": round(float(measured_depth), 6),
        "fraction": round(fraction, 8),
        "total_records": total_records,
        "kept_records": kept_records,
        "realized_fraction": round(realized, 8),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--in-bam", type=Path, default=Path("test/data/NA12878.bam"))
    parser.add_argument("--out-bam", type=Path, default=Path("bench/work/NA12878_15x.bam"))
    parser.add_argument("--target-depth", type=float, default=15.0)
    parser.add_argument("--blocks-json", type=Path, default=None)
    parser.add_argument("--meta-out", type=Path, default=None)
    args = parser.parse_args()

    measured = None
    if args.blocks_json is not None and args.blocks_json.exists():
        measured = float(json.loads(args.blocks_json.read_text(encoding="utf-8"))["mean_depth"])

    meta = downsample_bam(
        args.in_bam, args.out_bam, target_depth=args.target_depth, measured_depth=measured
    )
    if args.meta_out is not None:
        args.meta_out.parent.mkdir(parents=True, exist_ok=True)
        args.meta_out.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(
        f"Downsampled {meta['in_bam']} -> {meta['out_bam']}: "
        f"measured={meta['measured_depth']:.2f}x, fraction={meta['fraction']:.6f}, "
        f"kept={meta['kept_records']}/{meta['total_records']} ({meta['realized_fraction']:.6f})"
    )


if __name__ == "__main__":
    main()
