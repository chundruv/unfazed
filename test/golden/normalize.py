#!/usr/bin/env python3
"""Canonicalizer for comparing output against v1.0.3 golden files.

Per Plan S3, raw VCF and BED output must be byte-identical across threads and
PYTHONHASHSEED starting in Step 2. Normalization is used ONLY when comparing
with v1.0.3 goldens to account for v1.0.3's set-ordered read lists, string-sorted
site lists, and incomplete BED sort keys, without masking multiplicity or call diffs.
"""

import argparse
import sys
from pathlib import Path


def _sort_site_list(field: str) -> str:
    if field in ("-", "NA", ""):
        return field
    items = field.split(",")

    def _site_key(tok: str):
        try:
            return (0, int(tok), tok)
        except ValueError:
            return (1, 0, tok)

    return ",".join(sorted(items, key=_site_key))


def _sort_read_list(field: str) -> str:
    if field in ("-", "NA", ""):
        return field
    # Sort preserving duplicates so v1.0.3's UET=2 double-append bug is not hidden.
    return ",".join(sorted(field.split(",")))


def normalize_bed_text(text: str) -> str:
    headers = []
    rows = []
    for raw_line in text.splitlines():
        if not raw_line.strip():
            continue
        if raw_line.startswith("#"):
            headers.append(raw_line.rstrip("\r\n"))
            continue
        cols = raw_line.rstrip("\r\n").split("\t")
        if len(cols) >= 13:
            cols[9] = _sort_site_list(cols[9])
            cols[10] = _sort_read_list(cols[10])
            cols[11] = _sort_site_list(cols[11])
            cols[12] = _sort_read_list(cols[12])
        norm_line = "\t".join(cols)
        chrom = cols[0] if len(cols) > 0 else ""
        try:
            start = int(cols[1]) if len(cols) > 1 else 0
        except ValueError:
            start = 0
        try:
            end = int(cols[2]) if len(cols) > 2 else 0
        except ValueError:
            end = 0
        vartype = cols[3] if len(cols) > 3 else ""
        kid = cols[4] if len(cols) > 4 else ""
        rows.append(((chrom, start, end, kid, vartype, norm_line), norm_line))

    rows.sort(key=lambda item: item[0])
    out_lines = headers + [line for _, line in rows]
    return ("\n".join(out_lines) + "\n") if out_lines else ""


def normalize_vcf_text(text: str, strip_deps_header: bool = False) -> str:
    out_lines = []
    for raw_line in text.splitlines():
        line = raw_line.rstrip("\r\n")
        if strip_deps_header and line.startswith("##unfazedDeps="):
            continue
        out_lines.append(line)
    return ("\n".join(out_lines) + "\n") if out_lines else ""


def normalize_text(text: str, fmt: str = "auto", strip_deps_header: bool = False) -> str:
    if fmt == "auto":
        first = next((ln for ln in text.splitlines() if ln.strip()), "")
        if first.startswith("##fileformat=VCF") or first.startswith("#CHROM\t"):
            fmt = "vcf"
        else:
            fmt = "bed"
    if fmt == "vcf":
        return normalize_vcf_text(text, strip_deps_header=strip_deps_header)
    if fmt == "bed":
        return normalize_bed_text(text)
    raise ValueError(f"Unsupported format: {fmt}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", default="-", help="Input file or '-' for stdin")
    parser.add_argument(
        "--format",
        choices=["auto", "vcf", "bed"],
        default="auto",
        help="Input format (default: auto)",
    )
    parser.add_argument(
        "--strip-deps-header",
        action="store_true",
        help="Strip ##unfazedDeps= header line when comparing across Step 5+",
    )
    parser.add_argument("-o", "--output", default="-", help="Output file or '-' for stdout")
    args = parser.parse_args()

    if args.input == "-":
        raw = sys.stdin.read()
    else:
        raw = Path(args.input).read_text(encoding="utf-8")

    normalized = normalize_text(raw, fmt=args.format, strip_deps_header=args.strip_deps_header)
    if args.output == "-":
        sys.stdout.write(normalized)
    else:
        Path(args.output).write_text(normalized, encoding="utf-8")


if __name__ == "__main__":
    main()
