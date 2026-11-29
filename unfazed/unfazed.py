#!/usr/bin/env python
from __future__ import print_function

from collections import Counter
from glob import glob
import gzip
import os
import sys
from typing import Optional

import cyvcf2
from cyvcf2 import VCF, Writer
import numpy as np
import pysam

from . import read_collector
from .__init__ import __version__
from .informative_site_finder import autophaseable
from .snv_phaser import phase_snvs
from .sv_phaser import phase_svs
from .utils import (
    DEFAULT_FIXES,
    HET,
    HOM_ALT,
    LABELS,
    SNV_TYPES,
    SV_TYPES,
    VCF_TYPES,
    PhasingConfig,
    SkipRecorder,
    ThreadLocalWorkerPool,
    VariantProcessingError,
    build_record_key,
    format_variant_key,
    sort_site_strings,
    strip_chr,
)


def _parse_bed_lines(dnms_file, fix_io_gt: bool = True):
    for line in dnms_file:
        if not line or line[0] == "#":
            continue
        fields = line.strip().split()
        if not fields:
            continue
        if not len(fields) == 5:
            sys.exit(
                "dnms bed file must contain the following columns exactly: "
                + ", ".join(LABELS)
            )
        raw_vt = fields[4]
        unsupported = False
        if fix_io_gt:
            vt_upper = raw_vt.upper()
            if vt_upper in SV_TYPES:
                vartype = vt_upper
            elif vt_upper in SNV_TYPES:
                vartype = SNV_TYPES[0]
            else:
                vartype = raw_vt
                unsupported = True
        else:
            vartype = raw_vt
            if vartype not in SV_TYPES:
                vartype = SNV_TYPES[0]

        yield {
            "chrom": fields[0],
            "start": int(fields[1]),
            "end": int(fields[2]),
            "kid": fields[3],
            "vartype": vartype,
            "bam": "",
            "from_vcf": False,
            "_unsupported_bed_vartype": unsupported,
        }


def read_vars_bed(bedname, fix_io_gt: Optional[bool] = None):
    """Read 5-column BED DNM records.

    INDEL BED convention: ``start = variant.start`` (0-based VCF anchor base)
    and ``end = start + len(REF)``.
    """
    use_fix = DEFAULT_FIXES["fix-io-gt"] if fix_io_gt is None else bool(fix_io_gt)
    with open(bedname, "r", encoding="utf-8") as dnms_file:
        yield from _parse_bed_lines(dnms_file, fix_io_gt=use_fix)


def read_vars_bedzip(bedzipname, fix_io_gt: Optional[bool] = None):
    """Read gzipped 5-column BED DNM records in text mode."""
    use_fix = DEFAULT_FIXES["fix-io-gt"] if fix_io_gt is None else bool(fix_io_gt)
    mode = "rt" if use_fix else "rb"
    open_kw = {"encoding": "utf-8"} if use_fix else {}
    with gzip.open(bedzipname, mode, **open_kw) as dnms_file:
        yield from _parse_bed_lines(dnms_file, fix_io_gt=use_fix)


def read_vars_vcf(vcfname, fix_refalt: Optional[bool] = None):
    use_fix = DEFAULT_FIXES["fix-refalt"] if fix_refalt is None else bool(fix_refalt)
    vcf = VCF(vcfname)
    try:
        for variant in vcf:
            chrom = variant.CHROM
            start = variant.start
            end = variant.end

            vartype = variant.INFO.get("SVTYPE")
            if vartype is None:
                vartype = SNV_TYPES[0]

            alts = [str(a) for a in (variant.ALT or [])]
            ref_str = str(variant.REF)
            alt_str = alts[0] if len(alts) == 1 else (",".join(alts) if alts else "")

            for i, gt in enumerate(variant.gt_types):
                if gt in [HET, HOM_ALT]:
                    kid = vcf.samples[i]
                    entry = {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "kid": kid,
                        "vartype": vartype,
                        "bam": "",
                    }
                    if use_fix:
                        entry["ref"] = ref_str
                        entry["alt"] = alt_str
                        entry["alts"] = alts
                        entry["from_vcf"] = True
                    yield entry
    finally:
        vcf.close()


def get_bam_names(bam_dir, bam_pairs, cram_ref):
    bam_dict = {}
    cram_found = False
    if bam_dir is not None:
        for bam in sorted(glob(os.path.join(bam_dir, "*.bam"))):
            sample_id = os.path.splitext(os.path.basename(bam))[0]
            if sample_id not in bam_dict:
                bam_dict[sample_id] = set()
            bam_dict[sample_id].add(bam)
        for cram in sorted(glob(os.path.join(bam_dir, "*.cram"))):
            cram_found = True
            sample_id = os.path.splitext(os.path.basename(cram))[0]
            if sample_id not in bam_dict:
                bam_dict[sample_id] = set()
            bam_dict[sample_id].add(cram)

    if bam_pairs is not None and len(bam_pairs) > 0:
        for bam_pair in bam_pairs:
            sample_id, bam = bam_pair
            if not os.path.exists(bam) or not os.path.isfile(bam):
                sys.exit("invalid filename " + bam)
            bam_dict[sample_id] = set()
            bam_dict[sample_id].add(bam)
            if bam[-4:] == "cram":
                cram_found = True

    if cram_found:
        if cram_ref is None:
            sys.exit("Missing reference file for CRAM")
        elif not os.path.isfile(cram_ref):
            sys.exit("Reference file is not valid")
    return bam_dict


def parse_ped(ped, kids, quiet=False):
    labels = ["kid", "dad", "mom", "sex"]
    kid_entries = {}
    missing_parents = []
    with open(ped, "r") as pedfile:
        for line in pedfile:
            fields = line.strip().split()
            if not fields:
                continue
            if len(fields) >= 4 and fields[1] in kids:
                if fields[2] == "0" or fields[3] == "0":
                    if not quiet:
                        print(
                            "Parent of sample {} missing from pedigree file, will be skipped".format(
                                fields[1]
                            ),
                            file=sys.stderr,
                        )
                    missing_parents.append(fields[1])
                    continue
                kid_entries[fields[1]] = dict(zip(labels, fields[1:5]))

    for sample in sorted(kids):
        if (
            (sample not in kid_entries)
            and (sample not in missing_parents)
            and not quiet
        ):
            print(
                "{} missing from pedigree file, will be skipped".format(sample),
                file=sys.stderr,
            )
    return kid_entries


def summarize_autophased(read_record, verbose):
    chrom = read_record["region"]["chrom"]
    if strip_chr(chrom).lower() == "y":
        origin_parent = read_record["dad"]
        other_parent = read_record["mom"]
    else:
        origin_parent = read_record["mom"]
        other_parent = read_record["dad"]

    record = {
        "chrom": chrom,
        "start": int(read_record["region"]["start"]),
        "end": int(read_record["region"]["end"]),
        "vartype": read_record["vartype"],
        "kid": read_record["kid"],
        "origin_parent": origin_parent,
        "other_parent": other_parent,
        "evidence_count": 1,
        "evidence_types": ["SEX-CHROM"],
    }
    if verbose:
        record["origin_parent_sites"] = "NA"
        record["origin_parent_reads"] = "NA"
        record["other_parent_sites"] = "NA"
        record["other_parent_reads"] = "NA"
    return record


def _summarize_record_legacy(
    read_record, include_ambiguous, verbose, evidence_min_ratio
):
    dad_read_count = len(read_record["dad_reads"])
    mom_read_count = len(read_record["mom_reads"])
    origin_parent = None
    origin_parent_sites = []
    origin_parent_reads = []
    evidence_count = 0
    other_parent = None
    other_parent_sites = []
    other_parent_reads = []
    evidence_types = []
    ambig = False

    if (dad_read_count > 0) and (dad_read_count >= evidence_min_ratio * mom_read_count):
        origin_parent = read_record["dad"]
        other_parent = read_record["mom"]
        evidence_count = len(read_record["dad_sites"])
        origin_parent_sites += read_record["dad_sites"]
        origin_parent_reads += read_record["dad_reads"]
        other_parent_sites += read_record["mom_sites"]
        other_parent_reads += read_record["mom_reads"]
        evidence_types.append("READBACKED")
    elif (mom_read_count > 0) and (
        mom_read_count >= evidence_min_ratio * dad_read_count
    ):
        origin_parent = read_record["mom"]
        other_parent = read_record["dad"]
        evidence_count = len(read_record["mom_sites"])
        origin_parent_sites += read_record["mom_sites"]
        origin_parent_reads += read_record["mom_reads"]
        other_parent_sites += read_record["dad_sites"]
        other_parent_reads += read_record["dad_reads"]
        evidence_types.append("READBACKED")
    elif dad_read_count > 0 and mom_read_count > 0:
        origin_parent = read_record["dad"] + "|" + read_record["mom"]
        evidence_count = dad_read_count + mom_read_count
        origin_parent_sites += read_record["dad_sites"]
        origin_parent_reads += read_record["dad_reads"]
        other_parent_sites += read_record["mom_sites"]
        other_parent_reads += read_record["mom_reads"]
        evidence_types.append("AMBIGUOUS_READBACKED")
        ambig = True

    dad_cnv_site_count = len(read_record["cnv_dad_sites"])
    mom_cnv_site_count = len(read_record["cnv_mom_sites"])
    if (dad_cnv_site_count > 0) and (
        dad_cnv_site_count >= evidence_min_ratio * mom_cnv_site_count
    ):
        if origin_parent == read_record["mom"] and not ("READBACKED" in evidence_types):
            origin_parent = None
            evidence_count += dad_cnv_site_count + mom_cnv_site_count
            origin_parent_sites += read_record["cnv_dad_sites"]
            other_parent_sites = read_record["cnv_mom_sites"]
            evidence_types = ["AMBIGUOUS_BOTH"]
            ambig = True
        else:
            origin_parent = read_record["dad"]
            other_parent = read_record["mom"]
            evidence_count = dad_cnv_site_count
            origin_parent_sites += read_record["cnv_dad_sites"]
            origin_parent_reads += read_record["dad_reads"]
            other_parent_sites += read_record["mom_sites"]
            other_parent_reads += read_record["mom_reads"]
            if "AMBIGUOUS_READBACKED" in evidence_types:
                evidence_types.remove("AMBIGUOUS_READBACKED")
                ambig = False
            evidence_types.append("ALLELE-BALANCE")
    elif (mom_cnv_site_count > 0) and (
        mom_cnv_site_count >= evidence_min_ratio * dad_cnv_site_count
    ):
        if (origin_parent == read_record["dad"]) and not (
            "READBACKED" in evidence_types
        ):
            origin_parent = None
            evidence_count += dad_cnv_site_count + mom_cnv_site_count
            origin_parent_sites += read_record["cnv_dad_sites"]
            other_parent_sites += read_record["cnv_mom_sites"]
            evidence_types = ["AMBIGUOUS_BOTH"]
            ambig = True
        else:
            origin_parent = read_record["mom"]
            other_parent = read_record["dad"]
            evidence_count = mom_cnv_site_count
            origin_parent_sites += read_record["cnv_mom_sites"]
            origin_parent_reads += read_record["mom_reads"]
            other_parent_sites += read_record["dad_sites"]
            other_parent_reads += read_record["dad_reads"]
            if "AMBIGUOUS_READBACKED" in evidence_types:
                evidence_types.remove("AMBIGUOUS_READBACKED")
            evidence_types.append("ALLELE-BALANCE")
    elif ((dad_cnv_site_count + mom_cnv_site_count) > 0) and not (
        "READBACKED" in evidence_types
    ):
        origin_parent = None
        evidence_count += dad_cnv_site_count + mom_cnv_site_count
        origin_parent_sites += read_record["cnv_dad_sites"]
        other_parent_sites = read_record["cnv_mom_sites"]
        evidence_types.append("AMBIGUOUS_ALLELE-BALANCE")
        ambig = True

    if (origin_parent is None or ambig) and not include_ambiguous:
        return None
    origin_parent_sites = sort_site_strings(origin_parent_sites)
    other_parent_sites = sort_site_strings(other_parent_sites)
    origin_parent_reads = sorted(origin_parent_reads)
    other_parent_reads = sorted(other_parent_reads)

    merged_record = {
        "chrom": read_record["region"]["chrom"],
        "start": int(read_record["region"]["start"]),
        "end": int(read_record["region"]["end"]),
        "vartype": read_record["vartype"],
        "kid": read_record["kid"],
        "origin_parent": origin_parent,
        "other_parent": other_parent,
        "evidence_count": evidence_count,
        "evidence_types": evidence_types,
    }
    if verbose:
        merged_record["origin_parent_sites"] = (
            ",".join(origin_parent_sites) if len(origin_parent_sites) > 0 else "-"
        )
        merged_record["origin_parent_reads"] = (
            ",".join(origin_parent_reads) if len(origin_parent_reads) > 0 else "-"
        )
        merged_record["other_parent_sites"] = (
            ",".join(other_parent_sites) if len(other_parent_sites) > 0 else "-"
        )
        merged_record["other_parent_reads"] = (
            ",".join(other_parent_reads) if len(other_parent_reads) > 0 else "-"
        )
    return merged_record


def summarize_record(
    read_record,
    include_ambiguous,
    verbose,
    evidence_min_ratio,
    config: Optional[PhasingConfig] = None,
):
    if read_record["evidence_type"] == "SEX-CHROM":
        return summarize_autophased(read_record, verbose)

    fix_ab = (
        config.fix_enabled("fix-ab-contradiction")
        if config is not None
        else DEFAULT_FIXES["fix-ab-contradiction"]
    )
    ratio = float(evidence_min_ratio)
    if not fix_ab:
        return _summarize_record_legacy(
            read_record, include_ambiguous, verbose, ratio
        )

    dad = read_record["dad"]
    mom = read_record["mom"]
    rb_dad_sites = list(read_record["dad_sites"]) if read_record["dad_sites"] else []
    rb_mom_sites = list(read_record["mom_sites"]) if read_record["mom_sites"] else []
    rb_dad_reads = list(read_record["dad_reads"]) if read_record["dad_reads"] else []
    rb_mom_reads = list(read_record["mom_reads"]) if read_record["mom_reads"] else []
    ab_dad_sites = (
        list(read_record["cnv_dad_sites"]) if read_record["cnv_dad_sites"] else []
    )
    ab_mom_sites = (
        list(read_record["cnv_mom_sites"]) if read_record["cnv_mom_sites"] else []
    )

    dad_rc = len(rb_dad_reads)
    mom_rc = len(rb_mom_reads)
    if dad_rc > 0 and dad_rc >= ratio * mom_rc:
        rb_state = "DAD"
    elif mom_rc > 0 and mom_rc >= ratio * dad_rc:
        rb_state = "MOM"
    elif (dad_rc + mom_rc) > 0:
        rb_state = "AMBIG"
    else:
        rb_state = "NONE"

    dad_sc = len(ab_dad_sites)
    mom_sc = len(ab_mom_sites)
    if dad_sc > 0 and dad_sc >= ratio * mom_sc:
        ab_state = "DAD"
    elif mom_sc > 0 and mom_sc >= ratio * dad_sc:
        ab_state = "MOM"
    elif (dad_sc + mom_sc) > 0:
        ab_state = "AMBIG"
    else:
        ab_state = "NONE"

    if rb_state == "NONE" and ab_state == "NONE":
        return None

    def _dedup_sites(seq):
        return sort_site_strings({str(s) for s in seq})

    def _dedup_reads(seq):
        return sorted({str(r) for r in seq})

    ambig = False
    other_parent = None
    # strict-ambig-both: an unambiguous modality paired with an AMBIGUOUS one is
    # reported as AMBIGUOUS_BOTH; paired with no evidence (NONE) it still stands.
    strict = config is not None and config.heuristic_enabled("strict-ambig-both")

    if rb_state in ("DAD", "MOM") and (
        ab_state == "NONE" or (ab_state == "AMBIG" and not strict)
    ):
        # Unambiguous read-backed alone (or paired with ambiguous allele-balance)
        if rb_state == "DAD":
            origin_parent, other_parent = dad, mom
            origin_parent_sites = _dedup_sites(rb_dad_sites)
            origin_parent_reads = _dedup_reads(rb_dad_reads)
            other_parent_sites = _dedup_sites(rb_mom_sites)
            other_parent_reads = _dedup_reads(rb_mom_reads)
        else:
            origin_parent, other_parent = mom, dad
            origin_parent_sites = _dedup_sites(rb_mom_sites)
            origin_parent_reads = _dedup_reads(rb_mom_reads)
            other_parent_sites = _dedup_sites(rb_dad_sites)
            other_parent_reads = _dedup_reads(rb_dad_reads)
        evidence_count = len(origin_parent_sites)
        evidence_types = ["READBACKED"]
    elif ab_state in ("DAD", "MOM") and (
        rb_state == "NONE" or (rb_state == "AMBIG" and not strict)
    ):
        # Unambiguous allele-balance alone (or paired with ambiguous read-backed)
        if ab_state == "DAD":
            origin_parent, other_parent = dad, mom
            origin_parent_sites = _dedup_sites(ab_dad_sites)
            other_parent_sites = _dedup_sites(ab_mom_sites)
        else:
            origin_parent, other_parent = mom, dad
            origin_parent_sites = _dedup_sites(ab_mom_sites)
            other_parent_sites = _dedup_sites(ab_dad_sites)
        origin_parent_reads = []
        other_parent_reads = []
        evidence_count = len(origin_parent_sites)
        evidence_types = ["ALLELE-BALANCE"]
    elif rb_state == ab_state and rb_state in ("DAD", "MOM"):
        # Read-backed and allele-balance agree (UET=2): deduplicated union of sites and reads
        if rb_state == "DAD":
            origin_parent, other_parent = dad, mom
            origin_parent_sites = _dedup_sites(rb_dad_sites + ab_dad_sites)
            origin_parent_reads = _dedup_reads(rb_dad_reads)
            other_parent_sites = _dedup_sites(rb_mom_sites + ab_mom_sites)
            other_parent_reads = _dedup_reads(rb_mom_reads)
        else:
            origin_parent, other_parent = mom, dad
            origin_parent_sites = _dedup_sites(rb_mom_sites + ab_mom_sites)
            origin_parent_reads = _dedup_reads(rb_mom_reads)
            other_parent_sites = _dedup_sites(rb_dad_sites + ab_dad_sites)
            other_parent_reads = _dedup_reads(rb_dad_reads)
        evidence_count = len(origin_parent_sites)
        evidence_types = ["READBACKED", "ALLELE-BALANCE"]
    elif rb_state == "AMBIG" and ab_state == "NONE":
        ambig = True
        origin_parent = f"{dad}|{mom}"
        origin_parent_sites = _dedup_sites(rb_dad_sites)
        origin_parent_reads = _dedup_reads(rb_dad_reads)
        other_parent_sites = _dedup_sites(rb_mom_sites)
        other_parent_reads = _dedup_reads(rb_mom_reads)
        evidence_count = dad_rc + mom_rc
        evidence_types = ["AMBIGUOUS_READBACKED"]
    elif rb_state == "NONE" and ab_state == "AMBIG":
        ambig = True
        origin_parent = f"{dad}|{mom}"
        origin_parent_sites = _dedup_sites(ab_dad_sites)
        origin_parent_reads = []
        other_parent_sites = _dedup_sites(ab_mom_sites)
        other_parent_reads = []
        evidence_count = dad_sc + mom_sc
        evidence_types = ["AMBIGUOUS_ALLELE-BALANCE"]
    else:
        # Contradiction ((DAD, MOM) or (MOM, DAD)) or dual-ambiguous ((AMBIG, AMBIG)) -> AMBIGUOUS_BOTH (UET=5)
        ambig = True
        origin_parent = f"{dad}|{mom}"
        origin_parent_sites = _dedup_sites(rb_dad_sites + ab_dad_sites)
        origin_parent_reads = _dedup_reads(rb_dad_reads)
        other_parent_sites = _dedup_sites(rb_mom_sites + ab_mom_sites)
        other_parent_reads = _dedup_reads(rb_mom_reads)
        if rb_state == "DAD":
            rb_ev = len(_dedup_sites(rb_dad_sites))
        elif rb_state == "MOM":
            rb_ev = len(_dedup_sites(rb_mom_sites))
        else:
            rb_ev = dad_rc + mom_rc
        evidence_count = rb_ev + dad_sc + mom_sc
        evidence_types = ["AMBIGUOUS_BOTH"]

    if ambig and not include_ambiguous:
        return None

    merged_record = {
        "chrom": read_record["region"]["chrom"],
        "start": int(read_record["region"]["start"]),
        "end": int(read_record["region"]["end"]),
        "vartype": read_record["vartype"],
        "kid": read_record["kid"],
        "origin_parent": origin_parent,
        "other_parent": other_parent,
        "evidence_count": evidence_count,
        "evidence_types": evidence_types,
    }
    if verbose:
        merged_record["origin_parent_sites"] = (
            ",".join(origin_parent_sites) if len(origin_parent_sites) > 0 else "-"
        )
        merged_record["origin_parent_reads"] = (
            ",".join(origin_parent_reads) if len(origin_parent_reads) > 0 else "-"
        )
        merged_record["other_parent_sites"] = (
            ",".join(other_parent_sites) if len(other_parent_sites) > 0 else "-"
        )
        merged_record["other_parent_reads"] = (
            ",".join(other_parent_reads) if len(other_parent_reads) > 0 else "-"
        )
    return merged_record


def write_vcf_output(
    in_vcf_name,
    read_records,
    include_ambiguous,
    verbose,
    outfile,
    evidence_min_ratio,
    config: Optional[PhasingConfig] = None,
):
    fix_refalt = (
        config.fix_enabled("fix-refalt")
        if config is not None
        else DEFAULT_FIXES["fix-refalt"]
    )
    fix_io_gt = (
        config.fix_enabled("fix-io-gt")
        if config is not None
        else DEFAULT_FIXES["fix-io-gt"]
    )
    vcf = VCF(in_vcf_name)
    writer = None
    try:
        vcf.add_to_header(
            "##unfazed="
            + __version__
            + ". Phase info in pipe-separated GT field order -> 1|0 is paternal, 0|1 is maternal"
        )
        if fix_io_gt:
            vcf.add_to_header(
                f"##unfazedDeps=pysam={pysam.__version__};cyvcf2={cyvcf2.__version__};numpy={np.__version__}"
            )
        vcf.add_format_to_header(
            {
                "ID": "UOPS",
                "Description": "Count of pieces of evidence supporting the "
                + "unfazed-identified origin parent or `-1` if missing",
                "Type": "Float",
                "Number": "1",
            }
        )
        vcf.add_format_to_header(
            {
                "ID": "UET",
                "Description": "Unfazed evidence type: "
                + "`0` (readbacked), "
                + "`1` (allele-balance, for CNVs only), "
                + "`2` (both), "
                + "`3` (ambiguous readbacked), "
                + "`4` (ambiguous allele-balance), "
                + "`5` (ambiguous both), "
                + "`6` (auto-phased sex-chromosome variant in male), or "
                + "`-1` (missing)",
                "Type": "Float",
                "Number": "1",
            }
        )
        writer = Writer(outfile, vcf)

        for variant in vcf:
            unfazed_gts = variant.genotypes
            uops = []
            uet = []
            alts = list(variant.ALT or [])
            for i, gt in enumerate(variant.gt_types):
                uops_entry = -1
                uet_entry = -1

                if gt in [HET, HOM_ALT] and (not fix_io_gt or len(alts) == 1):
                    vartype = variant.INFO.get("SVTYPE")
                    if vartype is None:
                        vartype = SNV_TYPES[0]

                    alt_val = str(alts[0]) if len(alts) == 1 else None
                    key = build_record_key(
                        variant.CHROM,
                        variant.start,
                        variant.end,
                        vcf.samples[i],
                        vartype,
                        ref=str(variant.REF) if alt_val is not None else None,
                        alt=alt_val,
                        fix_refalt=fix_refalt,
                    )
                    rec_obj = read_records.get(key)
                    if rec_obj is None and fix_refalt:
                        legacy_key = build_record_key(
                            variant.CHROM,
                            variant.start,
                            variant.end,
                            vcf.samples[i],
                            vartype,
                            fix_refalt=False,
                        )
                        rec_obj = read_records.get(legacy_key)

                    if rec_obj is not None:
                        record_summary = summarize_record(
                            rec_obj,
                            include_ambiguous,
                            verbose,
                            evidence_min_ratio,
                            config=config,
                        )
                        if record_summary is not None:
                            origin_parent = record_summary["origin_parent"]
                            can_rewrite_gt = (not fix_io_gt) or (
                                gt == HET
                                and len(unfazed_gts[i]) == 3
                                and sorted(unfazed_gts[i][:2]) == [0, 1]
                            )
                            if can_rewrite_gt:
                                if origin_parent == rec_obj["dad"]:
                                    unfazed_gts[i][0] = 1
                                    unfazed_gts[i][1] = 0
                                    unfazed_gts[i][2] = True
                                elif origin_parent == rec_obj["mom"]:
                                    unfazed_gts[i][0] = 0
                                    unfazed_gts[i][1] = 1
                                    unfazed_gts[i][2] = True

                            uops_entry = record_summary["evidence_count"]

                            evidence_types = record_summary["evidence_types"]
                            uet_entry = -1
                            if "AMBIGUOUS_READBACKED" in evidence_types:
                                uet_entry = 3
                            elif "AMBIGUOUS_ALLELE-BALANCE" in evidence_types:
                                uet_entry = 4
                            elif "AMBIGUOUS_BOTH" in evidence_types:
                                uet_entry = 5
                            elif "SEX-CHROM" in evidence_types:
                                uet_entry = 6
                            elif (
                                "READBACKED" in evidence_types
                                and "ALLELE-BALANCE" in evidence_types
                            ):
                                uet_entry = 2
                            elif "READBACKED" in evidence_types:
                                uet_entry = 0
                            elif "ALLELE-BALANCE" in evidence_types:
                                uet_entry = 1

                uops.append(uops_entry)
                uet.append(uet_entry)
            variant.genotypes = unfazed_gts
            variant.set_format("UOPS", np.array(uops))
            variant.set_format("UET", np.array(uet))

            writer.write_record(variant)
    finally:
        if writer is not None:
            writer.close()
        vcf.close()


def write_bed_output(
    read_records,
    include_ambiguous,
    verbose,
    outfile,
    evidence_min_ratio,
    config: Optional[PhasingConfig] = None,
):
    header = [
        "#chrom",
        "start",
        "end",
        "vartype",
        "kid",
        "origin_parent",
        "other_parent",
        "evidence_count",
        "evidence_types",
    ]

    template_fields = [
        "{chrom}",
        "{start}",
        "{end}",
        "{vartype}",
        "{kid}",
        "{origin_parent}",
        "{other_parent}",
        "{evidence_count}",
        "{evidence_types}",
    ]

    if verbose:
        header += [
            "origin_parent_sites",
            "origin_parent_reads",
            "other_parent_sites",
            "other_parent_reads",
        ]

        template_fields += [
            "{origin_parent_sites}",
            "{origin_parent_reads}",
            "{other_parent_sites}",
            "{other_parent_reads}",
        ]

    template = "\t".join(template_fields)
    keyed_summaries = []

    for key in read_records:
        record_summary = summarize_record(
            read_records[key],
            include_ambiguous,
            verbose,
            evidence_min_ratio,
            config=config,
        )

        if record_summary is not None:
            keyed_summaries.append((str(key), record_summary))

    keyed_summaries.sort(
        key=lambda item: (
            item[1]["chrom"],
            item[1]["start"],
            item[1]["end"],
            item[1]["kid"],
            item[1]["vartype"],
            item[0],
        )
    )

    if outfile == "/dev/stdout":
        print("\t".join(header))
        for _, record_summary in keyed_summaries:
            record_summary["evidence_types"] = ",".join(
                record_summary["evidence_types"]
            )
            print(template.format(**record_summary))
    else:
        with open(outfile, "w") as outfile_fh:
            print("\t".join(header), file=outfile_fh)
            for _, record_summary in keyed_summaries:
                record_summary["evidence_types"] = ",".join(
                    record_summary["evidence_types"]
                )
                print(template.format(**record_summary), file=outfile_fh)


def unfazed(args):
    config = args if isinstance(args, PhasingConfig) else PhasingConfig.from_args(args)
    fix_refalt = config.fix_enabled("fix-refalt")
    fix_io_gt = config.fix_enabled("fix-io-gt")
    input_type = ""
    bam_names_dict = get_bam_names(config.bam_dir, config.bam_pairs, config.reference)
    snvs = []
    svs = []
    if config.dnms.endswith(".bed"):
        raw_iter = read_vars_bed(config.dnms, fix_io_gt=fix_io_gt)
        input_type = "bed"
    elif config.dnms.endswith(".bed.gz"):
        raw_iter = read_vars_bedzip(config.dnms, fix_io_gt=fix_io_gt)
        input_type = "bed"
    elif any(config.dnms.endswith(vcf_type) for vcf_type in VCF_TYPES):
        raw_iter = read_vars_vcf(config.dnms, fix_refalt=fix_refalt)
        input_type = "vcf"
    else:
        sys.exit(
            "dnms file type is unrecognized. Must be bed, bed.gz, vcf, vcf.gz, or bcf"
        )

    output_type = config.output_type if config.output_type is not None else input_type
    if output_type == "vcf" and input_type != "vcf":
        print(
            "Invalid option: --output-type is vcf, but input is not a vcf type. "
            + "Rerun with `--output-type bed` or input dnms as one of the following:",
            ", ".join(VCF_TYPES),
            file=sys.stderr,
        )
        sys.exit(1)

    kids = set()
    missing_samples = set()
    duplicated_samples = set()
    bam_filtered_vars = []
    for var_fields in raw_iter:
        sample = var_fields["kid"]
        if sample not in bam_names_dict:
            if sample not in missing_samples:
                if not config.quiet:
                    print("missing alignment file for", sample, file=sys.stderr)
                missing_samples.add(sample)
            continue
        elif len(bam_names_dict[sample]) != 1:
            if sample not in duplicated_samples:
                if not config.quiet:
                    print(
                        "multiple alignment files for",
                        sample + ".",
                        "Please specify correct alignment file using --bam-pairs",
                        file=sys.stderr,
                    )
                duplicated_samples.add(sample)
            continue
        kids.add(sample)
        bam = sorted(bam_names_dict[sample])[0]
        var_fields["bam"] = bam
        var_fields["cram_ref"] = config.reference
        bam_filtered_vars.append(var_fields)

    pedigrees = parse_ped(config.ped, kids, quiet=config.quiet)
    valid_kids = set(pedigrees.keys())
    kid_vars = [v for v in bam_filtered_vars if v["kid"] in valid_kids]

    if not kid_vars:
        sys.exit("No phaseable variants")

    skip_recorder = SkipRecorder()

    bed_key_counts: Counter = Counter()
    if input_type == "bed" and fix_refalt:
        for v in kid_vars:
            if not v.get("_unsupported_bed_vartype"):
                bkey = build_record_key(
                    v["chrom"], v["start"], v["end"], v["kid"], v["vartype"], fix_refalt=False
                )
                bed_key_counts[bkey] += 1

    for var_fields in kid_vars:
        vkey = format_variant_key(var_fields)
        if var_fields.get("_unsupported_bed_vartype"):
            skip_recorder.record("unsupported_bed_vartype", variant_key=vkey)
            continue
        if input_type == "bed" and fix_refalt:
            bkey = build_record_key(
                var_fields["chrom"],
                var_fields["start"],
                var_fields["end"],
                var_fields["kid"],
                var_fields["vartype"],
                fix_refalt=False,
            )
            if bed_key_counts[bkey] > 1:
                skip_recorder.record("duplicate_bed_key", variant_key=vkey)
                continue
        if input_type == "vcf" and (fix_io_gt or fix_refalt):
            alts = var_fields.get("alts")
            if alts is not None:
                if len(alts) > 1:
                    skip_recorder.record("multiallelic_dnm_genotype", variant_key=vkey)
                    continue
                if len(alts) < 1 or alts[0] == "*":
                    skip_recorder.record("no_usable_dnm_genotype", variant_key=vkey)
                    continue

        vt_up = var_fields["vartype"].upper()
        if vt_up in SV_TYPES:
            svs.append(var_fields)
        elif vt_up in SNV_TYPES:
            snvs.append(var_fields)
        elif fix_io_gt:
            skip_recorder.record("unsupported_svtype", variant_key=vkey)

    if not fix_io_gt and (len(snvs) + len(svs)) == 0:
        sys.exit("No phaseable variants")

    kids_list = list(pedigrees.keys())
    phased_svs = {}
    phased_snvs = {}
    try:
        if len(snvs) + len(svs) > 0:
            with ThreadLocalWorkerPool() as worker_pool:
                concordant_upper_lens = read_collector.compute_concordant_upper_lens(
                    svs + snvs,
                    pedigrees,
                    config,
                    worker_pool,
                    lambda d, p, b: autophaseable(d, p, b, config=config),
                )
                if len(svs) > 0:
                    phased_svs = phase_svs(
                        svs,
                        kids_list,
                        pedigrees,
                        config.sites,
                        config.threads,
                        config.build,
                        config.no_extended,
                        config.multiread_proc_min,
                        config.quiet,
                        config.ab_homref,
                        config.ab_homalt,
                        config.ab_het,
                        config.min_gt_qual,
                        config.min_depth,
                        config.search_dist,
                        config.insert_size_max_sample,
                        config.stdevs,
                        config.min_map_qual,
                        config.readlen,
                        config.split_error_margin,
                        config=config,
                        concordant_upper_lens=concordant_upper_lens,
                        worker_pool=worker_pool,
                        skip_recorder=skip_recorder,
                    )
                if len(snvs) > 0:
                    phased_snvs = phase_snvs(
                        snvs,
                        kids_list,
                        pedigrees,
                        config.sites,
                        config.threads,
                        config.build,
                        config.no_extended,
                        config.multiread_proc_min,
                        config.quiet,
                        config.ab_homref,
                        config.ab_homalt,
                        config.ab_het,
                        config.min_gt_qual,
                        config.min_depth,
                        config.search_dist,
                        config.insert_size_max_sample,
                        config.stdevs,
                        config.min_map_qual,
                        config.readlen,
                        config.split_error_margin,
                        config=config,
                        concordant_upper_lens=concordant_upper_lens,
                        worker_pool=worker_pool,
                        skip_recorder=skip_recorder,
                    )
    except VariantProcessingError as err:
        print(f"ERROR: {err}", file=sys.stderr)
        raise

    skip_recorder.emit_stderr(quiet=config.quiet)

    all_phased = dict(phased_snvs)
    all_phased.update(phased_svs)

    if output_type == "vcf":
        write_vcf_output(
            config.dnms,
            all_phased,
            config.include_ambiguous,
            config.verbose,
            config.outfile,
            config.evidence_min_ratio,
            config=config,
        )
    elif output_type == "bed":
        write_bed_output(
            all_phased,
            config.include_ambiguous,
            config.verbose,
            config.outfile,
            config.evidence_min_ratio,
            config=config,
        )
