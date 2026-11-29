#!/usr/bin/env python
from __future__ import print_function

from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
import contextlib
import dataclasses
from glob import glob
import gzip
import hashlib
import json
import multiprocessing
import os
import sys
import threading
import time
from typing import Any, Dict, FrozenSet, Iterator, List, Optional, Tuple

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


# ---------------------------------------------------------------------------
# Step 7: kid-grouped chunks, checkpoint/resume and --on-error.
#
# Every DNM is phased independently of the others (site finding sweeps merged
# windows, but each DNM keeps only its own sites), so splitting the DNMs into
# chunks and merging the chunk results in chunk order gives the same records as
# one pass over all DNMs, whatever the chunk size or thread count.
# ---------------------------------------------------------------------------

CHUNK_MIN_DNMS = 16
CHUNK_MAX_DNMS = 128

# Executor gate (plan Step 7): process workers are adopted only if -t 4 with
# threads is under this speedup over -t 1 on the synthetic SNV cohort. Measured
# 0.75x (threads are GIL-bound), so "auto" uses spawned processes; see
# bench/results/step7_executor_gate.json (bench/executor_gate.py). Callers that
# run unfazed() from a script with -t > 1 need an ``if __name__ == "__main__"``
# guard, as for any spawn-based multiprocessing.
EXECUTOR_GATE_SPEEDUP = 2.0
GATE_DECISION_EXECUTOR = "process"

CHECKPOINT_FORMAT = 1
MANIFEST_NAME = "manifest.json"

# Config fields that change how a run executes or how merged records are
# summarised and written, never a chunk's records; they are left out of shard
# keys so a finished checkpoint can be re-rendered (e.g. VCF vs verbose BED).
# Shards holding error skips are never reused (load_shard), so on_error is safe here.
_NON_RESULT_CONFIG_FIELDS = frozenset(
    (
        "threads", "checkpoint_dir", "on_error", "executor", "quiet", "outfile",
        "output_type", "include_ambiguous", "verbose", "evidence_min_ratio",
    )
)


def chunk_size(n_dnms: int, threads: int) -> int:
    """DNMs per chunk: ``clamp(ceil(N / (4 * threads)), 16, 128)``."""
    t = max(1, int(threads))
    per = -(-max(0, int(n_dnms)) // (4 * t))
    return min(CHUNK_MAX_DNMS, max(CHUNK_MIN_DNMS, per))


def _dnm_order_key(d: Dict[str, Any]) -> Tuple[Any, ...]:
    return (
        str(d["chrom"]),
        int(d["start"]),
        int(d["end"]),
        str(d["vartype"]),
        str(d.get("ref") or ""),
        str(d.get("alt") or ""),
    )


def build_chunks(dnms: List[Dict[str, Any]], threads: int) -> List[List[Dict[str, Any]]]:
    """Group DNMs by kid (sorted), order each kid's by (chrom, pos), cut fixed-count chunks."""
    size = chunk_size(len(dnms), threads)
    by_kid: Dict[str, List[Dict[str, Any]]] = {}
    for d in dnms:
        by_kid.setdefault(str(d["kid"]), []).append(d)
    chunks: List[List[Dict[str, Any]]] = []
    for kid in sorted(by_kid):
        items = sorted(by_kid[kid], key=_dnm_order_key)
        for lo in range(0, len(items), size):
            chunks.append(items[lo : lo + size])
    return chunks


def resolve_executor(config: PhasingConfig) -> str:
    return GATE_DECISION_EXECUTOR if config.executor == "auto" else config.executor


def _result_config(config: PhasingConfig) -> Dict[str, Any]:
    return {
        k: v
        for k, v in config.to_dict().items()
        if k not in _NON_RESULT_CONFIG_FIELDS
    }


def _file_identity(path: Optional[str]) -> List[Any]:
    if not path:
        return [None, None, None]
    try:
        st = os.stat(path)
    except OSError:
        return [str(path), None, None]
    return [str(path), int(st.st_size), int(st.st_mtime_ns)]


def _digest(payload: Any) -> str:
    blob = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _run_inputs(config: PhasingConfig) -> List[List[Any]]:
    return [
        _file_identity(config.dnms),
        _file_identity(config.sites),
        _file_identity(config.ped),
        _file_identity(config.reference),
    ]


def chunk_key(
    chunk: List[Dict[str, Any]],
    pedigrees: Dict[str, Dict[str, Any]],
    config: PhasingConfig,
    run_inputs: List[List[Any]],
) -> str:
    """sha256 over version, result-relevant config, the chunk's DNMs and input file stats."""
    bams = sorted({str(d.get("bam") or "") for d in chunk})
    kids = sorted({str(d["kid"]) for d in chunk})
    return _digest(
        {
            "format": CHECKPOINT_FORMAT,
            "version": __version__,
            "config": _result_config(config),
            "inputs": run_inputs + [_file_identity(b) for b in bams],
            "pedigree": {k: pedigrees.get(k) for k in kids},
            "dnms": [dict(sorted(d.items())) for d in chunk],
        }
    )


def _bam_scan_key(bam: str, config: PhasingConfig) -> str:
    return _digest(
        {
            "format": CHECKPOINT_FORMAT,
            "version": __version__,
            "config": _result_config(config),
            "bam": _file_identity(bam),
            "reference": _file_identity(config.reference),
        }
    )


def write_json_atomic(path: str, obj: Any) -> None:
    """Write ``obj`` to ``path`` through a sibling ``.tmp`` file and ``os.replace``."""
    tmp = f"{path[:-5] if path.endswith('.json') else path}.{os.getpid()}-{threading.get_ident()}.tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, sort_keys=True, separators=(",", ":"))
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def _shard_path(checkpoint_dir: str, key: str) -> str:
    return os.path.join(checkpoint_dir, f"{key}.json")


def load_shard(checkpoint_dir: str, key: str) -> Optional[Dict[str, Any]]:
    """A finished chunk's shard, or None if absent, unreadable, for another key, or
    holding ``--on-error skip`` error skips. Such chunks are always re-run: an
    ``abort`` run must see the error, and a ``skip`` run must not freeze a failure
    whose cause (e.g. a missing index) has since been fixed."""
    try:
        with open(_shard_path(checkpoint_dir, key), "r", encoding="utf-8") as fh:
            obj = json.load(fh)
    except (OSError, ValueError):
        return None
    if not isinstance(obj, dict) or obj.get("format") != CHECKPOINT_FORMAT:
        return None
    if obj.get("key") != key:
        return None
    for field_name in ("snv_records", "sv_records", "skips", "error_skips"):
        if not isinstance(obj.get(field_name), list):
            return None
    if obj["error_skips"]:
        return None
    return obj


def _read_manifest(checkpoint_dir: str) -> Dict[str, Any]:
    try:
        with open(os.path.join(checkpoint_dir, MANIFEST_NAME), "r", encoding="utf-8") as fh:
            obj = json.load(fh)
    except (OSError, ValueError):
        return {}
    if not isinstance(obj, dict) or obj.get("format") != CHECKPOINT_FORMAT:
        return {}
    return obj


@dataclasses.dataclass(frozen=True)
class ChunkTask:
    """Everything one chunk needs; plain picklable data (no handles or locks)."""

    index: int
    key: Optional[str]
    dnms: Tuple[Dict[str, Any], ...]
    pedigrees: Dict[str, Dict[str, Any]]
    config: PhasingConfig
    upper_lens: "read_collector.PrecomputedUpperLens"
    vcf_samples: FrozenSet[str]
    checkpoint_dir: Optional[str] = None


def _phase_dnm_list(
    dnms: List[Dict[str, Any]],
    task: ChunkTask,
    pool: ThreadLocalWorkerPool,
) -> Tuple[Dict[str, Any], Dict[str, Any], List[Tuple[str, int, Optional[str]]]]:
    cfg = task.config
    skips = SkipRecorder(keep_events=True)
    svs = [d for d in dnms if str(d["vartype"]).upper() in SV_TYPES]
    snvs = [d for d in dnms if str(d["vartype"]).upper() in SNV_TYPES]
    kids = list(task.pedigrees.keys())
    common = dict(
        config=cfg,
        concordant_upper_lens=task.upper_lens,
        worker_pool=pool,
        skip_recorder=skips,
        vcf_samples=task.vcf_samples,
    )
    phased_svs: Dict[str, Any] = {}
    phased_snvs: Dict[str, Any] = {}
    if svs:
        phased_svs = phase_svs(
            svs, kids, task.pedigrees, cfg.sites, cfg.threads, cfg.build,
            cfg.no_extended, cfg.multiread_proc_min, cfg.quiet, cfg.ab_homref,
            cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            cfg.search_dist, cfg.insert_size_max_sample, cfg.stdevs,
            cfg.min_map_qual, cfg.readlen, cfg.split_error_margin, **common,
        )
    if snvs:
        phased_snvs = phase_snvs(
            snvs, kids, task.pedigrees, cfg.sites, cfg.threads, cfg.build,
            cfg.no_extended, cfg.multiread_proc_min, cfg.quiet, cfg.ab_homref,
            cfg.ab_homalt, cfg.ab_het, cfg.min_gt_qual, cfg.min_depth,
            cfg.search_dist, cfg.insert_size_max_sample, cfg.stdevs,
            cfg.min_map_qual, cfg.readlen, cfg.split_error_margin, **common,
        )
    return phased_snvs, phased_svs, list(skips.events or [])


def run_chunk(task: ChunkTask, pool: ThreadLocalWorkerPool) -> Dict[str, Any]:
    """Phase one chunk (single-threaded inside); returns plain data.

    With ``on_error == "skip"`` a failed chunk is re-run one DNM at a time, and
    each DNM that still raises ``VariantProcessingError`` is dropped with the
    skip reason ``error_<ExceptionClass>``. Writes the shard when checkpointing.
    """
    error_skips: List[List[str]] = []
    try:
        snv_recs, sv_recs, events = _phase_dnm_list(list(task.dnms), task, pool)
    except VariantProcessingError:
        if task.config.on_error != "skip":
            raise
        snv_recs, sv_recs, events = {}, {}, []
        for d in task.dnms:
            try:
                s1, v1, e1 = _phase_dnm_list([d], task, pool)
            except VariantProcessingError as err:
                vkey = format_variant_key(d)
                cls = err.cause_type
                events.append((f"error_{cls}", 1, vkey))
                error_skips.append([vkey, cls, str(err)])
                continue
            snv_recs.update(s1)
            sv_recs.update(v1)
            events.extend(e1)
    result = {
        "format": CHECKPOINT_FORMAT,
        "key": task.key,
        "index": task.index,
        "n_dnms": len(task.dnms),
        "snv_records": [[k, v] for k, v in snv_recs.items()],
        "sv_records": [[k, v] for k, v in sv_recs.items()],
        "skips": [list(e) for e in events],
        "error_skips": error_skips,
    }
    if task.checkpoint_dir and task.key:
        write_json_atomic(_shard_path(task.checkpoint_dir, task.key), result)
    # Worker-side counters (not stored in the shard): in-process monkeypatches
    # cannot observe spawned workers, so tests read these instead.
    ctx = pool.get_context()
    result["worker"] = {
        "pid": os.getpid(),
        "open_handles": ctx.open_handle_count,
        "max_handles": ctx.max_handles,
        "evictions": ctx.evictions,
    }
    return result


# Handle cache of a spawned chunk worker process. Each spawned process imports
# this module afresh, so this pool is per process; it keeps that process's
# handles (bounded by the WorkerContext LRU) open across the chunks it runs.
# The coordinator process never uses it.
_PROCESS_WORKER_POOL = ThreadLocalWorkerPool()


def run_chunk_in_worker_process(task: ChunkTask) -> Dict[str, Any]:
    """ProcessPoolExecutor entry point (module level, so spawn can pickle it)."""
    return run_chunk(task, _PROCESS_WORKER_POOL)


class _Manifest:
    """Coordinator-owned manifest.json; rewritten atomically after each chunk."""

    def __init__(self, checkpoint_dir: Optional[str], base: Dict[str, Any]) -> None:
        self.checkpoint_dir = checkpoint_dir
        self.data = base

    def mark(self, index: int, source: str) -> None:
        entry = self.data["chunks"][index]
        entry["status"] = "done"
        entry["source"] = source

    def flush(self) -> None:
        if self.checkpoint_dir:
            write_json_atomic(os.path.join(self.checkpoint_dir, MANIFEST_NAME), self.data)


def _exit_when_orphaned(coordinator_pid: int, poll_sec: float = 0.5) -> None:
    """Worker initializer: exit once the coordinator is gone.

    Each worker holds both ends of the executor's queues, so a killed coordinator
    never shows up as EOF and orphans would otherwise wait forever. A shard being
    written at that moment is left as a ``.tmp`` file, never a partial ``.json``.
    """

    def watch() -> None:
        while os.getppid() == coordinator_pid:
            time.sleep(poll_sec)
        os._exit(70)

    threading.Thread(target=watch, name="unfazed-orphan-watch", daemon=True).start()


@contextlib.contextmanager
def _process_executor(max_workers: int) -> Iterator[ProcessPoolExecutor]:
    executor = ProcessPoolExecutor(
        max_workers=max_workers,
        mp_context=multiprocessing.get_context("spawn"),
        initializer=_exit_when_orphaned,
        initargs=(os.getpid(),),
    )
    try:
        yield executor
    finally:
        # Unstarted futures were already cancelled by _run_chunk_tasks on failure.
        executor.shutdown(wait=True)


def _run_chunk_tasks(
    tasks: List[ChunkTask],
    threads: int,
    executor_kind: str,
    pool: ThreadLocalWorkerPool,
    on_done,
) -> None:
    """Run ``tasks`` inline (-t 1, or a single chunk) or on ``threads`` thread or
    spawned-process workers; ``on_done(result)`` runs on the coordinator thread as
    each chunk finishes. On failure, chunks not yet started are cancelled and the
    error of the lowest-index failed chunk is raised."""
    if threads <= 1 or len(tasks) <= 1:
        for task in tasks:
            on_done(run_chunk(task, pool))
        return
    failures: List[Tuple[int, BaseException]] = []
    n_workers = min(threads, len(tasks))
    if executor_kind == "process":
        scope = _process_executor(n_workers)
        submit_fn = run_chunk_in_worker_process
        submit_args: Tuple[Any, ...] = ()
    else:
        scope = pool.executor_scope(n_workers)
        submit_fn = run_chunk
        submit_args = (pool,)

    def collect(futs) -> None:
        for fut in sorted(futs, key=lambda f: fut_index[f]):
            if fut.cancelled():
                continue
            exc = fut.exception()
            if exc is not None:
                failures.append((fut_index[fut], exc))
            else:
                on_done(fut.result())

    with scope as executor:
        fut_index = {
            executor.submit(submit_fn, t, *submit_args): t.index for t in tasks
        }
        try:
            pending = set(fut_index)
            while pending and not failures:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                collect(done)
            if pending:
                for fut in pending:
                    fut.cancel()
                wait(pending)
                collect(pending)
        except BaseException:
            # Ctrl-C or an error in on_done: drop queued chunks so leaving the
            # executor waits only for the ones already running.
            for fut in fut_index:
                fut.cancel()
            raise
    if failures:
        failures.sort(key=lambda item: item[0])
        raise failures[0][1]


def phase_in_chunks(
    dnms: List[Dict[str, Any]],
    pedigrees: Dict[str, Dict[str, Any]],
    config: PhasingConfig,
    skip_recorder: SkipRecorder,
) -> Dict[str, Any]:
    """Coordinator: scan each active BAM once, run kid-grouped chunks, merge in chunk order."""
    threads = max(1, int(config.threads))
    chunk_cfg = dataclasses.replace(config, threads=1)
    chunks = build_chunks(dnms, threads)
    ckpt = config.checkpoint_dir

    def is_auto(d, p, b):
        return autophaseable(d, p, b, config=config)

    vcf_samples = set()
    for d in dnms:
        if not is_auto(d, pedigrees, config.build):
            ped = pedigrees[d["kid"]]
            vcf_samples.update((d["kid"], ped["dad"], ped["mom"]))
    vcf_samples_f = frozenset(vcf_samples)

    keys: List[Optional[str]] = [None] * len(chunks)
    results: List[Optional[Dict[str, Any]]] = [None] * len(chunks)
    prior: Dict[str, Any] = {}
    prior_lens: Dict[str, Any] = {}
    if ckpt:
        os.makedirs(ckpt, exist_ok=True)
        run_inputs = _run_inputs(config)
        keys = [chunk_key(c, pedigrees, config, run_inputs) for c in chunks]
        for i, key in enumerate(keys):
            results[i] = load_shard(ckpt, key)
        prior = _read_manifest(ckpt).get("concordant_upper_len") or {}
        if not isinstance(prior, dict):
            prior = {}
        for bam, entry in prior.items():
            try:
                if entry.get("key") == _bam_scan_key(bam, config):
                    prior_lens[bam] = read_collector.upper_len_from_json(entry)
            except (AttributeError, KeyError, TypeError, ValueError):
                continue

    todo = [i for i in range(len(chunks)) if results[i] is None]
    manifest = _Manifest(
        ckpt,
        {
            "format": CHECKPOINT_FORMAT,
            "version": __version__,
            "threads": threads,
            "chunk_size": chunk_size(len(dnms), threads),
            "on_error": config.on_error,
            "complete": False,
            "chunks": [
                {
                    "index": i,
                    "key": keys[i],
                    "kid": str(chunks[i][0]["kid"]),
                    "n_dnms": len(chunks[i]),
                    "status": "pending",
                    "source": None,
                }
                for i in range(len(chunks))
            ],
            "concordant_upper_len": {},
            "skip_summary": {},
            "error_skips": [],
        },
    )
    for i in range(len(chunks)):
        if results[i] is not None:
            manifest.mark(i, "shard")

    with ThreadLocalWorkerPool() as pool:
        todo_dnms = [d for i in todo for d in chunks[i]]
        upper = read_collector.compute_concordant_upper_lens(
            todo_dnms, pedigrees, config, pool, is_auto, known=prior_lens
        )
        upper_lens = read_collector.PrecomputedUpperLens(upper)
        if ckpt:
            # Keep still-valid entries for BAMs this run did not need (all chunks done).
            lens_json = {
                bam: prior[bam] for bam in prior_lens if bam not in upper
            }
            for bam in sorted(upper):
                lens_json[bam] = {
                    "key": _bam_scan_key(bam, config),
                    **read_collector.upper_len_to_json(upper[bam]),
                }
            manifest.data["concordant_upper_len"] = lens_json
        manifest.flush()

        tasks = []
        for i in todo:
            kids = {str(d["kid"]) for d in chunks[i]}
            tasks.append(
                ChunkTask(
                    index=i,
                    key=keys[i],
                    dnms=tuple(chunks[i]),
                    pedigrees={k: pedigrees[k] for k in sorted(kids)},
                    config=chunk_cfg,
                    upper_lens=upper_lens,
                    vcf_samples=vcf_samples_f,
                    checkpoint_dir=ckpt,
                )
            )

        def on_done(result: Dict[str, Any]) -> None:
            idx = int(result["index"])
            results[idx] = result
            manifest.mark(idx, "computed")
            manifest.data["chunks"][idx]["worker"] = result.get("worker")
            manifest.flush()
            if not config.quiet:
                for vkey, cls, msg in result["error_skips"]:
                    print(
                        f"WARNING: skipped {vkey} ({cls}) under --on-error skip: {msg}",
                        file=sys.stderr,
                    )

        _run_chunk_tasks(tasks, threads, resolve_executor(config), pool, on_done)

    phased_snvs: Dict[str, Any] = {}
    phased_svs: Dict[str, Any] = {}
    error_skips: List[Any] = []
    for result in results:
        assert result is not None
        skip_recorder.replay(result["skips"])
        phased_snvs.update((k, v) for k, v in result["snv_records"])
        phased_svs.update((k, v) for k, v in result["sv_records"])
        error_skips.extend(result["error_skips"])
    manifest.data["complete"] = True
    manifest.data["skip_summary"] = skip_recorder.to_dict()
    manifest.data["error_skips"] = error_skips
    manifest.flush()

    all_phased = dict(phased_snvs)
    all_phased.update(phased_svs)
    return all_phased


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

    all_phased = {}
    try:
        if len(snvs) + len(svs) > 0:
            all_phased = phase_in_chunks(svs + snvs, pedigrees, config, skip_recorder)
    except VariantProcessingError as err:
        print(f"ERROR: {err}", file=sys.stderr)
        raise

    skip_recorder.emit_stderr(quiet=config.quiet)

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
