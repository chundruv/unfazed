#!/usr/bin/env python
from __future__ import print_function

from glob import glob
import gzip
import os
import sys
from typing import Dict

import numpy as np
from cyvcf2 import VCF, Writer

from . import read_collector
from .__init__ import __version__
from .informative_site_finder import autophaseable
from .snv_phaser import phase_snvs
from .sv_phaser import phase_svs
from .utils import (
    HET,
    HOM_ALT,
    LABELS,
    SNV_TYPES,
    SV_TYPES,
    VCF_TYPES,
    PhasingConfig,
    ThreadLocalWorkerPool,
    WorkerContext,
    sort_site_strings,
    strip_chr,
)


def read_vars_bed(bedname):
    with open(bedname, "r") as dnms_file:
        for line in dnms_file:
            if line[0] == "#":
                continue
            fields = line.strip().split()
            if not len(fields) == 5:
                sys.exit(
                    "dnms bed file must contain the following columns exactly: "
                    + ", ".join(LABELS)
                )
            vartype = fields[4]
            if vartype not in SV_TYPES:
                vartype = SNV_TYPES[0]

            yield {
                "chrom": fields[0],
                "start": int(fields[1]),
                "end": int(fields[2]),
                "kid": fields[3],
                "vartype": vartype,
                "bam": "",
            }


def read_vars_bedzip(bedzipname):
    with gzip.open(bedzipname, "rb") as dnms_file:
        for line in dnms_file:
            if line[0] == "#":
                continue
            fields = line.strip().split()
            if not len(fields) == 5:
                sys.exit(
                    "dnms bed file must contain the following columns exactly: "
                    + ", ".join(LABELS)
                )

            vartype = fields[4]
            if vartype not in SV_TYPES:
                vartype = SNV_TYPES[0]

            yield {
                "chrom": fields[0],
                "start": int(fields[1]),
                "end": int(fields[2]),
                "kid": fields[3],
                "vartype": vartype,
                "bam": "",
            }


def read_vars_vcf(vcfname):
    vcf = VCF(vcfname)
    try:
        for variant in vcf:
            chrom = variant.CHROM
            start = variant.start
            end = variant.end

            vartype = variant.INFO.get("SVTYPE")
            if vartype is None:
                vartype = SNV_TYPES[0]

            for i, gt in enumerate(variant.gt_types):
                if gt in [HET, HOM_ALT]:
                    kid = vcf.samples[i]
                    yield {
                        "chrom": chrom,
                        "start": start,
                        "end": end,
                        "kid": kid,
                        "vartype": vartype,
                        "bam": "",
                    }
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


def summarize_record(read_record, include_ambiguous, verbose, evidence_min_ratio):
    if read_record["evidence_type"] == "SEX-CHROM":
        return summarize_autophased(read_record, verbose)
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

    # logic for readbacked phasing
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

    # logic for cnv phasing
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
        return
    origin_parent_sites = sort_site_strings(origin_parent_sites)
    other_parent_sites = sort_site_strings(other_parent_sites)
    origin_parent_reads = sorted(origin_parent_reads)
    other_parent_reads = sorted(other_parent_reads)

    origin_parent_sites = (
        ",".join(origin_parent_sites) if len(origin_parent_sites) > 0 else "-"
    )
    origin_parent_reads = (
        ",".join(origin_parent_reads) if len(origin_parent_reads) > 0 else "-"
    )
    other_parent_sites = (
        ",".join(other_parent_sites) if len(other_parent_sites) > 0 else "-"
    )
    other_parent_reads = (
        ",".join(other_parent_reads) if len(other_parent_reads) > 0 else "-"
    )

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
        merged_record["origin_parent_sites"] = origin_parent_sites
        merged_record["origin_parent_reads"] = origin_parent_reads
        merged_record["other_parent_sites"] = other_parent_sites
        merged_record["other_parent_reads"] = other_parent_reads
    return merged_record


def write_vcf_output(
    in_vcf_name, read_records, include_ambiguous, verbose, outfile, evidence_min_ratio
):
    vcf = VCF(in_vcf_name)
    writer = None
    try:
        vcf.add_to_header(
            "##unfazed="
            + __version__
            + ". Phase info in pipe-separated GT field order -> 1|0 is paternal, 0|1 is maternal"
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
            for i, gt in enumerate(variant.gt_types):
                uops_entry = -1
                uet_entry = -1

                if gt in [HET, HOM_ALT]:
                    vartype = variant.INFO.get("SVTYPE")
                    if vartype is None:
                        vartype = SNV_TYPES[0]

                    key_fields = {
                        "chrom": variant.CHROM,
                        "start": variant.start,
                        "end": variant.end,
                        "sample": vcf.samples[i],
                        "vartype": vartype,
                    }
                    key = "{chrom}_{start}_{end}_{sample}_{vartype}".format(**key_fields)
                    if key in read_records:
                        record_summary = summarize_record(
                            read_records[key],
                            include_ambiguous,
                            verbose,
                            evidence_min_ratio,
                        )
                        if record_summary is not None:
                            origin_parent = record_summary["origin_parent"]
                            if origin_parent == read_records[key]["dad"]:
                                unfazed_gts[i][0] = 1
                                unfazed_gts[i][1] = 0
                                unfazed_gts[i][2] = True
                            elif origin_parent == read_records[key]["mom"]:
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
    read_records, include_ambiguous, verbose, outfile, evidence_min_ratio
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
    record_summaries = []

    for key in read_records:
        record_summary = summarize_record(
            read_records[key], include_ambiguous, verbose, evidence_min_ratio
        )

        if record_summary is not None:
            record_summaries.append(record_summary)

    record_summaries = sorted(
        record_summaries,
        key=lambda x: (x["chrom"], x["start"], x["end"], x["kid"], x["vartype"]),
    )

    if outfile == "/dev/stdout":
        print("\t".join(header))
        for record_summary in record_summaries:
            record_summary["evidence_types"] = ",".join(
                record_summary["evidence_types"]
            )
            print(template.format(**record_summary))
    else:
        with open(outfile, "w") as outfile_fh:
            print("\t".join(header), file=outfile_fh)
            for record_summary in record_summaries:
                record_summary["evidence_types"] = ",".join(
                    record_summary["evidence_types"]
                )
                print(template.format(**record_summary), file=outfile_fh)


def _compute_run_concordant_upper_lens(
    dnms,
    pedigrees,
    config: PhasingConfig,
    worker_pool: ThreadLocalWorkerPool,
) -> Dict[str, float]:
    active_bams = {}
    for d in dnms:
        if d.get("bam") and not autophaseable(d, pedigrees, config.build):
            active_bams[d["bam"]] = d.get("cram_ref")
    upper_lens: Dict[str, float] = {}
    if not active_bams:
        return upper_lens
    if config.threads == 1:
        ctx = worker_pool.get_context()
        for bam_path in sorted(active_bams):
            bamfile = ctx.get_alignment(bam_path, active_bams[bam_path])
            upper_lens[bam_path] = read_collector.estimate_concordant_insert_len(
                bamfile,
                config.insert_size_max_sample,
                config.stdevs,
                readlen=config.readlen,
            )
    else:
        with WorkerContext() as coord_ctx:
            for bam_path in sorted(active_bams):
                bamfile = coord_ctx.get_alignment(bam_path, active_bams[bam_path])
                upper_lens[bam_path] = read_collector.estimate_concordant_insert_len(
                    bamfile,
                    config.insert_size_max_sample,
                    config.stdevs,
                    readlen=config.readlen,
                )
    return upper_lens


def unfazed(args):
    config = args if isinstance(args, PhasingConfig) else PhasingConfig.from_args(args)
    input_type = ""
    bam_names_dict = get_bam_names(config.bam_dir, config.bam_pairs, config.reference)
    snvs = []
    svs = []
    reader = None
    if config.dnms.endswith(".bed"):
        reader = read_vars_bed
        input_type = "bed"
    elif config.dnms.endswith(".bed.gz"):
        reader = read_vars_bedzip
        input_type = "bed"
    elif any(config.dnms.endswith(vcf_type) for vcf_type in VCF_TYPES):
        reader = read_vars_vcf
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
    for var_fields in reader(config.dnms):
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

        if var_fields["vartype"].upper() in SV_TYPES:
            svs.append(var_fields)
        elif var_fields["vartype"].upper() in SNV_TYPES:
            snvs.append(var_fields)

    pedigrees = parse_ped(config.ped, kids, quiet=config.quiet)
    kids = list(pedigrees.keys())

    snvs = [snv for snv in snvs if snv["kid"] in kids]
    svs = [sv for sv in svs if sv["kid"] in kids]

    if (len(snvs) + len(svs)) == 0:
        sys.exit("No phaseable variants")

    phased_svs = {}
    phased_snvs = {}
    with ThreadLocalWorkerPool() as worker_pool:
        concordant_upper_lens = _compute_run_concordant_upper_lens(
            svs + snvs, pedigrees, config, worker_pool
        )
        if len(svs) > 0:
            phased_svs = phase_svs(
                svs,
                kids,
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
            )
        if len(snvs) > 0:
            phased_snvs = phase_snvs(
                snvs,
                kids,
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
            )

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
        )
    elif output_type == "bed":
        write_bed_output(
            all_phased,
            config.include_ambiguous,
            config.verbose,
            config.outfile,
            config.evidence_min_ratio,
        )
