#! /usr/bin/env python
# Python 2/3 compatibility
import sys
from typing import Callable, Dict, Optional

import numpy as np
import pysam

from .site_searcher import binary_search
from .utils import (
    CIGAR_MAP,
    ContigResolver,
    PhasingConfig,
    ThreadLocalWorkerPool,
    WorkerContext,
    clamp_bam_interval,
)


def estimate_concordant_insert_len(
    bamfile, insert_size_max_sample, stdevs, readlen=151
):
    is_cram = bool(getattr(bamfile, "is_cram", False))
    if not is_cram:
        reset_fn = getattr(bamfile, "reset", None)
        if callable(reset_fn):
            try:
                reset_fn()
            except NotImplementedError:
                is_cram = True

    insert_sizes = []
    for i, read in enumerate(bamfile):
        insert = abs(read.tlen - (readlen * 2))
        insert_sizes.append(insert)
        if i >= insert_size_max_sample:
            break
    if not insert_sizes and is_cram and callable(getattr(bamfile, "fetch", None)):
        for i, read in enumerate(bamfile.fetch()):
            insert = abs(read.tlen - (readlen * 2))
            insert_sizes.append(insert)
            if i >= insert_size_max_sample:
                break
    if not insert_sizes:
        return 0.0
    insert_sizes = np.array(insert_sizes)
    # filter out the top .1% as weirdies
    insert_sizes = np.percentile(insert_sizes, 99.5)

    frag_len = int(np.mean(insert_sizes))
    stdev = np.std(insert_sizes)
    concordant_size = frag_len + (stdev * stdevs)
    return concordant_size


def compute_concordant_upper_lens(
    dnms,
    pedigrees,
    config: PhasingConfig,
    worker_pool: ThreadLocalWorkerPool,
    is_autophaseable_fn: Callable,
    concordant_upper_lens: Optional[Dict[str, float]] = None,
) -> Dict[str, float]:
    if concordant_upper_lens is not None:
        return concordant_upper_lens
    active_bams = {}
    for d in dnms:
        if d.get("bam") and not is_autophaseable_fn(d, pedigrees, config.build):
            active_bams[d["bam"]] = d.get("cram_ref")
    upper_lens: Dict[str, float] = {}
    if not active_bams:
        return upper_lens
    if config.threads == 1:
        ctx = worker_pool.get_context()
        for bam_path in sorted(active_bams):
            bamfile = ctx.get_alignment(bam_path, active_bams[bam_path])
            upper_lens[bam_path] = estimate_concordant_insert_len(
                bamfile,
                config.insert_size_max_sample,
                config.stdevs,
                readlen=config.readlen,
            )
    else:
        with WorkerContext() as coord_ctx:
            for bam_path in sorted(active_bams):
                bamfile = coord_ctx.get_alignment(bam_path, active_bams[bam_path])
                upper_lens[bam_path] = estimate_concordant_insert_len(
                    bamfile,
                    config.insert_size_max_sample,
                    config.stdevs,
                    readlen=config.readlen,
                )
    return upper_lens


def goodread(read, discordant=False, min_mapq=1, min_base_qual=20):
    if not read:
        return False
    if (
        read.is_qcfail
        or read.is_unmapped
        or read.is_duplicate
        or int(read.mapping_quality) < min_mapq
        or read.is_secondary
        or read.is_supplementary
        or read.mate_is_unmapped
        or (read.next_reference_id != read.reference_id)
    ):
        return False
    if not discordant:
        low_quals = 0
        for qual in read.query_qualities:
            if qual < min_base_qual:
                low_quals += 1
        mismatches = 0
        for operation in read.cigartuples:
            if CIGAR_MAP[operation[0] not in ["=", "M"]]:
                mismatches += 1
        if low_quals > 10 or mismatches > 10:
            return False
    return True


def get_allele_at(read, mate, pos, var_len, readlen=151):
    read_ref_positions = read.get_reference_positions(full_length=True)
    if mate:
        mate_ref_positions = mate.get_reference_positions(full_length=True)

    if pos in read_ref_positions:
        read_pos = read_ref_positions.index(pos)
        if read_pos < 4 or read_pos > (readlen - 4):
            return False
        if len(read.query_sequence) > read_pos + var_len:
            return read.query_sequence[read_pos : read_pos + var_len]
    elif mate and pos in mate_ref_positions:
        mate_pos = mate_ref_positions.index(pos)
        if mate_pos < 4 or mate_pos > (readlen - 4):
            return False
        if len(mate.query_sequence) > mate_pos + var_len:
            return mate.query_sequence[mate_pos : mate_pos + var_len]
    return False


def connect_reads(
    grouped_readsets,
    read_sites,
    site_reads,
    new_reads,
    fetched_reads,
    min_base_qual=20,
    readlen=151,
):
    reads_to_add = {"ref": [], "alt": []}
    for haplotype in new_reads:
        other_haplotype = "ref" if haplotype == "alt" else "alt"
        for readname, found_pos in new_reads[haplotype]:
            if readname not in read_sites:
                # if the read isn't in the read sites collection it's from the original
                # variant and didn't overlap any het sites
                continue
            for site in read_sites[readname]:
                # we don't want to reprocess the same site where we found the read originally
                # reads from the breakpoints of dnmsv have -1 as pos
                if site["pos"] == found_pos:
                    continue
                finder_allele = get_allele_at(
                    fetched_reads[readname][0],
                    fetched_reads[readname][1],
                    site["pos"],
                    1,
                    readlen=readlen,
                )
                non_finder_allele = None
                if finder_allele:
                    if finder_allele == site["ref_allele"]:
                        non_finder_allele = site["alt_allele"]
                    elif finder_allele == site["alt_allele"]:
                        non_finder_allele = site["ref_allele"]

                if not (finder_allele and non_finder_allele):
                    continue
                for site_readname in site_reads[site["pos"]]:
                    # if we haven't already found the reads in the next_site, add them
                    if (site_readname not in grouped_readsets["ref"]) and (
                        site_readname not in grouped_readsets["alt"]
                    ):
                        # we need to assign this read to a haplotype
                        # either the same hp as the de novo or not
                        read, mate = fetched_reads[site_readname]
                        new_read_allele = get_allele_at(
                            read, mate, site["pos"], 1, readlen=readlen
                        )
                        if not new_read_allele:
                            continue
                        read_ref_positions = read.get_reference_positions(
                            full_length=True
                        )
                        if site["pos"] not in read_ref_positions:
                            continue
                        read_site_pos = read_ref_positions.index(site["pos"])
                        if read.query_qualities[read_site_pos] < min_base_qual:
                            continue
                        if not new_read_allele:
                            continue

                        if new_read_allele == finder_allele:
                            reads_to_add[haplotype].append([site_readname, site["pos"]])
                            grouped_readsets[haplotype].add(site_readname)
                        elif new_read_allele == non_finder_allele:
                            reads_to_add[other_haplotype].append(
                                [site_readname, site["pos"]]
                            )
                            grouped_readsets[other_haplotype].add(site_readname)

    if len(reads_to_add["alt"]) + len(reads_to_add["ref"]) > 0:
        grouped_readsets = connect_reads(
            grouped_readsets,
            read_sites,
            site_reads,
            reads_to_add,
            fetched_reads,
            min_base_qual=min_base_qual,
            readlen=readlen,
        )

    return grouped_readsets


def group_reads_by_haplotype(
    bamfile,
    region,
    grouped_reads,
    het_sites,
    reads_idx,
    concordant_upper_len,
    min_mapq=1,
    min_base_qual=20,
    readlen=151,
    extended_rb_read_goal=1000000,
    contig_resolver: Optional[ContigResolver] = None,
):
    """
    using the heterozygous sites to group the reads into those which come from the same
    haplotype as the de novo variant (alt) and those that don't (ref)
    """
    resolver = contig_resolver or ContigResolver.from_alignment(bamfile)
    resolved_chrom = resolver.resolve(region["chrom"])
    if het_sites and resolved_chrom is None:
        raise ValueError(f"invalid contig `{region['chrom']}`")

    fetched_reads = {}
    read_sites = {}
    site_reads = {}
    het_site = het_sites[-1] if het_sites else None
    for het_site in het_sites:
        f_start, f_end = clamp_bam_interval(het_site["pos"], het_site["pos"] + 1)
        bam_iter = bamfile.fetch(resolved_chrom, f_start, f_end)

        for i, read in enumerate(bam_iter):
            if i > extended_rb_read_goal:
                continue
            insert_size = abs(read.tlen - (readlen * 2))
            # if it's a high-quality concordant read we might use it
            if goodread(
                read, min_mapq=min_mapq, min_base_qual=min_base_qual
            ) and (insert_size <= concordant_upper_len):
                try:
                    mate = bamfile.mate(read)
                except ValueError:
                    continue
                if goodread(
                    mate, min_mapq=min_mapq, min_base_qual=min_base_qual
                ):
                    mismatch_count = 0
                    for tup in read.cigartuples:
                        operation = CIGAR_MAP[tup[0]]
                        if operation not in ["M", "="]:
                            mismatch_count += 1
                    if mismatch_count > 5:
                        continue

                    ref_positions = read.get_reference_positions(full_length=True)
                    mate_ref_positions = mate.get_reference_positions(
                        full_length=True
                    )
                    if (ref_positions.count(None) > 5) or (
                        mate_ref_positions.count(None) > 5
                    ):
                        continue

                    read_coords = [read.reference_start, read.reference_end]
                    mate_coords = [mate.reference_start, mate.reference_end]
                    if (
                        mate_coords[0] <= read_coords[0] <= mate_coords[1]
                        or mate_coords[0] <= read_coords[1] <= mate_coords[1]
                    ):
                        continue
                    if read.query_name not in read_sites:
                        read_sites[read.query_name] = []
                    if het_site["pos"] not in site_reads:
                        site_reads[het_site["pos"]] = []

                    read_sites[read.query_name].append(het_site)
                    site_reads[het_site["pos"]].append(read.query_name)
                    fetched_reads[read.query_name] = [read, mate]

    grouped_readsets = {"ref": set(), "alt": set()}
    new_reads = {"alt": [], "ref": []}

    for refalt in ["ref", "alt"]:
        for read in grouped_reads[refalt]:
            # store reads with the haplotype they match
            # also make a list of readnames and nonreal positions for the matching algorithm
            grouped_readsets[refalt].add(read.query_name)
            new_reads[refalt].append([read.query_name, -1])
            try:
                mate = bamfile.mate(read)
                fetched_reads[read.query_name] = [read, mate]
                match_sites = binary_search(
                    read.reference_start, read.reference_end, het_sites
                )
                if len(match_sites) <= 0:
                    continue
                if read.query_name not in read_sites:
                    read_sites[read.query_name] = []
                if het_site["pos"] not in site_reads:
                    site_reads[het_site["pos"]] = []

                for match_site in match_sites:
                    read_sites[read.query_name].append(match_site)
                    site_reads[het_site["pos"]].append(read.query_name)
            except ValueError:
                continue

    connected_reads = connect_reads(
        grouped_readsets,
        read_sites,
        site_reads,
        new_reads,
        fetched_reads,
        min_base_qual=min_base_qual,
        readlen=readlen,
    )
    extended_grouped_reads = {"ref": [], "alt": []}
    for haplotype in ("ref", "alt"):
        for readname in sorted(connected_reads[haplotype]):
            if readname not in fetched_reads:
                continue
            readpair = fetched_reads[readname]
            for read in readpair:
                extended_grouped_reads[haplotype].append(read)
    return extended_grouped_reads


def indel_match_alleles(
    informative_reads, read, mate, ref, alt, position, min_base_qual=20
):
    """
    Assume the alleles are different lengths (INDEL case only)
    """
    var_len = max(len(ref), len(alt))
    read_ref_positions = read.get_reference_positions(full_length=True)

    if position in read_ref_positions:
        read_pos = read_ref_positions.index(position)
    else:
        return
    operations = []
    for tup in read.cigartuples:
        operations += [CIGAR_MAP[tup[0]] for x in range(tup[1])]
    variant_ops = operations[read_pos : read_pos + var_len]
    variant_quals = read.query_qualities[read_pos : read_pos + var_len]
    for qual in variant_quals:
        if qual < min_base_qual:
            return

    if "I" in variant_ops or "D" in variant_ops:
        informative_reads["alt"].append(read)
        if mate:
            informative_reads["alt"].append(mate)
    elif 7 < read_pos < (len(read_ref_positions) - 7):
        informative_reads["ref"].append(read)
        if mate:
            informative_reads["ref"].append(mate)


def snv_match_alleles(informative_reads, read, mate, ref, alt, position, readlen=151):
    """
    Assume both alleles are the same length
    """
    ref_len = len(ref)
    alt_len = len(alt)
    variant_len = max(ref_len, alt_len)
    read_allele = get_allele_at(read, mate, position, variant_len, readlen=readlen)

    if not read_allele:
        return
    if ref_len >= alt_len:
        if read_allele == ref:
            informative_reads["ref"].append(read)
            if mate:
                informative_reads["ref"].append(mate)
        elif read_allele[:alt_len] == alt:
            informative_reads["alt"].append(read)
            if mate:
                informative_reads["alt"].append(mate)
    else:
        if read_allele == alt:
            informative_reads["alt"].append(read)
            if mate:
                informative_reads["alt"].append(mate)
        elif read_allele[: ref_len + 1] == ref:
            informative_reads["ref"].append(read)
            if mate:
                informative_reads["ref"].append(mate)


def _open_standalone_alignment(bam_name, cram_ref):
    if bam_name.endswith("cram"):
        bamfile = pysam.AlignmentFile(bam_name, "rc", reference_filename=cram_ref)
    else:
        bamfile = pysam.AlignmentFile(bam_name, "rb")
    return bamfile, ContigResolver.from_alignment(bamfile)


def bam_has_contig(ctx: Optional[WorkerContext], bam_name, cram_ref, chrom) -> bool:
    """True if the alignment header resolves ``chrom`` (or lists no contigs).

    Phasers call this before ``collect_reads_*`` so a DNM on a contig the kid's
    BAM lacks is an expected skip (``unresolvable_bam_contig``) rather than an
    abort. ``collect_reads_*`` still raise ``ValueError`` for direct callers.
    With a ``ctx`` the cached handle is reused, so no extra file open happens.
    """
    if ctx is None:
        bamfile, resolver = _open_standalone_alignment(bam_name, cram_ref)
        try:
            return resolver.resolve(chrom) is not None
        finally:
            bamfile.close()
    _, resolver = ctx.get_alignment_with_resolver(bam_name, cram_ref)
    return resolver.resolve(chrom) is not None


def collect_reads_snv(
    bam_name,
    region,
    het_sites,
    ref,
    alt,
    cram_ref,
    no_extended,
    concordant_upper_len,
    insert_size_max_sample,
    stdevs,
    min_map_qual,
    min_gt_qual,
    readlen,
    split_error_margin,
    config: Optional[PhasingConfig] = None,
    ctx: Optional[WorkerContext] = None,
):
    """
    given an alignment file name, a de novo SNV region,
    and a list of heterozygous sites for haplotype grouping,
    return the reads that support the variant as a dictionary with two lists,
    containing reads that support and reads that don't
    """
    if config is not None:
        no_extended = config.no_extended
        insert_size_max_sample = config.insert_size_max_sample
        stdevs = config.stdevs
        min_map_qual = config.min_map_qual
        min_gt_qual = config.min_gt_qual
        readlen = config.readlen
        split_error_margin = config.split_error_margin

    owns_handle = ctx is None
    if owns_handle:
        bamfile, resolver = _open_standalone_alignment(bam_name, cram_ref)
    else:
        bamfile, resolver = ctx.get_alignment_with_resolver(bam_name, cram_ref)

    try:
        if concordant_upper_len is None:
            concordant_upper_len = estimate_concordant_insert_len(
                bamfile, insert_size_max_sample, stdevs, readlen=readlen
            )

        supporting_reads = []
        informative_reads = {"alt": supporting_reads, "ref": []}
        resolved_chrom = resolver.resolve(region["chrom"])
        if resolved_chrom is None:
            raise ValueError(f"invalid contig `{region['chrom']}`")

        position = int(region["start"])
        exact_contig = (not resolver.has_header_contigs) or (
            str(region["chrom"]) in resolver.exact
        )
        fix_io = config.fix_enabled("fix-io-gt") if config is not None else False
        win_start = position - 1 if (exact_contig or fix_io) else position
        f_start, f_end = clamp_bam_interval(win_start, position + 1)
        bam_iter = bamfile.fetch(resolved_chrom, f_start, f_end)
        for read in bam_iter:
            insert_size = abs(read.tlen - (readlen * 2))
            if not goodread(
                read, min_mapq=min_map_qual, min_base_qual=min_gt_qual
            ) or (insert_size > concordant_upper_len):
                continue
            # find mate for informative site check
            try:
                mate = bamfile.mate(read)
                if not goodread(
                    mate, min_mapq=min_map_qual, min_base_qual=min_gt_qual
                ):
                    continue
            except ValueError:
                continue
            ref_positions = read.get_reference_positions(full_length=True)
            mate_ref_positions = mate.get_reference_positions(full_length=True)
            if (ref_positions.count(None) > 5) or (
                mate_ref_positions.count(None) > 5
            ):
                continue
            read_coords = [read.reference_start, read.reference_end]
            mate_coords = [mate.reference_start, mate.reference_end]
            if (
                mate_coords[0] <= read_coords[0] <= mate_coords[1]
                or mate_coords[0] <= read_coords[1] <= mate_coords[1]
            ):
                continue

            if len(ref) == len(alt):
                snv_match_alleles(
                    informative_reads,
                    read,
                    mate,
                    ref,
                    alt,
                    position,
                    readlen=readlen,
                )
            else:
                indel_match_alleles(
                    informative_reads,
                    read,
                    mate,
                    ref,
                    alt,
                    position,
                    min_base_qual=min_gt_qual,
                )

        if no_extended:
            return informative_reads, concordant_upper_len
        informative_reads = group_reads_by_haplotype(
            bamfile,
            region,
            informative_reads,
            het_sites,
            0,
            concordant_upper_len,
            min_mapq=min_map_qual,
            min_base_qual=min_gt_qual,
            readlen=readlen,
            extended_rb_read_goal=insert_size_max_sample,
            contig_resolver=resolver,
        )
        return informative_reads, concordant_upper_len
    finally:
        if owns_handle:
            bamfile.close()


def collect_reads_sv(
    bam_name,
    region,
    het_sites,
    cram_ref,
    no_extended,
    concordant_upper_len,
    insert_size_max_sample,
    stdevs,
    min_map_qual,
    min_gt_qual,
    readlen,
    split_error_margin,
    config: Optional[PhasingConfig] = None,
    ctx: Optional[WorkerContext] = None,
):
    """
    given an alignment file name, a de novo SV region,
    and a list of heterozygous sites for haplotype grouping,
    return the reads that support the variant as a dictionary with two lists,
    containing reads that support and reads that don't
    """
    if config is not None:
        no_extended = config.no_extended
        insert_size_max_sample = config.insert_size_max_sample
        stdevs = config.stdevs
        min_map_qual = config.min_map_qual
        min_gt_qual = config.min_gt_qual
        readlen = config.readlen
        split_error_margin = config.split_error_margin

    owns_handle = ctx is None
    if owns_handle:
        bamfile, resolver = _open_standalone_alignment(bam_name, cram_ref)
    else:
        bamfile, resolver = ctx.get_alignment_with_resolver(bam_name, cram_ref)

    try:
        if concordant_upper_len is None:
            concordant_upper_len = estimate_concordant_insert_len(
                bamfile, insert_size_max_sample, stdevs, readlen=readlen
            )

        resolved_chrom = resolver.resolve(region["chrom"])
        if resolved_chrom is None:
            raise ValueError(f"invalid contig `{region['chrom']}`")

        supporting_reads = []
        banned_reads = []
        var_len = abs(float(region["end"]) - float(region["start"]))
        for position in region["start"], region["end"]:
            position = int(position)
            f_start, f_end = clamp_bam_interval(
                position - concordant_upper_len, position + concordant_upper_len
            )
            bam_iter = bamfile.fetch(resolved_chrom, f_start, f_end)
            banned_reads = []
            for read in bam_iter:
                # skip if the mate has been banned for QC issues
                if read.query_name in banned_reads:
                    continue
                if not goodread(
                    read, True, min_mapq=min_map_qual, min_base_qual=min_gt_qual
                ):
                    continue

                # find mate for informative site check
                try:
                    mate = bamfile.mate(read)
                except ValueError:
                    continue
                insert_size = abs(read.tlen - (readlen * 2))
                if not goodread(
                    mate, True, min_mapq=min_map_qual, min_base_qual=min_gt_qual
                ):
                    continue

                operations = []
                for tup in read.cigartuples:
                    operations += [CIGAR_MAP[tup[0]] for x in range(tup[1])]
                start_matches = operations[:10].count("M") + operations[:10].count("=")
                end_matches = operations[-10:].count("M") + operations[-10:].count("=")
                if end_matches < 7 and start_matches < 7:
                    banned_reads.append(read.query_name)
                    continue

                if read.has_tag("SA"):
                    if (position - split_error_margin) <= read.reference_start <= (
                        position + split_error_margin
                    ) or (position - split_error_margin) <= read.reference_end <= (
                        position + split_error_margin
                    ):
                        supporting_reads.append(read)
                        supporting_reads.append(mate)
                elif (insert_size > concordant_upper_len) and (
                    0.7 < abs(var_len / insert_size) < 1.3
                ):
                    try:
                        mate = bamfile.mate(read)
                    except ValueError:
                        continue
                    left_read_positions = [
                        min(mate.reference_start, read.reference_start),
                        min(mate.reference_end, read.reference_end),
                    ]
                    right_read_positions = [
                        max(mate.reference_start, read.reference_start),
                        max(mate.reference_end, read.reference_end),
                    ]
                    concordant_with_wiggle = int(concordant_upper_len)
                    if not (
                        (region["start"] - concordant_with_wiggle)
                        < left_read_positions[0]
                        < (region["start"] + concordant_with_wiggle)
                        and (region["end"] - concordant_with_wiggle)
                        < right_read_positions[0]
                        < (region["end"] + concordant_with_wiggle)
                    ):
                        continue

                    supporting_reads.append(mate)
                    supporting_reads.append(read)
                else:
                    ref_positions = read.get_reference_positions(full_length=True)
                    if position in ref_positions:
                        region_pos = ref_positions.index(position)
                    elif position - 1 in ref_positions:
                        region_pos = ref_positions.index(position - 1)
                    elif position + 1 in ref_positions:
                        region_pos = ref_positions.index(position + 1)
                    else:
                        continue
                    if (region_pos < 2) or (region_pos > (len(ref_positions) - 4)):
                        continue
                    before_positions = list(set(ref_positions[: region_pos - 1]))
                    after_positions = list(set(ref_positions[region_pos + 1 :]))
                    if (
                        len(before_positions) == 1
                        and before_positions[0] is None
                        or len(after_positions) == 1
                        and after_positions[0] is None
                    ):
                        supporting_reads.append(mate)
                        supporting_reads.append(read)

        filtered_supporting_reads = []
        for read in supporting_reads:
            if read.query_name not in banned_reads:
                filtered_supporting_reads.append(read)

        # don't try to call phase with fewer than 2 supporting reads
        if len(filtered_supporting_reads) < 2:
            return {"alt": [], "ref": []}, concordant_upper_len
        informative_reads = {"alt": filtered_supporting_reads, "ref": []}
        if no_extended:
            return informative_reads, concordant_upper_len
        informative_reads = group_reads_by_haplotype(
            bamfile,
            region,
            informative_reads,
            het_sites,
            0,
            concordant_upper_len,
            min_mapq=min_map_qual,
            min_base_qual=min_gt_qual,
            readlen=readlen,
            extended_rb_read_goal=insert_size_max_sample,
            contig_resolver=resolver,
        )
        return informative_reads, concordant_upper_len
    finally:
        if owns_handle:
            bamfile.close()


if __name__ == "__main__":
    sys.exit("Import this as a module")
