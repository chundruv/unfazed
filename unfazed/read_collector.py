#! /usr/bin/env python
# Python 2/3 compatibility
from bisect import bisect_left, bisect_right
import sys
from typing import Any, Callable, Dict, Iterator, List, Optional, Sequence, Tuple

import numpy as np
import pysam

from .site_searcher import binary_search
from .utils import (
    CIGAR_MAP,
    DEFAULT_FIXES,
    ContigResolver,
    PhasingConfig,
    ThreadLocalWorkerPool,
    WorkerContext,
    cigar_slice_has_indel,
    clamp_bam_interval,
    count_edge_cigar_matches,
    count_unaligned_query_bases,
    query_pos_length,
    ref_to_query_pos,
    sv_clipped_at_breakpoint,
)


def merge_bam_windows(
    intervals: Sequence[Tuple[int, int]], pad: int = 0
) -> List[Tuple[int, int]]:
    """Pad 0-based half-open BAM intervals by ``pad`` and merge overlapping/touching spans."""
    if not intervals:
        return []
    p = max(0, int(pad))
    padded: List[Tuple[int, int]] = []
    for raw_start, raw_end in intervals:
        s, e = clamp_bam_interval(int(raw_start) - p, int(raw_end) + p)
        if e <= s:
            e = s + 1
        padded.append((s, e))
    padded.sort()
    merged: List[Tuple[int, int]] = [padded[0]]
    for s, e in padded[1:]:
        cur_s, cur_e = merged[-1]
        if s <= cur_e:
            if e > cur_e:
                merged[-1] = (cur_s, e)
        else:
            merged.append((s, e))
    return merged


class ReadWindowPool:
    """Pooled BAM window reader with exact sub-interval replay and ``mate()`` replication."""

    def __init__(
        self,
        bamfile: Any,
        chrom: str,
        tid: int,
        contig_len: Optional[int],
        windows: Sequence[Tuple[int, int, int]],
        reads: List[Any],
        starts: List[int],
        ends: List[int],
        prefix_max_end: List[int],
        records_by_qname_bit: Dict[Tuple[str, int], List[Any]],
        seq_by_id: Dict[int, int],
    ) -> None:
        self.bamfile = bamfile
        self.chrom = chrom
        self.tid = tid
        self.contig_len = contig_len
        self.windows: Tuple[Tuple[int, int, int], ...] = tuple(windows)
        self._reads = reads
        self._starts = starts
        self._ends = ends
        self._prefix_max_end = prefix_max_end
        self.records_by_qname_bit = records_by_qname_bit
        self._seq_by_id = seq_by_id
        self.fallback_mate_calls: int = 0

    @staticmethod
    def _record_end(rec: Any) -> int:
        r_start = rec.reference_start
        r_end = rec.reference_end
        if r_end is None or r_end <= r_start:
            return r_start + 1
        return r_end

    @staticmethod
    def _add_to_mate_bucket(
        records_by_qname_bit: Dict[Tuple[str, int], List[Any]],
        key: Tuple[str, int],
        rec: Any,
    ) -> None:
        bucket = records_by_qname_bit.get(key)
        if bucket is None:
            records_by_qname_bit[key] = [rec]
            return
        flag = rec.flag
        r_tid = rec.reference_id
        r_start = rec.reference_start
        rec_cigar: Optional[str] = None
        for prev in bucket:
            if (
                prev.reference_start == r_start
                and prev.flag == flag
                and prev.reference_id == r_tid
            ):
                if rec_cigar is None:
                    rec_cigar = rec.cigarstring
                if prev.cigarstring == rec_cigar:
                    return
        bucket.append(rec)

    @classmethod
    def from_intervals(
        cls,
        bamfile: Any,
        chrom: str,
        intervals: Sequence[Tuple[int, int]],
        pad: int = 0,
    ) -> "ReadWindowPool":
        merged = merge_bam_windows(intervals, pad=pad)
        get_tid = getattr(bamfile, "get_tid", None)
        tid = int(get_tid(chrom)) if callable(get_tid) else -1
        contig_len: Optional[int] = None
        lengths = getattr(bamfile, "lengths", None)
        if lengths is not None and 0 <= tid < len(lengths):
            contig_len = int(lengths[tid])

        win_triples: List[Tuple[int, int, int]] = []
        reads: List[Any] = []
        starts: List[int] = []
        ends: List[int] = []
        prefix_max_end: List[int] = []
        records_by_qname_bit: Dict[Tuple[str, int], List[Any]] = {}
        seq_by_id: Dict[int, int] = {}

        prev_win_end = -1
        running_max_end = -1
        seq_idx = 0

        for w_start, w_end in merged:
            win_triples.append((tid, w_start, w_end))
            for rec in bamfile.fetch(chrom, w_start, w_end):
                r_start = rec.reference_start
                # Across sorted disjoint windows W_0 < W_1 < ..., a record from W_k
                # (which satisfies r_end > w_start > prev_win_end) already overlapped
                # an earlier window iff r_start < prev_win_end.
                if r_start >= prev_win_end:
                    r_end = cls._record_end(rec)
                    if r_end > running_max_end:
                        running_max_end = r_end
                    reads.append(rec)
                    starts.append(r_start)
                    ends.append(r_end)
                    prefix_max_end.append(running_max_end)
                    seq_by_id[id(rec)] = seq_idx
                    seq_idx += 1

                flag = rec.flag
                qname = rec.query_name
                if flag & 0x40:
                    cls._add_to_mate_bucket(records_by_qname_bit, (qname, 0x40), rec)
                if flag & 0x80:
                    cls._add_to_mate_bucket(records_by_qname_bit, (qname, 0x80), rec)

            prev_win_end = w_end

        return cls(
            bamfile=bamfile,
            chrom=chrom,
            tid=tid,
            contig_len=contig_len,
            windows=win_triples,
            reads=reads,
            starts=starts,
            ends=ends,
            prefix_max_end=prefix_max_end,
            records_by_qname_bit=records_by_qname_bit,
            seq_by_id=seq_by_id,
        )

    def fetch(self, chrom: str, start: int, end: int) -> Iterator[Any]:
        """Yield records overlapping ``[start, end)`` in exact BAM file order."""
        s, e = clamp_bam_interval(start, end)
        if e <= s:
            return iter(())
        if chrom != self.chrom or not any(
            w_s <= s and e <= w_e for _, w_s, w_e in self.windows
        ):
            return self.bamfile.fetch(chrom, s, e)
        if not self._reads:
            return iter(())
        hi = bisect_left(self._starts, e)
        if hi <= 0:
            return iter(())
        lo = bisect_right(self._prefix_max_end, s, 0, hi)
        ends = self._ends
        reads = self._reads
        return (reads[i] for i in range(lo, hi) if ends[i] > s)

    def _covering_window_end(self, mtid: int, mpos: int) -> Optional[int]:
        for w_tid, w_start, w_end in self.windows:
            if w_tid == mtid and w_start <= mpos:
                if mpos + 1 < w_end or (
                    self.contig_len is not None and w_end >= self.contig_len
                ):
                    return w_end
        return None

    def mate(self, read: Any) -> Any:
        """Return ``bamfile.mate(read)`` from pooled windows when ``mpos`` is covered.

        Note on pysam 0.22.1 ``AlignmentFile.mate`` semantics: ``libcalignmentfile.pyx``
        calls ``self.fetch(mpos, mpos + 1, tid=mtid)``, which binds positional
        ``contig=mpos, start=mpos + 1, stop=None, tid=mtid`` and therefore iterates
        records on ``mtid`` whose htslib span ``[pos, end)`` (with unmapped records
        treated as ``[pos, pos + 1)``) satisfies ``end > mpos + 1`` in file order.
        """
        flag = read.flag
        if (flag & 0x1) == 0:
            raise ValueError(f"read {read.query_name}: is unpaired")
        if (flag & 0x8) != 0:
            raise ValueError(f"mate {read.query_name}: is unmapped")

        mtid = read.next_reference_id
        mpos = read.next_reference_start
        w_end = self._covering_window_end(mtid, mpos)
        if w_end is None:
            self.fallback_mate_calls += 1
            return self.bamfile.mate(read)

        opp_mask = (flag ^ 0xC0) & 0xC0
        if opp_mask == 0:
            raise ValueError("mate not found")

        qname = read.query_name
        if opp_mask == 0x40 or opp_mask == 0x80:
            cands: Sequence[Any] = self.records_by_qname_bit.get((qname, opp_mask), ())
        else:
            c40 = self.records_by_qname_bit.get((qname, 0x40), ())
            c80 = self.records_by_qname_bit.get((qname, 0x80), ())
            seen_ids = set()
            merged_cands = []
            for c in (*c40, *c80):
                cid = id(c)
                if cid not in seen_ids:
                    seen_ids.add(cid)
                    merged_cands.append(c)
            merged_cands.sort(
                key=lambda c: (c.reference_start, self._seq_by_id.get(id(c), 0))
            )
            cands = merged_cands

        query_start = mpos + 1
        has_beyond_window = False
        for cand in cands:
            if cand.reference_id != mtid:
                continue
            c_start = cand.reference_start
            if c_start >= w_end:
                has_beyond_window = True
                break
            c_end = self._record_end(cand)
            if c_end > query_start:
                return cand

        if has_beyond_window and (
            self.contig_len is None or w_end < self.contig_len
        ):
            self.fallback_mate_calls += 1
            return self.bamfile.mate(read)

        raise ValueError("mate not found")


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
    read_pos = ref_to_query_pos(read, pos)
    if read_pos is not None:
        if read_pos < 4 or read_pos > (readlen - 4):
            return False
        if len(read.query_sequence) > read_pos + var_len:
            return read.query_sequence[read_pos : read_pos + var_len]
    elif mate:
        mate_pos = ref_to_query_pos(mate, pos)
        if mate_pos is not None:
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
                        read_site_pos = ref_to_query_pos(read, site["pos"])
                        if read_site_pos is None:
                            continue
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
    window_pool: Optional[ReadWindowPool] = None,
    config: Optional[PhasingConfig] = None,
):
    """
    using the heterozygous sites to group the reads into those which come from the same
    haplotype as the de novo variant (alt) and those that don't (ref)
    """
    fix_io_gt = (
        config.fix_enabled("fix-io-gt")
        if config is not None
        else DEFAULT_FIXES["fix-io-gt"]
    )
    resolver = contig_resolver or ContigResolver.from_alignment(bamfile)
    resolved_chrom = resolver.resolve(region["chrom"])
    if het_sites and resolved_chrom is None:
        raise ValueError(f"invalid contig `{region['chrom']}`")

    fetch_fn = window_pool.fetch if window_pool is not None else bamfile.fetch
    mate_fn = window_pool.mate if window_pool is not None else bamfile.mate

    fetched_reads = {}
    read_sites = {}
    site_reads = {}
    het_site = het_sites[-1] if het_sites else None
    for het_site in het_sites:
        f_start, f_end = clamp_bam_interval(het_site["pos"], het_site["pos"] + 1)
        bam_iter = fetch_fn(resolved_chrom, f_start, f_end)

        for i, read in enumerate(bam_iter):
            if i > extended_rb_read_goal:
                continue
            insert_size = abs(read.tlen - (readlen * 2))
            # if it's a high-quality concordant read we might use it
            if goodread(
                read, min_mapq=min_mapq, min_base_qual=min_base_qual
            ) and (insert_size <= concordant_upper_len):
                try:
                    mate = mate_fn(read)
                except ValueError:
                    continue
                if goodread(
                    mate, min_mapq=min_mapq, min_base_qual=min_base_qual
                ):
                    mismatch_count = 0
                    for op, _ in read.cigartuples:
                        if op != 0 and op != 7:
                            mismatch_count += 1
                    if mismatch_count > 5:
                        continue

                    if (count_unaligned_query_bases(read) > 5) or (
                        count_unaligned_query_bases(mate) > 5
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
                mate = mate_fn(read)
                fetched_reads[read.query_name] = [read, mate]
                match_sites = binary_search(
                    read.reference_start, read.reference_end, het_sites
                )
                if len(match_sites) <= 0:
                    continue
                if read.query_name not in read_sites:
                    read_sites[read.query_name] = []
                if fix_io_gt:
                    for match_site in match_sites:
                        read_sites[read.query_name].append(match_site)
                        site_reads.setdefault(match_site["pos"], []).append(
                            read.query_name
                        )
                else:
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
    read_pos = ref_to_query_pos(read, position)
    if read_pos is None:
        return
    variant_quals = read.query_qualities[read_pos : read_pos + var_len]
    for qual in variant_quals:
        if qual < min_base_qual:
            return

    if cigar_slice_has_indel(read, read_pos, read_pos + var_len):
        informative_reads["alt"].append(read)
        if mate:
            informative_reads["alt"].append(mate)
    elif 7 < read_pos < (query_pos_length(read) - 7):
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

        target_intervals: List[Tuple[int, int]] = [(f_start, f_end)]
        if not no_extended and het_sites:
            target_intervals.extend(
                clamp_bam_interval(h["pos"], h["pos"] + 1) for h in het_sites
            )
        pad = max(0, int(concordant_upper_len) + 2 * int(readlen))
        window_pool = ReadWindowPool.from_intervals(
            bamfile, resolved_chrom, target_intervals, pad=pad
        )

        bam_iter = window_pool.fetch(resolved_chrom, f_start, f_end)
        for read in bam_iter:
            insert_size = abs(read.tlen - (readlen * 2))
            if not goodread(
                read, min_mapq=min_map_qual, min_base_qual=min_gt_qual
            ) or (insert_size > concordant_upper_len):
                continue
            # find mate for informative site check
            try:
                mate = window_pool.mate(read)
                if not goodread(
                    mate, min_mapq=min_map_qual, min_base_qual=min_gt_qual
                ):
                    continue
            except ValueError:
                continue
            if (count_unaligned_query_bases(read) > 5) or (
                count_unaligned_query_bases(mate) > 5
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
            window_pool=window_pool,
            config=config,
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

        bp_positions = (int(region["start"]), int(region["end"]))
        bp_intervals = [
            clamp_bam_interval(
                pos - concordant_upper_len, pos + concordant_upper_len
            )
            for pos in bp_positions
        ]
        target_intervals = list(bp_intervals)
        if not no_extended and het_sites:
            target_intervals.extend(
                clamp_bam_interval(h["pos"], h["pos"] + 1) for h in het_sites
            )
        pad = max(0, int(concordant_upper_len) + 2 * int(readlen))
        window_pool = ReadWindowPool.from_intervals(
            bamfile, resolved_chrom, target_intervals, pad=pad
        )

        supporting_reads = []
        banned_reads = []
        var_len = abs(float(region["end"]) - float(region["start"]))
        for position, (f_start, f_end) in zip(bp_positions, bp_intervals):
            bam_iter = window_pool.fetch(resolved_chrom, f_start, f_end)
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
                    mate = window_pool.mate(read)
                except ValueError:
                    continue
                insert_size = abs(read.tlen - (readlen * 2))
                if not goodread(
                    mate, True, min_mapq=min_map_qual, min_base_qual=min_gt_qual
                ):
                    continue

                start_matches, end_matches = count_edge_cigar_matches(read, 10)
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
                elif sv_clipped_at_breakpoint(read, position):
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
            window_pool=window_pool,
            config=config,
        )
        return informative_reads, concordant_upper_len
    finally:
        if owns_handle:
            bamfile.close()


if __name__ == "__main__":
    sys.exit("Import this as a module")
