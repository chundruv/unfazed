#! /usr/bin/env python
# Python 2/3 compatibility
from bisect import bisect_left, bisect_right
import sys
from typing import Any, Callable, Dict, Iterator, List, Optional, Sequence, Tuple

import numpy as np
import pysam

from .site_searcher import binary_search
from .site_searcher import sites_in_span
from .utils import (
    CIGAR_MAP,
    DEFAULT_FIXES,
    MAX_READS_POINT_CEILING,
    MAX_READS_SV_CEILING,
    ContigResolver,
    PhasingConfig,
    ThreadLocalWorkerPool,
    WorkerContext,
    cap_templates,
    cigar_slice_has_indel,
    clamp_bam_interval,
    count_edge_cigar_matches,
    count_unaligned_query_bases,
    heuristic_on,
    minimal_period,
    normalize_alleles,
    query_pos_length,
    observe_base,
    ref_to_query_pos,
    rotate_left,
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

    def mate(self, read: Any, primary_only: bool = False) -> Any:
        """Return ``bamfile.mate(read)`` from pooled windows when ``mpos`` is covered.

        ``primary_only`` (primary-mate heuristic) returns the first primary record
        overlapping ``[mpos, mpos + 1)``, exactly as ``primary_mate()`` does when
        ``mpos`` is outside the pooled windows (its only fallback).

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
            if primary_only:
                return primary_mate(self.bamfile, read)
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

        if primary_only:
            # Same predicate as primary_mate(): the first primary record (file order)
            # overlapping [mpos, mpos + 1). The window covers mpos, so every record
            # overlapping it was pooled; no bamfile fallback is needed.
            for cand in cands:
                if cand.reference_id != mtid or (cand.flag & 0x900):
                    continue
                if cand.reference_start > mpos:
                    break
                if self._record_end(cand) > mpos:
                    return cand
            raise ValueError("mate not found")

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


def primary_mate(bamfile: Any, read: Any) -> Any:
    """Primary-only mate lookup: the first non-secondary, non-supplementary record
    with the same name and the opposite READ1/READ2 bit overlapping the mate position.

    Raises ``ValueError`` like ``AlignmentFile.mate`` when there is none.
    """
    flag = read.flag
    if (flag & 0x1) == 0:
        raise ValueError(f"read {read.query_name}: is unpaired")
    if (flag & 0x8) != 0:
        raise ValueError(f"mate {read.query_name}: is unmapped")
    opp_mask = (flag ^ 0xC0) & 0xC0
    if opp_mask == 0:
        raise ValueError("mate not found")
    mtid = read.next_reference_id
    mpos = read.next_reference_start
    contig = bamfile.get_reference_name(mtid)
    qname = read.query_name
    for cand in bamfile.fetch(contig, mpos, mpos + 1):
        if cand.query_name != qname or (cand.flag & 0x900):
            continue
        if cand.flag & opp_mask:
            return cand
    raise ValueError("mate not found")


class FragmentStats(float):
    """Concordance threshold (the float value) plus fragment-length mean and SD.

    A ``float`` subclass, so code that compares or adds ``concordant_upper_len``
    keeps working; the sv-pair-model reads ``mean``/``sd`` from it.
    """

    def __new__(cls, threshold, mean=0.0, sd=0.0, n=0, source="legacy"):
        obj = float.__new__(cls, threshold)
        obj.mean = float(mean)
        obj.sd = float(sd)
        obj.n = int(n)
        obj.source = str(source)
        return obj

    def __reduce__(self):
        return (FragmentStats, (float(self), self.mean, self.sd, self.n, self.source))


def _is_clean_pair_record(read) -> bool:
    """Proper, primary, non-duplicate, mapped pair record (one per template: tlen > 0)."""
    return not (
        read.is_unmapped
        or read.mate_is_unmapped
        or not read.is_proper_pair
        or read.is_secondary
        or read.is_supplementary
        or read.is_duplicate
        or read.is_qcfail
        or read.template_length <= 0
    )


def _fragment_stats_from(frags, stdevs, threshold=None, source="fragment_length"):
    arr = np.array(frags, dtype=float)
    cut = np.percentile(arr, 99.5)
    kept = arr[arr <= cut]
    mean = float(kept.mean())
    sd = float(kept.std())
    thr = mean + stdevs * sd if threshold is None else float(threshold)
    return FragmentStats(thr, mean=mean, sd=sd, n=int(kept.size), source=source)


def _mapped_contigs(bamfile) -> List[Tuple[str, int]]:
    lengths = dict(zip(bamfile.references, bamfile.lengths))
    try:
        mapped = [
            s.contig for s in bamfile.get_index_statistics() if int(s.mapped) > 0
        ]
    except Exception:
        mapped = []
    if mapped:
        return [(c, int(lengths[c])) for c in mapped if c in lengths]
    return [(c, int(lengths[c])) for c in bamfile.references]


def estimate_fragment_stats(
    bamfile, insert_size_max_sample, stdevs, search_dist, n_streams=16
) -> FragmentStats:
    """fragment-length heuristic: |template_length| of clean pairs from 16 open-ended streams.

    Stream starts are spread evenly over the contigs that have mapped reads
    (index statistics), so a region-sliced or single-contig BAM is sampled where
    its reads are. Each stream reads forward to the contig end until it has its
    share of new templates. Values above the 99.5th percentile are trimmed;
    threshold = mean + ``stdevs`` * SD. With no clean pairs, ``search_dist``.
    """
    contigs = _mapped_contigs(bamfile)
    total = sum(length for _, length in contigs)
    per_stream = max(1, -(-int(insert_size_max_sample) // n_streams))
    frags: List[int] = []
    seen = set()
    if total > 0:
        for k in range(n_streams):
            offset = (k * total) // n_streams
            acc = 0
            contig, pos = contigs[-1][0], 0
            for c, length in contigs:
                if offset < acc + length:
                    contig, pos = c, offset - acc
                    break
                acc += length
            got = 0
            scanned = 0
            for read in bamfile.fetch(contig, pos):
                scanned += 1
                if scanned > 4 * per_stream:
                    break
                if not _is_clean_pair_record(read):
                    continue
                qn = read.query_name
                if qn in seen:
                    continue
                seen.add(qn)
                frags.append(abs(read.template_length))
                got += 1
                if got >= per_stream:
                    break
    if not frags:
        return FragmentStats(
            float(search_dist), mean=float(search_dist), sd=0.0, n=0,
            source="fallback_search_dist",
        )
    return _fragment_stats_from(frags, stdevs)


def estimate_insert_stats(bamfile, config: Optional[PhasingConfig], readlen=None):
    """The single insert-size scan for one BAM, honouring the read-selection switches.

    - fragment-length on: ``estimate_fragment_stats`` (16 streams).
    - else sv-pair-model on: the legacy file-order scan, which also collects
      clean-pair fragment lengths in the same pass, so the legacy threshold is
      kept and the pair model still gets a mean and SD.
    - else: the legacy ``estimate_concordant_insert_len`` float, unchanged.
    """
    cfg = config if config is not None else PhasingConfig()
    rl = cfg.readlen if readlen is None else readlen
    if heuristic_on(config, "fragment-length"):
        return estimate_fragment_stats(
            bamfile, cfg.insert_size_max_sample, cfg.stdevs, cfg.search_dist
        )
    if heuristic_on(config, "sv-pair-model"):
        frags: List[int] = []
        legacy = estimate_concordant_insert_len(
            bamfile, cfg.insert_size_max_sample, cfg.stdevs, readlen=rl,
            fragment_sink=frags,
        )
        if not frags:
            return FragmentStats(legacy, mean=float(legacy), sd=0.0, n=0, source="legacy_no_pairs")
        return _fragment_stats_from(
            frags, cfg.stdevs, threshold=legacy, source="legacy_threshold_file_order_fragments"
        )
    return estimate_concordant_insert_len(
        bamfile, cfg.insert_size_max_sample, cfg.stdevs, readlen=rl
    )


def insert_metric(read, readlen, config: Optional[PhasingConfig]) -> int:
    """Per-read insert measure compared against the concordance threshold.

    Legacy ``abs(tlen - 2*readlen)`` (strand-asymmetric); ``|tlen|`` under fragment-length.
    """
    if heuristic_on(config, "fragment-length"):
        return abs(read.tlen)
    return abs(read.tlen - (readlen * 2))


def estimate_concordant_insert_len(
    bamfile, insert_size_max_sample, stdevs, readlen=151, fragment_sink=None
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
        if fragment_sink is not None and _is_clean_pair_record(read):
            fragment_sink.append(abs(read.template_length))
        if i >= insert_size_max_sample:
            break
    if not insert_sizes and is_cram and callable(getattr(bamfile, "fetch", None)):
        for i, read in enumerate(bamfile.fetch()):
            insert = abs(read.tlen - (readlen * 2))
            insert_sizes.append(insert)
            if fragment_sink is not None and _is_clean_pair_record(read):
                fragment_sink.append(abs(read.template_length))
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
    known: Optional[Dict[str, float]] = None,
) -> Dict[str, float]:
    """One insert-size scan per active BAM (a BAM with a non-autophased DNM).

    ``known`` values (e.g. from a checkpoint manifest) are reused without a scan.
    """
    if concordant_upper_lens is not None:
        return concordant_upper_lens
    active_bams = {}
    for d in dnms:
        if d.get("bam") and not is_autophaseable_fn(d, pedigrees, config.build):
            active_bams[d["bam"]] = d.get("cram_ref")
    upper_lens: Dict[str, float] = {}
    to_scan = []
    for bam_path in sorted(active_bams):
        if known is not None and bam_path in known:
            upper_lens[bam_path] = known[bam_path]
        else:
            to_scan.append(bam_path)
    if not to_scan:
        return upper_lens
    if config.threads == 1:
        ctx = worker_pool.get_context()
        for bam_path in to_scan:
            bamfile = ctx.get_alignment(bam_path, active_bams[bam_path])
            upper_lens[bam_path] = estimate_insert_stats(bamfile, config)
    else:
        with WorkerContext() as coord_ctx:
            for bam_path in to_scan:
                bamfile = coord_ctx.get_alignment(bam_path, active_bams[bam_path])
                upper_lens[bam_path] = estimate_insert_stats(bamfile, config)
    return upper_lens


class PrecomputedUpperLens(dict):
    """Concordance thresholds handed to a chunk by the coordinator.

    Chunk workers must never run an insert-size scan, so asking for a BAM the
    coordinator did not scan raises instead of returning ``None`` (which would
    make ``collect_reads_*`` scan inside the worker).
    """

    def get(self, key, default=None):
        if key not in self:
            raise KeyError(f"no precomputed concordant_upper_len for {key!r}")
        return dict.__getitem__(self, key)

    def __reduce__(self):
        return (PrecomputedUpperLens, (dict(self),))


def upper_len_to_json(value) -> Dict[str, object]:
    """Lossless JSON form of a concordance threshold (all FragmentStats fields)."""
    if isinstance(value, FragmentStats):
        return {
            "kind": "fragment_stats",
            "value": float(value),
            "mean": value.mean,
            "sd": value.sd,
            "n": value.n,
            "source": value.source,
        }
    if isinstance(value, np.floating):
        return {"kind": "numpy_float64", "value": float(value)}
    return {"kind": "float", "value": float(value)}


def upper_len_from_json(obj: Dict[str, object]):
    kind = obj.get("kind")
    if kind == "fragment_stats":
        return FragmentStats(
            float(obj["value"]),
            mean=float(obj["mean"]),
            sd=float(obj["sd"]),
            n=int(obj["n"]),
            source=str(obj["source"]),
        )
    if kind == "numpy_float64":
        return np.float64(obj["value"])
    if kind == "float":
        return float(obj["value"])
    raise ValueError(f"unknown concordant_upper_len kind {kind!r}")


def goodread(read, discordant=False, min_mapq=1, min_base_qual=20, cigar_qc=False):
    """Legacy read filter. ``cigar_qc`` (heuristic) counts CIGAR operations other
    than M/= per tuple; the legacy line ``CIGAR_MAP[op not in [...]]`` is always
    truthy, so it counts every operation."""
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
        if cigar_qc:
            for op, _ in read.cigartuples:
                if op != 0 and op != 7:
                    mismatches += 1
        else:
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
    observe_fn=None,
    legacy_bq_check=True,
):
    """Legacy recursive haplotype extension.

    ``observe_fn(read, mate, pos)`` (site-base-quality / overlapping-pairs)
    replaces ``get_allele_at`` for both the finder and the new read; the legacy
    read-only base-quality check is kept unless ``legacy_bq_check`` is False.
    """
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
                if observe_fn is not None:
                    finder_allele = observe_fn(
                        fetched_reads[readname][0],
                        fetched_reads[readname][1],
                        site["pos"],
                    )
                else:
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
                        if observe_fn is not None:
                            new_read_allele = observe_fn(read, mate, site["pos"])
                        else:
                            new_read_allele = get_allele_at(
                                read, mate, site["pos"], 1, readlen=readlen
                            )
                        if not new_read_allele:
                            continue
                        if legacy_bq_check and observe_fn is not None:
                            # Template-level: check BQ on whichever mate covers the site
                            # (overlapping-pairs can leave the site on either segment).
                            cover = [
                                (seg, q)
                                for seg in (read, mate)
                                if seg is not None
                                for q in [ref_to_query_pos(seg, site["pos"])]
                                if q is not None
                            ]
                            if not cover or all(
                                seg.query_qualities[q] < min_base_qual for seg, q in cover
                            ):
                                continue
                        elif legacy_bq_check:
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
            observe_fn=observe_fn,
            legacy_bq_check=legacy_bq_check,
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
    is_sv: bool = False,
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
    cigar_qc = heuristic_on(config, "cigar-qc")
    primary_only = heuristic_on(config, "primary-mate")
    keep_overlapping = heuristic_on(config, "overlapping-pairs")
    max_reads_on = heuristic_on(config, "max-reads")
    multisnp = heuristic_on(config, "multisnp-allele-check")
    chaining = heuristic_on(config, "template-chaining")
    use_observe = heuristic_on(config, "site-base-quality") or keep_overlapping
    max_templates = config.max_reads if config is not None else 100

    resolver = contig_resolver or ContigResolver.from_alignment(bamfile)
    resolved_chrom = resolver.resolve(region["chrom"])
    if het_sites and resolved_chrom is None:
        raise ValueError(f"invalid contig `{region['chrom']}`")

    fetch_fn = window_pool.fetch if window_pool is not None else bamfile.fetch
    if not primary_only:
        mate_fn = window_pool.mate if window_pool is not None else bamfile.mate
    elif window_pool is not None:
        def mate_fn(r):
            return window_pool.mate(r, primary_only=True)
    else:
        def mate_fn(r):
            return primary_mate(bamfile, r)

    fetched_reads = {}
    read_sites = {}
    site_reads = {}
    het_site = het_sites[-1] if het_sites else None
    for het_site in het_sites:
        f_start, f_end = clamp_bam_interval(het_site["pos"], het_site["pos"] + 1)
        bam_iter = fetch_fn(resolved_chrom, f_start, f_end)
        accepted = []

        for i, read in enumerate(bam_iter):
            if max_reads_on and i >= MAX_READS_POINT_CEILING:
                break
            if i > extended_rb_read_goal:
                continue
            insert_size = insert_metric(read, readlen, config)
            # if it's a high-quality concordant read we might use it
            if goodread(
                read, min_mapq=min_mapq, min_base_qual=min_base_qual, cigar_qc=cigar_qc
            ) and (insert_size <= concordant_upper_len):
                try:
                    mate = mate_fn(read)
                except ValueError:
                    continue
                if goodread(
                    mate, min_mapq=min_mapq, min_base_qual=min_base_qual, cigar_qc=cigar_qc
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
                        # overlapping-pairs keeps overlapping mates only as an FR pair
                        if not (keep_overlapping and is_fr_pair(read, mate)):
                            continue
                    accepted.append((read, mate))

        if keep_overlapping:
            # Both mates of an overlapping pair can cover the site: one entry per template.
            seen_here = set()
            unique = []
            for r, m in accepted:
                if r.query_name not in seen_here:
                    seen_here.add(r.query_name)
                    unique.append((r, m))
            accepted = unique
        if max_reads_on and accepted:
            kept = cap_templates((r.query_name for r, _ in accepted), max_templates)
            accepted = [(r, m) for r, m in accepted if r.query_name in kept]
        for read, mate in accepted:
            if read.query_name not in read_sites:
                read_sites[read.query_name] = []
            if het_site["pos"] not in site_reads:
                site_reads[het_site["pos"]] = []

            read_sites[read.query_name].append(het_site)
            site_reads[het_site["pos"]].append(read.query_name)
            if keep_overlapping and read.query_name in fetched_reads:
                continue  # keep the first-seen (read, mate) order for the template
            fetched_reads[read.query_name] = [read, mate]

    if chaining:
        seed_alt, seed_ref = set(), set()
        for refalt, seeds in (("ref", seed_ref), ("alt", seed_alt)):
            for read in grouped_reads[refalt]:
                qn = read.query_name
                seeds.add(qn)
                if qn in fetched_reads and fetched_reads[qn][1] is not None:
                    continue
                try:
                    fetched_reads[qn] = [read, mate_fn(read)]
                except ValueError:
                    continue
        return chain_templates(
            seed_alt,
            seed_ref,
            {q: tuple(v) for q, v in fetched_reads.items()},
            het_sites,
            config,
            is_sv=is_sv,
        )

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
                if multisnp:
                    match_sites = sites_in_span(
                        read.reference_start, read.reference_end, het_sites
                    )
                else:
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

    observe_fn = None
    if use_observe:
        def observe_fn(r, m, p):
            return observe_base(r, m, p, 1, config)

    connected_reads = connect_reads(
        grouped_readsets,
        read_sites,
        site_reads,
        new_reads,
        fetched_reads,
        min_base_qual=min_base_qual,
        readlen=readlen,
        observe_fn=observe_fn,
        legacy_bq_check=not heuristic_on(config, "site-base-quality"),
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


def is_fr_pair(read, mate) -> bool:
    """FR orientation: one forward and one reverse mate, the forward one leftmost."""
    if read.is_reverse == mate.is_reverse:
        return False
    fwd, rev = (mate, read) if read.is_reverse else (read, mate)
    return fwd.reference_start <= rev.reference_start


def _segment_sites(seg, sites, positions):
    if seg is None or seg.reference_end is None:
        return []
    return sites_in_span(seg.reference_start, seg.reference_end, sites, positions)


def chain_templates(
    seed_alt,
    seed_ref,
    templates,
    het_sites,
    config: Optional[PhasingConfig],
    is_sv: bool = False,
):
    """template-chaining: extend DNM haplotypes over a template<->het-site graph.

    ``templates`` maps qname -> (read, mate). Seeds are DNM-alt templates (and
    DNM-ref templates for SNVs). Synchronous breadth-first waves:

    - Pileup het check: a site may anchor only if, over all templates covering
      it, both alleles occur with minor-allele fraction >= 0.2.
    - Joint polarity: with X = the site's alt allele and Y = its ref allele,
      S1 = #(alt-haplotype templates showing X) + #(ref-haplotype showing Y) and
      S2 = #(alt-haplotype showing Y) + #(ref-haplotype showing X). The site
      anchors if max(S1, S2) >= ``chain_min_support`` and max/(S1+S2) >= 0.9.
    - Unassigned templates covering an anchored site are proposed for the
      haplotype their allele implies. Proposals use only pre-wave assignments;
      a template with conflicting proposals in one wave is removed for good.
    - Bridging (non-seed) templates need min(MAPQ of both mates) >= ``bridge_min_mapq``.
    - SVs need at least 2 seed templates. ``chain_max_hops`` (0 = unlimited)
      bounds the number of waves.

    Returns ``{"ref": [...], "alt": [...]}`` of reads (both mates), sorted by qname.
    Templates without a mate record are dropped, as in the legacy path.
    """
    cfg = config if config is not None else PhasingConfig()
    min_support = max(1, int(cfg.chain_min_support))
    max_hops = int(cfg.chain_max_hops)
    bridge_mapq = int(cfg.bridge_min_mapq)

    usable = {q: t for q, t in templates.items() if t[0] is not None and t[1] is not None}
    seeds_alt = {q for q in seed_alt if q in usable}
    seeds_ref = {q for q in seed_ref if q in usable} if not is_sv else set()
    both = seeds_alt & seeds_ref
    seeds_alt -= both
    seeds_ref -= both
    if is_sv and len(seeds_alt) < 2:
        return {"ref": [], "alt": []}

    sites = []
    seen_keys = set()
    for s in sorted(het_sites, key=lambda x: (x["pos"], x["ref_allele"], x["alt_allele"])):
        key = (s["pos"], s["ref_allele"], s["alt_allele"])
        if key not in seen_keys:
            seen_keys.add(key)
            sites.append(s)
    positions = [s["pos"] for s in sites]
    site_key = [(s["pos"], s["ref_allele"], s["alt_allele"]) for s in sites]
    key_index = {k: i for i, k in enumerate(site_key)}

    obs: Dict[Tuple, Dict[str, str]] = {k: {} for k in site_key}
    sites_of: Dict[str, List[Tuple]] = {}
    for q in sorted(usable):
        read, mate = usable[q]
        idxs = set()
        for seg in (read, mate):
            for s in _segment_sites(seg, sites, positions):
                idxs.add(key_index[(s["pos"], s["ref_allele"], s["alt_allele"])])
        for i in sorted(idxs):
            s = sites[i]
            allele = observe_base(read, mate, s["pos"], 1, config)
            if allele == s["ref_allele"]:
                o = "R"
            elif allele == s["alt_allele"]:
                o = "A"
            else:
                continue
            obs[site_key[i]][q] = o
            sites_of.setdefault(q, []).append(site_key[i])

    het_ok = {}
    for k in site_key:
        n_a = sum(1 for o in obs[k].values() if o == "A")
        n_r = len(obs[k]) - n_a
        het_ok[k] = n_a > 0 and n_r > 0 and 5 * min(n_a, n_r) >= (n_a + n_r)

    tmpl_mapq = {
        q: min(int(t[0].mapping_quality), int(t[1].mapping_quality))
        for q, t in usable.items()
    }

    assigned: Dict[str, str] = {}
    for q in seeds_alt:
        assigned[q] = "alt"
    for q in seeds_ref:
        assigned[q] = "ref"
    excluded = set()
    anchored = set()
    frontier = sorted(assigned)
    hop = 0
    while frontier:
        if max_hops > 0 and hop >= max_hops:
            break
        hop += 1
        cand_sites = sorted({k for q in frontier for k in sites_of.get(q, [])} - anchored)
        proposals: Dict[str, set] = {}
        for k in cand_sites:
            if not het_ok[k]:
                continue
            s1 = s2 = 0
            for q, o in obs[k].items():
                lab = assigned.get(q)
                if lab is None:
                    continue
                if (lab == "alt") == (o == "A"):
                    s1 += 1
                else:
                    s2 += 1
            mx = max(s1, s2)
            if mx < min_support or 10 * mx < 9 * (s1 + s2):
                continue
            anchored.add(k)
            alt_on_alt = s1 > s2
            for q, o in obs[k].items():
                if q in assigned or q in excluded or tmpl_mapq[q] < bridge_mapq:
                    continue
                lab = "alt" if ((o == "A") == alt_on_alt) else "ref"
                proposals.setdefault(q, set()).add(lab)
        new = []
        for q in sorted(proposals):
            labs = proposals[q]
            if len(labs) > 1:
                excluded.add(q)
                continue
            assigned[q] = next(iter(labs))
            new.append(q)
        frontier = new

    out = {"ref": [], "alt": []}
    for q in sorted(assigned):
        read, mate = usable[q]
        out[assigned[q]].extend([read, mate])
    return out


def _reference_bases(config, ctx, resolved_chrom, start, end, reads) -> Dict[int, str]:
    """Reference bases over ``[start, end)``: from ``--reference`` when set (via the
    worker's cached FASTA), else reconstructed from the reads' MD tags."""
    ref: Dict[int, str] = {}
    start = max(0, int(start))
    if config is not None and config.reference:
        fasta = ctx.get_fasta(config.reference) if ctx is not None else pysam.FastaFile(config.reference)
        try:
            contig = ContigResolver(fasta.references).resolve(resolved_chrom)
            if contig is not None:
                seq = fasta.fetch(contig, start, end).upper()
                return {start + i: b for i, b in enumerate(seq)}
        finally:
            if ctx is None:
                fasta.close()
    for read in reads:
        if read is None or not read.has_tag("MD"):
            continue
        try:
            pairs = read.get_aligned_pairs(with_seq=True)
        except (ValueError, KeyError):
            continue
        for _, rp, base in pairs:
            if rp is not None and base is not None and start <= rp < end and rp not in ref:
                ref[rp] = base.upper()
    return ref


def repeat_tract(ref: Dict[int, str], pos_t: int, seq: str, kind: str) -> Tuple[int, int]:
    """0-based half-open run of ``seq``'s repeat unit around ``pos_t``.

    Deletion: the deleted bases plus the reference run continuing the deleted
    unit on both sides. Insertion (between ``pos_t - 1`` and ``pos_t``): the
    reference run matching the inserted unit on both sides. Extension compares
    against the allele's own unit, so it does not need reference bases inside
    the deletion; unknown bases stop it.
    """
    p = minimal_period(seq)
    unit = seq[:p]
    if kind == "del":
        a, b = pos_t, pos_t + len(seq)
        while (a - 1) in ref and ref[a - 1] == unit[(a - 1 - pos_t) % p]:
            a -= 1
        while b in ref and ref[b] == unit[(b - pos_t) % p]:
            b += 1
        return a, b
    a = b = pos_t
    while b in ref and ref[b] == unit[(b - pos_t) % p]:
        b += 1
    while (a - 1) in ref and ref[a - 1] == unit[(a - 1 - pos_t) % p]:
        a -= 1
    return a, b


def _indel_segment_call(seg, norm, tract, ref, min_bq):
    """'alt', 'ref', 'other' (a different indel nearby) or None (uninformative)."""
    pos_t, ref_t, alt_t, kind = norm
    a, b = tract
    if seg is None or not seg.cigartuples or seg.reference_end is None:
        return None
    seq = seg.query_sequence
    quals = seg.query_qualities
    if not seq or quals is None:
        return None
    window = (b - a) + 1
    reach = max(window, 7)
    lo, hi = a - reach, b + reach
    found = []
    rpos, qpos = seg.reference_start, 0
    for op, length in seg.cigartuples:
        if op in (0, 7, 8):
            rpos += length
            qpos += length
        elif op == 1:
            if lo <= rpos <= hi:
                found.append(("ins", rpos, length, qpos))
            qpos += length
        elif op == 4:
            qpos += length
        elif op in (2, 3):
            if op == 2 and lo <= rpos <= hi:
                found.append(("del", rpos, length, qpos))
            rpos += length
    if found:
        if len(found) != 1:
            return "other"
        f_kind, r, length, q = found[0]
        want_len = len(alt_t) if kind == "ins" else len(ref_t)
        shift = r - pos_t
        if f_kind != kind or length != want_len or abs(shift) > window:
            return "other"
        anchor = q - 1
        after = q + want_len if kind == "ins" else q
        if anchor < 4 or after > len(seq) - 5:
            return None
        qual_idx = range(anchor, after + 1) if kind == "del" else range(anchor, q + want_len)
        if any(quals[i] < min_bq for i in qual_idx):
            return None
        if kind == "ins":
            if seq[q : q + want_len].upper() != rotate_left(alt_t, shift):
                return "other"
        else:
            deleted = "".join(ref.get(r + i, "") for i in range(want_len))
            if len(deleted) == want_len and deleted != rotate_left(ref_t, shift):
                return "other"
        return "alt"
    flank_lo, flank_hi = a - 7, b + 7
    if seg.reference_start > flank_lo or seg.reference_end < flank_hi:
        return None
    q_lo = ref_to_query_pos(seg, flank_lo)
    q_hi = ref_to_query_pos(seg, flank_hi - 1)
    if q_lo is None or q_hi is None or q_lo < 4 or q_hi > len(seq) - 5:
        return None
    return "ref"


def indel_cigar_call(read, mate, norm, tract, ref, config: Optional[PhasingConfig]):
    """Template-level indel-cigar call: 'alt', 'ref' or None.

    Both mates are classified. If either carries a different indel nearby
    ('other') the template is neither ref nor alt; mates that disagree (alt vs
    ref) give no call; otherwise the one informative call is used.
    """
    cfg = config if config is not None else PhasingConfig()
    c_r = _indel_segment_call(read, norm, tract, ref, cfg.min_gt_qual)
    c_m = _indel_segment_call(mate, norm, tract, ref, cfg.min_gt_qual)
    if "other" in (c_r, c_m):
        return None
    calls = {c for c in (c_r, c_m) if c is not None}
    return calls.pop() if len(calls) == 1 else None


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
            if config is not None:
                concordant_upper_len = estimate_insert_stats(bamfile, config, readlen=readlen)
            else:
                concordant_upper_len = estimate_concordant_insert_len(
                    bamfile, insert_size_max_sample, stdevs, readlen=readlen
                )

        cigar_qc = heuristic_on(config, "cigar-qc")
        primary_only = heuristic_on(config, "primary-mate")
        keep_overlapping = heuristic_on(config, "overlapping-pairs")
        use_observe = heuristic_on(config, "site-base-quality") or keep_overlapping
        indel_cigar = heuristic_on(config, "indel-cigar")
        max_reads_on = heuristic_on(config, "max-reads")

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

        # indel-cigar: normalise once, before the SNV/MNV vs INDEL dispatch.
        norm = normalize_alleles(position, ref, alt) if indel_cigar else None
        if norm is not None and norm[3] in ("complex", "none"):
            return {"alt": [], "ref": []}, concordant_upper_len

        fetch_start, fetch_end = f_start, f_end
        target_intervals: List[Tuple[int, int]] = [(f_start, f_end)]
        if norm is not None:
            pos_t, ref_t = norm[0], norm[1]
            if norm[3] in ("snv", "mnv"):
                # A trimmed prefix moves the variant: fetch reads over pos_t itself.
                fetch_start, fetch_end = clamp_bam_interval(pos_t - 1, pos_t + len(ref_t))
                target_intervals.append((fetch_start, fetch_end))
            else:
                # Reference context for the repeat tract (+-300 bp), pooled whatever the pad.
                target_intervals.append(clamp_bam_interval(pos_t - 300, pos_t + 300))
        if not no_extended and het_sites:
            target_intervals.extend(
                clamp_bam_interval(h["pos"], h["pos"] + 1) for h in het_sites
            )
        pad = max(0, int(concordant_upper_len) + 2 * int(readlen))
        window_pool = ReadWindowPool.from_intervals(
            bamfile, resolved_chrom, target_intervals, pad=pad
        )

        tract = ref_bases = None
        if norm is not None and norm[3] in ("ins", "del"):
            pos_t, ref_t, alt_t, kind = norm
            ctx_reads = list(window_pool.fetch(resolved_chrom, pos_t - 300, pos_t + 300))
            ref_bases = _reference_bases(
                config, ctx, resolved_chrom, pos_t - 300, pos_t + 300, ctx_reads
            )
            tract = repeat_tract(ref_bases, pos_t, alt_t if kind == "ins" else ref_t, kind)
            fetch_start, fetch_end = clamp_bam_interval(tract[0] - 7, tract[1] + 7)

        seen_templates = set()
        bam_iter = window_pool.fetch(resolved_chrom, fetch_start, fetch_end)
        for i, read in enumerate(bam_iter):
            if max_reads_on and i >= MAX_READS_POINT_CEILING:
                break
            insert_size = insert_metric(read, readlen, config)
            if not goodread(
                read, min_mapq=min_map_qual, min_base_qual=min_gt_qual, cigar_qc=cigar_qc
            ) or (insert_size > concordant_upper_len):
                continue
            # find mate for informative site check
            try:
                mate = window_pool.mate(read, primary_only=primary_only)
                if not goodread(
                    mate, min_mapq=min_map_qual, min_base_qual=min_gt_qual, cigar_qc=cigar_qc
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
                # overlapping-pairs keeps overlapping mates only as an FR pair
                if not (keep_overlapping and is_fr_pair(read, mate)):
                    continue
            if keep_overlapping or norm is not None:
                # Both mates can fall in the (wider) window: evaluate each template once.
                if read.query_name in seen_templates:
                    continue
                seen_templates.add(read.query_name)

            if norm is not None:
                pos_t, ref_t, alt_t, kind = norm
                if kind in ("ins", "del"):
                    call = indel_cigar_call(read, mate, norm, tract, ref_bases, config)
                else:
                    allele = observe_base(read, mate, pos_t, len(ref_t), config)
                    call = "ref" if allele == ref_t else ("alt" if allele == alt_t else None)
                if call is not None:
                    informative_reads[call].append(read)
                    informative_reads[call].append(mate)
            elif len(ref) == len(alt):
                if use_observe:
                    allele = observe_base(read, mate, position, len(ref), config)
                    if allele == ref:
                        informative_reads["ref"].extend([read, mate])
                    elif allele == alt:
                        informative_reads["alt"].extend([read, mate])
                else:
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

        if max_reads_on:
            kept = cap_templates(
                (r.query_name for hap in ("alt", "ref") for r in informative_reads[hap]),
                config.max_reads,
            )
            informative_reads = {
                hap: [r for r in informative_reads[hap] if r.query_name in kept]
                for hap in ("alt", "ref")
            }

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
    vartype: Optional[str] = None,
):
    """
    given an alignment file name, a de novo SV region,
    and a list of heterozygous sites for haplotype grouping,
    return the reads that support the variant as a dictionary with two lists,
    containing reads that support and reads that don't

    ``vartype`` selects the sv-pair-model (DEL only; DUP/INV keep the legacy rule).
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
            if config is not None:
                concordant_upper_len = estimate_insert_stats(bamfile, config, readlen=readlen)
            else:
                concordant_upper_len = estimate_concordant_insert_len(
                    bamfile, insert_size_max_sample, stdevs, readlen=readlen
                )

        cigar_qc = heuristic_on(config, "cigar-qc")
        primary_only = heuristic_on(config, "primary-mate")
        accumulate_bans = heuristic_on(config, "sv-banned-reads")
        max_reads_on = heuristic_on(config, "max-reads")
        pair_model = (
            heuristic_on(config, "sv-pair-model")
            and str(vartype or "").upper() == "DEL"
            and isinstance(concordant_upper_len, FragmentStats)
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
        banned_all = set()
        var_len = abs(float(region["end"]) - float(region["start"]))
        for position, (f_start, f_end) in zip(bp_positions, bp_intervals):
            bam_iter = window_pool.fetch(resolved_chrom, f_start, f_end)
            banned_reads = []
            for i, read in enumerate(bam_iter):
                if max_reads_on and i >= MAX_READS_SV_CEILING:
                    break
                # skip if the mate has been banned for QC issues
                if read.query_name in banned_reads or (
                    accumulate_bans and read.query_name in banned_all
                ):
                    continue
                if not goodread(
                    read, True, min_mapq=min_map_qual, min_base_qual=min_gt_qual,
                    cigar_qc=cigar_qc,
                ):
                    continue

                # find mate for informative site check
                try:
                    mate = window_pool.mate(read, primary_only=primary_only)
                except ValueError:
                    continue
                insert_size = insert_metric(read, readlen, config)
                if not goodread(
                    mate, True, min_mapq=min_map_qual, min_base_qual=min_gt_qual,
                    cigar_qc=cigar_qc,
                ):
                    continue

                start_matches, end_matches = count_edge_cigar_matches(read, 10)
                if end_matches < 7 and start_matches < 7:
                    banned_reads.append(read.query_name)
                    banned_all.add(read.query_name)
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
                    del_pair_fits(read, mate, var_len, concordant_upper_len, stdevs)
                    if pair_model
                    else 0.7 < abs(var_len / insert_size) < 1.3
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

        final_bans = banned_all if accumulate_bans else banned_reads
        filtered_supporting_reads = []
        for read in supporting_reads:
            if read.query_name not in final_bans:
                filtered_supporting_reads.append(read)

        if max_reads_on and filtered_supporting_reads:
            # The SV template cap applies only after filtering to supporting reads.
            kept = cap_templates(
                (r.query_name for r in filtered_supporting_reads), config.max_reads
            )
            filtered_supporting_reads = [
                r for r in filtered_supporting_reads if r.query_name in kept
            ]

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
            is_sv=True,
        )
        return informative_reads, concordant_upper_len
    finally:
        if owns_handle:
            bamfile.close()


def del_pair_fits(read, mate, var_len, stats, stdevs) -> bool:
    """sv-pair-model (DEL): FR pair whose implied deletion length fits the SV.

    The leftmost mate must be forward and the rightmost reverse, and
    ``|(|tlen| - mean_frag) - var_len| <= max(0.3 * var_len, stdevs * sd)``.
    """
    left, right = (read, mate) if read.reference_start <= mate.reference_start else (mate, read)
    if left.is_reverse or not right.is_reverse:
        return False
    implied_len = abs(read.template_length) - stats.mean
    return abs(implied_len - var_len) <= max(0.3 * var_len, stdevs * stats.sd)


if __name__ == "__main__":
    sys.exit("Import this as a module")
