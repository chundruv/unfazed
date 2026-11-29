from collections import OrderedDict
from collections.abc import Mapping
from concurrent.futures import ThreadPoolExecutor
import contextlib
from dataclasses import dataclass, field
import os
import pickle
import sys
import threading
from typing import Any, Dict, FrozenSet, Iterable, Iterator, List, Optional, Tuple
import warnings
import zlib

import cyvcf2
import pysam

HOM_ALT = 3
GT_UNKNOWN = 2  # this isn't used, just stated for clarity
HET = 1
HOM_REF = 0
SEX_KEY = {"male": 1, "female": 2}
VCF_TYPES = ["vcf", "vcf.gz", "bcf"]
SV_TYPES = ["DEL", "DUP", "INV", "CNV", "DUP:TANDEM", "DEL:ME", "CPX", "CTX"]
SNV_TYPES = ["POINT", "SNV", "INDEL"]
LABELS = ["chrom", "start", "end", "kid", "vartype"]
QUIET_MODE = False
# pysam.readthedocs.io/en/latest/api.html#pysam.AlignedSegment.cigartuples
CIGAR_MAP = {
    0: "M",
    1: "I",
    2: "D",
    3: "N",
    4: "S",
    5: "H",
    6: "P",
    7: "=",
    8: "X",
    9: "B",
}
# Official NCBI GRC pseudoautosomal regions stored 0-based half-open [start, end):
# GRCh37 (X len 155,270,560; Y len 59,373,566):
#   PAR1: X 1-based [60001, 2699520], Y 1-based [10001, 2649520]
#   PAR2: X 1-based [154931044, 155260560], Y 1-based [59034050, 59363566]
grch37_par1 = {
    "x": [60000, 2699520],
    "y": [10000, 2649520],
}
grch37_par2 = {
    "x": [154931043, 155260560],
    "y": [59034049, 59363566],
}

# GRCh38 (X len 156,040,895; Y len 57,227,415):
#   PAR1: X 1-based [10001, 2781479], Y 1-based [10001, 2781479]
#   PAR2: X 1-based [155701383, 156030895], Y 1-based [56887903, 57217415]
grch38_par1 = {
    "x": [10000, 2781479],
    "y": [10000, 2781479],
}
grch38_par2 = {
    "x": [155701382, 156030895],
    "y": [56887902, 57217415],
}

_LEGACY_GRCH37_PAR1 = {"x": [10001, 2781479], "y": [10001, 2781479]}
_LEGACY_GRCH37_PAR2 = {"x": [155701383, 156030895], "y": [56887903, 57217415]}
_LEGACY_GRCH38_PAR1 = {"x": [60001, 2699520], "y": [10001, 2649520]}
_LEGACY_GRCH38_PAR2 = {"x": [154931044, 155260560], "y": [59034050, 59363566]}


# Step 5 defect-fix switches (on by default from Step 5).
DEFAULT_FIXES: Dict[str, bool] = {
    "fix-par": True,
    "fix-sv-autophase": True,
    "fix-ab-contradiction": True,
    "fix-refalt": True,
    "fix-dup-check": True,
    "fix-io-gt": True,
}

# Step 6 read-selection and heuristic switches. Step 8 froze the defaults to the
# switches accepted by the pre-registered tune-only ablation
# (bench/results/step6_ablation_tune.json: cigar-qc, primary-mate, indel-cigar,
# max-reads); every other switch stays off. A partial ``heuristics`` mapping
# passed to PhasingConfig overrides these defaults key by key, so "everything
# off" must list every switch (see ALL_HEURISTICS_OFF).
DEFAULT_HEURISTICS: Dict[str, bool] = {
    "fragment-length": False,
    "cigar-qc": True,
    "sv-banned-reads": False,
    "primary-mate": True,
    "sv-pair-model": False,
    "sv-site-windows": False,
    "cnv-kid-quality": False,
    "het-site-kid-quality": False,
    "site-base-quality": False,
    "overlapping-pairs": False,
    "multisnp-allele-check": False,
    "template-chaining": False,
    "indel-cigar": True,
    "max-reads": True,
    "strict-ambig-both": False,
}
# Every heuristic switch off: the Step 5 reference behaviour.
ALL_HEURISTICS_OFF: Dict[str, bool] = {k: False for k in DEFAULT_HEURISTICS}


class FrozenSwitchMap(Mapping):
    """Immutable, hashable, picklable mapping of boolean switch flags."""

    __slots__ = ("_items", "_dict")

    def __init__(
        self,
        values: Optional[Mapping[str, bool]] = None,
        defaults: Optional[Mapping[str, bool]] = None,
    ) -> None:
        merged: Dict[str, bool] = {}
        if defaults is not None:
            for k, v in defaults.items():
                merged[str(k)] = bool(v)
        if values is not None:
            if isinstance(values, Mapping):
                it = values.items()
            else:
                it = values
            for k, v in it:
                merged[str(k)] = bool(v)
        items = tuple(sorted(merged.items()))
        object.__setattr__(self, "_items", items)
        object.__setattr__(self, "_dict", dict(items))

    def __setattr__(self, name: str, value: Any) -> None:
        raise AttributeError("FrozenSwitchMap is immutable")

    def __delattr__(self, name: str) -> None:
        raise AttributeError("FrozenSwitchMap is immutable")

    def __getitem__(self, key: str) -> bool:
        return self._dict[key]

    def __iter__(self) -> Iterator[str]:
        return iter(self._dict)

    def __len__(self) -> int:
        return len(self._items)

    def __eq__(self, other: Any) -> bool:
        if isinstance(other, FrozenSwitchMap):
            return self._items == other._items
        if isinstance(other, Mapping):
            return self._dict == {str(k): bool(v) for k, v in other.items()}
        return NotImplemented

    def __hash__(self) -> int:
        return hash(self._items)

    def __repr__(self) -> str:
        return f"FrozenSwitchMap({dict(self._items)!r})"

    def __reduce__(self) -> Tuple[Any, Tuple[Dict[str, bool]]]:
        return (FrozenSwitchMap, (dict(self._items),))


def _coerce_float_pair(val: Any) -> Tuple[float, float]:
    if isinstance(val, str):
        parts = [float(x) for x in val.split(":")]
    else:
        parts = [float(x) for x in val]
    if len(parts) != 2:
        raise ValueError(f"Expected 2-element allele-balance range, got {val!r}")
    return (parts[0], parts[1])


def _coerce_bam_pairs(val: Any) -> Tuple[Tuple[str, str], ...]:
    if not val:
        return ()
    out: List[Tuple[str, str]] = []
    for item in val:
        if isinstance(item, str):
            parts = item.split(":", 1)
        else:
            parts = list(item)
        if len(parts) != 2:
            raise ValueError(f"Invalid bam pair: {item!r}")
        out.append((str(parts[0]), str(parts[1])))
    return tuple(out)


@dataclass(frozen=True)
class PhasingConfig:
    """Immutable configuration replacing module globals across Unfazed."""

    dnms: str = ""
    sites: str = ""
    ped: str = ""
    bam_dir: Optional[str] = None
    bam_pairs: Tuple[Tuple[str, str], ...] = ()
    threads: int = 2
    output_type: Optional[str] = None
    include_ambiguous: bool = False
    verbose: bool = False
    outfile: str = "/dev/stdout"
    reference: Optional[str] = None
    build: str = "37"
    no_extended: bool = False
    multiread_proc_min: int = 1000
    quiet: bool = False
    min_gt_qual: int = 20
    min_depth: int = 10
    ab_homref: Tuple[float, float] = (0.0, 0.2)
    ab_homalt: Tuple[float, float] = (0.8, 1.0)
    ab_het: Tuple[float, float] = (0.2, 0.8)
    evidence_min_ratio: float = 10
    search_dist: int = 5000
    insert_size_max_sample: int = 1000000
    min_map_qual: int = 1
    stdevs: int = 3
    readlen: int = 151
    split_error_margin: int = 5
    max_reads: int = 100
    # template-chaining parameters (internal; used only when that heuristic is on).
    # 0 for chain_max_hops means no hop limit.
    bridge_min_mapq: int = 20
    chain_min_support: int = 2
    chain_max_hops: int = 0
    # Step 7 execution: per-chunk shards are written only with checkpoint_dir.
    checkpoint_dir: Optional[str] = None
    on_error: str = "abort"  # "abort" | "skip"
    # Chunk executor: "auto" applies the measured gate (see unfazed.CHUNK_EXECUTOR_GATE);
    # "thread" / "process" force one (internal; not a CLI flag).
    executor: str = "auto"
    fixes: FrozenSwitchMap = field(
        default_factory=lambda: FrozenSwitchMap(defaults=DEFAULT_FIXES)
    )
    heuristics: FrozenSwitchMap = field(
        default_factory=lambda: FrozenSwitchMap(defaults=DEFAULT_HEURISTICS)
    )

    def __post_init__(self) -> None:
        object.__setattr__(self, "bam_pairs", _coerce_bam_pairs(self.bam_pairs))
        object.__setattr__(self, "ab_homref", _coerce_float_pair(self.ab_homref))
        object.__setattr__(self, "ab_homalt", _coerce_float_pair(self.ab_homalt))
        object.__setattr__(self, "ab_het", _coerce_float_pair(self.ab_het))
        object.__setattr__(
            self, "evidence_min_ratio", float(self.evidence_min_ratio)
        )
        if self.on_error not in ("abort", "skip"):
            raise ValueError(f"on_error must be 'abort' or 'skip', got {self.on_error!r}")
        if self.executor not in ("auto", "thread", "process"):
            raise ValueError(f"executor must be auto/thread/process, got {self.executor!r}")

        fix_keys = (
            self.fixes.keys()
            if isinstance(self.fixes, Mapping)
            else [k for k, _ in (self.fixes or ())]
        )
        unknown_fixes = sorted({str(k) for k in fix_keys} - set(DEFAULT_FIXES))
        if unknown_fixes:
            raise ValueError(f"Unknown fix switch(es): {', '.join(unknown_fixes)}")
        if (
            not isinstance(self.fixes, FrozenSwitchMap)
            or set(DEFAULT_FIXES).difference(self.fixes.keys())
        ):
            object.__setattr__(
                self, "fixes", FrozenSwitchMap(self.fixes, defaults=DEFAULT_FIXES)
            )

        heur_keys = (
            self.heuristics.keys()
            if isinstance(self.heuristics, Mapping)
            else [k for k, _ in (self.heuristics or ())]
        )
        unknown_heuristics = sorted(
            {str(k) for k in heur_keys} - set(DEFAULT_HEURISTICS)
        )
        if unknown_heuristics:
            raise ValueError(
                f"Unknown heuristic switch(es): {', '.join(unknown_heuristics)}"
            )
        if (
            not isinstance(self.heuristics, FrozenSwitchMap)
            or set(DEFAULT_HEURISTICS).difference(self.heuristics.keys())
        ):
            object.__setattr__(
                self,
                "heuristics",
                FrozenSwitchMap(self.heuristics, defaults=DEFAULT_HEURISTICS),
            )

    @classmethod
    def from_args(cls, args: Any) -> "PhasingConfig":
        return cls(
            dnms=getattr(args, "dnms", ""),
            sites=getattr(args, "sites", ""),
            ped=getattr(args, "ped", ""),
            bam_dir=getattr(args, "bam_dir", None),
            bam_pairs=getattr(args, "bam_pairs", None) or (),
            threads=int(getattr(args, "threads", 2)),
            output_type=getattr(args, "output_type", None),
            include_ambiguous=bool(getattr(args, "include_ambiguous", False)),
            verbose=bool(getattr(args, "verbose", False)),
            outfile=getattr(args, "outfile", "/dev/stdout"),
            reference=getattr(args, "reference", None),
            build=str(getattr(args, "build", "37")),
            no_extended=bool(getattr(args, "no_extended", False)),
            multiread_proc_min=int(getattr(args, "multiread_proc_min", 1000)),
            quiet=bool(getattr(args, "quiet", False)),
            min_gt_qual=int(getattr(args, "min_gt_qual", 20)),
            min_depth=int(getattr(args, "min_depth", 10)),
            ab_homref=getattr(args, "ab_homref", (0.0, 0.2)),
            ab_homalt=getattr(args, "ab_homalt", (0.8, 1.0)),
            ab_het=getattr(args, "ab_het", (0.2, 0.8)),
            evidence_min_ratio=getattr(args, "evidence_min_ratio", 10),
            search_dist=int(getattr(args, "search_dist", 5000)),
            insert_size_max_sample=int(getattr(args, "insert_size_max_sample", 1000000)),
            min_map_qual=int(getattr(args, "min_map_qual", 1)),
            stdevs=int(getattr(args, "stdevs", 3)),
            readlen=int(getattr(args, "readlen", 151)),
            split_error_margin=int(getattr(args, "split_error_margin", 5)),
            max_reads=int(getattr(args, "max_reads", 100)),
            checkpoint_dir=getattr(args, "checkpoint_dir", None),
            on_error=getattr(args, "on_error", "abort") or "abort",
        )

    def fix_enabled(self, name: str) -> bool:
        return bool(self.fixes[name])

    def heuristic_enabled(self, name: str) -> bool:
        return bool(self.heuristics[name])

    @property
    def enabled_heuristics(self) -> Tuple[str, ...]:
        return tuple(k for k, v in self.heuristics.items() if v)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "dnms": self.dnms,
            "sites": self.sites,
            "ped": self.ped,
            "bam_dir": self.bam_dir,
            "bam_pairs": [list(p) for p in self.bam_pairs],
            "threads": self.threads,
            "output_type": self.output_type,
            "include_ambiguous": self.include_ambiguous,
            "verbose": self.verbose,
            "outfile": self.outfile,
            "reference": self.reference,
            "build": self.build,
            "no_extended": self.no_extended,
            "multiread_proc_min": self.multiread_proc_min,
            "quiet": self.quiet,
            "min_gt_qual": self.min_gt_qual,
            "min_depth": self.min_depth,
            "ab_homref": list(self.ab_homref),
            "ab_homalt": list(self.ab_homalt),
            "ab_het": list(self.ab_het),
            "evidence_min_ratio": self.evidence_min_ratio,
            "search_dist": self.search_dist,
            "insert_size_max_sample": self.insert_size_max_sample,
            "min_map_qual": self.min_map_qual,
            "stdevs": self.stdevs,
            "readlen": self.readlen,
            "split_error_margin": self.split_error_margin,
            "max_reads": self.max_reads,
            "bridge_min_mapq": self.bridge_min_mapq,
            "chain_min_support": self.chain_min_support,
            "chain_max_hops": self.chain_max_hops,
            "checkpoint_dir": self.checkpoint_dir,
            "on_error": self.on_error,
            "executor": self.executor,
            "fixes": dict(self.fixes),
            "heuristics": dict(self.heuristics),
        }


def strip_chr(chrom: str) -> str:
    """Remove a leading 'chr' prefix (case-insensitive) without stripping trailing chars."""
    s = str(chrom)
    if len(s) >= 3 and s[:3].lower() == "chr":
        return s[3:]
    return s


def clamp_tabix_interval(start: int, end: int) -> Tuple[int, int]:
    """Clamp 1-based closed tabix query coordinates to >= 1."""
    s = max(1, int(start))
    e = max(s, int(end))
    return (s, e)


def clamp_bam_interval(start: int, end: int) -> Tuple[int, int]:
    """Clamp 0-based half-open pysam fetch coordinates to >= 0."""
    s = max(0, int(start))
    e = max(s, int(end))
    return (s, e)


def sort_site_strings(sites: Iterable[str]) -> List[str]:
    """Sort site coordinate strings numerically (preserving multiplicity)."""

    def _key(tok: str) -> Tuple[int, int, str]:
        try:
            return (0, int(tok), tok)
        except ValueError:
            return (1, 0, tok)

    return sorted(sites, key=_key)


def heuristic_on(config: Optional["PhasingConfig"], name: str) -> bool:
    """True iff ``config`` enables heuristic ``name`` (all heuristics are off without a config)."""
    return bool(config is not None and config.heuristic_enabled(name))


# Internal depth ceilings for the max-reads heuristic (records read per locus).
MAX_READS_POINT_CEILING = 5000
MAX_READS_SV_CEILING = 25000


def template_crc32(qname: str) -> int:
    return zlib.crc32(str(qname).encode("utf-8")) & 0xFFFFFFFF


def cap_templates(qnames: Iterable[str], max_templates: int) -> FrozenSet[str]:
    """Keep at most ``max_templates`` distinct templates with the lowest crc32(qname).

    Ties (crc32 collisions) are broken by name, so the kept set is deterministic.
    """
    unique = sorted(set(qnames), key=lambda q: (template_crc32(q), q))
    if max_templates is None or max_templates < 0:
        return frozenset(unique)
    return frozenset(unique[: int(max_templates)])


def rotate_left(seq: str, k: int) -> str:
    """Rotate ``seq`` left by ``k`` (negative ``k`` rotates right)."""
    if not seq:
        return seq
    k = k % len(seq)
    return seq[k:] + seq[:k]


def minimal_period(seq: str) -> int:
    """Smallest repeat unit length p: ``seq`` is a whole number of copies of seq[:p].

    The divisibility requirement matters for indels: inserting "ACA" into an AC
    repeat is not a tandem expansion, so its unit is the whole sequence.
    """
    n = len(seq)
    for p in range(1, n + 1):
        if n % p == 0 and all(seq[i] == seq[i - p] for i in range(p, n)):
            return p
    return max(1, n)


def normalize_alleles(pos: int, ref: str, alt: str) -> Tuple[int, str, str, str]:
    """Trim the shared suffix, then the shared prefix, of a biallelic REF/ALT pair.

    Returns ``(pos_t, ref_t, alt_t, kind)`` with ``pos_t = pos + prefix_len`` (0-based)
    and ``kind`` one of ``snv``, ``mnv``, ``ins`` (``ref_t`` empty), ``del``
    (``alt_t`` empty), ``complex`` (both non-empty, unequal lengths) or ``none``
    (identical alleles).
    """
    r, a = str(ref).upper(), str(alt).upper()
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    prefix = 0
    while prefix < len(r) and prefix < len(a) and r[prefix] == a[prefix]:
        prefix += 1
    r, a = r[prefix:], a[prefix:]
    pos_t = int(pos) + prefix
    if not r and not a:
        kind = "none"
    elif not r:
        kind = "ins"
    elif not a:
        kind = "del"
    elif len(r) == len(a):
        kind = "snv" if len(r) == 1 else "mnv"
    else:
        kind = "complex"
    return pos_t, r, a, kind


def ref_to_query_pos(read: Any, target_ref_pos: int) -> Optional[int]:
    """Return 0-based query index aligned to ``target_ref_pos``, or ``None``.

    Exact O(#cigar_ops) equivalent of::

        ref_positions = read.get_reference_positions(full_length=True)
        ref_positions.index(target_ref_pos) if target_ref_pos in ref_positions else None
    """
    tuples = read.cigartuples
    if not tuples:
        return None
    rpos = read.reference_start
    if target_ref_pos < rpos:
        return None
    rend = read.reference_end
    if rend is not None and target_ref_pos >= rend:
        return None
    qpos = 0
    for op, length in tuples:
        if op == 0 or op == 7 or op == 8:  # M, =, X
            if rpos <= target_ref_pos < rpos + length:
                return qpos + (target_ref_pos - rpos)
            rpos += length
            qpos += length
        elif op == 1 or op == 4:  # I, S
            qpos += length
        elif op == 2 or op == 3:  # D, N
            if target_ref_pos < rpos + length:
                return None
            rpos += length
    return None


def _observe_segment(
    seg: Any, ref_pos: int, length: int, check_quality: bool, min_bq: int, readlen: int
) -> Tuple[bool, Optional[str]]:
    """Return ``(covers, allele)`` for one segment; ``allele`` is None when unusable."""
    if seg is None or not seg.cigartuples:
        return (False, None)
    qpos = ref_to_query_pos(seg, ref_pos)
    if qpos is None:
        return (False, None)
    for i in range(1, length):
        # MNV bases must be contiguous M/=/X: each next ref base maps to the next query base.
        if ref_to_query_pos(seg, ref_pos + i) != qpos + i:
            return (True, None)
    seq = seg.query_sequence
    if not seq:
        return (True, None)
    if check_quality:
        if qpos < 4 or qpos + length > len(seq) - 4:
            return (True, None)
        quals = seg.query_qualities
        if quals is None or any(q < min_bq for q in quals[qpos : qpos + length]):
            return (True, None)
    else:
        # Legacy get_allele_at margin rule.
        if qpos < 4 or qpos > (readlen - 4) or len(seq) <= qpos + length:
            return (True, None)
    return (True, seq[qpos : qpos + length])


def observe_base(
    read: Any,
    mate: Any,
    ref_pos: int,
    length: int = 1,
    config: Optional["PhasingConfig"] = None,
    check_quality: Optional[bool] = None,
    consensus: Optional[bool] = None,
) -> Optional[str]:
    """Template-level allele at ``ref_pos`` (``length`` bases), or None.

    - ``check_quality`` (site-base-quality): every base has BQ >= ``min_gt_qual``
      and ``4 <= qpos`` and ``qpos + length <= len(seq) - 4``; otherwise the legacy
      ``get_allele_at`` margin rule applies.
    - MNVs (``length`` > 1) need a contiguous M/=/X alignment.
    - ``consensus`` (overlapping-pairs): when both mates give a usable allele they
      must agree; otherwise the read is used if it covers the position, else the
      mate (the legacy order).
    """
    cfg = config if config is not None else PhasingConfig()
    if check_quality is None:
        check_quality = heuristic_on(config, "site-base-quality")
    if consensus is None:
        consensus = heuristic_on(config, "overlapping-pairs")
    min_bq = cfg.min_gt_qual
    readlen = cfg.readlen
    cov_r, a_r = _observe_segment(read, ref_pos, length, check_quality, min_bq, readlen)
    if not consensus:
        if cov_r:
            return a_r
        cov_m, a_m = _observe_segment(mate, ref_pos, length, check_quality, min_bq, readlen)
        return a_m if cov_m else None
    _, a_m = _observe_segment(mate, ref_pos, length, check_quality, min_bq, readlen)
    if a_r is not None and a_m is not None:
        return a_r if a_r == a_m else None
    return a_r if a_r is not None else a_m


def count_unaligned_query_bases(read: Any) -> int:
    """Return ``read.get_reference_positions(full_length=True).count(None)`` from CIGAR tuples."""
    tuples = read.cigartuples
    if not tuples:
        return 0
    total = 0
    for op, length in tuples:
        if op == 1 or op == 4:  # I, S
            total += length
    return total


def query_pos_length(read: Any) -> int:
    """Return ``len(read.get_reference_positions(full_length=True))`` from CIGAR tuples."""
    tuples = read.cigartuples
    if not tuples:
        return 0
    total = 0
    for op, length in tuples:
        if op == 0 or op == 1 or op == 4 or op == 7 or op == 8:  # M, I, S, =, X
            total += length
    return total


def cigar_slice_has_indel(read: Any, start_idx: int, end_idx: int) -> bool:
    """Return True iff expanded CIGAR operations ``[start_idx:end_idx]`` contain ``'I'`` or ``'D'``."""
    tuples = read.cigartuples
    if not tuples or end_idx <= start_idx or end_idx <= 0:
        return False
    s = max(0, start_idx)
    cum = 0
    for op, length in tuples:
        nxt = cum + length
        if nxt > s and cum < end_idx and (op == 1 or op == 2):
            return True
        cum = nxt
        if cum >= end_idx:
            break
    return False


def count_edge_cigar_matches(read: Any, window: int = 10) -> Tuple[int, int]:
    """Count ``'M'``/``'='`` ops in the first ``window`` and last ``window`` expanded CIGAR slots."""
    tuples = read.cigartuples
    if not tuples or window <= 0:
        return (0, 0)
    start_matches = 0
    rem = window
    for op, length in tuples:
        take = length if length < rem else rem
        if op == 0 or op == 7:
            start_matches += take
        rem -= take
        if rem <= 0:
            break

    end_matches = 0
    rem = window
    for op, length in reversed(tuples):
        take = length if length < rem else rem
        if op == 0 or op == 7:
            end_matches += take
        rem -= take
        if rem <= 0:
            break

    return (start_matches, end_matches)


def sv_clipped_at_breakpoint(read: Any, position: int) -> bool:
    """Return True iff ``read`` passes the legacy SV breakpoint soft-clip/insertion check."""
    tuples = read.cigartuples
    if not tuples:
        return False
    rpos = read.reference_start
    if position + 1 < rpos:
        return False
    rend = read.reference_end
    if rend is not None and position - 1 >= rend:
        return False

    qpos = 0
    first_aligned: Optional[int] = None
    last_aligned = -1
    q_exact: Optional[int] = None
    q_minus1: Optional[int] = None
    q_plus1: Optional[int] = None
    p_m1 = position - 1
    p_p1 = position + 1

    for op, length in tuples:
        if op == 0 or op == 7 or op == 8:  # M, =, X
            if length > 0:
                if first_aligned is None:
                    first_aligned = qpos
                last_aligned = qpos + length - 1
                end_rpos = rpos + length
                if q_exact is None and rpos <= position < end_rpos:
                    q_exact = qpos + (position - rpos)
                if q_minus1 is None and rpos <= p_m1 < end_rpos:
                    q_minus1 = qpos + (p_m1 - rpos)
                if q_plus1 is None and rpos <= p_p1 < end_rpos:
                    q_plus1 = qpos + (p_p1 - rpos)
            rpos += length
            qpos += length
        elif op == 1 or op == 4:  # I, S
            qpos += length
        elif op == 2 or op == 3:  # D, N
            rpos += length

    if q_exact is not None:
        region_pos = q_exact
    elif q_minus1 is not None:
        region_pos = q_minus1
    elif q_plus1 is not None:
        region_pos = q_plus1
    else:
        return False

    if region_pos < 2 or region_pos > (qpos - 4):
        return False
    assert first_aligned is not None
    return (first_aligned >= region_pos - 1) or (last_aligned <= region_pos)


class ContigResolver:
    """Resolve query chromosome names ('22' vs 'chr22') against file header contigs."""

    def __init__(
        self, seqnames: Iterable[str], has_header_contigs: bool = True
    ) -> None:
        names = [str(n) for n in seqnames]
        self.seqnames: Tuple[str, ...] = tuple(names)
        self.has_header_contigs: bool = bool(has_header_contigs and len(names) > 0)
        self.exact: FrozenSet[str] = frozenset(names)
        self.by_stripped: Dict[str, str] = {}
        self.by_stripped_lower: Dict[str, str] = {}
        for name in names:
            st = strip_chr(name)
            if st not in self.by_stripped:
                self.by_stripped[st] = name
            st_low = st.lower()
            if st_low not in self.by_stripped_lower:
                self.by_stripped_lower[st_low] = name

    @classmethod
    def from_vcf(cls, vcf: Any, path: Optional[str] = None) -> "ContigResolver":
        seqnames = list(getattr(vcf, "seqnames", None) or [])
        if not seqnames and path:
            if os.path.exists(str(path) + ".tbi") or os.path.exists(str(path) + ".csi"):
                try:
                    with pysam.TabixFile(str(path)) as tbx:
                        seqnames = list(tbx.contigs)
                except Exception:
                    seqnames = []
        return cls(seqnames, has_header_contigs=bool(seqnames))

    @classmethod
    def from_alignment(cls, alignment_file: Any) -> "ContigResolver":
        refs = list(getattr(alignment_file, "references", None) or [])
        return cls(refs, has_header_contigs=bool(refs))

    def resolve(self, chrom: str) -> Optional[str]:
        q = str(chrom)
        if not self.has_header_contigs:
            return q
        if q in self.exact:
            return q
        st = strip_chr(q)
        if st in self.exact:
            return st
        if st in self.by_stripped:
            return self.by_stripped[st]
        st_low = st.lower()
        if st_low in self.by_stripped_lower:
            return self.by_stripped_lower[st_low]
        return None

    def format_tabix_region(
        self, chrom: str, start_1based: int, end_1based: int
    ) -> Optional[str]:
        resolved = self.resolve(chrom)
        if resolved is None:
            return None
        s, e = clamp_tabix_interval(start_1based, end_1based)
        return f"{resolved}:{s}-{e}"


def get_prefix(vcf: Any) -> str:
    """Legacy chromosome prefix helper retained with exact v1.0.3 behavior."""
    chrom_prefix = ""
    for var in vcf:
        if "chr" in var.CHROM.lower():
            chrom_prefix = var.CHROM[:3]
        return chrom_prefix
    return ""


def is_autophaseable(
    denovo: Mapping[str, Any],
    pedigrees: Mapping[str, Any],
    build: str,
    fix_par: bool = True,
) -> bool:
    """Return True iff ``denovo`` is a male X/Y variant outside pseudoautosomal regions.

    With ``fix_par=True`` (default), checks 0-based half-open ``[start, end)``
    overlap against the corrected GRC PAR1/PAR2 tables; any overlap blocks
    autophasing.
    """
    chrom = strip_chr(str(denovo["chrom"])).lower()
    if chrom not in ("x", "y"):
        return False
    if int(pedigrees[denovo["kid"]]["sex"]) != SEX_KEY["male"]:
        return False
    build_str = str(build)
    if build_str not in ("37", "38"):
        return False

    start = int(denovo["start"])
    if not fix_par:
        par1 = _LEGACY_GRCH37_PAR1 if build_str == "37" else _LEGACY_GRCH38_PAR1
        par2 = _LEGACY_GRCH37_PAR2 if build_str == "37" else _LEGACY_GRCH38_PAR2
        return not (
            par1[chrom][0] <= start <= par1[chrom][1]
            or par2[chrom][0] <= start <= par2[chrom][1]
        )

    end = max(start + 1, int(denovo.get("end", start + 1)))
    par1 = grch37_par1 if build_str == "37" else grch38_par1
    par2 = grch37_par2 if build_str == "37" else grch38_par2
    for par in (par1[chrom], par2[chrom]):
        if start < par[1] and end > par[0]:
            return False
    return True


def build_record_key(
    chrom: Any,
    start: Any,
    end: Any,
    kid: Any,
    vartype: Any,
    ref: Optional[str] = None,
    alt: Optional[str] = None,
    fix_refalt: bool = True,
) -> str:
    """Build phased record dictionary key, including ``(ref, alt)`` for VCF inputs."""
    base = f"{chrom}_{start}_{end}_{kid}_{vartype}"
    if fix_refalt and ref is not None and alt is not None:
        return f"{base}_{ref}_{alt}"
    return base


def format_variant_key(denovo: Mapping[str, Any]) -> str:
    """Format a canonical human- and machine-readable DNM variant identifier."""
    chrom = str(denovo.get("chrom", "?"))
    start = denovo.get("start", "?")
    end = denovo.get("end", "?")
    kid = str(denovo.get("kid", "?"))
    vartype = str(denovo.get("vartype", "?"))
    ref = denovo.get("ref")
    alt = denovo.get("alt")
    if ref is not None and alt is not None:
        return (
            f"{chrom}_{start}_{end}_{kid}_{vartype}_{ref}_{alt} "
            f"({chrom}:{start}-{end})"
        )
    return f"{chrom}_{start}_{end}_{kid}_{vartype} ({chrom}:{start}-{end})"


class VariantProcessingError(RuntimeError):
    """Raised when an unexpected exception occurs while processing a DNM variant."""

    def __init__(
        self,
        variant_key: str,
        cause: BaseException,
        stage: str = "",
        cause_type: Optional[str] = None,
    ) -> None:
        self.variant_key = str(variant_key)
        self.cause = cause
        self.stage = str(stage)
        # Class name of the original exception; kept explicitly because a cause
        # that cannot be pickled is replaced when the error crosses processes.
        self.cause_type = str(cause_type or type(cause).__name__)
        stage_part = f" during {self.stage}" if self.stage else ""
        super().__init__(
            f"Failed{stage_part} on variant {self.variant_key}: "
            f"{self.cause_type}: {cause}"
        )

    def __reduce__(self) -> Tuple[Any, Tuple[Any, ...]]:
        cause: BaseException = self.cause
        try:
            pickle.dumps(cause)
        except Exception:
            cause = RuntimeError(str(self.cause))
        return (
            VariantProcessingError,
            (self.variant_key, cause, self.stage, self.cause_type),
        )


class SkipRecorder:
    """Thread-safe structured counter for expected per-variant skip reasons.

    When ``variant_key`` is given, each (reason, variant) pair is counted once, so
    a variant seen by several passes (the SV CNV pass and read pass both run site
    finding) is not double-counted. Reasons carry their pass in the name
    (``*_cnv``, ``*_sv_reads``), so the summary reports distinct variants per
    reason, and a variant may appear under reasons from different passes.
    """

    def __init__(self, keep_events: bool = False) -> None:
        self._lock = threading.Lock()
        self._counts: Dict[str, int] = {}
        self._seen: set = set()
        self._reasons_by_variant: Dict[str, set] = {}
        # With keep_events, every counted record() call is kept as plain data
        # (reason, count, variant_key) so a chunk's skips can be returned to the
        # coordinator (or stored in a shard) and replayed with replay().
        self.events: Optional[List[Tuple[str, int, Optional[str]]]] = (
            [] if keep_events else None
        )

    def record(
        self, reason: str, count: int = 1, variant_key: Optional[str] = None
    ) -> None:
        if count <= 0:
            return
        key = str(reason)
        with self._lock:
            vk: Optional[str] = None
            if variant_key is not None:
                vk = str(variant_key)
                if (key, vk) in self._seen:
                    return
                self._seen.add((key, vk))
                self._reasons_by_variant.setdefault(vk, set()).add(key)
                count = 1
            self._counts[key] = self._counts.get(key, 0) + int(count)
            if self.events is not None:
                self.events.append((key, int(count), vk))

    def replay(self, events: Iterable[Any]) -> None:
        """Record ``(reason, count, variant_key)`` events kept by another recorder."""
        for reason, count, variant_key in events:
            self.record(reason, count=int(count), variant_key=variant_key)

    def has_any(self, variant_key: str, reasons: Iterable[str]) -> bool:
        """True if ``variant_key`` was already recorded under any of ``reasons``."""
        with self._lock:
            got = self._reasons_by_variant.get(str(variant_key))
            return bool(got) and any(r in got for r in reasons)

    @property
    def total(self) -> int:
        with self._lock:
            return sum(self._counts.values())

    def to_dict(self) -> Dict[str, int]:
        with self._lock:
            return {k: self._counts[k] for k in sorted(self._counts)}

    def format_summary(self) -> str:
        items = self.to_dict()
        if not items:
            return ""
        parts = ", ".join(f"{k}={v}" for k, v in items.items())
        return f"Skip summary: {parts}"

    def emit_stderr(self, quiet: bool = False) -> None:
        if quiet:
            return
        msg = self.format_summary()
        if msg:
            print(msg, file=sys.stderr)


def _close_quietly(handle: Any) -> None:
    close_fn = getattr(handle, "close", None)
    if callable(close_fn):
        try:
            close_fn()
        except Exception:
            pass


# Upper bound on open BAM/CRAM, VCF/BCF and FASTA handles held by one WorkerContext.
# Kid-grouped chunks touch one BAM (and one sites handle) at a time, so a small
# LRU keeps the working set open while bounding descriptors on large cohorts.
MAX_OPEN_HANDLES = 8


class WorkerContext:
    """Per-worker handle cache keyed strictly by the configured path string.

    At most ``max_handles`` handles (alignments, VCFs and FASTAs together) stay
    open; opening one more closes the least recently used. Callers re-fetch a
    handle through the context for each variant, so an evicted handle is simply
    reopened on its next use.
    """

    def __init__(self, max_handles: int = MAX_OPEN_HANDLES) -> None:
        self.owner_thread_id: int = threading.get_ident()
        self._closed: bool = False
        self.max_handles: int = max(1, int(max_handles))
        self.evictions: int = 0
        self._alignments: Dict[str, Tuple[Any, ContigResolver]] = {}
        self._vcfs: Dict[
            Tuple[str, Optional[FrozenSet[str]]],
            Tuple[Any, Dict[str, int], ContigResolver],
        ] = {}
        self._fastas: Dict[str, Any] = {}
        # (kind, cache key) in least- to most-recently-used order.
        self._lru: "OrderedDict[Tuple[str, Any], None]" = OrderedDict()

    @property
    def open_handle_count(self) -> int:
        return len(self._alignments) + len(self._vcfs) + len(self._fastas)

    def _store(self, kind: str) -> Dict[Any, Any]:
        if kind == "bam":
            return self._alignments
        if kind == "vcf":
            return self._vcfs
        return self._fastas

    def _touch(self, kind: str, key: Any) -> None:
        """Mark ``key`` most recently used, then close handles over the limit."""
        lru_key = (kind, key)
        if lru_key in self._lru:
            self._lru.move_to_end(lru_key)
        else:
            self._lru[lru_key] = None
        # Entries inserted into the dicts without _touch are counted but never
        # chosen for eviction; the handle just touched is never evicted.
        while self.open_handle_count > self.max_handles and len(self._lru) > 1:
            old_kind, old_key = next(iter(self._lru))
            del self._lru[(old_kind, old_key)]
            entry = self._store(old_kind).pop(old_key, None)
            if entry is None:
                continue
            _close_quietly(entry[0] if isinstance(entry, tuple) else entry)
            self.evictions += 1

    def get_fasta(self, fasta_path: str) -> Any:
        """Cached ``pysam.FastaFile`` for ``fasta_path`` (used only by indel-cigar)."""
        self._check_thread()
        key = str(fasta_path)
        handle = self._fastas.get(key)
        if handle is None:
            handle = pysam.FastaFile(key)
            self._fastas[key] = handle
        self._touch("fasta", key)
        return handle

    def _check_thread(self) -> None:
        if threading.get_ident() != self.owner_thread_id:
            raise RuntimeError(
                "WorkerContext handles must not be shared across threads"
            )

    def __getstate__(self) -> None:
        raise TypeError("WorkerContext handles cannot be pickled")

    def get_alignment_with_resolver(
        self, bam_path: str, cram_ref: Optional[str] = None
    ) -> Tuple[Any, ContigResolver]:
        self._check_thread()
        key = str(bam_path)
        cached = self._alignments.get(key)
        if cached is not None:
            self._touch("bam", key)
            return cached
        if key.endswith("cram"):
            handle = pysam.AlignmentFile(key, "rc", reference_filename=cram_ref)
        else:
            handle = pysam.AlignmentFile(key, "rb")
        resolver = ContigResolver.from_alignment(handle)
        entry = (handle, resolver)
        self._alignments[key] = entry
        self._touch("bam", key)
        return entry

    def get_alignment(
        self, bam_path: str, cram_ref: Optional[str] = None
    ) -> Any:
        handle, _ = self.get_alignment_with_resolver(bam_path, cram_ref=cram_ref)
        return handle

    def get_vcf_with_meta(
        self,
        vcf_path: str,
        samples: Optional[Iterable[str]] = None,
    ) -> Tuple[Any, Dict[str, int], ContigResolver]:
        """Return ``(handle, sample_dict, resolver)`` for ``vcf_path``.

        With ``samples`` the handle may be a cached full or superset handle, so
        its column order can differ from a handle opened elsewhere for the same
        request. Always index genotype arrays through the ``sample_dict``
        returned together with the handle being iterated, never through a map
        from another context.
        """
        self._check_thread()
        path_key = str(vcf_path)
        full_cached = self._vcfs.get((path_key, None))
        if full_cached is not None:
            self._touch("vcf", (path_key, None))
            return full_cached

        if samples is None:
            handle = cyvcf2.VCF(path_key)
            hdr_samples = list(handle.samples)
            sample_dict = {name: idx for idx, name in enumerate(hdr_samples)}
            resolver = ContigResolver.from_vcf(handle, path=path_key)
            entry = (handle, sample_dict, resolver)
            self._vcfs[(path_key, None)] = entry
            self._touch("vcf", (path_key, None))
            return entry

        req_set = frozenset(str(s) for s in samples)
        for (cached_path, attempted_set), entry in list(self._vcfs.items()):
            if (
                cached_path == path_key
                and attempted_set is not None
                and req_set.issubset(attempted_set)
            ):
                self._touch("vcf", (cached_path, attempted_set))
                return entry

        if req_set:
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore",
                    message="not all requested samples found in VCF",
                    category=UserWarning,
                )
                handle = cyvcf2.VCF(path_key, samples=sorted(req_set))
        else:
            handle = cyvcf2.VCF(path_key)
        hdr_samples = list(handle.samples)
        sample_dict = {name: idx for idx, name in enumerate(hdr_samples)}
        resolver = ContigResolver.from_vcf(handle, path=path_key)
        entry = (handle, sample_dict, resolver)
        self._vcfs[(path_key, req_set)] = entry
        self._touch("vcf", (path_key, req_set))
        return entry

    def get_vcf(
        self, vcf_path: str, samples: Optional[Iterable[str]] = None
    ) -> Any:
        handle, _, _ = self.get_vcf_with_meta(vcf_path, samples=samples)
        return handle

    @property
    def cached_alignment_paths(self) -> Tuple[str, ...]:
        return tuple(self._alignments.keys())

    @property
    def cached_vcf_paths(self) -> Tuple[str, ...]:
        return tuple(dict.fromkeys(k[0] for k in self._vcfs.keys()))

    def close(self) -> None:
        self._closed = True
        for handle, _ in self._alignments.values():
            _close_quietly(handle)
        self._alignments.clear()
        for handle, _, _ in self._vcfs.values():
            _close_quietly(handle)
        self._vcfs.clear()
        for handle in self._fastas.values():
            _close_quietly(handle)
        self._fastas.clear()
        self._lru.clear()

    def __enter__(self) -> "WorkerContext":
        return self

    def __exit__(self, *exc: Any) -> None:
        self.close()


class ThreadLocalWorkerPool:
    """Registry of thread-local WorkerContext instances with per-executor reaping."""

    def __init__(self) -> None:
        self._local = threading.local()
        self._lock = threading.Lock()
        self._contexts: List[Tuple[threading.Thread, WorkerContext]] = []

    def get_context(self) -> WorkerContext:
        ctx = getattr(self._local, "ctx", None)
        if ctx is None or ctx._closed:
            ctx = WorkerContext()
            self._local.ctx = ctx
            cur_thread = threading.current_thread()
            with self._lock:
                self._contexts.append((cur_thread, ctx))
        return ctx

    def reap_finished_threads(self) -> int:
        """Close and remove WorkerContexts belonging to threads that have exited."""
        to_close: List[WorkerContext] = []
        with self._lock:
            alive: List[Tuple[threading.Thread, WorkerContext]] = []
            for thread, ctx in self._contexts:
                if thread.is_alive():
                    alive.append((thread, ctx))
                else:
                    to_close.append(ctx)
            self._contexts = alive
        for ctx in to_close:
            ctx.close()
        return len(to_close)

    @contextlib.contextmanager
    def executor_scope(self, max_workers: int) -> Iterator[ThreadPoolExecutor]:
        """Run a ThreadPoolExecutor and close all worker contexts when it shuts down."""
        try:
            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                yield executor
        finally:
            self.reap_finished_threads()

    @property
    def active_context_count(self) -> int:
        with self._lock:
            return len(self._contexts)

    def close_all(self) -> None:
        with self._lock:
            entries = list(self._contexts)
            self._contexts.clear()
        for _, ctx in entries:
            ctx.close()
        if hasattr(self._local, "ctx"):
            delattr(self._local, "ctx")

    def __enter__(self) -> "ThreadLocalWorkerPool":
        return self

    def __exit__(self, *exc: Any) -> None:
        self.close_all()
