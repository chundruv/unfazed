#! /usr/bin/env python
from __future__ import print_function

import bisect
from dataclasses import dataclass
import sys
from typing import Any, Dict, FrozenSet, List, Optional, Tuple

from .utils import (
    DEFAULT_FIXES,
    HET,
    HOM_ALT,
    HOM_REF,
    SEX_KEY,
    SNV_TYPES,
    ContigResolver,
    PhasingConfig,
    SkipRecorder,
    ThreadLocalWorkerPool,
    VariantProcessingError,
    clamp_tabix_interval,
    format_variant_key,
    is_autophaseable,
)

_VALID_GTS = (HOM_REF, HET, HOM_ALT)


def compute_dnm_tabix_windows(
    denovo: Dict[str, Any], extra: int, whole_region: bool, union_windows: bool = False
) -> List[Tuple[int, int]]:
    """Compute 1-based closed tabix windows matching legacy get_position (including :32 quirk).

    ``union_windows`` (sv-site-windows heuristic) always adds the end window, so
    an SV shorter than ``extra`` still gets sites beyond its right breakpoint.
    """
    start = int(denovo["start"])
    end = int(denovo["end"])
    if whole_region:
        return [clamp_tabix_interval(start - extra, end + extra)]
    windows = [clamp_tabix_interval(start - extra, start + extra)]
    if (end - start) > extra or (union_windows and end > start):
        windows.append(clamp_tabix_interval(end - extra, end + extra))
    return windows


def get_position(
    vcf, denovo, extra, whole_region, resolver: Optional[ContigResolver] = None
):
    res = resolver or ContigResolver.from_vcf(vcf)
    resolved = res.resolve(denovo["chrom"])
    if resolved is None:
        return
    for w_start, w_end in compute_dnm_tabix_windows(denovo, extra, whole_region):
        loc = f"{resolved}:{w_start}-{w_end}"
        for variant in vcf(loc):
            yield variant


def is_high_quality_site(
    i, ref_depths, alt_depths, genotypes, gt_quals, config: PhasingConfig
):
    """Check if the potential informative site is high quality, guarding cyvcf2 sentinels."""
    gt = genotypes[i]
    if gt == HOM_REF:
        min_ab, max_ab = config.ab_homref
    elif gt == HOM_ALT:
        min_ab, max_ab = config.ab_homalt
    elif gt == HET:
        min_ab, max_ab = config.ab_het
    else:
        return False

    gq = gt_quals[i]
    if gq is None or gq < 0 or gq < config.min_gt_qual:
        return False

    rd = int(ref_depths[i])
    ad = int(alt_depths[i])
    if rd < 0 or ad < 0:
        return False
    tot = rd + ad
    if tot <= 0 or tot < config.min_depth:
        return False

    allele_bal = float(ad / float(tot))
    if min_ab <= allele_bal <= max_ab:
        return True
    return False


def get_kid_allele(
    denovo,
    genotypes,
    ref_depths,
    alt_depths,
    kid_idx,
    dad_idx,
    mom_idx,
    config: PhasingConfig,
    gt_quals=None,
):
    kid_rd = int(ref_depths[kid_idx])
    kid_ad = int(alt_depths[kid_idx])
    if kid_rd < 0 or kid_ad < 0:
        return None
    kid_tot = kid_rd + kid_ad

    # cnv-kid-quality: the kid's genotype must be confident (GQ >= min_gt_qual) at
    # CNV sites, and for DEL its allele balance must fit the called homozygote.
    kid_quality = config.heuristic_enabled("cnv-kid-quality")
    if kid_quality and denovo["vartype"] in ("DEL", "DUP"):
        gq = gt_quals[kid_idx] if gt_quals is not None else None
        if gq is None or gq < 0 or gq < config.min_gt_qual:
            return None

    if (denovo["vartype"] == "DEL") and kid_tot > 4:
        if kid_quality:
            ab = kid_ad / float(kid_tot)
            lo, hi = (
                config.ab_homalt if genotypes[kid_idx] == HOM_ALT else config.ab_homref
            )
            if genotypes[kid_idx] in (HOM_ALT, HOM_REF) and not (lo <= ab <= hi):
                return None
        if genotypes[kid_idx] == HOM_ALT:
            return "ref_parent"
        elif genotypes[kid_idx] == HOM_REF:
            return "alt_parent"
        return None
    elif (
        (denovo["vartype"] == "DUP")
        and (kid_rd > 2)
        and (kid_ad > 2)
        and kid_tot > config.min_depth
    ):
        if genotypes[kid_idx] == HET:
            kid_alt_allele_bal = kid_ad / float(kid_tot)
            if config.fix_enabled("fix-dup-check"):
                parent_gts = {genotypes[dad_idx], genotypes[mom_idx]}
                if parent_gts == {HOM_REF, HOM_ALT}:
                    if kid_alt_allele_bal >= 0.67:
                        return "alt_parent"
                    elif kid_alt_allele_bal <= 0.33:
                        return "ref_parent"
                    return None
                elif parent_gts == {HET, HOM_REF}:
                    if kid_alt_allele_bal >= 0.67:
                        return "alt_parent"
                    return None
                elif parent_gts == {HET, HOM_ALT}:
                    if kid_alt_allele_bal <= 0.33:
                        return "ref_parent"
                    return None
                return None

            dad_rd = int(ref_depths[dad_idx])
            dad_ad = int(alt_depths[dad_idx])
            mom_rd = int(ref_depths[mom_idx])
            mom_ad = int(alt_depths[mom_idx])
            dad_tot = dad_rd + dad_ad
            mom_tot = mom_rd + mom_ad
            if (
                dad_rd < 0
                or dad_ad < 0
                or mom_rd < 0
                or mom_ad < 0
                or dad_tot <= 0
                or mom_tot <= 0
            ):
                return None

            dad_alt_allele_bal = dad_ad / float(dad_tot)
            mom_alt_allele_bal = mom_ad / float(mom_tot)
            if (
                ((dad_alt_allele_bal + mom_alt_allele_bal) < 1)
                and (kid_alt_allele_bal > 0.5)
                or ((dad_alt_allele_bal + mom_alt_allele_bal) > 1)
                and (kid_alt_allele_bal < 0.5)
            ):
                return None

            if kid_alt_allele_bal >= 0.67:
                return "alt_parent"
            elif kid_alt_allele_bal <= 0.33:
                return "ref_parent"
            return None
        return None
    return None


def autophaseable(
    denovo, pedigrees, build, config: Optional[PhasingConfig] = None
):
    """
    variants in males on the X or Y chromosome and not in the
    pseudoautosomal regions can be automatically phased to the
    dad (if Y) or mom (if x)
    """
    fix_par = (
        config.fix_enabled("fix-par")
        if config is not None
        else DEFAULT_FIXES["fix-par"]
    )
    return is_autophaseable(denovo, pedigrees, build, fix_par=fix_par)


def _build_site_config(
    vcf_name,
    search_dist,
    threads,
    build,
    multithread_proc_min,
    quiet_mode,
    ab_homref,
    ab_homalt,
    ab_het,
    min_gt_qual,
    min_depth,
) -> PhasingConfig:
    return PhasingConfig(
        sites=str(vcf_name),
        search_dist=int(search_dist),
        threads=int(threads),
        build=str(build),
        multiread_proc_min=int(multithread_proc_min),
        quiet=bool(quiet_mode),
        ab_homref=ab_homref,
        ab_homalt=ab_homalt,
        ab_het=ab_het,
        min_gt_qual=int(min_gt_qual),
        min_depth=int(min_depth),
    )


@dataclass(frozen=True)
class _DnmTarget:
    """One DNM's sweep target.

    Carries sample *names*, never column indices: each worker resolves indices
    against the sample map of the handle it actually iterates, because a cached
    superset handle and a freshly opened subset handle order columns differently.
    """

    idx: int
    denovo: Dict[str, Any]
    variant_key: str
    start: int
    end: int
    exclude_self_span: bool
    has_vartype: bool
    vartype: str
    kid_id: str
    dad_id: str
    mom_id: str
    legacy_male_x_skip: bool
    # sv-site-windows: DEL read-backed pass drops sites strictly inside (start, end).
    exclude_interior: bool = False


# Skip reasons recorded by the site finder itself. Phasers do not add a
# "no informative sites" reason on top of these for the same variant.
SITE_FINDING_SKIP_REASONS = frozenset(
    {"missing_sample_in_sites", "unresolvable_sites_contig"}
)


@dataclass(frozen=True)
class _MergedCluster:
    region_str: str
    starts: Tuple[int, ...]
    ends: Tuple[int, ...]
    prefix_max_end: Tuple[int, ...]
    targets: Tuple[_DnmTarget, ...]


def _assign_mendelian_parents(
    dad_gt: int, mom_gt: int, dad_id: str, mom_id: str
) -> Optional[Tuple[str, str]]:
    if dad_gt in (HET, HOM_ALT) and mom_gt == HOM_REF:
        return (dad_id, mom_id)
    if mom_gt in (HET, HOM_ALT) and dad_gt == HOM_REF:
        return (mom_id, dad_id)
    if mom_gt == HET and dad_gt == HOM_ALT:
        return (dad_id, mom_id)
    if dad_gt == HET and mom_gt == HOM_ALT:
        return (mom_id, dad_id)
    return None


def _sweep_cluster_batch(
    sites_path: str,
    samples_arg: Optional[FrozenSet[str]],
    clusters: List[_MergedCluster],
    whole_region: bool,
    cfg: PhasingConfig,
    pool: ThreadLocalWorkerPool,
) -> Tuple[Dict[int, List[Dict[str, Any]]], Dict[int, List[Dict[str, Any]]]]:
    vcf_handle, sample_dict, _ = pool.get_context().get_vcf_with_meta(
        sites_path, samples=samples_arg
    )
    batch_cands: Dict[int, List[Dict[str, Any]]] = {}
    batch_hets: Dict[int, List[Dict[str, Any]]] = {}
    het_kid_quality = cfg.heuristic_enabled("het-site-kid-quality")
    mendelian_het_filter = cfg.heuristic_enabled("template-chaining")
    # (kid, dad, mom) column indices in THIS handle, resolved once per target.
    trio_idx: Dict[int, Tuple[int, int, int]] = {}

    def _indices(tgt: _DnmTarget) -> Tuple[int, int, int]:
        cached = trio_idx.get(tgt.idx)
        if cached is None:
            missing = [
                s for s in (tgt.kid_id, tgt.dad_id, tgt.mom_id) if s not in sample_dict
            ]
            if missing:
                raise RuntimeError(
                    f"sites handle lacks trio sample(s) {missing} that were present "
                    "when targets were built"
                )
            cached = (
                sample_dict[tgt.kid_id],
                sample_dict[tgt.dad_id],
                sample_dict[tgt.mom_id],
            )
            trio_idx[tgt.idx] = cached
        return cached

    for cluster in clusters:
        active_key = cluster.targets[0].variant_key
        try:
            starts = cluster.starts
            ends = cluster.ends
            prefix_max_end = cluster.prefix_max_end
            targets = cluster.targets

            for variant in vcf_handle(cluster.region_str):
                active_key = targets[0].variant_key
                alts = variant.ALT
                if (
                    len(alts) != 1
                    or len(variant.REF) > 1
                    or ("*" in alts or len(alts[0]) > 1)
                ):
                    continue

                pos1 = variant.POS
                hi = bisect.bisect_right(starts, pos1)
                if hi <= 0:
                    continue

                pos0 = variant.start
                v_chrom = variant.CHROM
                matched_targets: List[_DnmTarget] = []
                for j in range(hi - 1, -1, -1):
                    if prefix_max_end[j] < pos1:
                        break
                    if ends[j] >= pos1:
                        tgt = targets[j]
                        if v_chrom == "X" and tgt.legacy_male_x_skip:
                            continue
                        if tgt.exclude_self_span and (tgt.start <= pos0 < tgt.end):
                            continue
                        if tgt.exclude_interior and (tgt.start < pos0 < tgt.end):
                            continue
                        matched_targets.append(tgt)

                if not matched_targets:
                    continue

                # Decode GT first; decode AD and GQ only if at least one DNM is GT-eligible.
                genotypes = variant.gt_types
                eligible: List[
                    Tuple[_DnmTarget, Tuple[int, int, int], int, int, int, bool, bool]
                ] = []
                for tgt in matched_targets:
                    active_key = tgt.variant_key
                    t_idx = _indices(tgt)
                    kid_gt = genotypes[t_idx[0]]
                    dad_gt = genotypes[t_idx[1]]
                    mom_gt = genotypes[t_idx[2]]
                    parents_valid = dad_gt in _VALID_GTS and mom_gt in _VALID_GTS
                    if not parents_valid:
                        # het-site-kid-quality: bridge-only het sites no longer
                        # need parental genotypes; candidates still do.
                        if het_kid_quality and kid_gt == HET:
                            eligible.append(
                                (tgt, t_idx, kid_gt, dad_gt, mom_gt, True, False)
                            )
                        continue

                    want_het = kid_gt == HET
                    if (
                        want_het
                        and mendelian_het_filter
                        and dad_gt == mom_gt
                        and dad_gt in (HOM_REF, HOM_ALT)
                    ):
                        # template-chaining: a HET kid of two identical homozygous
                        # parents violates Mendelian inheritance; not a bridge site.
                        want_het = False
                    if dad_gt != mom_gt:
                        if whole_region and tgt.has_vartype:
                            want_cand = (
                                tgt.vartype == "DEL" and kid_gt in (HOM_ALT, HOM_REF)
                            ) or (tgt.vartype == "DUP" and kid_gt == HET)
                        else:
                            want_cand = kid_gt == HET
                    else:
                        want_cand = False

                    if want_cand and kid_gt in (HOM_ALT, HOM_REF):
                        if (dad_gt == HET or mom_gt == HET) and (
                            dad_gt == kid_gt or mom_gt == kid_gt
                        ):
                            want_cand = False

                    if want_het or want_cand:
                        eligible.append(
                            (tgt, t_idx, kid_gt, dad_gt, mom_gt, want_het, want_cand)
                        )

                if not eligible:
                    continue

                ref_depths = variant.gt_ref_depths
                alt_depths = variant.gt_alt_depths
                gt_quals = variant.gt_quals
                ref_allele = variant.REF
                alt_allele = alts[0]

                for (
                    tgt,
                    (kid_idx, dad_idx, mom_idx),
                    kid_gt,
                    dad_gt,
                    mom_gt,
                    want_het,
                    want_cand,
                ) in eligible:
                    active_key = tgt.variant_key
                    if het_kid_quality:
                        if want_het and is_high_quality_site(
                            kid_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                        ):
                            batch_hets.setdefault(tgt.idx, []).append(
                                {
                                    "pos": pos0,
                                    "ref_allele": ref_allele,
                                    "alt_allele": alt_allele,
                                }
                            )
                        if not want_cand:
                            continue
                        want_het = False
                    if not (
                        is_high_quality_site(
                            dad_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                        )
                        and is_high_quality_site(
                            mom_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                        )
                    ):
                        continue

                    if want_het:
                        batch_hets.setdefault(tgt.idx, []).append(
                            {
                                "pos": pos0,
                                "ref_allele": ref_allele,
                                "alt_allele": alt_allele,
                            }
                        )

                    if want_cand:
                        if whole_region and tgt.has_vartype:
                            kid_allele = get_kid_allele(
                                tgt.denovo,
                                genotypes,
                                ref_depths,
                                alt_depths,
                                kid_idx,
                                dad_idx,
                                mom_idx,
                                cfg,
                                gt_quals=gt_quals,
                            )
                            if not kid_allele:
                                continue
                        else:
                            if not is_high_quality_site(
                                kid_idx,
                                ref_depths,
                                alt_depths,
                                genotypes,
                                gt_quals,
                                cfg,
                            ):
                                continue
                            kid_allele = None

                        parents = _assign_mendelian_parents(
                            dad_gt, mom_gt, tgt.dad_id, tgt.mom_id
                        )
                        if parents is None:
                            continue
                        alt_parent, ref_parent = parents
                        cand: Dict[str, Any] = {
                            "pos": pos0,
                            "ref_allele": ref_allele,
                            "alt_allele": alt_allele,
                        }
                        if whole_region and tgt.has_vartype:
                            cand["kid_allele"] = kid_allele
                        cand["alt_parent"] = alt_parent
                        cand["ref_parent"] = ref_parent
                        batch_cands.setdefault(tgt.idx, []).append(cand)
        except VariantProcessingError:
            raise
        except Exception as exc:
            raise VariantProcessingError(
                active_key, exc, stage="site_finding"
            ) from exc

    return batch_cands, batch_hets


def _dedup_and_sort_sites(sites: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Drop repeats of the same record, keep distinct records at one POS, sort by pos.

    The key is (pos, ref, alt), so decomposed records at the same POS with
    different ALTs (e.g. ``bcftools norm -m-`` output) are all kept, as in
    v1.0.3. Each target's overlapping windows are merged before the sweep, so a
    record is normally emitted once per target; the dedup is a guard. (v1.0.3
    emitted a record twice when an SV's start and end windows overlapped; those
    exact repeats only duplicated evidence that is later collapsed by position.)
    The stable sort keeps VCF order among records at the same POS.
    """
    seen = set()
    unique: List[Dict[str, Any]] = []
    for site in sites:
        key = (site["pos"], site["ref_allele"], site["alt_allele"])
        if key not in seen:
            seen.add(key)
            unique.append(site)
    unique.sort(key=lambda x: x["pos"])
    return unique


def _sweep_informative_sites(
    dnms,
    pedigrees,
    sites_path: str,
    eff_search_dist: int,
    whole_region: bool,
    cfg: PhasingConfig,
    pool: ThreadLocalWorkerPool,
    skip_recorder: Optional[SkipRecorder] = None,
    use_sample_subset: bool = True,
    vcf_samples: Optional[FrozenSet[str]] = None,
):
    if not dnms:
        return []

    out_dnms: List[Dict[str, Any]] = []
    non_auto_indices: List[int] = []
    needed_samples = set()

    for idx, orig_dnm in enumerate(dnms):
        denovo = dict(orig_dnm)
        # Always allocate fresh per-pass site lists instead of mutating prior passes.
        denovo.pop("candidate_sites", None)
        denovo.pop("het_sites", None)
        out_dnms.append(denovo)

        vkey = format_variant_key(denovo)
        try:
            if autophaseable(denovo, pedigrees, cfg.build, config=cfg):
                continue
            kid_id = denovo["kid"]
            dad_id = pedigrees[kid_id]["dad"]
            mom_id = pedigrees[kid_id]["mom"]
        except Exception as exc:
            raise VariantProcessingError(vkey, exc, stage="site_finding") from exc

        needed_samples.update((kid_id, dad_id, mom_id))
        non_auto_indices.append(idx)

    if not non_auto_indices:
        if isinstance(dnms, list):
            dnms[:] = out_dnms
        return out_dnms

    # vcf_samples (kid-grouped chunks): the run-wide sample set, so every chunk
    # a worker sweeps reuses one sites handle instead of opening one per trio.
    # Genotypes are always indexed through the handle's own sample_dict.
    samples_arg: Optional[FrozenSet[str]] = (
        frozenset(needed_samples | set(vcf_samples or ()))
        if use_sample_subset
        else None
    )
    # Used only for sample presence and contig resolution. Column indices are
    # resolved per worker handle in _sweep_cluster_batch (this handle may be a
    # cached superset whose columns differ from a worker's freshly opened subset).
    _, sample_dict, resolver = pool.get_context().get_vcf_with_meta(
        sites_path, samples=samples_arg
    )

    intervals_by_chrom: Dict[str, List[Tuple[int, int, _DnmTarget]]] = {}
    initialized_indices: List[int] = []

    for idx in non_auto_indices:
        denovo = out_dnms[idx]
        vkey = format_variant_key(denovo)
        try:
            kid_id = denovo["kid"]
            dad_id = pedigrees[kid_id]["dad"]
            mom_id = pedigrees[kid_id]["mom"]
            if (
                kid_id not in sample_dict
                or dad_id not in sample_dict
                or mom_id not in sample_dict
            ):
                if skip_recorder is not None:
                    skip_recorder.record("missing_sample_in_sites", variant_key=vkey)
                continue

            denovo["candidate_sites"] = []
            denovo["het_sites"] = []
            initialized_indices.append(idx)

            resolved_chrom = resolver.resolve(denovo["chrom"])
            if resolved_chrom is None:
                if skip_recorder is not None:
                    skip_recorder.record("unresolvable_sites_contig", variant_key=vkey)
                continue

            vt_up = str(denovo.get("vartype", "")).upper()
            sv_windows = cfg.heuristic_enabled("sv-site-windows") and (
                "vartype" in denovo and vt_up not in SNV_TYPES
            )
            raw_ivs = compute_dnm_tabix_windows(
                denovo, eff_search_dist, whole_region, union_windows=sv_windows
            )
            if len(raw_ivs) == 2 and raw_ivs[1][0] <= raw_ivs[0][1]:
                dnm_ivs = [(raw_ivs[0][0], max(raw_ivs[0][1], raw_ivs[1][1]))]
            else:
                dnm_ivs = raw_ivs

            start0 = int(denovo["start"])
            end0 = int(denovo["end"])
            has_vt = "vartype" in denovo
            vt_str = str(denovo.get("vartype", ""))
            if cfg.fix_enabled("fix-refalt") and (
                not has_vt or vt_str.upper() in SNV_TYPES
            ):
                exclude_self = True
            else:
                exclude_self = (end0 - start0) < 20
            tgt = _DnmTarget(
                idx=idx,
                denovo=denovo,
                variant_key=vkey,
                start=start0,
                end=end0,
                exclude_self_span=exclude_self,
                has_vartype=has_vt,
                vartype=vt_str,
                kid_id=kid_id,
                dad_id=dad_id,
                mom_id=mom_id,
                legacy_male_x_skip=(
                    (not cfg.fix_enabled("fix-io-gt"))
                    and (pedigrees[kid_id]["sex"] == SEX_KEY["male"])
                ),
                # Read pass only: the CNV (whole-region) pass needs interior sites.
                exclude_interior=(
                    sv_windows and not whole_region and vt_str.upper() == "DEL"
                ),
            )
            chrom_list = intervals_by_chrom.setdefault(resolved_chrom, [])
            for w_start, w_end in dnm_ivs:
                chrom_list.append((w_start, w_end, tgt))
        except VariantProcessingError:
            raise
        except Exception as exc:
            raise VariantProcessingError(vkey, exc, stage="site_finding") from exc

    clusters: List[_MergedCluster] = []
    for resolved_chrom in sorted(intervals_by_chrom):
        ivs = sorted(
            intervals_by_chrom[resolved_chrom],
            key=lambda item: (item[0], item[1], item[2].idx),
        )
        cur_group = [ivs[0]]
        cur_start, cur_end = ivs[0][0], ivs[0][1]
        for iv in ivs[1:]:
            if iv[0] <= cur_end + 1:
                if iv[1] > cur_end:
                    cur_end = iv[1]
                cur_group.append(iv)
            else:
                starts = tuple(x[0] for x in cur_group)
                ends = tuple(x[1] for x in cur_group)
                pref: List[int] = []
                run_max = -1
                for e in ends:
                    if e > run_max:
                        run_max = e
                    pref.append(run_max)
                clusters.append(
                    _MergedCluster(
                        region_str=f"{resolved_chrom}:{cur_start}-{cur_end}",
                        starts=starts,
                        ends=ends,
                        prefix_max_end=tuple(pref),
                        targets=tuple(x[2] for x in cur_group),
                    )
                )
                cur_group = [iv]
                cur_start, cur_end = iv[0], iv[1]

        starts = tuple(x[0] for x in cur_group)
        ends = tuple(x[1] for x in cur_group)
        pref = []
        run_max = -1
        for e in ends:
            if e > run_max:
                run_max = e
            pref.append(run_max)
        clusters.append(
            _MergedCluster(
                region_str=f"{resolved_chrom}:{cur_start}-{cur_end}",
                starts=starts,
                ends=ends,
                prefix_max_end=tuple(pref),
                targets=tuple(x[2] for x in cur_group),
            )
        )

    merged_cands: Dict[int, List[Dict[str, Any]]] = {}
    merged_hets: Dict[int, List[Dict[str, Any]]] = {}

    if clusters:
        n_workers = min(max(1, int(cfg.threads)), len(clusters))
        if n_workers > 1:
            # Partition clusters deterministically into n_workers contiguous batches
            batches: List[List[_MergedCluster]] = []
            total = len(clusters)
            for w in range(n_workers):
                lo = (w * total) // n_workers
                hi = ((w + 1) * total) // n_workers
                if lo < hi:
                    batches.append(clusters[lo:hi])
            with pool.executor_scope(len(batches)) as executor:
                futures = [
                    executor.submit(
                        _sweep_cluster_batch,
                        sites_path,
                        samples_arg,
                        batch,
                        whole_region,
                        cfg,
                        pool,
                    )
                    for batch in batches
                ]
                for fut in futures:
                    b_cands, b_hets = fut.result()
                    for d_idx, c_list in b_cands.items():
                        merged_cands.setdefault(d_idx, []).extend(c_list)
                    for d_idx, h_list in b_hets.items():
                        merged_hets.setdefault(d_idx, []).extend(h_list)
        else:
            merged_cands, merged_hets = _sweep_cluster_batch(
                sites_path,
                samples_arg,
                clusters,
                whole_region,
                cfg,
                pool,
            )

    for idx in initialized_indices:
        out_dnms[idx]["candidate_sites"] = _dedup_and_sort_sites(
            merged_cands.get(idx, [])
        )
        out_dnms[idx]["het_sites"] = _dedup_and_sort_sites(merged_hets.get(idx, []))

    if isinstance(dnms, list):
        dnms[:] = out_dnms
    return out_dnms


def find(
    dnms,
    pedigrees,
    vcf_name,
    search_dist,
    threads,
    build,
    multithread_proc_min,
    quiet_mode,
    ab_homref,
    ab_homalt,
    ab_het,
    min_gt_qual,
    min_depth,
    whole_region=True,
    config: Optional[PhasingConfig] = None,
    worker_pool: Optional[ThreadLocalWorkerPool] = None,
    skip_recorder: Optional[SkipRecorder] = None,
    use_sample_subset: bool = True,
    vcf_samples: Optional[FrozenSet[str]] = None,
):
    """
    Unified interval-merged site-finding sweep.
    --multiread-proc-min is retained as a no-op for CLI/API compatibility (C1).
    ``vcf_samples`` widens the sites-handle sample subset (see the sweep).
    """
    cfg = config or _build_site_config(
        vcf_name=vcf_name,
        search_dist=search_dist,
        threads=threads,
        build=build,
        multithread_proc_min=multithread_proc_min,
        quiet_mode=quiet_mode,
        ab_homref=ab_homref,
        ab_homalt=ab_homalt,
        ab_het=ab_het,
        min_gt_qual=min_gt_qual,
        min_depth=min_depth,
    )
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    sites_path = cfg.sites or str(vcf_name)
    eff_search_dist = (
        int(search_dist)
        if config is None
        else (
            int(search_dist)
            if whole_region and int(search_dist) == 0
            else cfg.search_dist
        )
    )
    try:
        return _sweep_informative_sites(
            dnms=dnms,
            pedigrees=pedigrees,
            sites_path=sites_path,
            eff_search_dist=eff_search_dist,
            whole_region=whole_region,
            cfg=cfg,
            pool=pool,
            skip_recorder=skip_recorder,
            use_sample_subset=use_sample_subset,
            vcf_samples=vcf_samples,
        )
    finally:
        if owns_pool:
            pool.close_all()


def find_many(
    dnms,
    pedigrees,
    vcf_name,
    search_dist,
    threads,
    build,
    whole_region=True,
    config: Optional[PhasingConfig] = None,
    worker_pool: Optional[ThreadLocalWorkerPool] = None,
    skip_recorder: Optional[SkipRecorder] = None,
    use_sample_subset: bool = True,
):
    """Unified site-finding entry point retained for API compatibility with find()."""
    cfg = config or PhasingConfig(
        sites=str(vcf_name),
        search_dist=int(search_dist),
        threads=int(threads),
        build=str(build),
    )
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    sites_path = cfg.sites or str(vcf_name)
    eff_search_dist = (
        int(search_dist)
        if config is None
        else (
            int(search_dist)
            if whole_region and int(search_dist) == 0
            else cfg.search_dist
        )
    )
    try:
        return _sweep_informative_sites(
            dnms=dnms,
            pedigrees=pedigrees,
            sites_path=sites_path,
            eff_search_dist=eff_search_dist,
            whole_region=whole_region,
            cfg=cfg,
            pool=pool,
            skip_recorder=skip_recorder,
            use_sample_subset=use_sample_subset,
        )
    finally:
        if owns_pool:
            pool.close_all()


if __name__ == "__main__":
    sys.exit("Import this as a module")
