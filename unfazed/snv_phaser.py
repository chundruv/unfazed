#! /usr/bin/env python
from __future__ import print_function

import sys
from typing import Dict, FrozenSet, Optional

from . import read_collector
from .informative_site_finder import SITE_FINDING_SKIP_REASONS, autophaseable, find
from .read_collector import bam_has_contig, collect_reads_snv
from .site_searcher import (
    match_informative_sites,
    phase_matches_by_template,
    template_site_mode,
)
from .utils import (
    DEFAULT_FIXES,
    HET,
    HOM_ALT,
    ContigResolver,
    PhasingConfig,
    SkipRecorder,
    ThreadLocalWorkerPool,
    VariantProcessingError,
    build_record_key,
    format_variant_key,
    is_autophaseable,
    ref_to_query_pos,
    sort_site_strings,
)


def phase_by_reads(matches, config: Optional[PhasingConfig] = None, reads=None):
    """Credit each informative-site observation to a parent.

    With site-base-quality, overlapping-pairs or multisnp-allele-check on, sites
    are read per template via ``observe_base`` (``phase_matches_by_template``);
    otherwise each segment's raw aligned base is used, as in v1.0.3.
    """
    if template_site_mode(config):
        return phase_matches_by_template(matches, config, reads)
    origin_parent_data = {}

    for ref_alt in matches:
        for match_info in matches[ref_alt]:
            read = match_info["read"]
            for match in match_info["matches"]:
                if len(origin_parent_data) == 0:
                    origin_parent_data[match["ref_parent"]] = []
                    origin_parent_data[match["alt_parent"]] = []
                read_pos = ref_to_query_pos(read, match["pos"])
                if read_pos is None:
                    continue
                kid_allele = read.query_sequence[read_pos]

                read_origin = ""
                if kid_allele == match["ref_allele"]:
                    read_origin = "ref_parent"
                elif kid_allele == match["alt_allele"]:
                    read_origin = "alt_parent"
                else:
                    continue

                if read_origin == "ref_parent":
                    if ref_alt == "ref":
                        origin_parent_data[match["alt_parent"]].append(
                            [read, match["pos"]]
                        )
                    else:
                        origin_parent_data[match["ref_parent"]].append(
                            [read, match["pos"]]
                        )
                else:
                    if ref_alt == "ref":
                        origin_parent_data[match["ref_parent"]].append(
                            [read, match["pos"]]
                        )
                    else:
                        origin_parent_data[match["alt_parent"]].append(
                            [read, match["pos"]]
                        )
    return origin_parent_data


def get_refalt(
    chrom,
    pos,
    vcf_filehandle,
    kid_idx,
    resolver: Optional[ContigResolver] = None,
    fix_refalt: Optional[bool] = None,
):
    use_fix = DEFAULT_FIXES["fix-refalt"] if fix_refalt is None else bool(fix_refalt)
    res = resolver or ContigResolver.from_vcf(vcf_filehandle)

    if not use_fix:
        alts = []
        ref = None
        region = res.format_tabix_region(chrom, int(pos), int(pos) + 1)
        if region is None:
            return ref, alts
        for variant in vcf_filehandle(region):
            if ref is None:
                ref = variant.REF
            for alt in variant.ALT:
                alts.append(alt)
        return ref, alts

    start0 = int(pos)
    pos1 = start0 + 1
    region = res.format_tabix_region(chrom, pos1, pos1)
    if region is None:
        return None, []

    usable = []
    for variant in vcf_filehandle(region):
        if int(variant.start) != start0:
            continue
        kid_gt = int(variant.gt_types[kid_idx])
        if kid_gt not in (HET, HOM_ALT):
            continue
        raw_alts = [str(a) for a in (variant.ALT or [])]
        if len(raw_alts) > 1:
            return str(variant.REF), raw_alts
        if len(raw_alts) == 1 and raw_alts[0] != "*":
            usable.append((str(variant.REF), raw_alts[0]))

    if not usable:
        return None, []
    if len(usable) > 1:
        return usable[0][0], [u[1] for u in usable]
    return usable[0][0], [usable[0][1]]


def _phase_one_snv(
    denovo,
    vcf,
    dad_id,
    mom_id,
    config: PhasingConfig,
    concordant_upper_lens: Dict[str, float],
    worker_pool: ThreadLocalWorkerPool,
    skip_recorder: Optional[SkipRecorder] = None,
    active_samples: Optional[FrozenSet[str]] = None,
):
    vkey = format_variant_key(denovo)
    try:
        ctx = worker_pool.get_context()
        fix_refalt = config.fix_enabled("fix-refalt")

        region = {
            "chrom": denovo["chrom"],
            "start": denovo["start"],
            "end": denovo["end"],
        }

        if fix_refalt and denovo.get("ref") is not None and (
            denovo.get("alt") is not None or "alts" in denovo
        ):
            raw_alts = (
                list(denovo["alts"])
                if "alts" in denovo and denovo["alts"] is not None
                else ([str(denovo["alt"])] if denovo.get("alt") else [])
            )
            if len(raw_alts) > 1:
                if skip_recorder is not None:
                    skip_recorder.record("multiallelic_dnm_genotype", variant_key=vkey)
                return None
            if len(raw_alts) < 1 or raw_alts[0] == "*":
                if skip_recorder is not None:
                    skip_recorder.record("no_usable_dnm_genotype", variant_key=vkey)
                return None
            ref = str(denovo["ref"])
            alt = str(raw_alts[0])
        else:
            req_samples = (
                active_samples
                if active_samples is not None
                else frozenset((denovo["kid"],))
            )
            vcf_filehandle, sample_dict, resolver = ctx.get_vcf_with_meta(
                vcf, samples=req_samples
            )
            if denovo["kid"] not in sample_dict:
                if skip_recorder is not None:
                    skip_recorder.record("missing_sample_in_sites", variant_key=vkey)
                return None
            ref, alts = get_refalt(
                region["chrom"],
                region["start"],
                vcf_filehandle,
                sample_dict[denovo["kid"]],
                resolver=resolver,
                fix_refalt=fix_refalt,
            )
            if len(alts) < 1:
                if skip_recorder is not None:
                    skip_recorder.record("no_usable_dnm_genotype", variant_key=vkey)
                return None
            elif len(alts) > 1:
                if skip_recorder is not None:
                    skip_recorder.record("multiallelic_dnm_genotype", variant_key=vkey)
                return None
            alt = alts[0]

        informative_sites = denovo["candidate_sites"]
        bam_path = denovo["bam"]
        if not bam_has_contig(ctx, bam_path, denovo["cram_ref"], region["chrom"]):
            if skip_recorder is not None:
                skip_recorder.record("unresolvable_bam_contig", variant_key=vkey)
            return None
        concordant_upper_len = concordant_upper_lens.get(bam_path)

        dnm_reads, concordant_upper_len = collect_reads_snv(
            bam_path,
            region,
            denovo["het_sites"],
            ref,
            alt,
            denovo["cram_ref"],
            config.no_extended,
            concordant_upper_len,
            config.insert_size_max_sample,
            config.stdevs,
            config.min_map_qual,
            config.min_gt_qual,
            config.readlen,
            config.split_error_margin,
            config=config,
            ctx=ctx,
        )

        matches = match_informative_sites(dnm_reads, informative_sites, config=config)

        if len(matches["alt"]) <= 0 and len(matches["ref"]) <= 0:
            if skip_recorder is not None:
                skip_recorder.record("no_overlapping_reads", variant_key=vkey)
            return None

        counts = phase_by_reads(matches, config=config, reads=dnm_reads)
        if dad_id in counts:
            dad_informative_sites = sort_site_strings(
                {str(c[1]) for c in counts[dad_id]}
            )
            dad_reads = sorted({c[0].query_name for c in counts[dad_id]})
        else:
            dad_informative_sites = []
            dad_reads = []

        if mom_id in counts:
            mom_informative_sites = sort_site_strings(
                {str(c[1]) for c in counts[mom_id]}
            )
            mom_reads = sorted({c[0].query_name for c in counts[mom_id]})
        else:
            mom_informative_sites = []
            mom_reads = []

        record = {
            "region": region,
            "vartype": denovo["vartype"],
            "kid": denovo["kid"],
            "dad": dad_id,
            "mom": mom_id,
            "dad_sites": dad_informative_sites,
            "mom_sites": mom_informative_sites,
            "evidence_type": "readbacked",
            "dad_reads": dad_reads,
            "mom_reads": mom_reads,
            "cnv_dad_sites": "",
            "cnv_mom_sites": "",
            "cnv_evidence_type": "",
        }
        rec_key = build_record_key(
            region["chrom"],
            region["start"],
            region["end"],
            denovo["kid"],
            denovo["vartype"],
            ref=denovo.get("ref"),
            alt=denovo.get("alt"),
            fix_refalt=fix_refalt,
        )
        return rec_key, record
    except VariantProcessingError:
        raise
    except Exception as exc:
        raise VariantProcessingError(vkey, exc, stage="snv_read_phasing") from exc


def multithread_read_phasing(
    denovo,
    records,
    vcf,
    dad_id,
    mom_id,
    no_extended,
    insert_size_max_sample,
    stdevs,
    min_map_qual,
    min_gt_qual,
    readlen,
    split_error_margin,
    config: Optional[PhasingConfig] = None,
    concordant_upper_lens: Optional[Dict[str, float]] = None,
    worker_pool: Optional[ThreadLocalWorkerPool] = None,
):
    cfg = config or PhasingConfig(
        sites=str(vcf),
        no_extended=bool(no_extended),
        insert_size_max_sample=int(insert_size_max_sample),
        stdevs=int(stdevs),
        min_map_qual=int(min_map_qual),
        min_gt_qual=int(min_gt_qual),
        readlen=int(readlen),
        split_error_margin=int(split_error_margin),
    )
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    try:
        res = _phase_one_snv(
            denovo,
            vcf,
            dad_id,
            mom_id,
            cfg,
            concordant_upper_lens if concordant_upper_lens is not None else {},
            pool,
        )
        if res is not None:
            key, record = res
            records[key] = record
    finally:
        if owns_pool:
            pool.close_all()


def run_read_phasing(
    dnms,
    pedigrees,
    vcf,
    threads,
    build,
    no_extended,
    multithread_proc_min,
    ab_homref,
    ab_homalt,
    ab_het,
    min_gt_qual,
    min_depth,
    search_dist,
    insert_size_max_sample,
    stdevs,
    min_map_qual,
    readlen,
    split_error_margin,
    config: Optional[PhasingConfig] = None,
    concordant_upper_lens: Optional[Dict[str, float]] = None,
    worker_pool: Optional[ThreadLocalWorkerPool] = None,
    skip_recorder: Optional[SkipRecorder] = None,
    vcf_samples: Optional[FrozenSet[str]] = None,
):
    cfg = config or PhasingConfig(
        sites=str(vcf),
        threads=int(threads),
        build=str(build),
        no_extended=bool(no_extended),
        multiread_proc_min=int(multithread_proc_min),
        ab_homref=ab_homref,
        ab_homalt=ab_homalt,
        ab_het=ab_het,
        min_gt_qual=int(min_gt_qual),
        min_depth=int(min_depth),
        search_dist=int(search_dist),
        insert_size_max_sample=int(insert_size_max_sample),
        stdevs=int(stdevs),
        min_map_qual=int(min_map_qual),
        readlen=int(readlen),
        split_error_margin=int(split_error_margin),
    )
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    owns_skips = skip_recorder is None
    skips = skip_recorder if skip_recorder is not None else SkipRecorder()
    sites_path = cfg.sites or str(vcf)

    try:
        upper_lens = read_collector.compute_concordant_upper_lens(
            dnms,
            pedigrees,
            cfg,
            pool,
            lambda d, p, b: autophaseable(d, p, b, config=cfg),
            concordant_upper_lens=concordant_upper_lens,
        )
        dnms_with_informative_sites = find(
            dnms,
            pedigrees,
            sites_path,
            cfg.search_dist,
            cfg.threads,
            cfg.build,
            cfg.multiread_proc_min,
            cfg.quiet,
            cfg.ab_homref,
            cfg.ab_homalt,
            cfg.ab_het,
            cfg.min_gt_qual,
            cfg.min_depth,
            whole_region=False,
            config=cfg,
            worker_pool=pool,
            skip_recorder=skips,
            vcf_samples=vcf_samples,
        )
        records = {}
        pending = []
        active_kids = set()
        for denovo in dnms_with_informative_sites or []:
            dad_id = pedigrees[denovo["kid"]]["dad"]
            mom_id = pedigrees[denovo["kid"]]["mom"]
            if autophase(
                denovo, pedigrees, records, dad_id, mom_id, cfg.build, config=cfg
            ):
                continue

            if "candidate_sites" not in denovo or len(denovo["candidate_sites"]) == 0:
                vkey = format_variant_key(denovo)
                if not skips.has_any(vkey, SITE_FINDING_SKIP_REASONS):
                    skips.record("no_informative_sites", variant_key=vkey)
                continue
            pending.append((denovo, dad_id, mom_id))
            active_kids.add(denovo["kid"])

        active_samples = frozenset(active_kids)
        if cfg.threads != 1 and pending:
            with pool.executor_scope(cfg.threads) as executor:
                futures = [
                    executor.submit(
                        _phase_one_snv,
                        denovo,
                        sites_path,
                        dad_id,
                        mom_id,
                        cfg,
                        upper_lens,
                        pool,
                        skips,
                        active_samples,
                    )
                    for denovo, dad_id, mom_id in pending
                ]
                for fut in futures:
                    res = fut.result()
                    if res is not None:
                        key, record = res
                        records[key] = record
        else:
            for denovo, dad_id, mom_id in pending:
                res = _phase_one_snv(
                    denovo,
                    sites_path,
                    dad_id,
                    mom_id,
                    cfg,
                    upper_lens,
                    pool,
                    skips,
                    active_samples,
                )
                if res is not None:
                    key, record = res
                    records[key] = record

        if owns_skips:
            skips.emit_stderr(quiet=cfg.quiet)
        return records
    finally:
        if owns_pool:
            pool.close_all()


def autophase(
    denovo,
    pedigrees,
    records,
    dad_id,
    mom_id,
    build,
    config: Optional[PhasingConfig] = None,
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
    fix_refalt = (
        config.fix_enabled("fix-refalt")
        if config is not None
        else DEFAULT_FIXES["fix-refalt"]
    )
    if not is_autophaseable(denovo, pedigrees, build, fix_par=fix_par):
        return False

    region = {
        "chrom": denovo["chrom"],
        "start": denovo["start"],
        "end": denovo["end"],
    }
    record = {
        "region": region,
        "vartype": denovo["vartype"],
        "kid": denovo["kid"],
        "dad": dad_id,
        "mom": mom_id,
        "cnv_dad_sites": "NA",
        "cnv_mom_sites": "NA",
        "cnv_evidence_type": "SEX-CHROM",
        "dad_sites": "",
        "mom_sites": "",
        "evidence_type": "SEX-CHROM",
        "dad_reads": [],
        "mom_reads": [],
    }
    rec_key = build_record_key(
        region["chrom"],
        region["start"],
        region["end"],
        denovo["kid"],
        denovo["vartype"],
        ref=denovo.get("ref"),
        alt=denovo.get("alt"),
        fix_refalt=fix_refalt,
    )
    records[rec_key] = record
    return True


def phase_snvs(
    dnms,
    kids,
    pedigrees,
    sites,
    threads,
    build,
    no_extended,
    multithread_proc_min,
    quiet_mode,
    ab_homref,
    ab_homalt,
    ab_het,
    min_gt_qual,
    min_depth,
    search_dist,
    insert_size_max_sample,
    stdevs,
    min_map_qual,
    readlen,
    split_error_margin,
    config: Optional[PhasingConfig] = None,
    concordant_upper_lens: Optional[Dict[str, float]] = None,
    worker_pool: Optional[ThreadLocalWorkerPool] = None,
    skip_recorder: Optional[SkipRecorder] = None,
    vcf_samples: Optional[FrozenSet[str]] = None,
):
    cfg = config or PhasingConfig(
        sites=str(sites),
        threads=int(threads),
        build=str(build),
        no_extended=bool(no_extended),
        multiread_proc_min=int(multithread_proc_min),
        quiet=bool(quiet_mode),
        ab_homref=ab_homref,
        ab_homalt=ab_homalt,
        ab_het=ab_het,
        min_gt_qual=int(min_gt_qual),
        min_depth=int(min_depth),
        search_dist=int(search_dist),
        insert_size_max_sample=int(insert_size_max_sample),
        stdevs=int(stdevs),
        min_map_qual=int(min_map_qual),
        readlen=int(readlen),
        split_error_margin=int(split_error_margin),
    )
    return run_read_phasing(
        dnms,
        pedigrees,
        sites,
        threads,
        build,
        no_extended,
        multithread_proc_min,
        ab_homref,
        ab_homalt,
        ab_het,
        min_gt_qual,
        min_depth,
        search_dist,
        insert_size_max_sample,
        stdevs,
        min_map_qual,
        readlen,
        split_error_margin,
        config=cfg,
        concordant_upper_lens=concordant_upper_lens,
        worker_pool=worker_pool,
        skip_recorder=skip_recorder,
        vcf_samples=vcf_samples,
    )
