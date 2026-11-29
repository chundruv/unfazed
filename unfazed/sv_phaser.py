#! /usr/bin/env python
from __future__ import print_function

import sys
from typing import Dict, FrozenSet, Optional

from . import read_collector
from .informative_site_finder import SITE_FINDING_SKIP_REASONS, autophaseable, find
from .read_collector import bam_has_contig, collect_reads_sv
from .site_searcher import (
    match_informative_sites,
    phase_matches_by_template,
    template_site_mode,
)
from .utils import (
    DEFAULT_FIXES,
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
    """Same as ``snv_phaser.phase_by_reads`` (template-level when a site switch is on)."""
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


def phase_by_snvs(informative_sites):
    if len(informative_sites) <= 0:
        return None
    origin_parent_data = {
        informative_sites[0]["ref_parent"]: [],
        informative_sites[0]["alt_parent"]: [],
    }

    for informative_site in informative_sites:
        origin_parent_data[informative_site[informative_site["kid_allele"]]].append(
            informative_site
        )
    return origin_parent_data


def _phase_one_sv_reads(
    denovo,
    dad_id,
    mom_id,
    config: PhasingConfig,
    concordant_upper_lens: Dict[str, float],
    worker_pool: ThreadLocalWorkerPool,
    skip_recorder: Optional[SkipRecorder] = None,
):
    vkey = format_variant_key(denovo)
    try:
        region = {
            "chrom": denovo["chrom"],
            "start": denovo["start"],
            "end": denovo["end"],
        }
        bam_path = denovo["bam"]
        concordant_upper_len = concordant_upper_lens.get(bam_path)
        ctx = worker_pool.get_context()
        if not bam_has_contig(ctx, bam_path, denovo["cram_ref"], region["chrom"]):
            if skip_recorder is not None:
                skip_recorder.record("unresolvable_bam_contig", variant_key=vkey)
            return None

        dnm_reads, concordant_upper_len = collect_reads_sv(
            bam_path,
            region,
            denovo["het_sites"],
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
            vartype=denovo.get("vartype"),
        )
        matches = match_informative_sites(
            dnm_reads, denovo["candidate_sites"], config=config
        )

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
            fix_refalt=config.fix_enabled("fix-refalt"),
        )
        return rec_key, record
    except VariantProcessingError:
        raise
    except Exception as exc:
        raise VariantProcessingError(vkey, exc, stage="sv_read_phasing") from exc


def multithread_read_phasing(
    denovo,
    records,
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
        res = _phase_one_sv_reads(
            denovo,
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
    multiread_proc_min,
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
        multiread_proc_min=int(multiread_proc_min),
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
            [dict(d) for d in dnms],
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
                    skips.record("no_informative_sites_sv_reads", variant_key=vkey)
                continue
            pending.append((denovo, dad_id, mom_id))

        if cfg.threads != 1 and pending:
            with pool.executor_scope(cfg.threads) as executor:
                futures = [
                    executor.submit(
                        _phase_one_sv_reads,
                        denovo,
                        dad_id,
                        mom_id,
                        cfg,
                        upper_lens,
                        pool,
                        skips,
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
                res = _phase_one_sv_reads(
                    denovo, dad_id, mom_id, cfg, upper_lens, pool, skips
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


def _phase_one_sv_cnv(
    denovo, dad_id, mom_id, config: Optional[PhasingConfig] = None
):
    vkey = format_variant_key(denovo)
    try:
        region = {
            "chrom": denovo["chrom"],
            "start": denovo["start"],
            "end": denovo["end"],
        }

        origin_data = phase_by_snvs(denovo["candidate_sites"])
        if not origin_data:
            return None

        evidence_items = {dad_id: [], mom_id: []}
        for parent in evidence_items:
            if parent in origin_data and len(origin_data[parent]) > 0:
                evidence_items[parent] = sort_site_strings(
                    {str(o["pos"]) for o in origin_data[parent]}
                )

        record = {
            "region": region,
            "vartype": denovo["vartype"],
            "kid": denovo["kid"],
            "dad": dad_id,
            "mom": mom_id,
            "cnv_dad_sites": evidence_items[dad_id],
            "cnv_mom_sites": evidence_items[mom_id],
            "cnv_evidence_type": "ALLELE-BALANCE",
            "dad_sites": "",
            "mom_sites": "",
            "evidence_type": "",
            "dad_reads": [],
            "mom_reads": [],
        }
        fix_refalt = (
            config.fix_enabled("fix-refalt")
            if config is not None
            else DEFAULT_FIXES["fix-refalt"]
        )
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
        raise VariantProcessingError(vkey, exc, stage="sv_cnv_phasing") from exc


def multithread_cnv_phasing(
    denovo, records, dad_id, mom_id, config: Optional[PhasingConfig] = None
):
    res = _phase_one_sv_cnv(denovo, dad_id, mom_id, config=config)
    if res is not None:
        key, record = res
        records[key] = record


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
    fix_sv_auto = (
        config.fix_enabled("fix-sv-autophase")
        if config is not None
        else DEFAULT_FIXES["fix-sv-autophase"]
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
    if fix_sv_auto:
        return True
    return None


def run_cnv_phasing(
    dnms,
    pedigrees,
    vcf,
    threads,
    build,
    multithread_proc_min,
    ab_homref,
    ab_homalt,
    ab_het,
    min_gt_qual,
    min_depth,
    config: Optional[PhasingConfig] = None,
    worker_pool: Optional[ThreadLocalWorkerPool] = None,
    skip_recorder: Optional[SkipRecorder] = None,
    vcf_samples: Optional[FrozenSet[str]] = None,
):
    """
    Specialized phasing for CNVs,
    using the informative sites from the region with a copy-number change
    """
    cfg = config or PhasingConfig(
        sites=str(vcf),
        threads=int(threads),
        build=str(build),
        multiread_proc_min=int(multithread_proc_min),
        ab_homref=ab_homref,
        ab_homalt=ab_homalt,
        ab_het=ab_het,
        min_gt_qual=int(min_gt_qual),
        min_depth=int(min_depth),
    )
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    owns_skips = skip_recorder is None
    skips = skip_recorder if skip_recorder is not None else SkipRecorder()
    sites_path = cfg.sites or str(vcf)
    cnv_cfg = PhasingConfig(**{**cfg.to_dict(), "search_dist": 0})

    try:
        records = {}
        to_sweep = []
        for orig in dnms:
            denovo = dict(orig)
            dad_id = pedigrees[denovo["kid"]]["dad"]
            mom_id = pedigrees[denovo["kid"]]["mom"]
            if autophase(
                denovo, pedigrees, records, dad_id, mom_id, cfg.build, config=cfg
            ):
                continue
            # Only non-autophaseable DEL/DUP records can be CNV-phased.
            if denovo["vartype"] not in ["DEL", "DUP"]:
                continue
            if autophaseable(denovo, pedigrees, cfg.build, config=cfg):
                continue
            to_sweep.append(denovo)

        dnms_with_informative_sites = find(
            to_sweep,
            pedigrees,
            sites_path,
            0,
            cfg.threads,
            cfg.build,
            cfg.multiread_proc_min,
            cfg.quiet,
            cfg.ab_homref,
            cfg.ab_homalt,
            cfg.ab_het,
            cfg.min_gt_qual,
            cfg.min_depth,
            whole_region=True,
            config=cnv_cfg,
            worker_pool=pool,
            skip_recorder=skips,
            vcf_samples=vcf_samples,
        )
        pending = []
        for denovo in dnms_with_informative_sites or []:
            dad_id = pedigrees[denovo["kid"]]["dad"]
            mom_id = pedigrees[denovo["kid"]]["mom"]
            if "candidate_sites" not in denovo or len(denovo["candidate_sites"]) == 0:
                vkey = format_variant_key(denovo)
                if not skips.has_any(vkey, SITE_FINDING_SKIP_REASONS):
                    skips.record("no_informative_sites_cnv", variant_key=vkey)
                continue
            pending.append((denovo, dad_id, mom_id))

        if cfg.threads != 1 and pending:
            with pool.executor_scope(cfg.threads) as executor:
                futures = [
                    executor.submit(_phase_one_sv_cnv, denovo, dad_id, mom_id, cfg)
                    for denovo, dad_id, mom_id in pending
                ]
                for fut in futures:
                    res = fut.result()
                    if res is not None:
                        key, record = res
                        records[key] = record
        else:
            for denovo, dad_id, mom_id in pending:
                res = _phase_one_sv_cnv(denovo, dad_id, mom_id, config=cfg)
                if res is not None:
                    key, record = res
                    records[key] = record
        if owns_skips:
            skips.emit_stderr(quiet=cfg.quiet)
        return records
    finally:
        if owns_pool:
            pool.close_all()


def phase_svs(
    dnms,
    kids,
    pedigrees,
    sites,
    threads,
    build,
    no_extended,
    multiread_proc_min,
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
        multiread_proc_min=int(multiread_proc_min),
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
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    owns_skips = skip_recorder is None
    skips = skip_recorder if skip_recorder is not None else SkipRecorder()

    try:
        upper_lens = read_collector.compute_concordant_upper_lens(
            dnms,
            pedigrees,
            cfg,
            pool,
            lambda d, p, b: autophaseable(d, p, b, config=cfg),
            concordant_upper_lens=concordant_upper_lens,
        )
        cnv_records = run_cnv_phasing(
            dnms,
            pedigrees,
            cfg.sites or str(sites),
            cfg.threads,
            cfg.build,
            cfg.multiread_proc_min,
            cfg.ab_homref,
            cfg.ab_homalt,
            cfg.ab_het,
            cfg.min_gt_qual,
            cfg.min_depth,
            config=cfg,
            worker_pool=pool,
            skip_recorder=skips,
            vcf_samples=vcf_samples,
        )
        read_records = run_read_phasing(
            dnms,
            pedigrees,
            cfg.sites or str(sites),
            cfg.threads,
            cfg.build,
            cfg.no_extended,
            cfg.multiread_proc_min,
            cfg.ab_homref,
            cfg.ab_homalt,
            cfg.ab_het,
            cfg.min_gt_qual,
            cfg.min_depth,
            cfg.search_dist,
            cfg.insert_size_max_sample,
            cfg.stdevs,
            cfg.min_map_qual,
            cfg.readlen,
            cfg.split_error_margin,
            config=cfg,
            concordant_upper_lens=upper_lens,
            worker_pool=pool,
            skip_recorder=skips,
            vcf_samples=vcf_samples,
        )
        fix_sv_auto = cfg.fix_enabled("fix-sv-autophase")
        for key in cnv_records:
            if key not in read_records:
                read_records[key] = cnv_records[key]
            elif fix_sv_auto and (
                cnv_records[key].get("evidence_type") == "SEX-CHROM"
                or read_records[key].get("evidence_type") == "SEX-CHROM"
            ):
                # SEX-CHROM records skip the merge so evidence_type stays "SEX-CHROM" (UET=6).
                continue
            else:
                read_records[key]["cnv_dad_sites"] = cnv_records[key]["cnv_dad_sites"]
                read_records[key]["cnv_mom_sites"] = cnv_records[key]["cnv_mom_sites"]
                read_records[key]["evidence_type"] += (
                    "," + cnv_records[key]["cnv_evidence_type"]
                )
        if owns_skips:
            skips.emit_stderr(quiet=cfg.quiet)
        return read_records
    finally:
        if owns_pool:
            pool.close_all()
