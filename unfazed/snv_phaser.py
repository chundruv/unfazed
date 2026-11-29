#! /usr/bin/env python
from __future__ import print_function

from concurrent.futures import ThreadPoolExecutor
import sys
from typing import Dict, Optional

from cyvcf2 import VCF

from . import read_collector
from .informative_site_finder import autophaseable, find
from .read_collector import collect_reads_snv
from .site_searcher import match_informative_sites
from .utils import (
    SEX_KEY,
    ContigResolver,
    PhasingConfig,
    ThreadLocalWorkerPool,
    WorkerContext,
    grch37_par1,
    grch37_par2,
    grch38_par1,
    grch38_par2,
    sort_site_strings,
    strip_chr,
)


def phase_by_reads(matches):
    origin_parent_data = {}

    for ref_alt in matches:
        for match_info in matches[ref_alt]:
            read = match_info["read"]
            for match in match_info["matches"]:
                if len(origin_parent_data) == 0:
                    origin_parent_data[match["ref_parent"]] = []
                    origin_parent_data[match["alt_parent"]] = []
                try:
                    read_pos = read.get_reference_positions(full_length=True).index(
                        match["pos"]
                    )
                except ValueError:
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
    chrom, pos, vcf_filehandle, kid_idx, resolver: Optional[ContigResolver] = None
):
    alts = []
    ref = None
    res = resolver or ContigResolver.from_vcf(vcf_filehandle)
    region = res.format_tabix_region(chrom, int(pos), int(pos) + 1)
    if region is None:
        return ref, alts
    for variant in vcf_filehandle(region):
        if ref is None:
            ref = variant.REF
        for alt in variant.ALT:
            alts.append(alt)
    return ref, alts


def _phase_one_snv(
    denovo,
    vcf,
    dad_id,
    mom_id,
    config: PhasingConfig,
    concordant_upper_lens: Dict[str, float],
    worker_pool: ThreadLocalWorkerPool,
):
    ctx = worker_pool.get_context()
    vcf_filehandle, sample_dict, resolver = ctx.get_vcf_with_meta(vcf)

    region = {
        "chrom": denovo["chrom"],
        "start": denovo["start"],
        "end": denovo["end"],
    }
    if denovo["kid"] not in sample_dict:
        return None
    ref, alts = get_refalt(
        region["chrom"],
        region["start"],
        vcf_filehandle,
        sample_dict[denovo["kid"]],
        resolver=resolver,
    )
    if len(alts) < 1:
        if not config.quiet:
            print(
                "No usable genotype for variant {chrom}:{start}-{end}".format(**region),
                file=sys.stderr,
            )
        return None
    elif len(alts) > 1:
        if not config.quiet:
            print(
                "Too many genotypes for variant {chrom}:{start}-{end}".format(**region),
                file=sys.stderr,
            )
        return None
    alt = alts[0]
    informative_sites = denovo["candidate_sites"]
    bam_path = denovo["bam"]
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

    matches = match_informative_sites(dnm_reads, informative_sites)

    if len(matches["alt"]) <= 0 and len(matches["ref"]) <= 0:
        if not config.quiet:
            print(
                "No reads overlap informative sites for variant {chrom}:{start}-{end}".format(
                    **region
                ),
                file=sys.stderr,
            )
        return None

    counts = phase_by_reads(matches)
    if dad_id in counts:
        dad_informative_sites = sort_site_strings({str(c[1]) for c in counts[dad_id]})
        dad_reads = sorted({c[0].query_name for c in counts[dad_id]})
    else:
        dad_informative_sites = []
        dad_reads = []

    if mom_id in counts:
        mom_informative_sites = sort_site_strings({str(c[1]) for c in counts[mom_id]})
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
    key = [
        str(region["chrom"]),
        str(region["start"]),
        str(region["end"]),
        denovo["kid"],
        denovo["vartype"],
    ]
    return "_".join(key), record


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


def _ensure_concordant_upper_lens(
    dnms,
    pedigrees,
    config: PhasingConfig,
    worker_pool: ThreadLocalWorkerPool,
    concordant_upper_lens: Optional[Dict[str, float]],
) -> Dict[str, float]:
    if concordant_upper_lens is not None:
        return concordant_upper_lens
    active_bams = {}
    for d in dnms:
        if d.get("bam") and not autophaseable(d, pedigrees, config.build):
            active_bams[d["bam"]] = d.get("cram_ref")
    out: Dict[str, float] = {}
    if not active_bams:
        return out
    if config.threads == 1:
        ctx = worker_pool.get_context()
        for bam_path in sorted(active_bams):
            bamfile = ctx.get_alignment(bam_path, active_bams[bam_path])
            out[bam_path] = read_collector.estimate_concordant_insert_len(
                bamfile,
                config.insert_size_max_sample,
                config.stdevs,
                readlen=config.readlen,
            )
    else:
        with WorkerContext() as coord_ctx:
            for bam_path in sorted(active_bams):
                bamfile = coord_ctx.get_alignment(bam_path, active_bams[bam_path])
                out[bam_path] = read_collector.estimate_concordant_insert_len(
                    bamfile,
                    config.insert_size_max_sample,
                    config.stdevs,
                    readlen=config.readlen,
                )
    return out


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

    try:
        upper_lens = _ensure_concordant_upper_lens(
            dnms, pedigrees, cfg, pool, concordant_upper_lens
        )
        dnms_with_informative_sites = find(
            dnms,
            pedigrees,
            vcf,
            search_dist,
            threads,
            build,
            multithread_proc_min,
            cfg.quiet,
            ab_homref,
            ab_homalt,
            ab_het,
            min_gt_qual,
            min_depth,
            whole_region=False,
            config=cfg,
            worker_pool=pool,
        )
        records = {}
        pending = []
        for denovo in dnms_with_informative_sites or []:
            dad_id = pedigrees[denovo["kid"]]["dad"]
            mom_id = pedigrees[denovo["kid"]]["mom"]
            if autophase(denovo, pedigrees, records, dad_id, mom_id, build):
                continue

            if "candidate_sites" not in denovo or len(denovo["candidate_sites"]) == 0:
                if not cfg.quiet:
                    print(
                        "No usable informative sites for variant {}:{}-{}".format(
                            denovo["chrom"], denovo["start"], denovo["end"]
                        ),
                        file=sys.stderr,
                    )
                continue
            pending.append((denovo, dad_id, mom_id))

        if threads != 1 and pending:
            with ThreadPoolExecutor(threads) as executor:
                futures = [
                    executor.submit(
                        _phase_one_snv,
                        denovo,
                        vcf,
                        dad_id,
                        mom_id,
                        cfg,
                        upper_lens,
                        pool,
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
                    denovo, vcf, dad_id, mom_id, cfg, upper_lens, pool
                )
                if res is not None:
                    key, record = res
                    records[key] = record

        return records
    finally:
        if owns_pool:
            pool.close_all()


def autophase(denovo, pedigrees, records, dad_id, mom_id, build):
    """
    variants in males on the X or Y chromosome and not in the
    pseudoautosomal regions can be automatically phased to the
    dad (if Y) or mom (if x)
    """
    chrom = strip_chr(denovo["chrom"]).lower()
    if chrom not in ["y", "x"]:
        return False
    if int(pedigrees[denovo["kid"]]["sex"]) != SEX_KEY["male"]:
        return False
    if build not in ["37", "38"]:
        return False

    if build == "37":
        par1 = grch37_par1
        par2 = grch37_par2

    if build == "38":
        par1 = grch38_par1
        par2 = grch38_par2

    if (
        par1[chrom][0] <= denovo["start"] <= par1[chrom][1]
        or par2[chrom][0] <= denovo["start"] <= par2[chrom][1]
    ):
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
    key = [
        str(region["chrom"]),
        str(region["start"]),
        str(region["end"]),
        denovo["kid"],
        denovo["vartype"],
    ]
    records["_".join(key)] = record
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
    )
