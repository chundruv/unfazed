#! /usr/bin/env python
from __future__ import print_function

import sys
from concurrent.futures import wait
from typing import Optional

from .utils import (
    HET,
    HOM_ALT,
    HOM_REF,
    SEX_KEY,
    ContigResolver,
    PhasingConfig,
    ThreadLocalWorkerPool,
    grch37_par1,
    grch37_par2,
    grch38_par1,
    grch38_par2,
    strip_chr,
)


def get_position(
    vcf, denovo, extra, whole_region, resolver: Optional[ContigResolver] = None
):
    res = resolver or ContigResolver.from_vcf(vcf)
    regions = []
    if whole_region:
        loc = res.format_tabix_region(
            denovo["chrom"],
            int(denovo["start"]) - extra,
            int(denovo["end"]) + extra,
        )
        if loc is not None:
            regions.append(loc)
    else:
        loc_start = res.format_tabix_region(
            denovo["chrom"],
            int(denovo["start"]) - extra,
            int(denovo["start"]) + extra,
        )
        if loc_start is not None:
            regions.append(loc_start)
        if (int(denovo["end"]) - int(denovo["start"])) > extra:
            loc_end = res.format_tabix_region(
                denovo["chrom"],
                int(denovo["end"]) - extra,
                int(denovo["end"]) + extra,
            )
            if loc_end is not None:
                regions.append(loc_end)

    for loc in regions:
        for variant in vcf(loc):
            yield variant


def is_high_quality_site(
    i, ref_depths, alt_depths, genotypes, gt_quals, config: PhasingConfig
):
    """
    check if the potential informative site is high quality.
    """
    if genotypes[i] == HOM_REF:
        min_ab, max_ab = config.ab_homref
    elif genotypes[i] == HOM_ALT:
        min_ab, max_ab = config.ab_homalt
    elif genotypes[i] == HET:
        min_ab, max_ab = config.ab_het
    else:
        return False
    if gt_quals[i] < config.min_gt_qual:
        return False
    if (ref_depths[i] + alt_depths[i]) < config.min_depth:
        return False

    allele_bal = float(alt_depths[i] / float(ref_depths[i] + alt_depths[i]))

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
):
    kid_allele = None
    if (denovo["vartype"] == "DEL") and (ref_depths[kid_idx] + alt_depths[kid_idx]) > 4:
        if genotypes[kid_idx] == HOM_ALT:
            kid_allele = "ref_parent"
        elif genotypes[kid_idx] == HOM_REF:
            kid_allele = "alt_parent"
        else:
            return
    elif (
        (denovo["vartype"] == "DUP")
        and (ref_depths[kid_idx] > 2)
        and (alt_depths[kid_idx] > 2)
        and (ref_depths[kid_idx] + alt_depths[kid_idx]) > config.min_depth
    ):
        if genotypes[kid_idx] == HET:
            kid_alt_allele_bal = alt_depths[kid_idx] / float(
                ref_depths[kid_idx] + alt_depths[kid_idx]
            )
            dad_alt_allele_bal = alt_depths[dad_idx] / float(
                ref_depths[dad_idx] + alt_depths[dad_idx]
            )
            mom_alt_allele_bal = alt_depths[mom_idx] / float(
                ref_depths[mom_idx] + alt_depths[mom_idx]
            )
            if (
                ((dad_alt_allele_bal + mom_alt_allele_bal) < 1)
                and (kid_alt_allele_bal > 0.5)
                or ((dad_alt_allele_bal + mom_alt_allele_bal) > 1)
                and (kid_alt_allele_bal < 0.5)
            ):
                return

            if kid_alt_allele_bal >= 0.67:
                kid_allele = "alt_parent"
            elif kid_alt_allele_bal <= 0.33:
                kid_allele = "ref_parent"
            else:
                return
        else:
            return
    else:
        return
    return kid_allele


def autophaseable(denovo, pedigrees, build):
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
    return True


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
):
    """
    Given list of denovo variant positions, a vcf_name, and the distance
    upstream or downstream to search, find informative sites.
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
    try:
        if len(dnms) >= cfg.multiread_proc_min:
            return find_many(
                dnms,
                pedigrees,
                sites_path,
                cfg.search_dist,
                cfg.threads,
                cfg.build,
                whole_region=whole_region,
                config=cfg,
                worker_pool=pool,
            )
        elif len(dnms) <= 0:
            return

        vcf, sample_dict, resolver = pool.get_context().get_vcf_with_meta(sites_path)
        for i, denovo in enumerate(dnms):
            if autophaseable(denovo, pedigrees, cfg.build):
                continue
            kid_id = denovo["kid"]
            dad_id = pedigrees[denovo["kid"]]["dad"]
            mom_id = pedigrees[denovo["kid"]]["mom"]

            missing = False
            for sample_id in [kid_id, dad_id, mom_id]:
                if sample_id not in sample_dict:
                    if not cfg.quiet:
                        print("{} missing from SNV vcf/bcf", file=sys.stderr)
                    missing = True
            if missing:
                continue
            kid_idx = sample_dict[kid_id]
            dad_idx = sample_dict[dad_id]
            mom_idx = sample_dict[mom_id]

            candidate_sites = []
            het_sites = []
            for variant in get_position(
                vcf, denovo, cfg.search_dist, whole_region, resolver=resolver
            ):
                if (
                    len(variant.ALT) != 1
                    or (len(variant.REF) > 1)
                    or ("*" in variant.ALT or len(variant.ALT[0]) > 1)
                ):
                    continue

                if variant.CHROM == "X" and (
                    pedigrees[denovo["kid"]]["sex"] == SEX_KEY["male"]
                ):
                    continue

                if ((denovo["end"] - denovo["start"]) < 20) and (
                    variant.start in range(denovo["start"], denovo["end"])
                ):
                    continue
                genotypes = variant.gt_types
                ref_depths = variant.gt_ref_depths
                alt_depths = variant.gt_alt_depths
                gt_quals = variant.gt_quals

                candidate = {
                    "pos": variant.start,
                    "ref_allele": variant.REF,
                    "alt_allele": variant.ALT[0],
                }

                if (
                    (genotypes[kid_idx] == HET)
                    and is_high_quality_site(
                        dad_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                    )
                    and is_high_quality_site(
                        mom_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                    )
                ):
                    het_sites.append(
                        {
                            "pos": variant.start,
                            "ref_allele": variant.REF,
                            "alt_allele": variant.ALT[0],
                        }
                    )

                if whole_region and ("vartype" in denovo):
                    candidate["kid_allele"] = get_kid_allele(
                        denovo,
                        genotypes,
                        ref_depths,
                        alt_depths,
                        kid_idx,
                        dad_idx,
                        mom_idx,
                        cfg,
                    )
                    if not candidate["kid_allele"]:
                        continue
                elif genotypes[kid_idx] != HET or not is_high_quality_site(
                    kid_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                ):
                    continue

                if not (
                    is_high_quality_site(
                        dad_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                    )
                    and is_high_quality_site(
                        mom_idx, ref_depths, alt_depths, genotypes, gt_quals, cfg
                    )
                ):
                    continue

                if genotypes[dad_idx] in (HET, HOM_ALT) and genotypes[mom_idx] == HOM_REF:
                    candidate["alt_parent"] = pedigrees[denovo["kid"]]["dad"]
                    candidate["ref_parent"] = pedigrees[denovo["kid"]]["mom"]
                elif (
                    genotypes[mom_idx] in (HET, HOM_ALT) and genotypes[dad_idx] == HOM_REF
                ):
                    candidate["alt_parent"] = pedigrees[denovo["kid"]]["mom"]
                    candidate["ref_parent"] = pedigrees[denovo["kid"]]["dad"]
                elif genotypes[mom_idx] == HET and genotypes[dad_idx] == HOM_ALT:
                    candidate["alt_parent"] = pedigrees[denovo["kid"]]["dad"]
                    candidate["ref_parent"] = pedigrees[denovo["kid"]]["mom"]
                elif genotypes[dad_idx] == HET and genotypes[mom_idx] == HOM_ALT:
                    candidate["alt_parent"] = pedigrees[denovo["kid"]]["mom"]
                    candidate["ref_parent"] = pedigrees[denovo["kid"]]["dad"]
                else:
                    continue

                if genotypes[kid_idx] in [HOM_ALT, HOM_REF]:
                    unique_allele = True
                    parent_gts = [genotypes[dad_idx], genotypes[mom_idx]]
                    if (HET in parent_gts) and (
                        HOM_ALT in parent_gts or HOM_REF in parent_gts
                    ):
                        for parent_gt in parent_gts:
                            kid_gt = genotypes[kid_idx]
                            if (parent_gt in [HOM_ALT, HOM_REF]) and (
                                kid_gt == parent_gt
                            ):
                                unique_allele = False
                    if not unique_allele:
                        continue

                candidate_sites.append(candidate)

            denovo["candidate_sites"] = sorted(candidate_sites, key=lambda x: x["pos"])
            denovo["het_sites"] = sorted(het_sites, key=lambda x: x["pos"])
            dnms[i] = denovo
        return dnms
    finally:
        if owns_pool:
            pool.close_all()


def create_lookups(dnms, pedigrees, build):
    """
    Lookup to find samples for a range where variants are informative for a given denovo
    """
    samples_by_location = {}
    vars_by_sample = {}
    chrom_ranges = {}
    dnms_autophase = []
    dnms_nonautophase = []
    for denovo in dnms:
        if autophaseable(denovo, pedigrees, build):
            dnms_autophase.append(denovo)
            continue
        dnms_nonautophase.append(denovo)

        chrom = denovo["chrom"]
        start = int(denovo["start"])
        end = int(denovo["end"])
        sample = denovo["kid"]

        if chrom not in chrom_ranges:
            chrom_ranges[chrom] = [start, end]
        if start < chrom_ranges[chrom][0]:
            chrom_ranges[chrom][0] = start
        if end > chrom_ranges[chrom][1]:
            chrom_ranges[chrom][1] = end

        if sample not in vars_by_sample:
            vars_by_sample[sample] = {}
        if chrom not in vars_by_sample[sample]:
            vars_by_sample[sample][chrom] = {}
        if start not in vars_by_sample[sample][chrom]:
            vars_by_sample[sample][chrom][start] = []
        vars_by_sample[sample][chrom][start].append(denovo)

        if chrom not in samples_by_location:
            samples_by_location[chrom] = {}

        if start not in samples_by_location[chrom]:
            samples_by_location[chrom][start] = []
        samples_by_location[chrom][start].append(sample)

        if (end - start) > 2:
            if end not in samples_by_location[chrom] and ((end - start) > 2):
                samples_by_location[chrom][end] = []
            samples_by_location[chrom][end].append(sample)
    return (
        samples_by_location,
        vars_by_sample,
        chrom_ranges,
        dnms_autophase,
        dnms_nonautophase,
    )


def get_close_vars(
    chrom, pos, samples_by_location, vars_by_sample, search_dist, whole_region
):
    close_var_keys = []
    if chrom not in samples_by_location:
        return close_var_keys
    if not whole_region:
        for dn_loc in samples_by_location[chrom]:
            if (dn_loc - search_dist) <= pos <= (dn_loc + search_dist):
                close_samples = samples_by_location[chrom][dn_loc]
                for close_sample in close_samples:
                    close_var_keys.append([close_sample, chrom, dn_loc])
    else:
        for dn_loc in samples_by_location[chrom]:
            close_samples = samples_by_location[chrom][dn_loc]
            for close_sample in close_samples:
                for denovo in vars_by_sample[close_sample][chrom][dn_loc]:
                    dn_start = int(denovo["start"])
                    dn_end = int(denovo["end"])
                    if (dn_start - search_dist) <= pos <= (dn_end + search_dist):
                        close_var_keys.append([close_sample, chrom, dn_start])
    return close_var_keys


def get_family_indexes(kid, pedigrees, sample_dict, quiet=False):
    dad_id = pedigrees[kid]["dad"]
    mom_id = pedigrees[kid]["mom"]
    missing = False
    for sample_id in [kid, dad_id, mom_id]:
        if sample_id not in sample_dict:
            if not quiet:
                print("{} missing from SNV bcf", file=sys.stderr)
            missing = True
    if missing:
        return None, None, None

    kid_idx = sample_dict[kid]
    dad_idx = sample_dict[dad_id]
    mom_idx = sample_dict[mom_id]

    return kid_idx, dad_idx, mom_idx


def add_good_candidate_variant(
    variant,
    vars_by_sample,
    dn_key,
    pedigrees,
    whole_region,
    sample_dict,
    build,
    config: PhasingConfig,
):
    kid, chrom, pos = dn_key
    kid_idx, dad_idx, mom_idx = get_family_indexes(
        kid, pedigrees, sample_dict, quiet=config.quiet
    )
    dad = pedigrees[kid]["dad"]
    mom = pedigrees[kid]["mom"]
    if None in [kid_idx, dad_idx, mom_idx]:
        return False
    if pos not in vars_by_sample[kid][chrom]:
        return False

    for i, denovo in enumerate(vars_by_sample[kid][chrom][pos]):
        if autophaseable(denovo, pedigrees, build):
            continue
        if ((denovo["end"] - denovo["start"]) < 20) and (
            variant.start in range(denovo["start"], denovo["end"])
        ):
            continue
        genotypes = variant.gt_types
        ref_depths = variant.gt_ref_depths
        alt_depths = variant.gt_alt_depths
        gt_quals = variant.gt_quals

        candidate = {
            "pos": variant.start,
            "ref_allele": variant.REF,
            "alt_allele": variant.ALT[0],
        }
        if (
            (genotypes[kid_idx] == HET)
            and is_high_quality_site(
                dad_idx, ref_depths, alt_depths, genotypes, gt_quals, config
            )
            and is_high_quality_site(
                mom_idx, ref_depths, alt_depths, genotypes, gt_quals, config
            )
        ):
            if "het_sites" not in vars_by_sample[kid][chrom][pos][i]:
                vars_by_sample[kid][chrom][pos][i]["het_sites"] = []
            vars_by_sample[kid][chrom][pos][i]["het_sites"].append(
                {
                    "pos": variant.start,
                    "ref_allele": variant.REF,
                    "alt_allele": variant.ALT[0],
                }
            )

        if whole_region and ("vartype" in denovo):
            candidate["kid_allele"] = get_kid_allele(
                denovo,
                genotypes,
                ref_depths,
                alt_depths,
                kid_idx,
                dad_idx,
                mom_idx,
                config,
            )
            if not candidate["kid_allele"]:
                continue
        elif genotypes[kid_idx] != HET or not is_high_quality_site(
            kid_idx, ref_depths, alt_depths, genotypes, gt_quals, config
        ):
            continue

        if not (
            is_high_quality_site(
                dad_idx, ref_depths, alt_depths, genotypes, gt_quals, config
            )
            and is_high_quality_site(
                mom_idx, ref_depths, alt_depths, genotypes, gt_quals, config
            )
        ):
            continue

        if genotypes[dad_idx] in (HET, HOM_ALT) and genotypes[mom_idx] == HOM_REF:
            candidate["alt_parent"] = dad
            candidate["ref_parent"] = mom
        elif genotypes[mom_idx] in (HET, HOM_ALT) and genotypes[dad_idx] == HOM_REF:
            candidate["alt_parent"] = mom
            candidate["ref_parent"] = dad
        elif genotypes[mom_idx] == HET and genotypes[dad_idx] == HOM_ALT:
            candidate["alt_parent"] = dad
            candidate["ref_parent"] = mom
        elif genotypes[dad_idx] == HET and genotypes[mom_idx] == HOM_ALT:
            candidate["alt_parent"] = mom
            candidate["ref_parent"] = dad
        else:
            continue

        if genotypes[kid_idx] in [HOM_ALT, HOM_REF]:
            unique_allele = True
            parent_gts = [genotypes[dad_idx], genotypes[mom_idx]]
            if (HET in parent_gts) and (HOM_ALT in parent_gts or HOM_REF in parent_gts):
                for parent_gt in parent_gts:
                    kid_gt = genotypes[kid_idx]
                    if (parent_gt in [HOM_ALT, HOM_REF]) and (kid_gt == parent_gt):
                        unique_allele = False
            if not unique_allele:
                continue
        if "candidate_sites" not in vars_by_sample[kid][chrom][pos][i]:
            vars_by_sample[kid][chrom][pos][i]["candidate_sites"] = []
        vars_by_sample[kid][chrom][pos][i]["candidate_sites"].append(candidate)
    return True


def multithread_find_many(
    vcf_name,
    chrom,
    chrom_range,
    samples_by_location,
    vars_by_sample,
    search_dist,
    pedigrees,
    whole_region,
    build,
    config: PhasingConfig,
    worker_pool: ThreadLocalWorkerPool,
):
    vcf, sample_dict, resolver = worker_pool.get_context().get_vcf_with_meta(vcf_name)
    search_string = resolver.format_tabix_region(
        chrom, chrom_range[0] - search_dist, chrom_range[1] + search_dist
    )
    if search_string is None:
        return

    vcf_iter = vcf(search_string)
    for variant in vcf_iter:
        if (
            len(variant.ALT) != 1
            or (len(variant.REF) > 1)
            or ("*" in variant.ALT or len(variant.ALT[0]) > 1)
        ):
            continue

        close_var_keys = get_close_vars(
            variant.CHROM,
            variant.POS,
            samples_by_location,
            vars_by_sample,
            search_dist,
            whole_region,
        )

        if len(close_var_keys) == 0:
            continue
        for close_var_key in close_var_keys:
            add_good_candidate_variant(
                variant,
                vars_by_sample,
                close_var_key,
                pedigrees,
                whole_region,
                sample_dict,
                build,
                config,
            )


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
):
    cfg = config or PhasingConfig(
        sites=str(vcf_name),
        search_dist=int(search_dist),
        threads=int(threads),
        build=str(build),
    )
    owns_pool = worker_pool is None
    pool = worker_pool if worker_pool is not None else ThreadLocalWorkerPool()
    sites_path = cfg.sites or str(vcf_name)
    eff_search_dist = int(search_dist) if config is None else (
        int(search_dist) if whole_region and int(search_dist) == 0 else cfg.search_dist
    )

    try:
        (
            samples_by_location,
            vars_by_sample,
            chrom_ranges,
            dnms_autophase,
            dnms,
        ) = create_lookups(dnms, pedigrees, cfg.build)
        chroms = sorted({dnm["chrom"] for dnm in dnms})

        if cfg.threads != 1 and chroms:
            with pool.executor_scope(cfg.threads) as executor:
                futures = [
                    executor.submit(
                        multithread_find_many,
                        sites_path,
                        chrom,
                        chrom_ranges[chrom],
                        samples_by_location,
                        vars_by_sample,
                        eff_search_dist,
                        pedigrees,
                        whole_region,
                        cfg.build,
                        cfg,
                        pool,
                    )
                    for chrom in chroms
                ]
                wait(futures)
        else:
            for chrom in chroms:
                multithread_find_many(
                    sites_path,
                    chrom,
                    chrom_ranges[chrom],
                    samples_by_location,
                    vars_by_sample,
                    eff_search_dist,
                    pedigrees,
                    whole_region,
                    cfg.build,
                    cfg,
                    pool,
                )

        dnms_annotated = []
        for sample in vars_by_sample:
            for chrom in vars_by_sample[sample]:
                for pos in vars_by_sample[sample][chrom]:
                    for denovo in vars_by_sample[sample][chrom][pos]:
                        if "candidate_sites" in denovo:
                            denovo["candidate_sites"] = sorted(
                                denovo["candidate_sites"], key=lambda x: x["pos"]
                            )
                        if "het_sites" in denovo:
                            denovo["het_sites"] = sorted(
                                denovo["het_sites"], key=lambda x: x["pos"]
                            )
                        dnms_annotated.append(denovo)
        return dnms_annotated + dnms_autophase
    finally:
        if owns_pool:
            pool.close_all()


if __name__ == "__main__":
    sys.exit("Import this as a module")
