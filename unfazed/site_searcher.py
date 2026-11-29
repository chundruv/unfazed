#! /usr/bin/env python
# Python 2/3 compatibility
from bisect import bisect_left
import sys

from .utils import heuristic_on, observe_base


def sites_in_span(start, end, sites, positions=None):
    """Sites with ``start <= pos < end`` from a pos-sorted list, in sorted order.

    The multisnp-allele-check replacement for ``binary_search`` (whose pivot rule,
    ``pos == end`` walk and pivot/right/left order are legacy quirks).
    """
    if end is None or not sites:
        return []
    pos_list = positions if positions is not None else [s["pos"] for s in sites]
    lo = bisect_left(pos_list, start)
    hi = bisect_left(pos_list, end)
    return list(sites[lo:hi])


def binary_search(start, end, informative_sites):
    matches = []
    query_start = 0
    query_end = len(informative_sites) - 1
    query_start_prev = -1
    query_end_prev = -1
    while len(matches) <= 0 and query_end > -1:
        # if the query region converges, no sites in read
        if query_start > query_end:
            break
        # if the query region isn't changing, no sites in read
        if (query_start == query_start_prev) and (query_end == query_end_prev):
            break

        query_start_prev = query_start
        query_end_prev = query_end
        query_pos = int((query_end + query_start) / 2)
        # if the query position is between the start and the end of the read, we've arrived
        if start <= informative_sites[query_pos]["pos"] < end:
            # keep the one that we found
            matches.append(informative_sites[query_pos])

            # check the next ones to see if they also fit the bill
            for isite in informative_sites[query_pos + 1:]:
                if start <= isite["pos"] <= end:
                    matches.append(isite)
                else:
                    break
            # and the previous ones
            for isite in informative_sites[:query_pos][::-1]:
                if start <= isite["pos"] <= end:
                    matches.append(isite)
                else:
                    break
            break
        elif informative_sites[query_pos]["pos"] > start:
            # move left, position is too high
            query_end = query_pos - 1
        elif informative_sites[query_pos]["pos"] < start:
            # move right, position is too low
            query_start = query_pos + 1
    return matches


def match_informative_sites(reads, informative_sites, config=None):
    """
    Given a list of pysam reads,
    and a dictionary of lists of informative sites,
    return the informative sites that are in the reads.
    Pasing in chrom because the pysam object keeps getting it wrong

    With the multisnp-allele-check heuristic, sites are found with ``bisect``
    over ``[start, end)`` and a read is rejected only if the alleles it actually
    shows imply different parents (legacy rejects whenever the covered sites
    disagree on which parent is the alt parent, whatever the read's bases).
    """
    if heuristic_on(config, "multisnp-allele-check"):
        return _match_informative_sites_by_allele(reads, informative_sites, config)
    matches = {}

    # reads are stored by whether they support ref or alt alleles
    for ref_alt in reads:
        matches[ref_alt] = []

        for read in reads[ref_alt]:
            site_matches = binary_search(
                read.reference_start, read.reference_end, informative_sites
            )

            if len(site_matches) > 0:
                ref_parents = set()
                alt_parents = set()
                for match in site_matches:
                    ref_parents.add(match["ref_parent"])
                    alt_parents.add(match["alt_parent"])
                if len(ref_parents) != 1 or len(alt_parents) != 1:
                    continue  # indicates a read that supports both parents, which doesn't work biologically
                match_info = {"matches": site_matches, "read": read}
                matches[ref_alt].append(match_info)
    return matches


TEMPLATE_SITE_HEURISTICS = ("site-base-quality", "overlapping-pairs", "multisnp-allele-check")


def template_site_mode(config) -> bool:
    """Informative sites are read per template (read + mate) via ``observe_base``
    whenever site-base-quality, overlapping-pairs or multisnp-allele-check is on."""
    return any(heuristic_on(config, h) for h in TEMPLATE_SITE_HEURISTICS)


def group_templates(segments):
    """qname -> up to two segments (one per READ1/READ2 bit) in first-seen order.

    The same record can appear more than once (e.g. an SV read supporting both
    breakpoints); identical objects and repeated mate bits are dropped.
    """
    out = {}
    for seg in segments:
        if seg is None:
            continue
        segs = out.setdefault(seg.query_name, [])
        if any(s is seg or (s.flag & 0xC0) == (seg.flag & 0xC0) for s in segs):
            continue
        segs.append(seg)
    return out


def template_site_alleles(segs, sites, positions, config):
    """``[(site, allele)]`` for every site covered by any segment of a template,
    in site order; ``allele`` is the template-level ``observe_base`` call (or None)."""
    read = segs[0]
    mate = segs[1] if len(segs) > 1 else None
    idxs = set()
    for seg in segs:
        if seg.reference_end is None:
            continue
        lo = bisect_left(positions, seg.reference_start)
        hi = bisect_left(positions, seg.reference_end)
        idxs.update(range(lo, hi))
    return [
        (sites[i], observe_base(read, mate, sites[i]["pos"], 1, config)) for i in sorted(idxs)
    ]


def implied_parent(site, allele):
    """Parent whose haplotype shows ``allele`` at an informative site, or None."""
    if allele == site["ref_allele"]:
        return site["ref_parent"]
    if allele == site["alt_allele"]:
        return site["alt_parent"]
    return None


def _match_informative_sites_by_allele(reads, informative_sites, config):
    """Template-level multi-SNP check: a template (both mates) is rejected only if
    the alleles it shows imply different parents. Only sites with a usable call
    are emitted, so a margin- or consensus-excluded site cannot be credited later."""
    positions = [s["pos"] for s in informative_sites]
    matches = {}
    for ref_alt in reads:
        matches[ref_alt] = []
        for segs in group_templates(reads[ref_alt]).values():
            usable = []
            implied = set()
            for site, allele in template_site_alleles(segs, informative_sites, positions, config):
                parent = implied_parent(site, allele)
                if parent is not None:
                    implied.add(parent)
                    usable.append(site)
            if not usable or len(implied) > 1:
                continue  # the template's own bases put it on both parents' haplotypes
            matches[ref_alt].append(
                {"matches": usable, "read": segs[0], "mate": segs[1] if len(segs) > 1 else None}
            )
    return matches


def phase_matches_by_template(matches, config, reads=None):
    """Template-level ``phase_by_reads`` (see ``template_site_mode``).

    Each template is credited once per covered site, with the allele from
    ``observe_base(read, mate, ...)``: mates that disagree (overlapping-pairs)
    or a base failing quality/margins gives no credit. ``reads`` (the ref/alt
    read groups) supplies a mate that covered no site itself.
    """
    origin_parent_data = {}
    for ref_alt in matches:
        pool = group_templates(reads.get(ref_alt, [])) if reads else {}
        sites_by_q = {}
        segs_by_q = {}
        for mi in matches[ref_alt]:
            q = mi["read"].query_name
            sites = sites_by_q.setdefault(q, {})
            for s in mi["matches"]:
                sites.setdefault((s["pos"], s["ref_allele"], s["alt_allele"]), s)
            segs_by_q.setdefault(q, []).extend([mi["read"], mi.get("mate")])
        for q, sites in sites_by_q.items():
            segs = group_templates(segs_by_q[q] + pool.get(q, []))[q]
            read = segs[0]
            mate = segs[1] if len(segs) > 1 else None
            for key in sorted(sites):
                match = sites[key]
                if len(origin_parent_data) == 0:
                    origin_parent_data[match["ref_parent"]] = []
                    origin_parent_data[match["alt_parent"]] = []
                allele = observe_base(read, mate, match["pos"], 1, config)
                if allele == match["ref_allele"]:
                    read_origin = "ref_parent"
                elif allele == match["alt_allele"]:
                    read_origin = "alt_parent"
                else:
                    continue
                if read_origin == "ref_parent":
                    parent = match["alt_parent"] if ref_alt == "ref" else match["ref_parent"]
                else:
                    parent = match["ref_parent"] if ref_alt == "ref" else match["alt_parent"]
                origin_parent_data[parent].append([read, match["pos"]])
    return origin_parent_data


if __name__ == "__main__":
    sys.exit("Import this as a module")
