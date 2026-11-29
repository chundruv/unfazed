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


def _match_informative_sites_by_allele(reads, informative_sites, config):
    positions = [s["pos"] for s in informative_sites]
    matches = {}
    for ref_alt in reads:
        matches[ref_alt] = []
        for read in reads[ref_alt]:
            site_matches = sites_in_span(
                read.reference_start, read.reference_end, informative_sites, positions
            )
            if not site_matches:
                continue
            implied = set()
            for site in site_matches:
                allele = observe_base(read, None, site["pos"], 1, config)
                if allele is None:
                    continue
                if allele == site["ref_allele"]:
                    implied.add(site["ref_parent"])
                elif allele == site["alt_allele"]:
                    implied.add(site["alt_parent"])
            if len(implied) > 1:
                continue  # the read's own bases put it on both parents' haplotypes
            matches[ref_alt].append({"matches": site_matches, "read": read})
    return matches


if __name__ == "__main__":
    sys.exit("Import this as a module")
