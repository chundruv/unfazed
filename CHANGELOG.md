# Changelog

## 2.0.0

Accuracy and speed release. Command-line flags, the `UOPS`/`UET` FORMAT tags,
the GT convention (`1|0` paternal, `0|1` maternal) and the 9- and 13-column BED
layouts are unchanged. v1.0.3 remains available from Bioconda and the v1.0.3
tag.

### Release gate (pre-registered; in-repo NA12878 chr22 data)

The switch set was chosen on tune blocks only. The 40 hold-out blocks were
then scored once (full-depth ~32x track, `-t 1`, `PYTHONHASHSEED=0`), with the
2.0.0 defaults, with every switch off (the Step 5 reference), and against the
sealed v1.0.3 reference, which a fresh v1.0.3 run reproduced exactly.
Concordant / discordant calls of phased (phased / total):

| Hold-out stratum | v1.0.3 | Step 5 (all switches off) | 2.0.0 |
|---|---:|---:|---:|
| SNV pseudo-DNMs | `960 / 0` of `960` (`960 / 1521`) | `960 / 0` of `960` | `960 / 0` of `960` |
| INDEL pseudo-DNMs | `85 / 1` of `86` (`86 / 144`) | `85 / 1` of `86` | `90 / 1` of `91` (`91 / 144`) |
| SV events | `7 / 0` of `7` (`7 / 13`) | `7 / 0` of `7` | `7 / 0` of `7` |

- A2 (2.0.0 vs Step 5) and A4 (2.0.0 vs v1.0.3) pass on every gated stratum,
  so the four switches ship. The all-switches-off fallback would also have
  passed A4. Wilson and block-bootstrap 95% CIs, the per-genotype and per-type
  SV breakdowns and the 15x track are in `bench/results/step8_release_gate.json`.
- Tune blocks: INDEL `65 / 0` of `65` (v1.0.3 `60 / 1` of `61`); SNV and SV
  unchanged.
- 15x track (descriptive): hold-out INDEL `79 / 2` of `81` (v1.0.3 `76 / 3` of
  `79`); tune SV `12 / 0` of `12` (v1.0.3 `11 / 0` of `11`).
- On this data the accuracy gain is in INDELs. The Step 5 defect fixes leave the
  full-depth truth counts unchanged here; they matter for cases these inputs barely contain
  (PAR boundaries, male X/Y SVs, contradictory evidence, decomposed records),
  each covered by unit tests.

### Defaults changed

- Four read-selection switches are now on by default, chosen by the
  pre-registered tune-only ablation (`bench/results/step6_ablation_tune.json`)
  and confirmed by the single hold-out run above:
  - `cigar-qc`: the read filter counts CIGAR operations other than M/= (v1.0.3
    counted every operation).
  - `primary-mate`: mate lookups use only the primary mate record, so a
    secondary or supplementary record no longer causes the pair to be rejected.
  - `indel-cigar`: INDEL alleles are read from the CIGAR after left/right
    normalisation, within a repeat-aware shift window, at template level; reads
    with a different indel count as neither allele.
  - `max-reads`: at most `--max-reads` (default 100) templates per locus, chosen
    by the lowest crc32 of the read name; for SVs after filtering to supporting
    reads. Internal depth ceilings: 5,000 records at point loci, 25,000 in SV
    windows.
- Not adopted: `template-chaining` with minimum support 1 and at most 2 hops
  looked better on tune SNVs (descriptive run) but was not selected by the
  pre-registered rule; adopting it would be a separate, human decision.
- The other eleven switches (`fragment-length`, `sv-banned-reads`,
  `sv-pair-model`, `sv-site-windows`, `cnv-kid-quality`, `het-site-kid-quality`,
  `site-base-quality`, `overlapping-pairs`, `multisnp-allele-check`,
  `template-chaining`, `strict-ambig-both`) stay off. They are internal
  (`PhasingConfig.heuristics`), not CLI flags.

### Fixed (wrong or lost calls)

- PAR tables were swapped between GRCh37 and GRCh38 and compared 1-based
  coordinates with 0-based starts; they now hold the GRC coordinates 0-based
  half-open, and any overlap with a PAR blocks sex-chromosome autophasing.
- Male non-PAR SVs on X/Y are autophased (they were dropped as
  `SEX-CHROM,SEX-CHROM`); SEX-CHROM records keep `UET=6`.
- Evidence summary: read-backed and allele-balance evidence that contradict
  each other is reported as `AMBIGUOUS_BOTH` (`UET=5`) instead of `UET=2`;
  reads are no longer double-counted; one unambiguous and one ambiguous modality
  report the unambiguous one; ambiguous allele balance reports origin
  `dad|mom`.
- `UOPS` for `UET=2` rows is now the size of the de-duplicated union of origin
  sites (v1.0.3 could report 3 while listing 4 sites).
- DNM REF/ALT come from the DNM VCF instead of a re-query of `--sites`; VCF
  record keys include `(ref, alt)`, so decomposed records at one position no
  longer overwrite each other. BED DNMs need an exact `start` match in
  `--sites`. INDEL BED convention: `start` = 0-based anchor base, `end = start +
  len(REF)`.
- DUP allele-balance phasing uses discrete parental genotypes (the
  shared-allele filter was inverted).
- Site finding: one interval-merged sweep replaces two diverging code paths
  (fixes a `KeyError` on SV `end` keys and dropped right-breakpoint sites); the
  DNM's own span is excluded from informative sites.
- `.bed.gz` input is read as text; unsupported BED SV types and multiallelic
  VCF DNMs are skipped with a reason; GT is rewritten only for diploid
  heterozygous calls (haploid and `1/1` GTs are kept).
- Worker exceptions are no longer swallowed: an unexpected error aborts with
  the variant named (see `--on-error`), and expected skips are summarised on
  stderr.

### Speed

- Handles are opened once per worker (at most 8 kept open per worker), the
  insert-size scan runs once per active BAM, informative sites come from one
  merged tabix sweep, and BAM reads come from pooled window fetches that
  reproduce `pysam`'s `mate()` exactly instead of one random seek per mate.
- DNMs run in kid-grouped chunks. With `-t > 1` chunks run in spawned worker
  processes: threads were measured at 0.78x at `-t 4` against the 2.0x gate,
  processes at 1.59x (`bench/results/step7_executor_gate.json`). Scripts that
  call `unfazed()` with `-t > 1` need an `if __name__ == "__main__":` guard.
- Output is byte-identical across `-t`, `PYTHONHASHSEED` and resumed runs.

### Added

- `--checkpoint-dir DIR`: per-chunk result shards plus `manifest.json`; a re-run
  with the same inputs and options reuses finished chunks. Nothing is written
  without it.
- `--on-error {abort,skip}` (default `abort`): with `skip`, a variant that
  raises is skipped and counted as `error_<ExceptionClass>` in the skip summary.
- One VCF header line, `##unfazedDeps=pysam=…;cyvcf2=…;numpy=…`.

### Changed flags

- `--max-reads` (default 100) now means templates kept per locus and takes
  effect, since `max-reads` is on by default.
- `--multiread-proc-min` is accepted but has no effect (site finding is always
  one merged pass).
- `--evidence-min-ratio` is parsed as a float.

### Compatibility notes

- With all switches off, output equals the Step 5 reference on every in-repo
  golden cell (`test/unit/test_release.py`); against v1.0.3 the audited row
  changes are in `test/golden/expected/step5_golden_diff.json`, and the 2.0.0
  defaults change no golden row beyond that
  (`test/golden/expected/step8_golden_diff.json`).
- Library use: functions called without a `PhasingConfig` (e.g. the low-level
  read collectors) keep every switch off, while the phasing entry points that
  build a default `PhasingConfig` get the four 2.0.0 defaults. Pass
  `heuristics=ALL_HEURISTICS_OFF` (from `unfazed.utils`) to reproduce the Step 5
  behaviour; a partial `heuristics` mapping overrides the defaults key by key.
- `indel-cigar` measures repeat tracts from `--reference` when one is given
  (always the case for CRAM input) and otherwise from the read sequence and MD
  tag. The truth runs used BAM input without `--reference`, so the reference
  path is covered only by synthetic unit tests.
- Accuracy and speed figures come from the in-repo region-sliced NA12878 chr22
  BAM and synthetic cohorts built from it; they do not represent production
  workloads.
