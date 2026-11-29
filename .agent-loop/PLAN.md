# Unfazed Phasing Accuracy & Speed Improvement Plan (rev. 5)

## Goal & Success Criteria

Goal: phase more *de novo* variants to a parent (yield), pick the right parent more often (accuracy), and cut runtime. The CLI, VCF `FORMAT` fields and BED layouts stay compatible.

**Evidence tags.**
- **[read]**: verified from source, tests or data, either by me or by the reviewer's measurement (noted where it applies).
- **[predicted]**: follows from the code; Step 1 confirms it by running unmodified code.
- **[hypothesis]**: needs measurement.

### Accuracy (A)

**Truth strata.**
- There are three gated strata:
  1. SNV pseudo-DNMs.
  2. INDEL pseudo-DNMs.
  3. All Mendelian-informative SV events.
- Descriptive breakdowns that are reported but never gated:
  - SVs, by parental genotype: (0/1, 0/0), (1/1, 0/0), (1/1, 0/1).
  - SVs, by type.
  - A 15x downsampled BAM track.
- Gates run only on the full-depth BAM (~32x).

**Frozen truth-error exclusions.** These rules live in `bench/truth/eval_truth.py`. Step 1 records their SHA-256 together with the truth tables, before any evaluation.
- **SNV/INDEL pseudo-DNMs (GATK `AD`/`GQ`).** Exclude a row if:
  - any trio member has GQ < 20, or
  - a parent called homozygous has ≥ 2 reads, or AB ≥ 0.05, for the allele it is called not to carry, or
  - the kid's AB is outside [0.2, 0.8].
- **SVs (SVTyper `RO`/`AO`/`AB`, no `AD`).** Exclude a row only if a trio member has GQ < 20. SVTyper's breakpoint AB is routinely 0.10–0.20 for true heterozygotes, so AB rules would wrongly drop real events. Per the reviewer's measurement, all 31 events survive, including the only DUP.

Every remaining discordant call counts. A discordance cannot be explained away after the fact.

**A1 — Step 5 defect fixes, gated on tune blocks only.**
- For each stratum: `n_discordant(Step 5) ≤ n_discordant(v1.0.3)`.
- Any concordant v1.0.3 call that Step 5 loses must now be reported as `AMBIGUOUS_*` (UET 3, 4 or 5). This is checked mechanically.
- Step 5 comes with a row-by-row golden diff. Its output becomes the reference for Step 6.

**A2 — Step 6 switches, evaluated in Step 8 (tune blocks for selection, then one run on hold-out blocks).** Compared with the Step 5 reference, for each gated stratum:
- `n_concordant` must be ≥ the reference.
- If `n_phased ≥ 100`: the discordance rate may rise by at most 1.0 percentage point.
- If `n_phased < 100`: `n_discordant` must be ≤ the reference.

**A3 — correctness unit tests.** Each bug gets a unit test whose expected values are derived outside `unfazed`:
- PAR boundaries.
- Male X/Y SV autophasing.
- The `summarize_record` state machine.
- Genotype (GT) preservation.
- The DUP matrix.
- Record-key collisions.
- The INDEL BED convention.

**A4 — release gate against v1.0.3.** On the hold-out blocks, per gated stratum, on the full-depth track, the frozen 2.0.0 configuration must have:
- `n_concordant ≥ v1.0.3`, and
- `n_discordant ≤ v1.0.3` when n < 100, or a discordance rate at most v1.0.3's + 1.0 percentage point when n ≥ 100.

If A4 fails, no switches are re-selected on hold-out data. The release falls back to the all-switches-off configuration, which must itself pass A4; otherwise the human decides.

**Reporting.** Every result shows `n_phased / n_total`, the number of blocks, Wilson 95% CIs and block-bootstrap 95% CIs.

### Speed (S)

**S1 — I/O operation limits.** Deterministic and safe to run in CI. Enforced from Step 4 by counting wrappers on the in-repo SNV (82) and SV (51) runs at `-t 1`.

| Operation | Limit |
|---|---|
| `AlignmentFile` opens | 1 per configured BAM path per worker |
| Sites-VCF opens | ≤ 1 per site-finding pass per worker |
| `fetch` calls per SNV | ≤ 1 + number of het-site clusters |
| `fetch` calls per SV | ≤ 2 + number of het-site clusters |
| `bamfile.mate()` fallback calls | ≤ 1% of the legacy count |
| Insert-size scans | 1 per active BAM per run, done by the coordinator |

**S2 — benchmarks.** Recorded, not a CI gate. They measure wall and CPU seconds per variant, peak RSS, `-t 1/2/4` scaling, and I/O wait, on the in-repo data and the synthetic cohorts (Design §1), with warm and cold page cache.
- README baseline: 7.3 s wall and 13.8 s CPU per variant.
- Provisional target: at least 3× lower CPU s/variant at `-t 1` on the synthetic SNV cohort after Step 4.
- The final target comes from the Step 1 profile.
- `bench/README.md` states that these numbers do not represent production until real data is supplied.

**S3 — determinism.** From Step 2, raw VCF and BED output is byte-identical:
- across `-t 1/2/4`,
- across `PYTHONHASHSEED` values,
- from Step 7, between an interrupted-then-resumed run and an uninterrupted run.

Normalisation is applied only when comparing with v1.0.3 goldens.

### Compatibility (C)

- **C1. Flags.** Every existing flag stays accepted.
  - `--multiread-proc-min` becomes a documented no-op.
  - `--max-reads` keeps default 100 and means "maximum templates per locus". It is effective only if Step 8 accepts the `max-reads` switch; otherwise it is documented as a no-op.
  - `--evidence-min-ratio` becomes `float`.
  - New optional flags: `--checkpoint-dir` and `--on-error {abort,skip}` (default `abort`).
- **C2. Outputs.** Unchanged:
  - The tag definitions for `UOPS`/`UET`.
  - The GT convention (`1|0` paternal, `0|1` maternal).
  - The 9- and 13-column BED layouts.
  - VCF/BED bodies and headers, except for one `##unfazedDeps=` VCF header line. Skip summaries go to stderr and the checkpoint manifest, never into outputs.
  - `UOPS` values change only for UET=2 rows, where they become the size of the deduplicated union of sites (a bug fix, recorded in the CHANGELOG).
- **C3. Release.** Version 2.0.0 with a `CHANGELOG.md`. v1.0.3 can be reproduced from Bioconda (`README.md:28`) or the v1.0.3 tag.

---

## Audit Findings

### A. Bugs that cause wrong calls or lost calls [read]

1. **PAR tables swapped between builds** (`unfazed/utils.py:26-43`).
   - Each table's PAR2 end + 10 kb equals the *other* build's chromosome length.
   - The tables are 1-based while `denovo["start"]` is 0-based.
   - Three duplicated `autophase*` checks look only at `start`.
2. **Male non-PAR SVs are never autophased.**
   - `return True` is missing (`sv_phaser.py:354`).
   - The merge then builds `"SEX-CHROM,SEX-CHROM"` (`:484-492`), and the call is dropped.
3. **`summarize_record`** (`unfazed.py:206-299`):
   - The `AMBIGUOUS_BOTH` branch can never be reached (`:242`, `:267`), so contradictions are reported as UET=2.
   - Reads are appended twice (`:256-258`, `:283-285`).
   - The maternal branch is missing `ambig = False` (`:286-288`).
   - Sites leak into the output: UOPS 3 is reported while 4 sites are listed (`sv_test:55`).
   - The origin is `None` for `AMBIGUOUS_ALLELE-BALANCE` (`:293`).
4. **DNM REF/ALT is re-queried from `--sites`.**
   - `read_vars_vcf` drops REF/ALT (`unfazed.py:69-90`).
   - `get_refalt` queries a 1-based window with a 0-based position (`snv_phaser.py:73-84`).
5. **Record-key collision.** `{chrom}_{start}_{end}_{sample}_{vartype}` (`unfazed.py:394`, `snv_phaser.py:202`, `sv_phaser.py:172`) merges decomposed VCF records that share coordinates but have different ALTs.
6. **`find` and `find_many` diverge.**
   - SV `end` keys raise `KeyError` in whole-region mode (`informative_site_finder.py:392-395,415`); the error is swallowed under threads.
   - Sites at the right breakpoint are dropped (`:451`).
   - The `chr` prefix is compared against `variant.CHROM` without normalisation.
   - The DNM dicts are mutated by two `find` passes.
7. **SV site windows.**
   - The end window is added only if `end − start > d` (`:32`).
   - Het sites inside a deletion are not excluded.
8. **Self-exclusion.**
   - An INDEL DNM's own `--sites` record is already dropped by the biallelic-SNV filter (`:239-244`).
   - The rule `(end − start) < 20` (`:253`) fails to exclude SNV sites *inside* deletions of 20 bp or more.
9. **Insert size** (`read_collector.py:11-25,181,395,511`):
   - Strand-asymmetric `abs(tlen − 2·READLEN)`.
   - A scalar percentile makes the SD 0.
   - Sampling takes the first N reads of the file.
10. **DUP shared-allele filter is inverted** (`informative_site_finder.py:107-125`, README.md:20). It also uses a continuous sum of parental ABs instead of discrete genotypes.
11. **No kid GQ/AB checks in CNV allele balance** (`:286-295`).
12. **Downstream mate bridges lost.** `fetched_reads` is overwritten with `[R2, R1]` (`read_collector.py:222`), and the check at `:117-121` only looks at element 0.
13. **Multi-SNP rejection ignores the read's actual bases** (`site_searcher.py:69-75`). The search adds a site at `pos == end` only if some site is strictly inside `[start, end)` (`:24-40`).
14. **Read-level defects.**
    - Overlapping FR pairs are rejected (`:207-214,411-418`).
    - `CIGAR_MAP[True]` is always truthy (`:49`).
    - INDEL matching indexes the expanded CIGAR by query offset (`:270-289`).
    - There is no base-quality check at the DNM site for SNVs (`get_allele_at`, `:56-73`) or at informative sites (`snv_phaser.py:29-34`).
    - A template whose two mates both cover the DNM site is evaluated once per mate, so it can land in both the alt and ref sets (`:394-425`).
    - `banned_reads` is reset at each breakpoint (`:498`).
    - `pysam`'s `mate()` can return a secondary or supplementary record that overlaps the mate's position. `goodread` then rejects it and the pair is lost (verified against pysam's `mate()` source).
15. **I/O.**
    - `.bed.gz` is opened `"rb"` (`unfazed.py:44`).
    - Unsupported BED SV types become `POINT` (`:29-31`).
    - Haploid GTs raise `IndexError`, and `1/1` is overwritten to a heterozygous phase (`:404-412`).
    - BED and read ordering are nondeterministic (`:497-499`).
    - `.format` is missing in messages (`informative_site_finder.py:226,430`).
    - `--evidence-min-ratio` is parsed as `int`.
16. **Harmless:** the dead male-`chrX` filter (`:247-250`) and the leaked `het_site["pos"]` (`read_collector.py:242-247`).

### B. Speed hypotheses (ranked by the Step 1 profile)

- **H1.** Files reopened for every variant.
- **H2.** Insert-size scans repeated per module and per thread.
- **H3.** Random seeks in `mate()`.
- **H4.** Per-read lists of positions and CIGAR operations.
- **H5.** The O(sites × DNMs) scan in `find_many`, plus eager AD/GQ decoding.
- **H6.** GIL contention.

### C. Test suite and test data

1. `unfazed_snv_test.sh:331,347` has `-t 1\` before `if`, which is a syntax error [predicted]. The `test/data/autophase*` fixtures are missing.
2. `unfazed_sv_test.sh:201` uses the wrong variable, which hides the set-ordered assertion at `:218`.
3. The SV VCF and BED assertions disagree for the same input (UOPS 29/30/22/16/64 vs 19/23/6/26). Step 1 settles this with repeated capture runs.
4. **Data provenance.** Corrected from rev. 4 using the reviewer's samtools measurement; Step 1 re-checks it.
   - `NA12878.bam` is GRCh37 (`b37`) and contig `22` only.
   - It covers 4,058,430 bp in 81 islands, where an island boundary is a gap > 15 kb. A 77-island count would need a gap > 22 kb.
   - Mean depth is 32.45x and median 32x.
   - It contains 1,653 unmapped mate records placed on `22`.
   - It was region-sliced, so reads near island edges lack their mates.
   - Rev. 4's "~180x / 77 islands" was wrong: read bases had been divided by ~820 kb instead of the 4.06 Mb actually covered.
5. `trio_hets_snvs_chr22.bed:3` labels a C>T SNV (`…_phased.vcf:227`) as INDEL. The repo does not define an INDEL BED convention.
6. `requirements.txt:3` lists `numpy` without a version pin.
7. **SV truth.**
   - The SVs are inherited, not *de novo*.
   - 38 of 51 rows are Mendelian-informative, giving 31 events.
   - 6 rows are 0/1 × 1/1.
   - Only 1 DUP and 0 INV events are informative. DUP/INV phasing therefore cannot be validated in-repo.

---

## Key Assumptions & Decisions

- **[User]** Yield, accuracy and speed are all in scope. No files change during planning.
- **[Repo evidence]** Public interfaces: the CLI (`__main__.py:19-225`), `UOPS`/`UET`, the GT convention, and the BED layouts (`unfazed.py:337-516`).
- **[Repo evidence]** SNV proxies are heterozygous in all three samples (`test/data/readme:4`). Truth for SNVs and INDELs therefore comes from leave-one-out pseudo-DNMs.
- **[Decision]** No `--legacy-phasing` flag. Goldens and A4 protect users.
  - Step 5 contains only fixes for wrong or lost calls; all read-selection changes are Step 6 switches.
  - Hold-out data is used exactly once.
  - CLI defaults stay as they are.
- **[Decision]** Gates run on the three top-level strata at full depth. The parental-genotype breakdown, the per-type breakdown and the 15x track are descriptive only.
- **[Decision]** Deferred:
  - Long reads.
  - DEL:ME/DUP:TANDEM.
  - Allele inference from pileups.
  - DUP/INV discordant-pair models (no truth data in the repo).
  - A simulated benchmark.
- **[Unknown; human decides]**
  - The production workload.
  - External truth data.
  - Whether a reviewed accuracy regression against v1.0.3 may ship.
  - Whether to keep the 15x track.

---

## Architecture & File-by-File Changes

### 1. Harness (Step 1; no changes to `unfazed/`)

- **Goldens** (`test/golden/{capture.sh,compare.sh,normalize.py,expected/}`):
  - Repair the test scripts (C1 and C2) and regenerate stale assertions from real output.
  - Relabel or document the mislabelled fixture row.
  - Generate `test/data/autophase*` (GRCh37 X).
  - Matrix: {SNV, SV} × {VCF→VCF, VCF→BED `--verbose`, BED→BED `--verbose`} × {default, `--include-ambiguous`}, plus cells with `-t 2` and `--multiread-proc-min 1`.
  - Capture each cell 3 times (`PYTHONHASHSEED` 0/1/2; `-t 1` and `-t 2`). Freeze a cell only if all runs agree; otherwise document the variance.
- **Blocks** (`bench/truth/blocks.py`):
  - Islands are the BAM's covered intervals (depth > 0), merged when separated by < 15,000 bp.
  - Blocks alternate tune/hold-out by parity, jointly for all strata.
  - Step 1 writes the derived count into the truth manifest; the reviewer measured 81.
- **Pseudo-DNMs** (`build_pseudo_dnms.py`). Biallelic sites from `trio_snvs_chr22.vcf.gz` where:
  - The kid is HET.
  - The parents are (HOM_REF, HET or HOM_ALT) or (HET, HOM_ALT).
  - The site passes the SNV/INDEL exclusions.
  - The site is > 10 bp from proxy DNMs, with no other variant within ±1 bp.
  - The site lies at least **M_edge = L + 2·READLEN** inside an island edge, where L is the insert size measured in Step 1. This keeps the pseudo-DNM's own reads and their mates inside the slice.

  Counts come from the rule and are recorded, not hard-coded; the reviewer estimated ~3,400 SNV+INDEL before the edge margin and 145 INDELs inside islands. Pseudo-DNMs stay in `--sites`. A Step 1 instrumented test proves that each pseudo-DNM's own record never appears in its candidate or het site lists (`informative_site_finder.py:239-256`).
- **SV truth** (`sv_truth.py`):
  - 38 informative rows: kid 0/1, parental GQ ≥ 20.
  - For 0/1 × 1/1 parents, ALT is attributed to the 1/1 parent (both parents carry the CNV).
  - Rows are grouped into 31 events when they share SVTYPE, truth parent and ≥ 50% reciprocal overlap. Overlapping deletions on opposite haplotypes (in trans) stay separate.
- **Evaluation** (`eval_truth.py`):
  - Applies stratum-scoped exclusions.
  - Writes checksums.
  - Reports yield, `k/n`, Wilson and block-bootstrap CIs, a per-UET breakdown and the descriptive breakdowns.
- **15x track** (`downsample_bam.py`):
  - Measured depth = mean depth over covered bases.
  - Fraction = `min(1.0, 15 / measured)`.
  - Reads are kept when their qname's `crc32` falls under the fraction, so mates stay together.
  - Descriptive only.
- **Synthetic cohorts** (`make_synthetic_cohort.py`):
  - SNV cohort: 15 kids × 82 = 1,230 DNMs. Each kid draws a different deterministic set of positions from the proxies and pseudo-DNMs.
  - SNV sites file: a 600-sample BCF that keeps every chr22 record (local only), plus an islands-only version for CI's S1 counts.
  - SV cohorts: 8 kids (408 SVs) and 20 kids (1,020 SVs). Positions are limited to the 51 events; this is documented.
  - Each kid gets its own BAM copy.
  - `profile.sh` records warm and cold cache runs (cold needs root, so it is optional), I/O wait, cProfile, `/usr/bin/time`, and operation counts.
- **Dependencies:**
  - Pin `numpy` to the version resolved in the Step 1 environment, verified importable with the `cyvcf2==0.31.0` and `pysam==0.22.1` wheels.
  - Add `requirements-dev.txt`.
  - Run `pytest` from `runtests.sh` and CI.

### 2. Config, handles, determinism (Step 2; output identical)

- A frozen `PhasingConfig` replaces all module globals and carries the `fixes`/`heuristics` switch tables.
- `strip_chr` helper and contig resolvers built from file headers.
- A thread-local `WorkerContext` caches handles keyed by the configured path string.
- `concordant_upper_len` is computed once per BAM with the legacy formula.
- Read names and sites (numeric) are sorted, and BED rows are sorted by `(chrom, start, end, kid, vartype)`. With this in place, S3 holds on raw output.

### 3. Unified site finding and loud failures (Step 3)

- One interval-merged tabix sweep replaces both paths. It reproduces `get_position` exactly, including the quirk at `:32`.
  - Sites are matched by `bisect` on 1-based `POS` and deduplicated by position.
  - GT is decoded first; AD/GQ only when needed.
  - Each pass gets fresh lists, and sentinel values are guarded.
  - The speed-up from `cyvcf2(samples=...)` is measured.
- **`site_searcher.binary_search` stays verbatim in Step 3.** Its pivot rule (`start ≤ pos < end`), its walk that includes `pos == end` only when a pivot exists, and its match order (pivot, then right, then left) feed the order-dependent `connect_reads`. It is replaced only under the Step 6 switch `multisnp-allele-check`.
- Every future is `.result()`-ed.
  - Expected skips become structured reasons, summarised **on stderr** (unless `--quiet`).
  - Unexpected exceptions abort and name the variant key; Step 7 adds `--on-error skip`.

### 4. Pooled window reads with exact `mate()` replication (Step 4; output identical)

- `ref_to_query_pos` uses CIGAR arithmetic, and CIGAR operations are counted from tuples.
- Target intervals are padded by M = L + 2·READLEN and merged, giving at most 1 (SNV) or 2 (SV) + het-cluster fetches.
- **Exact replication of `mate()`.** pysam's `mate()` fetches `[mpos, mpos+1)` on `mtid` and returns the first record in file order with the same qname and the opposite READ1/READ2 bit, whatever its flags. The pooled lookup copies this:
  - Every record (all flags) is stored in file order under `(qname, READ1/READ2 bit)`, deduplicated by `(flag, reference_id, reference_start, cigarstring)`.
  - The lookup returns the first record with the opposite bit and `reference_id == mtid` whose span overlaps `mpos`.
  - **Unmapped records** (`reference_end is None`) are treated as spanning `[pos, pos+1)`, as htslib does. This avoids a `TypeError` on the 1,653 placed-unmapped records.
  - `bamfile.mate()` is used only when `mpos` lies outside every fetched window.
- Reads are filtered against the legacy intervals, in coordinate order.
- `group_reads_by_haplotype`/`connect_reads` and the per-breakpoint `banned_reads` stay verbatim.

### 5. Fixes for wrong and lost calls (Step 5; on by default; A1)

- **PAR:**
  - Correct the tables (GRC: GRCh37 X/Y 155,270,560 / 59,373,566; GRCh38 156,040,895 / 57,227,415).
  - Store them 0-based half-open.
  - Use one `is_autophaseable` helper.
  - Block autophasing on any overlap with a PAR.
- **SV autophasing:** add `return True`; SEX-CHROM records skip the merge (UET=6).
- **`summarize_record` (`fix-ab-contradiction`):**
  - Read-backed and allele-balance agree: UET=2, deduplicated union of sites and reads, `evidence_count = len(union sites)`.
  - They contradict: `AMBIGUOUS_BOTH` (UET=5), origin `dad|mom`.
  - One unambiguous and one ambiguous: report the unambiguous modality alone, with its own evidence.
  - Allele-balance ambiguous only: `AMBIGUOUS_ALLELE-BALANCE`, origin `dad|mom`.
- **REF/ALT and record key (`fix-refalt`):**
  - VCF DNMs carry REF/ALT.
  - BED DNMs need an exact `start` match in `--sites`, with the kid HET or HOM_ALT and a single ALT; otherwise skip with a reason.
  - VCF-input keys add `(ref, alt)`, in both the phasers and `write_vcf_output`.
  - **INDEL BED convention:** `start = variant.start` (0-based anchor base) and `end = start + len(REF)`. Documented and tested with a synthetic insertion and deletion.
  - Self-exclusion covers the full `[start, end)` span for SNV/INDEL types.
- **DUP (`fix-dup-check`):** gate on discrete parental genotypes:
  - {HOM_REF, HOM_ALT}: accept both directions.
  - {HET, HOM_REF}: accept only kid AB ≥ 0.67.
  - {HET, HOM_ALT}: accept only kid AB ≤ 0.33.
- **I/O and GT:**
  - `.bed.gz` opened `"rt"`.
  - Unsupported BED SV types and multiallelic VCF DNMs skipped with a reason.
  - GT rewritten only for diploid HET.
  - `.format` fixes, dead-code removal, float `--evidence-min-ratio`, `##unfazedDeps=`.

### 6. Read-selection and heuristic switches (Step 6; all off by default; output equals Step 5 when off)

**Shared helper `observe_base(template, ref_pos, alleles)`.** Used at the DNM site, at bridging het sites and at informative sites.
- It returns an allele only if:
  - BQ ≥ `min_gt_qual`;
  - `4 ≤ qpos < len(query_sequence) − 4`;
  - for MNVs, the CIGAR is contiguous M/=/X;
  - when both mates cover the position, they agree.
- Otherwise it returns `None`.
- The switches `site-base-quality` (BQ and margins) and `overlapping-pairs` (accept overlapping FR pairs, with consensus at the template level) turn its parts on.

**Read selection**
- **`fragment-length`:**
  - Use `|template_length|` of proper, primary, non-duplicate pairs from 16 open-ended streams.
  - Trim to the 99.5th percentile; threshold = mean + `stdevs`·SD.
  - With no pairs, fall back to `search_dist`.
  - The coordinator computes it once per active BAM.
- **`sv-pair-model` (DEL only):**
  - Pass `vartype` in.
  - A DEL discordant pair must be FR, with `implied_len = |tlen| − mean_frag` and `|implied_len − var_len| ≤ max(0.3·var_len, stdevs·sd)`.
  - DUP and INV keep the legacy rule. Their pair models are deferred until truth data exists (DUP n=1, INV n=0).
- **`sv-banned-reads`:** accumulate bans across both breakpoints.
- **`cigar-qc`:** `goodread` counts CIGAR operations not in (0, 7).
- **`primary-mate`:** primary-only mate lookup.

**Site selection**
- **`sv-site-windows`:** always union both breakpoint windows; for DEL read-backed phasing, drop sites strictly inside `(start, end)`.
- **`cnv-kid-quality`:** kid GQ ≥ `min_gt_qual` for DEL and DUP; for DEL, kid AB within the homref/homalt bounds.
- **`het-site-kid-quality`:** require a high-quality kid HET at het sites; parental quality is no longer required at bridge-only sites.

**`template-chaining`** — a template↔het-site graph traversed in synchronous breadth-first waves (BFS), seeded with DNM-alt templates (and DNM-ref templates for SNVs).
- **Pileup het check (always on).** A site may anchor only if, across all templates covering it, both alleles appear with a minor-allele fraction ≥ 0.2. This rejects sites that are really homozygous, whether miscalled or from a shared allele.
- **Joint-polarity score.** `S1 = #(H_alt, X) + #(H_ref, Y)` and `S2 = #(H_alt, Y) + #(H_ref, X)`. Anchor if `max ≥ 2` and `max/(S1+S2) ≥ 0.9`.
- **Conflicts.** Templates that receive conflicting assignments within a wave are removed.
- **Exclusions.** Het sites that violate Mendelian inheritance are excluded.
- **Bridge quality.** Bridging templates need MAPQ ≥ `bridge_min_mapq`; ablation compares `--min-map-qual` against 20.
- **SV seeds.** At least 2 supporting templates.
- **Minimum support of 1** is ablated, with at most 2 hops.

**`multisnp-allele-check`:** replace `binary_search` with `bisect` over `[start, end)`. Infer the parent at each covered site from `observe_base`; reject a template only if those parents differ.

**`indel-cigar`**
- **Normalisation.** Trim the shared suffix, then the shared prefix, giving `pos_t = start + prefix_len`. Normalise once, before the SNV/MNV vs INDEL dispatch. Skip complex delins.
  - **Insertion:** the I operation follows ref base `pos_t − 1`.
  - **Deletion:** D covers `[pos_t, pos_t + len(ref_t))`.
- **Repeat tract.** The tract is the run of the unit around `pos_t`, measured from `--reference` if given, otherwise from the read sequence plus the MD tag.
  - **Shift window:** ± (tract length + 1).
  - **Insertion alt reads:** the inserted bases must equal `alt_t` rotated by `(shift mod len(alt_t))`. The specific rotation is required, not just any rotation.
  - **Deletion alt reads:** exact length within the window; the deleted sequence is checked via MD or the reference when available.
  - **Quality:** BQ ≥ `min_gt_qual` on inserted and anchor bases; read-end margin as in `observe_base`.
- **Ref reads** must span the whole tract plus a 7 bp indel-free flank on each side. Reads carrying a different indel are neither ref nor alt.

**Depth and reporting**
- **`max-reads`:**
  - Per locus, keep at most `--max-reads` (default 100) templates with the lowest `crc32(qname)`.
  - For SVs, apply the cap only after filtering to supporting reads.
  - Internal depth ceilings, not exposed as flags: 5,000 at point loci and 25,000 in SV windows.
- **`strict-ambig-both`:** report `AMBIGUOUS_BOTH` when one modality is ambiguous.

### 7. Chunked execution, checkpoint/resume, executor gate (Step 7)

- **Chunks** (unconditional): DNMs grouped per kid, sorted by (chrom, pos), at a fixed count `C = clamp(ceil(N/(4·threads)), 16, 128)` regardless of genomic span. Site finding inside a chunk uses merged tabix windows.
  - At the README scale (29,029 DNMs, 603 kids) this gives a few hundred chunks rather than about one per DNM.
  - Each worker keeps an LRU of at most 8 handles and closes evicted ones.
- **Coordinator work:** compute `concordant_upper_len` once per active BAM and pass it into chunk inputs, so S1 holds under threads or processes.
- **Checkpoint** (only with `--checkpoint-dir`; otherwise nothing is written to disk):
  - Workers write only `{chunk_sha256}.tmp` and then rename it to `{chunk_sha256}.json` with `os.replace`. The key covers version, `PhasingConfig`, the chunk's DNM keys, and input paths with sizes and mtimes.
  - Only the coordinator updates `manifest.json`, as futures complete, also via `os.replace`. The manifest holds per-BAM `concordant_upper_len` and the skip summary.
  - On resume: valid shards are skipped, BAMs whose chunks are all done are not rescanned, and the merge is deterministic.
- **`--on-error skip`** records the variant and the exception class as a skip reason.
- **Executor (gated):** adopt `ProcessPoolExecutor` (spawn-safe) only if `-t 4` threads give < 2.0× speedup on the synthetic SNV cohort. Otherwise keep threads and record the measurement.

### 8. Ablation, single-shot hold-out, release (Step 8)

**Pre-registered selection rule** in `ablate.py`, run on tune blocks only. Switches are added cumulatively in a fixed order:
1. Read-selection: `fragment-length`, `cigar-qc`, `sv-banned-reads`, `primary-mate`, `sv-pair-model`.
2. Site-selection: `sv-site-windows`, `cnv-kid-quality`, `het-site-kid-quality`.
3. `site-base-quality`, `overlapping-pairs`.
4. `multisnp-allele-check`, `template-chaining`.
5. `indel-cigar`.
6. `max-reads`, `strict-ambig-both`.

A switch is accepted if both hold:
- A2 holds on every gated stratum relative to the current set.
- Either:
  - **Gain switch:** Δ`n_concordant` ≥ max(2, 1% of `n_phased`) in some stratum, and the block-bootstrap 95% lower bound of that Δ is ≥ 0; or
  - **Safety switch** (`cigar-qc`, `max-reads`, `primary-mate`, `strict-ambig-both`): no stratum gets worse.

Marginal (one-at-a-time) results are reported descriptively.

**Then:**
- Freeze the switch vector.
- Run the hold-out once: A2 against Step 5 and A4 against v1.0.3, on the full-depth track, with 15x reported descriptively.
- If it fails, fall back to the all-off configuration, which must pass A4. No per-switch dropping.
- Update defaults, goldens, `test/func/*.sh`, README and CHANGELOG, and set the version to 2.0.0.

---

## Edge Cases, Failure Modes & Safety

- **Contigs and coordinates:** names resolved from headers; `strip_chr` removes the prefix only; query starts clamped to ≥ 1 (tabix) and ≥ 0 (pysam).
- **PAR / sex chromosomes:** any overlap with a PAR blocks autophasing; haploid and `1/1` GTs are kept as they are.
- **Decomposed DNMs:** VCF keys include `(ref, alt)`; BED inputs with duplicate keys are skipped with a reason.
- **Mate records:**
  - Exact `mate()` replication, including secondary, supplementary and placed-unmapped records.
  - Duplicate records from overlapping windows are removed.
  - Region-sliced BAM edges: missing mates behave as in legacy, and truth pseudo-DNMs keep the M_edge margin from island edges.
- **STRs and homopolymers:** ref reads must span the full tract; the shift window grows with the tract; the insertion rotation must match the shift.
- **Shared-allele bridge sites:** rejected by the pileup het check and the joint-polarity score.
- **Truth QC:** exclusion rules are scoped by stratum; the SV-only GQ rule keeps the DUP event.
- **Long runs:** atomic per-chunk shards; a coordinator-only manifest; resume; `--on-error skip`.
- **Memory:** bounded windows, depth ceilings, and an LRU of at most 8 handles per worker.
- Handles are never shared across workers or pickled.

---

## Verification & Test Plan

- **Every step:** `pytest test/unit`; `bash runtests.sh` (functional tests, then pytest, then `test/golden/compare.sh`); truth JSON from `eval_truth.py`.
- **Step 1:**
  - Golden stability across 3 captures.
  - Block count derived by rule and recorded (the reviewer expects 81).
  - Stratum-scoped exclusions leave 31 SV events, including the DUP.
  - 0/1 × 1/1 rows are attributed correctly.
  - Pseudo-DNMs respect M_edge, and self-exclusion is proven by instrumentation.
  - 15x fraction = `min(1, 15/measured)` and mates are kept together.
  - The synthetic cohort has distinct positions and full chr22 density.
  - CIs are computed.
- **Step 2:** raw byte-identical output across `PYTHONHASHSEED` and `-t 1/2`; the handle cache is keyed by configured path.
- **Step 3:**
  - The sweep matches `find()`.
  - `binary_search` is unchanged, and a regression test covers the `pos == end` boundary.
  - The `--multiread-proc-min 1` cells equal the default cells.
  - An injected failure exits non-zero, and the skip summary goes only to stderr.
- **Step 4:**
  - `ref_to_query_pos` equivalence.
  - The pooled lookup agrees with `bamfile.mate()` record by record on the test BAM, including placed-unmapped records.
  - A fixture where a secondary or supplementary mate record comes before the primary.
  - A long-CIGAR duplicate-record fixture.
  - S1 limits hold, and goldens match exactly.
- **Step 5:**
  - PAR ±1 bp; male X/Y SVs.
  - The 4×4 `summarize_record` matrix, including UOPS = size of the union for UET=2.
  - Key collision, the DUP matrix, full-span self-exclusion, the INDEL BED convention.
  - `.bed.gz`, GT preservation.
  - A1 on tune blocks.
- **Step 6:**
  - With all switches off, output equals Step 5.
  - Per-switch tests:
    - `observe_base` at the DNM, het and informative sites, including discordant overlapping mates.
    - DEL FR pair model.
    - SV interior and short-SV windows.
    - CNV kid GQ.
    - Pileup het check and joint-polarity rejection of a shared-allele bridge site.
    - Downstream bridges, conflict pruning, MAPQ bridge threshold.
    - `bisect` multi-SNP check.
    - INDEL `pos_t` shift, a 20 bp homopolymer and a dinucleotide STR with reads ending inside the tract, rotation tied to the shift, deletion checked via MD.
    - `primary-mate`; the SV `--max-reads` cap after filtering.
- **Step 7:**
  - Raw output identical across `-t 1/2/4`.
  - A run killed partway and resumed gives identical output.
  - Concurrent completions leave no lost manifest entries.
  - No files are written without `--checkpoint-dir`.
  - Shards are invalidated when config or inputs change.
  - One insert-size scan per active BAM under processes.
  - `--on-error skip` works; spawn-safe on macOS.
- **Step 8:** pre-registered tune ablation; single hold-out A2 and A4 run; descriptive 15x and per-genotype/per-type reports.

---

## Answers to Open Questions

1. **(Reviewer) Second BAM track, given the BAM is already ~32x?** Recommend a **15x** track (fraction `min(1, 15/32.45)` ≈ 0.46) for descriptive reporting only. It is not gated: production is about 30x and the full-depth BAM already represents that. Dropping the track entirely is also acceptable; this is the human's call.
2. **(Reviewer and Goldfish Q4) Production cohort, external truth data, DUP/INV truth?** Only the human can provide these. Until then, DUP and INV phasing changes stay on legacy behaviour (pair models deferred), and the SV results are honest only for DEL.
3. **(Goldfish Q1) UOPS for UET=2?** Report the size of the deduplicated union of origin-parent sites, fixing `sv_test:55` (3 reported, 4 listed). Recorded in the CHANGELOG.
4. **(Goldfish Q2) `--max-reads` contract?** Keep default 100, meaning "templates kept per locus". The 5,000 / 25,000 ceilings are internal constants. At ~32x the cap rarely binds. If Step 8 rejects the switch, the flag stays accepted and is documented as a no-op.
5. **(Goldfish Q3) Are pseudo-DNMs masked in `--sites`?** No. Each pseudo-DNM's own record is the only one carrying its truth, and it is already excluded by the biallelic-SNV filter and the self-exclusion (`informative_site_finder.py:239-256`). A Step 1 instrumented test proves it. Other pseudo-DNMs nearby are real inherited sites and are legitimate informative sites.
6. **(Rev. 4, kept) Accuracy regression against v1.0.3?** Recommend that it blocks the release (A4). The human may override only with an explicit sign-off in the CHANGELOG.

---

## Author Pushback

- **Reviewer finding 2 (Design §1, `build_pseudo_dnms.py`): "require pseudo-DNMs to lie at least `search_dist` (5 kb) inside BAM coverage-island boundaries."** Partly adopted, with an edge margin of M_edge = L + 2·READLEN (~1.2–1.5 kb) instead of 5 kb. Reasons:
  - The readme says SNV islands are only ±5 kb around each proxy (`test/data/readme:8`). A 5 kb interior margin would leave only the islands' centres, about the proxy positions themselves. Most surviving pseudo-DNMs would then sit inside large SV islands, many in inherited deletions where trio genotypes are distorted.
  - The truncation that matters for correctness is that the pseudo-DNM's own reads lose their mates; M_edge prevents this.
  - Informative sites cut off at island edges reduce yield **equally** for v1.0.3 and 2.0.0, so the A1, A2 and A4 comparisons stay fair. This is documented as a yield limit of the in-repo harness.
- **Goldfish #1 (Design §4 mate replication): "match `r.reference_start == mpos`."** Not adopted. pysam's `mate()` (verified by the reviewer in `libcalignmentfile.pyx`) iterates `fetch(mpos, mpos+1)`, which returns every record *overlapping* that 1-bp region. That includes secondary or supplementary records that start before `mpos` and span it. Matching on start position would diverge from legacy in exactly the cases the Step 4 fixture checks, and would break the "goldens match exactly" gate. Rev. 5 keeps overlap semantics and adds the reviewer's fix for placed-unmapped records.
- **Goldfish #1 (Design §6 `sv-pair-model`): "define exact DUP (RF) and INV pair models."** Deferred, not adopted. The repo has 1 informative DUP event and 0 informative INV events (C.7), so any DUP/INV model would ship with no truth to check it against, against A2/A4. The switch is restricted to DEL, where 30+ events exist, and DUP/INV keep legacy behaviour until the human supplies truth data.

---

## Implementation Steps

1. **Build the golden, block-split truth, 15x and synthetic-cohort harness without touching `unfazed/`.**
   - **Files:**
     - `test/func/unfazed_snv_test.sh`, `test/func/unfazed_sv_test.sh`.
     - `test/data/make_autophase_fixtures.py` (+ `test/data/autophase*`).
     - `test/golden/{capture.sh,compare.sh,normalize.py,expected/}`.
     - `bench/truth/{blocks.py,build_pseudo_dnms.py,sv_truth.py,eval_truth.py,downsample_bam.py}`.
     - `bench/{profile.sh,make_synthetic_cohort.py,README.md}`.
     - `requirements.txt` (numpy pin), `requirements-dev.txt`, `runtests.sh`.
     - `.circleci/config.yml`, `.circleci/setup.sh`.
     - `test/unit/test_harness.py`.
   - **Checks:**
     - Record the state of the unmodified suite.
     - 3-capture golden stability.
     - Block and pseudo-DNM counts derived by rule and recorded.
     - 31 SV events, including the DUP, under SV-only GQ QC.
     - Pseudo-DNM self-exclusion proven.
     - Truth checksums frozen.
     - v1.0.3 truth JSON for the full-depth and 15x tracks.
     - Baseline profile.
     - `pytest` and `runtests.sh` pass.
2. **Add `PhasingConfig`, a path-keyed handle cache, once-per-BAM insert size and raw deterministic output.**
   - **Files:** `unfazed/utils.py`, `__main__.py`, `unfazed.py`, `snv_phaser.py`, `sv_phaser.py`, `informative_site_finder.py`, `read_collector.py`, `test/unit/test_config_and_contigs.py`.
   - **Checks:** goldens match exactly; raw output byte-identical across `PYTHONHASHSEED` and `-t 1/2`; 1 BAM open and 1 insert-size scan per BAM.
3. **Merge site finding into one sweep, keep legacy `binary_search` and make failures loud on stderr.**
   - **Files:** `informative_site_finder.py`, `snv_phaser.py`, `sv_phaser.py`, `unfazed.py`, `utils.py`, `test/unit/test_site_finder.py`.
   - **Checks:**
     - Default-flag goldens match exactly.
     - The `--multiread-proc-min 1` cells equal the default cells.
     - `binary_search` boundary regression test.
     - The 1,020-SV cohort runs.
     - An injected error exits non-zero, and nothing extra appears in VCF/BED.
     - `samples=` timings recorded.
4. **Replace `mate()` seeks with pooled window fetches that replicate `mate()` exactly.**
   - **Files:** `read_collector.py`, `snv_phaser.py`, `sv_phaser.py`, `utils.py`, `test/unit/test_read_io.py`.
   - **Checks:**
     - `ref_to_query_pos` equivalence.
     - Record-by-record agreement with `bamfile.mate()`, including the placed-unmapped, secondary/supplementary-first and duplicate-record fixtures.
     - S1 limits.
     - Goldens match exactly at `-t 1/2`.
     - Timings recorded.
5. **Fix wrong-call and lost-call defects under the A1 gate.**
   - **Files:** `utils.py`, `informative_site_finder.py`, `snv_phaser.py`, `sv_phaser.py`, `unfazed.py`, `__main__.py`, `test/func/*.sh`, `test/golden/expected/`, `test/unit/test_defect_fixes.py`.
   - **Checks:**
     - A3 tests: PAR ±1 bp, male X/Y SVs, the `summarize_record` matrix with union UOPS, `(ref, alt)` key, the DUP matrix, full-span self-exclusion, INDEL BED convention, `.bed.gz`, GT preservation.
     - A1 on tune blocks.
     - Row-by-row golden diff.
     - Step 5 reference JSON.
6. **Add the read-selection and heuristic switches, off by default.**
   - **Files:** `read_collector.py`, `site_searcher.py`, `informative_site_finder.py`, `snv_phaser.py`, `sv_phaser.py`, `unfazed.py`, `utils.py`, `__main__.py`, `bench/truth/ablate.py`, `test/unit/test_heuristics.py`.
   - **Checks:**
     - With all switches off, output equals Step 5's goldens exactly.
     - Per-switch unit tests: `observe_base`, DEL pair model, SV windows, CNV kid GQ, pileup het check and joint polarity, chaining with conflict pruning and the MAPQ bridge threshold, `bisect` multi-SNP, INDEL `pos_t` and repeat tracts, primary-mate, SV `--max-reads`, `strict-ambig-both`.
     - Tune-only ablation JSONs under the pre-registered rule.
7. **Add kid-grouped chunks, checkpoint/resume and `--on-error`, and choose the executor by the measured gate.**
   - **Files:** `unfazed.py`, `__main__.py`, `snv_phaser.py`, `sv_phaser.py`, `informative_site_finder.py`, `read_collector.py`, `utils.py`, `test/unit/test_parallel_and_resume.py`.
   - **Checks:**
     - Raw output byte-identical across `-t 1/2/4` and across a kill-then-resume.
     - No lost manifest entries under concurrent completion.
     - No files without `--checkpoint-dir`.
     - Shards invalidated on config or input change.
     - One insert-size scan per active BAM.
     - LRU of at most 8 handles.
     - Executor decision recorded against the 2.0× gate.
8. **Freeze switches by the pre-registered tune rule, pass the single hold-out run (A2 and A4) and release 2.0.0.**
   - **Files:** `utils.py`, `unfazed/__init__.py`, `README.md`, `CHANGELOG.md`, `test/func/*.sh`, `test/golden/expected/`, `bench/results/`.
   - **Checks:**
     - A2 against Step 5 and A4 against v1.0.3 per gated stratum on the full-depth track, with Wilson and block-bootstrap CIs.
     - 15x track and per-genotype/per-type breakdowns reported.
     - Fall back to all-off if the hold-out fails.
     - Audited goldens.
     - Full `pytest` and `runtests.sh` pass.