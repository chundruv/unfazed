# Unfazed Truth & Performance Benchmark Harness (`bench/`)

> **Important:** All accuracy and speed measurements in `bench/` are derived from the in-repo `NA12878` chr22 region-sliced BAM (`4.06 Mb` covered across `81` islands at `32.45x` mean depth) and synthetic multi-trio cohorts constructed from those chr22 loci. **These numbers do not represent production workloads until real production trio/cohort data is supplied.**

---

## Directory Layout

- `bench/truth/` — Deterministic truth-set builders and evaluator:
  - `blocks.py` — Derives covered BAM islands (`depth > 0`, merged across gaps `< 15,000 bp`) and alternating parity splits (`even -> tune`, `odd -> holdout`).
  - `build_pseudo_dnms.py` — Constructs leave-one-out Mendelian-informative SNV and INDEL pseudo-DNMs inside `M_edge = L + 2*READLEN` of island boundaries and proves self-exclusion against `unfazed.informative_site_finder.find`.
  - `sv_truth.py` — Extracts Mendelian-informative SV rows under frozen SV-scoped QC (`GQ >= 20`) and groups same-type, same-origin rows with `>= 50%` reciprocal overlap into events while keeping *in-trans* overlapping deletions separate.
  - `rules.py` — Frozen truth-error exclusion rules (constants + function source hashed into `bench/truth/data/manifest.json` as `exclusion_rules_sha256`). Missing or non-finite GQ and missing AD fail QC.
  - `eval_truth.py` — Evaluator (verifies the manifest before scoring), Wilson 95% CIs, block-bootstrap 95% CIs, per-UET breakdowns, row accounting, hold-out sealing, and mechanical gate checks (`A1`, `A2`, `A4`).
  - `downsample_bam.py` — Template-consistent (`crc32(qname)`) downsampling to the descriptive `~15x` BAM track (`bench/work/NA12878_15x.bam`).
  - `regen_step1.py` — One-shot re-freeze: checks that `blocks.json` and the 15x downsample reproduce, rebuilds the truth tables and manifest, and re-captures the v1.0.3 reference evaluations plus a reproducibility report.
  - `data/` — Frozen derived truth tables, block definitions, and `manifest.json` SHA-256 checksums.
- `bench/make_synthetic_cohort.py` — Builds local/CI synthetic multi-trio cohorts in `bench/work/synthetic_cohort/` (git-ignored).
- `bench/profile.sh` — Measures warm/cold page-cache runtime, `-t 1/2/4` scaling, `/usr/bin/time` RSS and context switches, I/O wait proxy, `cProfile` hotspots, and `S1` I/O operation counts.
- `bench/results/` — Recorded baseline evaluations and profiles (`step1_unmodified_suite.json`, `v1.0.3_truth_full.json`, `v1.0.3_truth_15x.json`, `v1.0.3_baseline_repro.json`, `v1.0.3_profile.json`), plus per-step records: `step3_site_finder_bench.json` (`samples=` timings, 1,020-SV cohort) and `step3_truth_full.json` (tune evaluation of the Step 3 code at `-t 2`; its item outcomes equal v1.0.3's, checked by `test_step3_tune_truth_outcomes_equal_v103`), and `step6_ablation_tune.json` (pre-registered tune-only heuristic ablation, see below).
- `bench/results/sealed/` — hold-out aggregates and per-item SHA-256 commitments: the v1.0.3 `A4` reference (`v1.0.3_holdout_{full,15x}.json`) and the single Step 8 run (`v2.0.0_holdout_{full,15x}.json`, `step8_all_off_holdout_{full,15x}.json`). The hold-out blocks have now been used once; any further selection must not look at them.

---

## Derived Data Provenance & Limitations

| Quantity | Measured Value | Notes |
|---|---:|---|
| Reference build & contig | GRCh37 (`b37`), `22` | Contig `22` only in `test/data/NA12878.bam` |
| Covered bases (`depth > 0`) | `4,058,430 bp` | `SAMTOOLS_DEPTH_EXCLUDE_MASK = 0x704` |
| Mean / median depth | `32.45x` / `32.0x` | Exact M/=/X depth over covered bases |
| Placed-unmapped mate records | `1,653` | `is_unmapped` with `reference_id >= 0` |
| Coverage blocks (`gap < 15 kb`) | `81` (`41` tune, `40` holdout) | Shared across SNV, INDEL, and SV strata |
| Legacy `L` / `M_edge` | `861 bp` / `1,163 bp` | `M_edge = ceil(L) + 2 * 151` |
| Selected SNV pseudo-DNMs | `2,783` (`1,262` tune, `1,521` holdout) | Self-exclusion proven (`0` leaks) |
| Selected INDEL pseudo-DNMs | `261` (`117` tune, `144` holdout) | Self-exclusion proven (`0` leaks) |
| `+-1 bp` neighbour rule | Exact interval sweep | Re-frozen in round 4: the earlier 50 bp lookback missed upstream deletions spanning a candidate. The exact rule drops `16` more candidates (`1,427 -> 1,443`); `1` of them had been selected (a tune SNV that v1.0.3 left unphased), so item IDs after it were renumbered. Trio-monomorphic records still count as neighbours (conservative). |
| Informative SV rows / events | `38` rows -> `31` events | `30 DEL`, `1 DUP`, `0 INV` (`18` tune, `13` holdout) |
| 15x downsample fraction | `0.46223031` (`min(1, 15 / 32.451355)`) | Realized `448,468 / 969,535` records (`0.462560`) |

### Harness Limitations
1. **Island-edge truncation:** `NA12878.bam` was region-sliced around target variants (`~+-5 kb` around SNV proxies). Enforcing `M_edge = 1,163 bp` ensures every pseudo-DNM's own reads and mates remain inside the slice, while informative sites beyond an island boundary are absent equally for `v1.0.3` and `2.0.0`.
2. **v1.0.3 crash on the 15x SV input:** at `-t 1`, v1.0.3 aborts with `KeyError: 22928276` in `connect_reads` (`unfazed/read_collector.py:106`). The het site lies 28 bp upstream of truth event `sv_event_005` (tune DEL `22:22,928,304-22,928,441`), which v1.0.3 phases correctly at full depth but leaves unphased at 15x. The probe stops at the first error, so at least one SV fails. At `-t >= 2` worker exceptions are swallowed and failing SVs are silently left unphased; the round-3 15x baseline ran at `-t 6`. The 15x track now runs pseudo-DNMs at `-t 1` and SVs at `-t 2`, with the `-t 1` failure recorded in `v1.0.3_baseline_repro.json` (`x15_sv_t1_probe`). The full-depth gated reference runs both inputs at `-t 1` without errors. This is a new v1.0.3 defect for Step 3 (loud failures) and Step 5 (fix).
3. **SV locus & type coverage:** Synthetic SV cohorts (`408` and `1,020` SVs across `8` and `20` synthetic kids) are restricted to the `51` chr22 SV coordinates present in `test/data/trio_hets_svs_chr22.vcf.gz`. Truth validation has `30 DEL` events, `1 DUP` event, and `0 INV` events; `DUP`/`INV` pair models are therefore deferred until external truth data is provided.

---

## Evaluation Rules (pre-registered)

- **Hold-out sealing.** `eval_truth.py` computes, prints and writes only the `tune` split by default, and `item_outcomes` holds tune items only (the `all` split is sealed too, since `all − tune = holdout`). Only `--unseal-holdout` computes hold-out numbers; they go to a separate file and are never printed. Hold-out per-item outcomes from the round-3 freeze are still in branch history (commit `5feb766`); they are gone from the tree but cannot be removed from history without a rewrite.
- **Row accounting.** Every truth row must match exactly one phased-VCF record by `(chrom, start, end, ref, alt)`. A duplicated truth key raises. A truth row absent from the VCF raises unless `--allow-missing`; it is then scored `missing` (never `unphased`), and `A1`/`A2`/`A4` fail while any stratum has `n_missing > 0`. Unfazed's VCF writer emits every input record, so today `n_missing = 0`.
- **Same truth.** Gates fail if the two evaluations carry different `truth_manifest_sha256` values. `A1` raises if either side lacks per-item outcomes.
- **A2/A4 rule choice.** The rate rule (discordance rate may rise by at most 1.0 pp) applies only when `min(candidate n_phased, reference n_phased) >= 100`; otherwise the count rule (`n_discordant <= reference`) applies. Given `n_concordant >= reference`, this is equivalent to letting the reference decide, so a candidate cannot reach the lenient rule by phasing more. (Tune INDEL `n_phased` for v1.0.3 is `61`, so INDEL gates on tune use the count rule.)
- **Block bootstrap.** Every block of the split is resampled, including blocks with no items in a stratum, so all strata share the same spatial units; resamples that draw only empty blocks are dropped from the ratio.

---

## v1.0.3 Truth Baseline (`bench/results/v1.0.3_truth_*.json`)

Exclusion rules SHA-256: `bc287445863aadd15a535d2a50ebc684ede691cc1e91f3f7c1aa3272b45d5fea`. Tune blocks only; the v1.0.3 hold-out numbers are in `bench/results/sealed/` and in the Step 8 section below.

| Track | Run | Stratum | Phased / Total | Yield | Concordant | Discordant | Ambiguous |
|---|---|---|---:|---:|---:|---:|---:|
| `full_32x` (gated) | `-t 1`, seed 0 | `snv_pseudo_dnms` | `788 / 1262` | `62.44%` | `787` | `1` | `40` |
| `full_32x` (gated) | `-t 1`, seed 0 | `indel_pseudo_dnms` | `61 / 117` | `52.14%` | `60` | `1` | `7` |
| `full_32x` (gated) | `-t 1`, seed 0 | `sv_events` | `13 / 18` | `72.22%` | `13` | `0` | `1` |
| `downsampled_15x` (descriptive) | pseudo `-t 1`, SV `-t 2` | `snv_pseudo_dnms` | `742 / 1262` | `58.80%` | `742` | `0` | `30` |
| `downsampled_15x` (descriptive) | pseudo `-t 1`, SV `-t 2` | `indel_pseudo_dnms` | `56 / 117` | `47.86%` | `55` | `1` | `8` |
| `downsampled_15x` (descriptive) | pseudo `-t 1`, SV `-t 2` | `sv_events` | `11 / 18` | `61.11%` | `11` | `0` | `1` |

**Reproducibility** (`v1.0.3_baseline_repro.json`): the full-depth reference (`-t 1`, `PYTHONHASHSEED=0`, pysam 0.22.1 / cyvcf2 0.31.0 / numpy 1.26.4, Python 3.12.8) agrees item-for-item with a `-t 2`, `PYTHONHASHSEED=1` run and with the round-3 committed evaluation (which ran at `-t 6`) on all `3,075` items (tune and hold-out; hold-out compared by count only). At full depth, v1.0.3 raised no worker exceptions at `-t 1`.

---

## v1.0.3 Speed Profile & Ranked Bottlenecks (`bench/results/v1.0.3_profile.json`)

### Warm-Cache Scaling Summary

| Workload | `-t 1` Wall (`CPU s/var`) | `-t 2` Wall (`Speedup`) | `-t 4` Wall (`Speedup`, Invol. Ctx Switches) |
|---|---:|---:|---:|
| `snv_82` (3-sample VCF) | `47.77 s` (`0.611`) | `29.83 s` (`1.60x`) | `67.42 s` (`0.71x`, `16.0M`) |
| `sv_51` (3-sample VCF) | `62.36 s` (`1.268`) | `40.57 s` (`1.54x`) | `85.33 s` (`0.73x`, `19.9M`) |
| `snv_1230` (15 kids, 600-sample full BCF) | `900.37 s` (`0.730`) | `575.80 s` (`1.56x`) | `943.49 s` (`0.95x`, `190.2M`) |
| `sv_408` (8 kids, 600-sample islands BCF) | `579.06 s` (`1.414`) | `366.03 s` (`1.58x`) | `719.02 s` (`0.81x`, `167.5M`) |
| `sv_1020` (20 kids, `-t 1`) | Fails (`exit=1`) | — | `KeyError: 17779108` in `find_many` (`informative_site_finder.py:415`) |

### S1 I/O Operation Counts (`-t 1`)

| Operation | `snv_82` (`v1.0.3`) | `sv_51` (`v1.0.3`) | Step 4 `S1` Limit |
|---|---:|---:|---|
| `AlignmentFile` opens | `65` | `48` | `1` per configured BAM per worker |
| Sites-VCF opens | `67` | `2` | `<= 1` per site-finding pass per worker |
| `fetch` calls total (`per variant`) | `1,208` (`14.73`) | `1,003` (`19.67`) | `<= 1 + #clusters` (SNV) / `<= 2 + #clusters` (SV) |
| `bamfile.mate()` calls (`per variant`) | `34,219` (`417.30`) | `60,001` (`1,176.49`) | `<= 1%` of legacy (`<= 342` SNV, `<= 600` SV) |
| Insert-size scans | `1` (per BAM per phaser) | `1` (per BAM per phaser) | `1` per active BAM per run (coordinator) |

### Ranked Speed Hypotheses & Step 4 Target

Figures marked **unrecorded** are not in `v1.0.3_profile.json` (which holds cProfile and I/O counts for `snv_82` and `sv_51` only) and must not be used as gate inputs.

1. **H3 (`bamfile.mate()` random BGZF seeks) — Primary bottleneck (`94.7%–96.0%` of `-t 1` runtime):** `cProfile` measures `44.81 s / 47.31 s` in `mate()` on `snv_82` (`34,219` calls) and `63.31 s / 65.93 s` on `sv_51` (`60,001` calls).
2. **H6 (Thread contention at `-t 4`):** `-t 4` was *slower* than `-t 1` on every workload (`0.71x–0.95x` speedup, `16M–190M` involuntary context switches, kernel `sys` time exceeding `user` time). **Provisional:** system load was not recorded and other work ran on the machine during this profile, so Step 7's executor gate must use a fresh measurement (`profile.sh` now records `os.getloadavg()` before and after every timed run).
3. **H2 & H1 (Repeated insert-size scans and handle reopens):** `estimate_concordant_insert_len` costs `0.87 s` per BAM per phaser module on `snv_82`/`sv_51`. `--sites` is reopened `67` times on `snv_82` and BAM handles `65`/`48` times. The `snv_1230` counts (`~13 s` of insert-size scans, `~1,230` sites reopens) are **unrecorded extrapolations** from the per-variant pattern.
4. **H5 (`find_many` scan & eager 600-sample FORMAT decoding):** the `11.74 s` at `-t 1` on `snv_1230` (`291,854` chr22 records x `600` samples) is **unrecorded** (no saved run backs it).
5. **H4 (Per-read position/CIGAR list allocations):** `~0.35–0.40 s` across `goodread`, `list.count`, and `list.append` on `snv_82`/`sv_51`.

- **Step 4 CPU speed target:** the plan's provisional target stands: **at least `3x` lower CPU s/variant at `-t 1` on `snv_1230_600samples`** (baseline `0.730`, so `<= 0.243 CPU s/variant`). An earlier `5x` figure was an extrapolation from `snv_82`/`sv_51` and is withdrawn. `profile.sh` now records cProfile and S1 I/O counts for `snv_1230` at `-t 1`; the final target is set from that run before Step 4 starts.

---

## Reproducing Step 1 Artifacts

```bash
# 1. Derive coverage islands (only if the BAM changes) and the 15x track
.venv/bin/python -m bench.truth.blocks
.venv/bin/python -m bench.truth.downsample_bam \
    --blocks-json bench/truth/data/blocks.json \
    --meta-out bench/truth/data/downsample_15x_meta.json

# 2. Re-freeze truth tables + manifest and re-capture the v1.0.3 references
#    (needs unfazed/ at v1.0.3; ~40 min; runs full -t 1, full -t 2 and 15x concurrently)
.venv/bin/python -m bench.truth.regen_step1

# 3. Build synthetic cohorts (--ci-only skips the 60 MB full chr22 600-sample BCF)
.venv/bin/python -m bench.make_synthetic_cohort

# 4. Run baseline speed & S1 operation profile (set RUN_COLD_CACHE=1 with root for cold cache)
bash bench/profile.sh bench/results/v1.0.3_profile.json
```

### Evaluating a later step (Steps 2–7)

```bash
# Tune blocks only (the default); runs this checkout's unfazed/ via `python -m unfazed`
.venv/bin/python -m bench.truth.eval_truth --threads 1 --seed 0 --out bench/results/step5_truth_full.json
```

Then gate it in Python with `check_a1_gate(step5, v103)` or `check_a2_or_a4_gate(cand, ref, split="tune", gate_name="A2")`.

### Step 6 heuristic ablation (tune only)

```bash
.venv/bin/python -m bench.truth.ablate --jobs 9    # 31 configurations (run time not recorded); writes step6_ablation_tune.json
```

`bench/truth/ablate.py` holds the pre-registered rule as constants (switch order, the four safety switches, gain = Δ`n_concordant` ≥ max(2, ⌈1% of the current set's `n_phased`⌉) in some stratum with paired block-bootstrap 95% lower bound ≥ 0, safety = no stratum loses a concordant call or gains a discordant one, and A2 against the current set). It phases only tune rows (inputs are subset before phasing), refuses to decide unless the all-off run equals `step5_truth_full.json` item for item, and records A2 against Step 5 for every cumulative state. Marginal runs and the two template-chaining parameter variants are descriptive only. Step 8 turned the selected switches on by default; every ablation job sets all fifteen switches explicitly, so its all-off baseline is still all off.

Recorded result (`bench/results/step6_ablation_tune.json`, tune blocks, full depth). The JSON was regenerated after the review-round fixes (template-level reads for overlapping pairs and the multi-SNP check, FR-only overlapping pairs, `indel-cigar` template rules and shifted SNV window, exact-overlap `primary-mate`); every decision and count was identical to the first run:

| Stratum | All off (= Step 5) conc / disc of phased | Selected set conc / disc of phased |
|---|---:|---:|
| `snv_pseudo_dnms` | `787 / 1` of `788` | `787 / 1` of `788` |
| `indel_pseudo_dnms` | `60 / 1` of `61` | `65 / 0` of `65` |
| `sv_events` | `13 / 0` of `13` | `13 / 0` of `13` |

- **Accepted (cumulative order):** `cigar-qc` (safety, no change), `primary-mate` (safety, no change), `indel-cigar` (gain: INDEL +5 concordant, −1 discordant), `max-reads` (safety, no change).
- **Rejected by A2:** `fragment-length`, `het-site-kid-quality` and `site-base-quality` each lose one SNV concordant call; `sv-site-windows`, `het-site-kid-quality` and `strict-ambig-both` lose one SV event (`strict-ambig-both` moves it from phased to ambiguous: SV `n_ambiguous` 1 → 2); `multisnp-allele-check` adds one discordant SV event.
- **Rejected, no qualifying gain:** `sv-banned-reads`, `sv-pair-model`, `cnv-kid-quality`, `overlapping-pairs`, `template-chaining` (pre-registered defaults: bridge MAPQ 20, minimum support 2, no hop limit).
- **Descriptive only:** the template-chaining variant with minimum support 1 and at most 2 hops gives SNV `804 / 0` of `804` (+17 concordant, −1 discordant, bootstrap 95% CI of the gain [1, 46]) and removes the INDEL discordant call. Under the pre-registered rule it is not selected; adopting it would be a human decision at Step 8, not a re-selection.

### Step 8: freeze, single hold-out run, release 2.0.0

`bench/truth/release_gate.py` runs the three Step 8 stages; nothing in `eval_truth.py`, `rules.py` or the truth data changed.

```bash
.venv/bin/python -m bench.truth.release_gate verify-v103  # ~40 min; v1.0.3 (git 2d5c57c) reproduces the sealed A4 reference
.venv/bin/python -m bench.truth.release_gate precheck     # tune only: shipped defaults = ablation selection; all-off = Step 5
.venv/bin/python -m bench.truth.release_gate unseal       # the single hold-out run; refuses to run twice
```

- **Frozen vector.** `DEFAULT_HEURISTICS` turns on exactly `selected_switches` from `step6_ablation_tune.json`: `cigar-qc`, `primary-mate`, `indel-cigar`, `max-reads`. The descriptive `template-chaining` variant (support 1, 2 hops) is not adopted.
- **Precheck** (`step8_tune_precheck.json`, no hold-out data): the shipped defaults reproduce the ablation's selected-state tune counts, and an explicit all-off run equals `step5_truth_full.json` item for item.
- **Hold-out run** (`step8_release_gate.json`): the shipped defaults (`python -m unfazed`) and an all-switches-off driver (the Step 5 reference) on the full-depth track (gated) and the 15x track (descriptive), all at `-t 1`, `PYTHONHASHSEED=0`. Before any hold-out number is used, the all-off tune view must equal Step 5 and the frozen tune view must equal the ablation. `check_a2_or_a4_gate` is applied unchanged: A2 = 2.0.0 vs all-off, A4 = 2.0.0 vs sealed v1.0.3, A4-fallback = all-off vs v1.0.3. Hold-out files (`sealed/v2.0.0_holdout_{full,15x}.json`, `sealed/step8_all_off_holdout_{full,15x}.json`) hold aggregates and a SHA-256 commitment, no per-item outcomes; the tune views are `v2.0.0_truth_{full,15x}.json` and `step8_all_off_truth_{full,15x}.json`.
- **Verdict: ship the frozen switches** (A2 and A4 pass on every gated stratum; A4-fallback also passes).

| Hold-out stratum (full depth) | v1.0.3 conc / disc of phased | Step 5 (all off) | 2.0.0 | Rule |
|---|---:|---:|---:|---|
| `snv_pseudo_dnms` | `960 / 0` of `960` (of `1521`) | `960 / 0` of `960` | `960 / 0` of `960` | rate |
| `indel_pseudo_dnms` | `85 / 1` of `86` (of `144`) | `85 / 1` of `86` | `90 / 1` of `91` | count |
| `sv_events` | `7 / 0` of `7` (of `13`) | `7 / 0` of `7` | `7 / 0` of `7` | count |

2.0.0 hold-out yield (Wilson / block-bootstrap 95% CI): SNV `0.631` (`[0.607, 0.655]` / `[0.489, 0.711]`), INDEL `0.632` (`[0.551, 0.706]` / `[0.500, 0.791]`), SV `0.538` (`[0.291, 0.768]` / `[0.222, 0.818]`). Descriptive 15x hold-out: INDEL `79 / 2` of `81` (v1.0.3 `76 / 3` of `79`), SNV and SV equal to v1.0.3. The SV breakdowns by parental genotype and by type are equal for v1.0.3, Step 5 and 2.0.0 at full depth (the only DUP event is a tune event and stays unphased).

Goldens: the 2.0.0 defaults change no row of the 16 frozen in-repo cells; the five VCF cells differ from Step 5 only in the `##unfazed=` version line (`test/golden/expected/step8_golden_diff.json`, refreshed with `test/golden/refresh_goldens.py`). With every switch off, the 16 cells still equal the Step 5 outputs (`test/unit/test_release.py`).
