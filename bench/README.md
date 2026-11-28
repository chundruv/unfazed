# Unfazed Truth & Performance Benchmark Harness (`bench/`)

> **Important:** All accuracy and speed measurements in `bench/` are derived from the in-repo `NA12878` chr22 region-sliced BAM (`4.06 Mb` covered across `81` islands at `32.45x` mean depth) and synthetic multi-trio cohorts constructed from those chr22 loci. **These numbers do not represent production workloads until real production trio/cohort data is supplied.**

---

## Directory Layout

- `bench/truth/` — Deterministic truth-set builders and evaluator:
  - `blocks.py` — Derives covered BAM islands (`depth > 0`, merged across gaps `< 15,000 bp`) and alternating parity splits (`even -> tune`, `odd -> holdout`).
  - `build_pseudo_dnms.py` — Constructs leave-one-out Mendelian-informative SNV and INDEL pseudo-DNMs inside `M_edge = L + 2*READLEN` of island boundaries and proves self-exclusion against `unfazed.informative_site_finder.find`.
  - `sv_truth.py` — Extracts Mendelian-informative SV rows under frozen SV-scoped QC (`GQ >= 20`) and groups same-type, same-origin rows with `>= 50%` reciprocal overlap into events while keeping *in-trans* overlapping deletions separate.
  - `eval_truth.py` — Frozen truth-error exclusion rules (SHA-256 verified against `bench/truth/data/manifest.json`), Wilson 95% CIs, block-bootstrap 95% CIs, per-UET breakdowns, and mechanical gate checks (`A1`, `A2`, `A4`).
  - `downsample_bam.py` — Template-consistent (`crc32(qname)`) downsampling to the descriptive `~15x` BAM track (`bench/work/NA12878_15x.bam`).
  - `data/` — Frozen derived truth tables, block definitions, and `manifest.json` SHA-256 checksums.
- `bench/make_synthetic_cohort.py` — Builds local/CI synthetic multi-trio cohorts in `bench/work/synthetic_cohort/` (git-ignored).
- `bench/profile.sh` — Measures warm/cold page-cache runtime, `-t 1/2/4` scaling, `/usr/bin/time` RSS and context switches, I/O wait proxy, `cProfile` hotspots, and `S1` I/O operation counts.
- `bench/results/` — Recorded baseline evaluations and profiles (`step1_unmodified_suite.json`, `v1.0.3_truth_full.json`, `v1.0.3_truth_15x.json`, `v1.0.3_profile.json`).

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
| Selected SNV pseudo-DNMs | `2,784` (`1,263` tune, `1,521` holdout) | Self-exclusion proven (`0` leaks) |
| Selected INDEL pseudo-DNMs | `261` (`117` tune, `144` holdout) | Self-exclusion proven (`0` leaks) |
| Informative SV rows / events | `38` rows -> `31` events | `30 DEL`, `1 DUP`, `0 INV` (`18` tune, `13` holdout) |
| 15x downsample fraction | `0.46223031` (`min(1, 15 / 32.451355)`) | Realized `448,468 / 969,535` records (`0.462560`) |

### Harness Limitations
1. **Island-edge truncation:** `NA12878.bam` was region-sliced around target variants (`~+-5 kb` around SNV proxies). Enforcing `M_edge = 1,163 bp` ensures every pseudo-DNM's own reads and mates remain inside the slice, while informative sites beyond an island boundary are absent equally for `v1.0.3` and `2.0.0`.
2. **SV locus & type coverage:** Synthetic SV cohorts (`408` and `1,020` SVs across `8` and `20` synthetic kids) are restricted to the `51` chr22 SV coordinates present in `test/data/trio_hets_svs_chr22.vcf.gz`. Truth validation has `30 DEL` events, `1 DUP` event, and `0 INV` events; `DUP`/`INV` pair models are therefore deferred until external truth data is provided.

---

## v1.0.3 Truth Baseline (`bench/results/v1.0.3_truth_*.json`)

Exclusion rules SHA-256: `117863edd43f9dc09ddbd3673e5281b7619ab69f268412e739c318ea651c9082`

| Track | Split | Stratum | Phased / Total | Yield | Concordant | Discordant | Ambiguous |
|---|---|---|---:|---:|---:|---:|---:|
| `full_32x` (gated) | `all` | `snv_pseudo_dnms` | `1748 / 2784` | `62.79%` | `1747` | `1` | `57` |
| `full_32x` (gated) | `all` | `indel_pseudo_dnms` | `147 / 261` | `56.32%` | `145` | `2` | `16` |
| `full_32x` (gated) | `all` | `sv_events` | `20 / 31` | `64.52%` | `20` | `0` | `1` |
| `full_32x` (gated) | `tune` | `snv_pseudo_dnms` | `788 / 1263` | `62.39%` | `787` | `1` | `40` |
| `full_32x` (gated) | `tune` | `indel_pseudo_dnms` | `61 / 117` | `52.14%` | `60` | `1` | `7` |
| `full_32x` (gated) | `tune` | `sv_events` | `13 / 18` | `72.22%` | `13` | `0` | `1` |
| `full_32x` (gated) | `holdout` | `snv_pseudo_dnms` | `960 / 1521` | `63.12%` | `960` | `0` | `17` |
| `full_32x` (gated) | `holdout` | `indel_pseudo_dnms` | `86 / 144` | `59.72%` | `85` | `1` | `9` |
| `full_32x` (gated) | `holdout` | `sv_events` | `7 / 13` | `53.85%` | `7` | `0` | `0` |
| `downsampled_15x` (descriptive) | `all` | `snv_pseudo_dnms` | `1623 / 2784` | `58.30%` | `1623` | `0` | `47` |
| `downsampled_15x` (descriptive) | `all` | `indel_pseudo_dnms` | `135 / 261` | `51.72%` | `131` | `4` | `13` |
| `downsampled_15x` (descriptive) | `all` | `sv_events` | `18 / 31` | `58.06%` | `18` | `0` | `1` |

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
1. **H3 (`bamfile.mate()` random BGZF seeks) — Primary bottleneck (`94.7%–96.0%` of `-t 1` runtime):** `cProfile` measures `44.81 s / 47.31 s` in `mate()` on `snv_82` (`34,219` calls) and `63.31 s / 65.93 s` on `sv_51` (`60,001` calls).
2. **H6 (Thread contention at `-t 4`):** `-t 4` is *slower* than `-t 1` across every workload (`0.71x–0.95x` speedup, `16M–190M` involuntary context switches, kernel `sys` time exceeding `user` time) due to GIL/syscall contention during tight `mate()` seeks.
3. **H2 & H1 (Repeated insert-size scans and handle reopens):** `estimate_concordant_insert_len` costs `0.87 s` per BAM per phaser module (`15` kids = `~13 s` on `snv_1230`), while `get_refalt` + `collect_reads_*` reopen `--sites` (`67` times on `snv_82`, `~1,230` times on `snv_1230`) and BAM handles (`65`/`48` times).
4. **H5 (`find_many` scan & eager 600-sample FORMAT decoding):** `11.74 s` at `-t 1` on `snv_1230` (`291,854` chr22 records x `600` samples), becoming dominant once `mate()` seeks are eliminated.
5. **H4 (Per-read position/CIGAR list allocations):** `~0.35–0.40 s` across `goodread`, `list.count`, and `list.append` on `snv_82`/`sv_51`.

- **Step 4 CPU Speed Target (derived from Step 1 profile):** On `snv_1230_600samples` at `-t 1` (baseline `0.730 CPU s/variant`), eliminating `>99%` of `mate()` seeks (Step 4), handle reopens (Step 2), and `find_many` overhead (Step 3) sets a target of **at least `5x` lower CPU s/variant (`<= 0.146 CPU s/variant`)** after Step 4 (stricter than the provisional `3x` / `<= 0.243 CPU s/variant` target).

---

## Reproducing Step 1 Artifacts

```bash
# 1. Derive coverage islands, pseudo-DNMs, SV truth, and freeze manifest checksums
.venv/bin/python -m bench.truth.blocks
.venv/bin/python -m bench.truth.sv_truth
.venv/bin/python -m bench.truth.build_pseudo_dnms
.venv/bin/python -m bench.truth.eval_truth --freeze-manifest --out bench/results/v1.0.3_truth_full.json

# 2. Build 15x downsampled BAM and evaluate descriptive 15x track
.venv/bin/python -m bench.truth.downsample_bam \
    --blocks-json bench/truth/data/blocks.json \
    --meta-out bench/truth/data/downsample_15x_meta.json
.venv/bin/python -m bench.truth.eval_truth \
    --bam bench/work/NA12878_15x.bam \
    --track downsampled_15x \
    --out bench/results/v1.0.3_truth_15x.json

# 3. Build synthetic cohorts (--ci-only skips the 60 MB full chr22 600-sample BCF)
.venv/bin/python -m bench.make_synthetic_cohort

# 4. Run baseline speed & S1 operation profile (set RUN_COLD_CACHE=1 with root for cold cache)
bash bench/profile.sh bench/results/v1.0.3_profile.json
```
