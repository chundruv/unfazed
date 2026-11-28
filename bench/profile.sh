#!/usr/bin/env bash
set -euo pipefail

# Profile Unfazed runtime, RSS, thread scaling (-t 1/2/4), I/O wait, cProfile
# hotspots, and S1 I/O operation counts. Cold-cache benchmarks run only when
# RUN_COLD_CACHE=1 and root cache-drop privileges are available.

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT_DIR"

if [[ -x "$ROOT_DIR/.venv/bin/python" ]]; then
    PYTHON_BIN="$ROOT_DIR/.venv/bin/python"
    export PATH="$ROOT_DIR/.venv/bin:$PATH"
else
    PYTHON_BIN="$(command -v python3 || command -v python)"
fi

OUT_JSON="${1:-bench/results/v1.0.3_profile.json}"
INCLUDE_SYNTHETIC="${PROFILE_SYNTHETIC:-1}"
CPROFILE_REFRESH_ONLY="${PROFILE_CPROFILE_REFRESH_ONLY:-0}"

"$PYTHON_BIN" - "$ROOT_DIR" "$OUT_JSON" "$INCLUDE_SYNTHETIC" "$CPROFILE_REFRESH_ONLY" <<'PY'
import cProfile
import io
import json
import os
import platform
import pstats
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

root_dir = Path(sys.argv[1])
out_json = Path(sys.argv[2])
include_synthetic = sys.argv[3] == "1"
cprofile_refresh_only = sys.argv[4] == "1"

sys.path.insert(0, str(root_dir))
import unfazed as unfazed_pkg

unfazed_bin = str(Path(sys.executable).parent / "unfazed")
if not os.path.exists(unfazed_bin):
    unfazed_bin = "unfazed"

bam = str(root_dir / "test/data/NA12878.bam")
sites = str(root_dir / "test/data/trio_snvs_chr22.vcf.gz")
ped = str(root_dir / "test/data/trio.ped")
snv_vcf = str(root_dir / "test/data/trio_hets_snvs_chr22.vcf.gz")
sv_vcf = str(root_dir / "test/data/trio_hets_svs_chr22.vcf.gz")

# Warm OS page cache for in-repo data
for p in (bam, bam + ".bai", sites, sites + ".tbi", snv_vcf, sv_vcf):
    with open(p, "rb") as fh:
        while fh.read(1024 * 1024):
            pass


def loadavg() -> list:
    """1/5/15-minute system load averages (recorded around every timed run)."""
    try:
        return [round(x, 2) for x in os.getloadavg()]
    except OSError:
        return [None, None, None]


def repo_relative(text: str) -> str:
    """Strip the absolute checkout path (and home directory) from logged text."""
    text = text.replace(str(root_dir) + os.sep, "").replace(str(root_dir), ".")
    return text.replace(str(Path.home()), "~")


def run_timed_subprocess(cmd, n_variants: int) -> dict:
    is_mac = platform.system() == "Darwin"
    time_cmd = ["/usr/bin/time", "-l"] + cmd if is_mac else ["/usr/bin/time", "-v"] + cmd
    load_before = loadavg()
    t0 = time.perf_counter()
    proc = subprocess.run(time_cmd, capture_output=True, text=True)
    wall = time.perf_counter() - t0
    load_after = loadavg()
    stderr = proc.stderr

    user_s = 0.0
    sys_s = 0.0
    max_rss_bytes = 0
    vol_ctx = 0
    invol_ctx = 0

    if is_mac:
        m = re.search(r"([0-9.]+)\s+real\s+([0-9.]+)\s+user\s+([0-9.]+)\s+sys", stderr)
        if m:
            user_s = float(m.group(2))
            sys_s = float(m.group(3))
        m_rss = re.search(r"(\d+)\s+maximum resident set size", stderr)
        if m_rss:
            max_rss_bytes = int(m_rss.group(1))
        m_v = re.search(r"(\d+)\s+voluntary context switches", stderr)
        if m_v:
            vol_ctx = int(m_v.group(1))
        m_iv = re.search(r"(\d+)\s+involuntary context switches", stderr)
        if m_iv:
            invol_ctx = int(m_iv.group(1))
    else:
        m_u = re.search(r"User time \(seconds\):\s*([0-9.]+)", stderr)
        m_s = re.search(r"System time \(seconds\):\s*([0-9.]+)", stderr)
        m_r = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", stderr)
        if m_u:
            user_s = float(m_u.group(1))
        if m_s:
            sys_s = float(m_s.group(1))
        if m_r:
            max_rss_bytes = int(m_r.group(1)) * 1024

    cpu_s = user_s + sys_s
    io_wait_est_s = max(0.0, wall - cpu_s)
    return {
        "exit_code": proc.returncode,
        "n_variants": n_variants,
        "wall_sec": round(wall, 4),
        "user_sec": round(user_s, 4),
        "sys_sec": round(sys_s, 4),
        "cpu_sec": round(cpu_s, 4),
        "wall_sec_per_variant": round(wall / max(1, n_variants), 5),
        "cpu_sec_per_variant": round(cpu_s / max(1, n_variants), 5),
        "non_cpu_wall_sec_t1_iowait_proxy": round(io_wait_est_s, 4),
        "peak_rss_mb": round(max_rss_bytes / (1024.0 * 1024.0), 2),
        "voluntary_ctxt_switches": vol_ctx,
        "involuntary_ctxt_switches": invol_ctx,
        "loadavg_before": load_before,
        "loadavg_after": load_after,
    }


def count_io_and_cprofile_inprocess(argv_list, n_variants: int) -> dict:
    """Count exact pysam/cyvcf2 I/O calls and collect cProfile top functions at -t 1."""
    import cyvcf2
    import pysam
    import unfazed.__main__ as u_main
    import unfazed.informative_site_finder as u_isf
    import unfazed.read_collector as u_rc
    import unfazed.snv_phaser as u_snv
    import unfazed.sv_phaser as u_sv
    import unfazed.unfazed as u_unf

    # Reset module-level caches before run
    if hasattr(u_snv, "concordant_upper_lens"):
        u_snv.concordant_upper_lens.clear()
    if hasattr(u_sv, "concordant_upper_lens"):
        u_sv.concordant_upper_lens.clear()

    counts = {
        "alignment_file_opens": 0,
        "vcf_opens_total": 0,
        "sites_vcf_opens": 0,
        "bam_fetch_calls": 0,
        "bam_mate_calls": 0,
        "bam_full_iter_calls": 0,
        "insert_size_scans": 0,
    }

    orig_af = pysam.AlignmentFile
    orig_vcf = cyvcf2.VCF
    orig_est_ins = u_rc.estimate_concordant_insert_len

    def counting_est_ins(*args, **kwargs):
        counts["insert_size_scans"] += 1
        return orig_est_ins(*args, **kwargs)

    class CountingAlignmentFile:
        def __init__(self, *args, **kwargs):
            counts["alignment_file_opens"] += 1
            self._inner = orig_af(*args, **kwargs)

        def fetch(self, *args, **kwargs):
            counts["bam_fetch_calls"] += 1
            return self._inner.fetch(*args, **kwargs)

        def mate(self, *args, **kwargs):
            counts["bam_mate_calls"] += 1
            return self._inner.mate(*args, **kwargs)

        def __iter__(self):
            counts["bam_full_iter_calls"] += 1
            return iter(self._inner)

        def __enter__(self):
            self._inner.__enter__()
            return self

        def __exit__(self, *exc):
            return self._inner.__exit__(*exc)

        def __getattr__(self, name):
            return getattr(self._inner, name)

    def counting_vcf(path, *args, **kwargs):
        counts["vcf_opens_total"] += 1
        if "trio_snvs" in str(path) or "sites" in str(path):
            counts["sites_vcf_opens"] += 1
        return orig_vcf(path, *args, **kwargs)

    pysam.AlignmentFile = CountingAlignmentFile
    cyvcf2.VCF = counting_vcf
    u_isf.VCF = counting_vcf
    u_snv.VCF = counting_vcf
    u_unf.VCF = counting_vcf
    u_rc.estimate_concordant_insert_len = counting_est_ins

    prof = cProfile.Profile()
    old_argv = sys.argv[:]
    load_before = loadavg()
    try:
        sys.argv = ["unfazed"] + argv_list
        t0 = time.perf_counter()
        prof.enable()
        u_main.main()
        prof.disable()
        wall = time.perf_counter() - t0
    finally:
        sys.argv = old_argv
        pysam.AlignmentFile = orig_af
        cyvcf2.VCF = orig_vcf
        u_isf.VCF = orig_vcf
        u_snv.VCF = orig_vcf
        u_unf.VCF = orig_vcf
        u_rc.estimate_concordant_insert_len = orig_est_ins

    s_tot = io.StringIO()
    ps = pstats.Stats(prof, stream=s_tot)
    sorted_items = sorted(ps.stats.items(), key=lambda kv: kv[1][2], reverse=True)
    top_tottime = []
    for func, (cc, nc, tt, ct, _) in sorted_items[:12]:
        top_tottime.append(
            {
                "function": f"{os.path.basename(func[0])}:{func[1]}:{func[2]}",
                "ncalls": nc,
                "tottime_sec": round(tt, 4),
                "cumtime_sec": round(ct, 4),
            }
        )

    counts["fetch_calls_per_variant"] = round(counts["bam_fetch_calls"] / max(1, n_variants), 2)
    counts["mate_calls_per_variant"] = round(counts["bam_mate_calls"] / max(1, n_variants), 2)
    return {
        "wall_sec_profiled": round(wall, 4),
        "loadavg_before": load_before,
        "loadavg_after": loadavg(),
        "io_counts": counts,
        "top_tottime": top_tottime[:12],
    }


if cprofile_refresh_only and out_json.exists():
    results = json.loads(out_json.read_text(encoding="utf-8"))
else:
    results = {
        "version": unfazed_pkg.__version__,
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "readme_reference_baseline": {"wall_sec_per_variant": 7.3, "cpu_sec_per_variant": 13.8},
        "warm_cache_scaling": {"snv_82": {}, "sv_51": {}},
        "s1_io_and_cprofile_t1": {},
        "synthetic_cohorts": {},
        "cold_cache": {"skipped": True, "reason": "RUN_COLD_CACHE!=1 (requires root purge/drop_caches)"},
    }

def try_drop_page_cache() -> tuple:
    if platform.system() == "Darwin":
        res = subprocess.run(["sudo", "-n", "purge"], capture_output=True, text=True)
    else:
        res = subprocess.run(
            ["sudo", "-n", "sh", "-c", "sync && echo 3 > /proc/sys/vm/drop_caches"],
            capture_output=True,
            text=True,
        )
    if res.returncode == 0:
        return True, "ok"
    return False, (res.stderr.strip() or f"exit_code={res.returncode}")


def save_partial():
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


with tempfile.TemporaryDirectory(prefix="unfazed_prof_") as tmp:
    out_f = os.path.join(tmp, "out.vcf")
    if not cprofile_refresh_only and os.environ.get("RUN_COLD_CACHE") == "1":
        ok_drop, drop_msg = try_drop_page_cache()
        if ok_drop:
            cold_snv = run_timed_subprocess(
                [unfazed_bin, "-d", snv_vcf, "-s", sites, "-p", ped,
                 "-g", "37", "-t", "1", "-o", "vcf", "--quiet",
                 "--bam-pairs", f"NA12878:{bam}", "--outfile", out_f],
                82,
            )
            ok_drop2, _ = try_drop_page_cache()
            cold_sv = run_timed_subprocess(
                [unfazed_bin, "-d", sv_vcf, "-s", sites, "-p", ped,
                 "-g", "37", "-t", "1", "-o", "vcf", "--quiet",
                 "--bam-pairs", f"NA12878:{bam}", "--outfile", out_f],
                51,
            ) if ok_drop2 else None
            results["cold_cache"] = {"skipped": False, "snv_82_t1": cold_snv, "sv_51_t1": cold_sv}
        else:
            results["cold_cache"] = {
                "skipped": True,
                "reason": f"Non-interactive root cache drop unavailable: {drop_msg}",
            }

    # Re-warm OS page cache for warm-cache runs
    for p in (bam, bam + ".bai", sites, sites + ".tbi", snv_vcf, sv_vcf):
        with open(p, "rb") as fh:
            while fh.read(1024 * 1024):
                pass

    for threads in (() if cprofile_refresh_only else (1, 2, 4)):
        print(f"[profile] warm snv_82 -t {threads} ...", flush=True)
        snv_cmd = [
            unfazed_bin, "-d", snv_vcf, "-s", sites, "-p", ped,
            "-g", "37", "-t", str(threads), "-o", "vcf", "--quiet",
            "--bam-pairs", f"NA12878:{bam}", "--outfile", out_f,
        ]
        results["warm_cache_scaling"]["snv_82"][f"t{threads}"] = run_timed_subprocess(snv_cmd, 82)

        print(f"[profile] warm sv_51 -t {threads} ...", flush=True)
        sv_cmd = [
            unfazed_bin, "-d", sv_vcf, "-s", sites, "-p", ped,
            "-g", "37", "-t", str(threads), "-o", "vcf", "--quiet",
            "--bam-pairs", f"NA12878:{bam}", "--outfile", out_f,
        ]
        results["warm_cache_scaling"]["sv_51"][f"t{threads}"] = run_timed_subprocess(sv_cmd, 51)
        save_partial()

    print("[profile] in-process S1 IO + cProfile snv_82 -t 1 ...", flush=True)
    results["s1_io_and_cprofile_t1"]["snv_82"] = count_io_and_cprofile_inprocess(
        ["-d", snv_vcf, "-s", sites, "-p", ped, "-g", "37", "-t", "1", "-o", "vcf",
         "--quiet", "--bam-pairs", f"NA12878:{bam}", "--outfile", out_f],
        82,
    )
    save_partial()
    print("[profile] in-process S1 IO + cProfile sv_51 -t 1 ...", flush=True)
    results["s1_io_and_cprofile_t1"]["sv_51"] = count_io_and_cprofile_inprocess(
        ["-d", sv_vcf, "-s", sites, "-p", ped, "-g", "37", "-t", "1", "-o", "vcf",
         "--quiet", "--bam-pairs", f"NA12878:{bam}", "--outfile", out_f],
        51,
    )
    save_partial()

    if include_synthetic and not cprofile_refresh_only:
        cohort_dir = root_dir / "bench/work/synthetic_cohort"
        manifest_p = cohort_dir / "cohort_manifest.json"
        if manifest_p.exists():
            cm = json.loads(manifest_p.read_text(encoding="utf-8"))
            bcf_sites = cm.get("sites_600_full_bcf") or cm["sites_600_islands_bcf"]
            results["synthetic_cohorts"] = {
                "snv_1230_600samples": {},
                "sv_408_600samples": {},
                "sv_1020_t1_check": None,
            }
            for th in (1, 2, 4):
                print(f"[profile] synthetic snv_1230 (600 samples) -t {th} ...", flush=True)
                results["synthetic_cohorts"]["snv_1230_600samples"][f"t{th}"] = run_timed_subprocess(
                    [unfazed_bin, "-d", cm["snv_cohort"]["vcf"], "-s", bcf_sites,
                     "-p", cm["ped"], "-b", cm["bam_dir"], "-g", "37", "-t", str(th),
                     "-o", "bed", "--quiet", "--outfile", os.path.join(tmp, f"syn_snv_t{th}.bed")],
                    cm["snv_cohort"]["n_total_dnms"],
                )
                save_partial()
            for th in (1, 2, 4):
                print(f"[profile] synthetic sv_408 (600 samples) -t {th} ...", flush=True)
                results["synthetic_cohorts"]["sv_408_600samples"][f"t{th}"] = run_timed_subprocess(
                    [unfazed_bin, "-d", cm["sv_cohort_408"]["vcf"], "-s", cm["sites_600_islands_bcf"],
                     "-p", cm["ped"], "-b", cm["bam_dir"], "-g", "37", "-t", str(th),
                     "-o", "bed", "--quiet", "--outfile", os.path.join(tmp, f"syn_sv408_t{th}.bed")],
                    cm["sv_cohort_408"]["n_total_svs"],
                )
                save_partial()
            print("[profile] synthetic sv_1020 -t 1 check ...", flush=True)
            # Check SV 1020 at -t 1 (expected to fail with KeyError in v1.0.3 before Step 3)
            sv1020_proc = subprocess.run(
                [unfazed_bin, "-d", cm["sv_cohort_1020"]["vcf"], "-s", cm["sites_600_islands_bcf"],
                 "-p", cm["ped"], "-b", cm["bam_dir"], "-g", "37", "-t", "1",
                 "-o", "bed", "--quiet", "--outfile", os.path.join(tmp, "syn_sv1020.bed")],
                capture_output=True, text=True,
            )
            results["synthetic_cohorts"]["sv_1020_t1_check"] = {
                "exit_code": sv1020_proc.returncode,
                "stderr_tail": repo_relative(
                    "\n".join(sv1020_proc.stderr.strip().splitlines()[-5:])
                ),
            }
            save_partial()

    if include_synthetic:
        cohort_dir = root_dir / "bench/work/synthetic_cohort"
        manifest_p = cohort_dir / "cohort_manifest.json"
        if manifest_p.exists():
            cm = json.loads(manifest_p.read_text(encoding="utf-8"))
            bcf_sites = cm.get("sites_600_full_bcf") or cm["sites_600_islands_bcf"]
            print("[profile] in-process S1 IO + cProfile snv_1230 (600 samples) -t 1 ...", flush=True)
            results["s1_io_and_cprofile_t1"]["snv_1230_600samples"] = count_io_and_cprofile_inprocess(
                ["-d", cm["snv_cohort"]["vcf"], "-s", bcf_sites, "-p", cm["ped"],
                 "-b", cm["bam_dir"], "-g", "37", "-t", "1", "-o", "bed", "--quiet",
                 "--outfile", os.path.join(tmp, "syn_snv_cprofile.bed")],
                cm["snv_cohort"]["n_total_dnms"],
            )
            save_partial()

out_json.parent.mkdir(parents=True, exist_ok=True)
out_json.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
print(f"Wrote profile results to {out_json}")
print(
    "SNV-82 (-t 1):",
    results["warm_cache_scaling"]["snv_82"]["t1"]["wall_sec"], "s wall,",
    results["warm_cache_scaling"]["snv_82"]["t1"]["cpu_sec_per_variant"], "CPU s/var,",
    "IO:", results["s1_io_and_cprofile_t1"]["snv_82"]["io_counts"],
)
print(
    "SV-51 (-t 1):",
    results["warm_cache_scaling"]["sv_51"]["t1"]["wall_sec"], "s wall,",
    results["warm_cache_scaling"]["sv_51"]["t1"]["cpu_sec_per_variant"], "CPU s/var,",
    "IO:", results["s1_io_and_cprofile_t1"]["sv_51"]["io_counts"],
)
PY
