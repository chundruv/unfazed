"""Step 7: kid-grouped chunks, checkpoint/resume, --on-error and the executor gate."""

import json
import os
import pickle
import random
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

import pysam
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import unfazed.read_collector as u_rc
import unfazed.unfazed as u_unf
from unfazed.__main__ import setup_args
from unfazed.unfazed import unfazed
from unfazed.utils import (
    MAX_OPEN_HANDLES,
    PhasingConfig,
    SkipRecorder,
    ThreadLocalWorkerPool,
    VariantProcessingError,
    WorkerContext,
)

DATA = REPO_ROOT / "test/data"
TRIOS = {
    "NA12878": ("NA12891", "NA12892"),
    "KID2": ("DAD2", "MOM2"),
    "KID3": ("DAD3", "MOM3"),
}


def _bed_rows(path):
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        rows.append((f[0], int(f[1]), int(f[2]), f[4]))
    return rows


def _link_bam(src_dir, dst_dir, name, copy=False):
    for suffix in (".bam", ".bam.bai"):
        dst = dst_dir / f"{name}{suffix}"
        if copy:
            shutil.copyfile(src_dir / f"NA12878{suffix}", dst)
        else:
            os.symlink(src_dir / f"NA12878{suffix}", dst)
    return dst_dir / f"{name}.bam"


@pytest.fixture(scope="module")
def cohort(tmp_path_factory):
    """Three trios on the in-repo chr22 data: NA12878 (82 SNVs + 51 SVs), KID2
    (82 SNVs), KID3 (40 SNVs, private BAM copy). 255 DNMs give 6/10/18 chunks
    at -t 1/2/4."""
    d = tmp_path_factory.mktemp("step7_cohort")
    snvs = _bed_rows(DATA / "trio_hets_snvs_chr22.bed")
    svs = _bed_rows(DATA / "trio_hets_svs_chr22.bed")

    with pysam.TabixFile(str(DATA / "trio_snvs_chr22.vcf.gz")) as tbx:
        header = list(tbx.header)
        chrom_line = header[-1].split("\t")
        col = {n: i for i, n in enumerate(chrom_line)}
        trio_idx = [col["NA12878"], col["NA12891"], col["NA12892"]]
        names = [s for kid, (dad, mom) in TRIOS.items() for s in (kid, dad, mom)]
        out_header = header[:-1] + ["\t".join(chrom_line[:9] + names)]
        rows = {}
        for chrom, s, e, _ in snvs + svs:
            for row in tbx.fetch(chrom, max(0, s - 6000), e + 6000):
                parts = row.split("\t")
                trio = [parts[i] for i in trio_idx]
                rows[(int(parts[1]), parts[3], parts[4])] = "\t".join(parts[:9] + trio * 3)
    raw = d / "sites3.vcf"
    sites = d / "sites3.vcf.gz"
    raw.write_text("\n".join(out_header + [rows[k] for k in sorted(rows)]) + "\n", encoding="utf-8")
    pysam.tabix_compress(str(raw), str(sites), force=True)
    pysam.tabix_index(str(sites), preset="vcf", force=True)

    ped = d / "three_trios.ped"
    lines = ["#Family-ID\tIndividual-ID\tPaternal-ID\tMaternal-ID\tGender"]
    for i, (kid, (dad, mom)) in enumerate(TRIOS.items()):
        lines += [f"F{i}\t{kid}\t{dad}\t{mom}\t2", f"F{i}\t{dad}\t0\t0\t1", f"F{i}\t{mom}\t0\t0\t2"]
    ped.write_text("\n".join(lines) + "\n", encoding="utf-8")

    bams = d / "bams"
    bams.mkdir()
    bam_pairs = [
        ("NA12878", str(_link_bam(DATA, bams, "NA12878"))),
        ("KID2", str(_link_bam(DATA, bams, "KID2"))),
        ("KID3", str(_link_bam(DATA, bams, "KID3", copy=True))),
    ]

    bed = d / "dnms3.bed"
    out = ["#chrom\tstart\tend\tkid_id\tvar_type"]
    out += [f"{c}\t{s}\t{e}\tNA12878\t{vt}" for c, s, e, vt in snvs + svs]
    out += [f"{c}\t{s}\t{e}\tKID2\t{vt}" for c, s, e, vt in snvs]
    out += [f"{c}\t{s}\t{e}\tKID3\t{vt}" for c, s, e, vt in snvs[:40]]
    bed.write_text("\n".join(out) + "\n", encoding="utf-8")
    assert len(out) - 1 == 255

    info = {
        "dir": d,
        "bed": str(bed),
        "sites": str(sites),
        "ped": str(ped),
        "bam_pairs": bam_pairs,
        "n_dnms": 255,
    }
    ref_out = d / "reference_t1.bed"
    unfazed(_cfg(info, ref_out))
    info["reference"] = ref_out.read_bytes()
    assert {ln.split("\t")[4] for ln in ref_out.read_text().splitlines()[1:]} == set(TRIOS)
    return info


def _cfg(cohort, out, **kw):
    base = dict(
        dnms=cohort["bed"], sites=cohort["sites"], ped=cohort["ped"],
        bam_pairs=cohort["bam_pairs"], threads=1, output_type="bed", verbose=True,
        include_ambiguous=True, quiet=True, outfile=str(out), build="37",
    )
    base.update(kw)
    return PhasingConfig(**base)


def _tree(path):
    return sorted(str(p.relative_to(path)) for p in Path(path).rglob("*"))


def _manifest(ckpt):
    return json.loads((Path(ckpt) / "manifest.json").read_text(encoding="utf-8"))


def _sources(ckpt):
    return [c["source"] for c in _manifest(ckpt)["chunks"]]


@pytest.fixture
def scan_counter(monkeypatch):
    """Counts insert-size scans made in this (coordinator) process."""
    calls = []
    orig = u_rc.estimate_insert_stats

    def counted(bamfile, config, readlen=None):
        calls.append(str(bamfile.filename.decode() if isinstance(bamfile.filename, bytes) else bamfile.filename))
        return orig(bamfile, config, readlen=readlen)

    monkeypatch.setattr(u_rc, "estimate_insert_stats", counted)
    return calls


# ---------------------------------------------------------------------------
# Chunk rule
# ---------------------------------------------------------------------------
def test_chunk_size_rule_and_kid_grouped_chunks():
    assert u_unf.chunk_size(255, 1) == 64
    assert u_unf.chunk_size(255, 2) == 32
    assert u_unf.chunk_size(255, 4) == 16
    assert u_unf.chunk_size(10, 4) == 16  # floor 16
    assert u_unf.chunk_size(100000, 2) == 128  # ceiling 128
    assert u_unf.chunk_size(0, 1) == 16

    rng = random.Random(7)
    dnms = []
    for kid in ("K_b", "K_a", "K_c"):
        for _ in range(37 if kid != "K_c" else 5):
            pos = rng.randrange(1, 10_000_000)
            dnms.append({"chrom": rng.choice(["1", "2", "X"]), "start": pos, "end": pos + 1,
                         "kid": kid, "vartype": "POINT"})
    rng.shuffle(dnms)
    for threads in (1, 2, 4):
        size = u_unf.chunk_size(len(dnms), threads)
        chunks = u_unf.build_chunks(dnms, threads)
        assert sum(len(c) for c in chunks) == len(dnms)
        assert all(len({d["kid"] for d in c}) == 1 for c in chunks)
        assert all(1 <= len(c) <= size for c in chunks)
        kid_order = [c[0]["kid"] for c in chunks]
        assert kid_order == sorted(kid_order)
        for kid in ("K_a", "K_b", "K_c"):
            flat = [d for c in chunks if c[0]["kid"] == kid for d in c]
            assert flat == sorted(flat, key=lambda d: (d["chrom"], d["start"]))
            # only the kid's last chunk may be short
            sizes = [len(c) for c in chunks if c[0]["kid"] == kid]
            assert all(s == size for s in sizes[:-1])
        # input order does not matter
        assert u_unf.build_chunks(list(reversed(dnms)), threads) == chunks


# ---------------------------------------------------------------------------
# Determinism across -t and executors; nothing written without --checkpoint-dir
# ---------------------------------------------------------------------------
def test_raw_output_identical_across_threads_and_executors_and_no_files(cohort, tmp_path, monkeypatch):
    work = tmp_path / "cwd"
    work.mkdir()
    monkeypatch.chdir(work)
    before_cohort = _tree(cohort["dir"])
    outs = tmp_path / "outs"
    outs.mkdir()
    runs = [(2, "auto"), (4, "auto"), (4, "thread"), (2, "process")]
    for threads, executor in runs:
        out = outs / f"t{threads}_{executor}.bed"
        unfazed(_cfg(cohort, out, threads=threads, executor=executor))
        assert out.read_bytes() == cohort["reference"], (threads, executor)
    assert u_unf.resolve_executor(PhasingConfig()) == "process"
    assert _tree(work) == []
    assert _tree(cohort["dir"]) == before_cohort
    assert _tree(outs) == sorted(f"t{t}_{e}.bed" for t, e in runs)


# ---------------------------------------------------------------------------
# Checkpoint shards, manifest, full resume (BED and VCF)
# ---------------------------------------------------------------------------
def test_checkpoint_shards_manifest_and_full_resume(cohort, tmp_path, scan_counter):
    ckpt = tmp_path / "ckpt"
    out1 = tmp_path / "first.bed"
    unfazed(_cfg(cohort, out1, threads=4, checkpoint_dir=str(ckpt)))
    assert out1.read_bytes() == cohort["reference"]
    assert len(scan_counter) == 3  # one insert-size scan per active BAM, in the coordinator

    man = _manifest(ckpt)
    chunks = man["chunks"]
    assert man["complete"] is True and man["threads"] == 4 and man["chunk_size"] == 16
    assert len(chunks) == 18
    assert [c["index"] for c in chunks] == list(range(18))
    assert all(c["status"] == "done" and c["source"] == "computed" for c in chunks)
    assert len({c["key"] for c in chunks}) == 18
    assert sum(c["n_dnms"] for c in chunks) == cohort["n_dnms"]
    shard_files = sorted(p.name for p in ckpt.glob("*.json") if p.name != "manifest.json")
    assert shard_files == sorted(f"{c['key']}.json" for c in chunks)
    assert not list(ckpt.glob("*.tmp"))
    assert sorted(man["concordant_upper_len"]) == sorted(p for _, p in cohort["bam_pairs"])
    assert man["skip_summary"]  # the skip summary also lands in the manifest
    # Spawned workers did the work, each holding at most MAX_OPEN_HANDLES handles.
    pids = {c["worker"]["pid"] for c in chunks}
    assert os.getpid() not in pids and 1 <= len(pids) <= 4
    assert all(c["worker"]["open_handles"] <= MAX_OPEN_HANDLES for c in chunks)
    for c in chunks:
        shard = json.loads((ckpt / f"{c['key']}.json").read_text(encoding="utf-8"))
        assert shard["key"] == c["key"] and "worker" not in shard

    # Same run again: every chunk from its shard, no BAM rescanned, same bytes.
    scan_counter.clear()
    out2 = tmp_path / "second.bed"
    unfazed(_cfg(cohort, out2, threads=4, checkpoint_dir=str(ckpt)))
    assert out2.read_bytes() == cohort["reference"]
    assert scan_counter == []
    assert _sources(ckpt) == ["shard"] * 18

    # Output options are not part of the key: plain (non-verbose, no ambiguous) BED from shards.
    plain_fresh = tmp_path / "plain_fresh.bed"
    plain_resumed = tmp_path / "plain_resumed.bed"
    unfazed(_cfg(cohort, plain_fresh, verbose=False, include_ambiguous=False))
    unfazed(_cfg(cohort, plain_resumed, threads=4, verbose=False, include_ambiguous=False,
                 checkpoint_dir=str(ckpt)))
    assert _sources(ckpt) == ["shard"] * 18
    assert plain_resumed.read_bytes() == plain_fresh.read_bytes()


def test_vcf_output_from_shards_is_byte_identical(tmp_path):
    base = dict(
        dnms=str(DATA / "trio_hets_snvs_chr22.vcf.gz"),
        sites=str(DATA / "trio_snvs_chr22.vcf.gz"), ped=str(DATA / "trio.ped"),
        bam_pairs=[("NA12878", str(DATA / "NA12878.bam"))], output_type="vcf",
        include_ambiguous=True, quiet=True, build="37",
    )
    fresh = tmp_path / "fresh.vcf"
    unfazed(PhasingConfig(**base, threads=1, outfile=str(fresh)))
    ckpt = tmp_path / "ckpt"
    first = tmp_path / "first.vcf"
    unfazed(PhasingConfig(**base, threads=4, outfile=str(first), checkpoint_dir=str(ckpt)))
    assert set(_sources(ckpt)) == {"computed"} and len(_sources(ckpt)) > 1
    resumed = tmp_path / "resumed.vcf"
    unfazed(PhasingConfig(**base, threads=4, outfile=str(resumed), checkpoint_dir=str(ckpt)))
    assert set(_sources(ckpt)) == {"shard"}
    assert first.read_bytes() == fresh.read_bytes() == resumed.read_bytes()


# ---------------------------------------------------------------------------
# Kill, then resume (same -t, different -t, corrupt shard)
# ---------------------------------------------------------------------------
KILL_DRIVER = """
import os
import signal
import sys

sys.path.insert(0, {repo!r})

import unfazed.unfazed as u_unf
from unfazed.__main__ import main


def _install_kill(after, which):
    # Patched in this (coordinator) process only; spawned workers write shards unpatched.
    orig = u_unf.write_json_atomic
    count = [0]

    def write(path, obj):
        orig(path, obj)
        if path.endswith("manifest.json") == (which == "manifest"):
            count[0] += 1
            if count[0] >= after:
                os.kill(os.getpid(), signal.SIGKILL)

    u_unf.write_json_atomic = write


if __name__ == "__main__":
    which = sys.argv.pop(1)
    _install_kill(int(sys.argv.pop(1)), which)
    sys.exit(main() or 0)
"""


def _run_kill_driver(cohort, tmp_path, ckpt, out, which, after, threads):
    driver = tmp_path / "kill_driver.py"
    driver.write_text(KILL_DRIVER.format(repo=str(REPO_ROOT)), encoding="utf-8")
    bam_args = [f"{k}:{p}" for k, p in cohort["bam_pairs"]]
    return subprocess.run(
        [sys.executable, str(driver), which, str(after), "-d", cohort["bed"], "-s", cohort["sites"],
         "-p", cohort["ped"], "-g", "37", "-t", str(threads), "-o", "bed", "--verbose",
         "--include-ambiguous", "-q", "--outfile", str(out),
         "--checkpoint-dir", str(ckpt), "--bam-pairs", *bam_args],
        # Pipes close only when every process holding them exits, so this also
        # checks that orphaned spawned workers exit after the coordinator dies.
        capture_output=True, text=True, timeout=120,
    )


def test_kill_then_resume_is_byte_identical(cohort, tmp_path):
    ckpt = tmp_path / "ckpt"
    killed_out = tmp_path / "killed.bed"
    # -t 1 runs chunks inline: SIGKILL right after the 3rd shard is written.
    proc = _run_kill_driver(cohort, tmp_path, ckpt, killed_out, "shard", 3, 1)
    assert proc.returncode == -9, proc.stderr[-2000:]
    assert not killed_out.exists()
    man = _manifest(ckpt)
    assert man["complete"] is False
    assert len(man["chunks"]) == 6
    shards = [p for p in ckpt.glob("*.json") if p.name != "manifest.json"]
    assert len(shards) == 3
    assert [c["status"] for c in man["chunks"]].count("done") == 2  # killed before the 3rd was recorded

    # A torn or foreign file under a valid name is treated as absent.
    keys = [c["key"] for c in man["chunks"]]
    (ckpt / f"{keys[3]}.json").write_text("{not json", encoding="utf-8")
    (ckpt / f"{keys[4]}.json").write_text(json.dumps({"format": 1, "key": "other"}), encoding="utf-8")

    resumed = tmp_path / "resumed_t1.bed"
    unfazed(_cfg(cohort, resumed, threads=1, checkpoint_dir=str(ckpt), quiet=True,
                 verbose=True, include_ambiguous=True))
    assert resumed.read_bytes() == cohort["reference"]
    assert _sources(ckpt) == ["shard"] * 3 + ["computed"] * 3
    assert _manifest(ckpt)["complete"] is True

    # Resume at another -t: chunks are cut differently (32 instead of 64 DNMs), so
    # only chunks with exactly the same DNMs (the kids' tails: KID2 DNMs 64-81,
    # NA12878 DNMs 128-132) match a shard; the manifest describes only the
    # current chunks and the output is unchanged.
    resumed_t2 = tmp_path / "resumed_t2.bed"
    unfazed(_cfg(cohort, resumed_t2, threads=2, checkpoint_dir=str(ckpt)))
    assert resumed_t2.read_bytes() == cohort["reference"]
    man2 = _manifest(ckpt)
    assert man2["threads"] == 2 and len(man2["chunks"]) == 10
    reused = [c for c in man2["chunks"] if c["source"] == "shard"]
    assert [(c["kid"], c["n_dnms"]) for c in reused] == [("KID2", 18), ("NA12878", 5)]
    assert {c["key"] for c in reused} == {c["key"] for c in man2["chunks"]} & set(keys)


def test_kill_coordinator_with_process_workers_then_resume(cohort, tmp_path):
    ckpt = tmp_path / "ckpt"
    killed_out = tmp_path / "killed.bed"
    # -t 2 (spawned workers): SIGKILL the coordinator at its 4th manifest write,
    # i.e. right after recording the 3rd finished chunk of 10.
    proc = _run_kill_driver(cohort, tmp_path, ckpt, killed_out, "manifest", 4, 2)
    assert proc.returncode == -9, proc.stderr[-2000:]
    assert not killed_out.exists()
    man = _manifest(ckpt)
    assert man["complete"] is False and len(man["chunks"]) == 10
    assert [c["status"] for c in man["chunks"]].count("done") == 3
    resumed = tmp_path / "resumed.bed"
    unfazed(_cfg(cohort, resumed, threads=2, checkpoint_dir=str(ckpt)))
    assert resumed.read_bytes() == cohort["reference"]
    man2 = _manifest(ckpt)
    assert man2["complete"] is True
    # Shards recorded before the kill (and any an orphaned worker finished) are reused.
    assert _sources(ckpt).count("shard") >= 3


# ---------------------------------------------------------------------------
# Manifest updates under concurrent completion
# ---------------------------------------------------------------------------
def test_no_lost_manifest_entries_under_concurrent_completion(tmp_path, monkeypatch):
    n = 40

    def fake_run_chunk(task, pool):
        time.sleep(random.Random(task.index).uniform(0, 0.02))
        return {"index": task.index, "snv_records": [], "sv_records": [], "skips": [],
                "error_skips": [], "worker": {"thread": threading.get_ident()}}

    monkeypatch.setattr(u_unf, "run_chunk", fake_run_chunk)
    cfg = PhasingConfig()
    tasks = [
        u_unf.ChunkTask(index=i, key=f"k{i}", dnms=(), pedigrees={}, config=cfg,
                        upper_lens=u_rc.PrecomputedUpperLens(), vcf_samples=frozenset())
        for i in range(n)
    ]
    manifest = u_unf._Manifest(
        str(tmp_path),
        {"format": 1, "chunks": [{"index": i, "key": f"k{i}", "status": "pending", "source": None}
                                  for i in range(n)]},
    )
    seen = []
    coordinator = threading.get_ident()
    writer_threads = set()

    def on_done(result):
        writer_threads.add(threading.get_ident())
        seen.append(result["index"])
        manifest.mark(result["index"], "computed")
        manifest.flush()

    with ThreadLocalWorkerPool() as pool:
        u_unf._run_chunk_tasks(tasks, 8, "thread", pool, on_done)
    assert sorted(seen) == list(range(n))
    assert writer_threads == {coordinator}  # only the coordinator writes the manifest
    on_disk = json.loads((tmp_path / "manifest.json").read_text(encoding="utf-8"))
    assert [c["status"] for c in on_disk["chunks"]] == ["done"] * n
    assert not list(tmp_path.glob("*.tmp"))


def test_failed_chunk_cancels_the_rest_and_raises_lowest_index(monkeypatch):
    started = []

    def fake_run_chunk(task, pool):
        started.append(task.index)
        if task.index in (3, 5):
            raise VariantProcessingError(f"v{task.index}", ValueError("boom"), stage="t")
        time.sleep(0.01)
        return {"index": task.index}

    monkeypatch.setattr(u_unf, "run_chunk", fake_run_chunk)
    tasks = [
        u_unf.ChunkTask(index=i, key=None, dnms=(), pedigrees={}, config=PhasingConfig(),
                        upper_lens=u_rc.PrecomputedUpperLens(), vcf_samples=frozenset())
        for i in range(200)
    ]
    with ThreadLocalWorkerPool() as pool:
        with pytest.raises(VariantProcessingError) as exc:
            u_unf._run_chunk_tasks(tasks, 2, "thread", pool, lambda r: None)
    assert exc.value.variant_key == "v3"
    assert len(started) < 200


def test_interrupt_or_on_done_error_cancels_queued_chunks(monkeypatch):
    started = []

    def fake_run_chunk(task, pool):
        started.append(task.index)
        time.sleep(0.01)
        return {"index": task.index}

    monkeypatch.setattr(u_unf, "run_chunk", fake_run_chunk)
    tasks = [
        u_unf.ChunkTask(index=i, key=None, dnms=(), pedigrees={}, config=PhasingConfig(),
                        upper_lens=u_rc.PrecomputedUpperLens(), vcf_samples=frozenset())
        for i in range(200)
    ]
    for exc_type in (KeyboardInterrupt, OSError):
        started.clear()
        seen = []

        def on_done(result):
            seen.append(result["index"])
            if len(seen) == 3:
                raise exc_type("stop")

        t0 = time.perf_counter()
        with ThreadLocalWorkerPool() as pool:
            with pytest.raises(exc_type):
                u_unf._run_chunk_tasks(tasks, 2, "thread", pool, on_done)
        assert len(started) < 20, (exc_type, len(started))
        assert time.perf_counter() - t0 < 1.0  # 200 x 10 ms on 2 workers would take ~1 s


# ---------------------------------------------------------------------------
# Invalidation on config or input change; one scan per active BAM
# ---------------------------------------------------------------------------
def test_shards_invalidated_on_config_and_input_change(cohort, tmp_path, scan_counter):
    private = tmp_path / "bams"
    private.mkdir()
    kid3_bam = _link_bam(DATA, private, "KID3", copy=True)
    pairs = [p for p in cohort["bam_pairs"] if p[0] != "KID3"] + [("KID3", str(kid3_bam))]
    ckpt = tmp_path / "ckpt"

    def run(name, **kw):
        out = tmp_path / f"{name}.bed"
        unfazed(_cfg(cohort, out, threads=2, bam_pairs=pairs, checkpoint_dir=str(ckpt), **kw))
        return out.read_bytes()

    assert run("a") == cohort["reference"]
    man = _manifest(ckpt)
    kid_of = [c["kid"] for c in man["chunks"]]
    assert len(scan_counter) == 3

    # Execution-only options (threads executor, --on-error, quiet) keep shards valid.
    scan_counter.clear()
    run("b", executor="thread", on_error="skip", quiet=False)
    assert _sources(ckpt) == ["shard"] * len(kid_of)
    assert scan_counter == []

    # Input change: a new mtime on KID3's BAM invalidates only KID3's chunks and rescans only it.
    st = os.stat(kid3_bam)
    os.utime(kid3_bam, ns=(st.st_atime_ns, st.st_mtime_ns + 5_000_000_000))
    scan_counter.clear()
    assert run("c") == cohort["reference"]
    assert _sources(ckpt) == ["computed" if k == "KID3" else "shard" for k in kid_of]
    assert scan_counter == [str(kid3_bam)]

    # Partially done BAMs reuse the manifest's threshold: drop one KID2 shard.
    kid2_key = next(c["key"] for c in _manifest(ckpt)["chunks"] if c["kid"] == "KID2")
    (ckpt / f"{kid2_key}.json").unlink()
    scan_counter.clear()
    assert run("d") == cohort["reference"]
    assert scan_counter == []
    assert _sources(ckpt).count("computed") == 1

    # Config change: every chunk recomputed and every BAM rescanned.
    scan_counter.clear()
    run("e", min_gt_qual=21)
    assert _sources(ckpt) == ["computed"] * len(kid_of)
    assert len(scan_counter) == 3


def test_chunk_key_covers_config_inputs_and_dnms(cohort, tmp_path):
    ped = tmp_path / "copy.ped"
    shutil.copyfile(cohort["ped"], ped)
    cfg = _cfg(cohort, tmp_path / "o.bed", ped=str(ped))
    dnms = [{"chrom": "22", "start": 100, "end": 101, "kid": "KID2", "vartype": "POINT",
             "bam": cohort["bam_pairs"][1][1], "cram_ref": None}]
    peds = {"KID2": {"kid": "KID2", "dad": "DAD2", "mom": "MOM2", "sex": "2"}}

    def key(c=cfg, d=dnms, p=peds):
        return u_unf.chunk_key(d, p, c, u_unf._run_inputs(c))

    k0 = key()
    assert len(k0) == 64 and key() == k0
    # Execution and output-rendering options do not change the key.
    import dataclasses

    for change in (dict(threads=4), dict(quiet=False), dict(outfile="/x"), dict(executor="thread"),
                   dict(on_error="skip"), dict(checkpoint_dir="/c"), dict(verbose=False),
                   dict(include_ambiguous=False), dict(output_type="vcf"), dict(evidence_min_ratio=3)):
        assert key(c=dataclasses.replace(cfg, **change)) == k0, change
    # Phasing options, switches, the chunk's DNMs, pedigree and input files do.
    for change in (dict(min_gt_qual=21), dict(search_dist=4000), dict(heuristics={"cigar-qc": False}),
                   dict(fixes={"fix-par": False}), dict(build="38")):
        assert key(c=dataclasses.replace(cfg, **change)) != k0, change
    assert key(d=[dict(dnms[0], start=101, end=102)]) != k0
    assert key(d=dnms + [dict(dnms[0], start=200, end=201)]) != k0
    assert key(p={"KID2": dict(peds["KID2"], sex="1")}) != k0
    st = os.stat(ped)
    os.utime(ped, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000_000))
    assert key() != k0


def test_upper_len_json_round_trip_and_precomputed_guard():
    fs = u_rc.FragmentStats(612.25, mean=401.5, sd=70.25, n=31, source="fragment_length")
    back = u_rc.upper_len_from_json(json.loads(json.dumps(u_rc.upper_len_to_json(fs))))
    assert isinstance(back, u_rc.FragmentStats)
    assert (float(back), back.mean, back.sd, back.n, back.source) == (612.25, 401.5, 70.25, 31, "fragment_length")
    import numpy as np

    v = np.float64(512.123456789)
    back_v = u_rc.upper_len_from_json(json.loads(json.dumps(u_rc.upper_len_to_json(v))))
    assert type(back_v) is np.float64 and back_v == v
    assert u_rc.upper_len_from_json(u_rc.upper_len_to_json(0.0)) == 0.0

    lens = u_rc.PrecomputedUpperLens({"a.bam": fs})
    assert lens.get("a.bam") is fs
    with pytest.raises(KeyError):
        lens.get("missing.bam")
    again = pickle.loads(pickle.dumps(lens))
    assert isinstance(again, u_rc.PrecomputedUpperLens) and again["a.bam"].mean == 401.5


# ---------------------------------------------------------------------------
# WorkerContext LRU
# ---------------------------------------------------------------------------
def test_worker_context_lru_closes_evicted_handles(tmp_path):
    names = [f"S{i:02d}" for i in range(12)]
    paths = [str(_link_bam(DATA, tmp_path, n)) for n in names]
    ctx = WorkerContext()
    assert ctx.max_handles == MAX_OPEN_HANDLES == 8
    handles = {}
    for p in paths:
        handles[p] = ctx.get_alignment(p)
        assert ctx.open_handle_count <= 8
    assert ctx.open_handle_count == 8 and ctx.evictions == 4
    assert all(not handles[p].is_open for p in paths[:4])
    assert all(handles[p].is_open for p in paths[4:])
    assert ctx.cached_alignment_paths == tuple(paths[4:])

    # A hit refreshes recency: touch the oldest open one, then open one evicted path.
    ctx.get_alignment(paths[4])
    reopened = ctx.get_alignment(paths[0])
    assert reopened.is_open and not handles[paths[5]].is_open and handles[paths[4]].is_open

    # VCF handles share the same budget; an entry inserted without the LRU is
    # counted but never evicted.
    sentinel = object()
    ctx._vcfs[("not/opened.vcf", frozenset({"X"}))] = (sentinel, {}, None)
    ctx.get_vcf(str(DATA / "trio_snvs_chr22.vcf.gz"), samples=["NA12878"])
    ctx.get_vcf(str(DATA / "trio_snvs_chr22.vcf.gz"), samples=["NA12891"])
    assert ctx.open_handle_count == 8
    assert ("not/opened.vcf", frozenset({"X"})) in ctx._vcfs
    ctx.close()
    assert ctx.open_handle_count == 0 and not reopened.is_open


def test_worker_context_never_evicts_the_handle_just_requested(tmp_path):
    ctx = WorkerContext(max_handles=1)
    a = ctx.get_alignment(str(_link_bam(DATA, tmp_path, "A")))
    b = ctx.get_alignment(str(_link_bam(DATA, tmp_path, "B")))
    assert b.is_open and not a.is_open and ctx.open_handle_count == 1
    ctx.close()


# ---------------------------------------------------------------------------
# --on-error
# ---------------------------------------------------------------------------
@pytest.fixture
def broken_kid3(cohort, tmp_path):
    """KID3's BAM without an index: the coordinator's insert-size scan still works,
    but every per-variant fetch in a worker (thread or spawned process) fails."""
    d = tmp_path / "noindex"
    d.mkdir()
    bam = d / "KID3.bam"
    shutil.copyfile(DATA / "NA12878.bam", bam)
    return [p for p in cohort["bam_pairs"] if p[0] != "KID3"] + [("KID3", str(bam))]


@pytest.mark.parametrize("threads,executor", [(1, "auto"), (2, "process"), (2, "thread")])
def test_on_error_abort_names_variant_and_writes_no_output(cohort, broken_kid3, tmp_path, threads, executor):
    out = tmp_path / "never.bed"
    with pytest.raises(VariantProcessingError) as exc:
        unfazed(_cfg(cohort, out, threads=threads, executor=executor, bam_pairs=broken_kid3))
    assert "_KID3_" in exc.value.variant_key
    assert exc.value.cause_type == "ValueError"
    assert "without index" in str(exc.value)
    assert not out.exists()


def test_on_error_skip_drops_only_failing_variants(cohort, broken_kid3, tmp_path, capfd):
    ckpt = tmp_path / "ckpt"
    out = tmp_path / "skip.bed"
    unfazed(_cfg(cohort, out, threads=2, bam_pairs=broken_kid3, on_error="skip",
                 checkpoint_dir=str(ckpt), quiet=False))
    err = capfd.readouterr().err
    ref_lines = cohort["reference"].decode().splitlines()
    want = [ln for ln in ref_lines if ln.startswith("#") or ln.split("\t")[4] != "KID3"]
    assert out.read_text().splitlines() == want
    man = _manifest(ckpt)
    skipped = man["error_skips"]
    assert skipped and all("_KID3_" in vkey and cls == "ValueError" for vkey, cls, _ in skipped)
    assert man["skip_summary"]["error_ValueError"] == len(skipped)
    assert f"error_ValueError={len(skipped)}" in err
    assert err.count("WARNING: skipped") == len(skipped)
    # KID3 variants never reaching read collection keep their usual skip reasons.
    n_kid3_rows = sum(1 for ln in ref_lines[1:] if ln.split("\t")[4] == "KID3")
    assert n_kid3_rows <= len(skipped) <= 40

    kid_of = [c["kid"] for c in man["chunks"]]
    retried = ["computed" if k == "KID3" else "shard" for k in kid_of]
    # Shards holding error skips are never reused: an abort run sees the error...
    with pytest.raises(VariantProcessingError):
        unfazed(_cfg(cohort, tmp_path / "abort.bed", threads=2, bam_pairs=broken_kid3,
                     checkpoint_dir=str(ckpt)))
    # ...a skip run retries only those chunks...
    unfazed(_cfg(cohort, tmp_path / "skip2.bed", threads=2, bam_pairs=broken_kid3,
                 on_error="skip", checkpoint_dir=str(ckpt)))
    assert _sources(ckpt) == retried
    assert (tmp_path / "skip2.bed").read_bytes() == out.read_bytes()
    # ...so once the cause is fixed (index added; the BAM itself is unchanged, so
    # the shard keys are too) the variants are phased again on resume.
    shutil.copyfile(DATA / "NA12878.bam.bai", Path(broken_kid3[-1][1] + ".bai"))
    fixed = tmp_path / "fixed.bed"
    unfazed(_cfg(cohort, fixed, threads=2, bam_pairs=broken_kid3, on_error="skip",
                 checkpoint_dir=str(ckpt)))
    assert _sources(ckpt) == retried
    assert _manifest(ckpt)["error_skips"] == []
    assert fixed.read_bytes() == cohort["reference"]


def test_variant_processing_error_pickles_with_unpicklable_cause():
    class LocalError(Exception):
        pass

    err = VariantProcessingError("22_1_2_K_POINT (22:1-2)", LocalError("bad thing"), stage="x")
    back = pickle.loads(pickle.dumps(err))
    assert str(back) == str(err)
    assert back.variant_key == err.variant_key and back.stage == "x"
    assert back.cause_type == "LocalError"
    ok = pickle.loads(pickle.dumps(VariantProcessingError("k", ValueError("v"))))
    assert isinstance(ok.cause, ValueError) and ok.cause_type == "ValueError"


def test_skip_recorder_events_replay_with_dedupe():
    a = SkipRecorder(keep_events=True)
    a.record("r1", variant_key="v1")
    a.record("r1", variant_key="v1")
    a.record("r2", count=3)
    assert a.events == [("r1", 1, "v1"), ("r2", 3, None)]
    b = SkipRecorder()
    b.record("r1", variant_key="v1")
    b.replay(json.loads(json.dumps(a.events)))
    assert b.to_dict() == {"r1": 1, "r2": 3}
    assert SkipRecorder().events is None


# ---------------------------------------------------------------------------
# CLI flags and config
# ---------------------------------------------------------------------------
def test_cli_flags_and_config_round_trip(tmp_path):
    req = ["-d", "x.bed", "-s", "s.vcf.gz", "-p", "p.ped", "-g", "37"]
    args = setup_args().parse_args(req)
    cfg = PhasingConfig.from_args(args)
    assert cfg.checkpoint_dir is None and cfg.on_error == "abort" and cfg.executor == "auto"
    args = setup_args().parse_args(req + ["--checkpoint-dir", str(tmp_path / "c"), "--on-error", "skip"])
    cfg = PhasingConfig.from_args(args)
    assert cfg.checkpoint_dir == str(tmp_path / "c") and cfg.on_error == "skip"
    assert PhasingConfig(**cfg.to_dict()) == cfg
    with pytest.raises(SystemExit):
        setup_args().parse_args(req + ["--on-error", "retry"])
    with pytest.raises(ValueError):
        PhasingConfig(on_error="retry")
    with pytest.raises(ValueError):
        PhasingConfig(executor="fork")
    help_text = setup_args().format_help()
    assert "--checkpoint-dir" in help_text and "--on-error {abort,skip}" in help_text
    assert "--executor" not in help_text  # internal, not a CLI flag (C1)


# ---------------------------------------------------------------------------
# Executor gate artefact
# ---------------------------------------------------------------------------
def test_executor_gate_recorded_and_applied():
    art = json.loads((REPO_ROOT / "bench/results/step7_executor_gate.json").read_text(encoding="utf-8"))
    assert art["gate_speedup"] == u_unf.EXECUTOR_GATE_SPEEDUP == 2.0
    timed = [r for r in art["runs"] if not r.get("warmup")]
    med = art["median_wall_sec"]
    import statistics

    for key in ("thread_t1", "thread_t4"):
        ex, th = key.split("_t")
        walls = [r["wall_sec"] for r in timed if r["executor"] == ex and r["threads"] == int(th)]
        assert len(walls) == art["repeats"] >= 3
        assert med[key] == round(statistics.median(walls), 4)
    speedup = round(med["thread_t1"] / med["thread_t4"], 3)
    assert art["thread_speedup_t4_vs_t1"] == speedup
    assert art["decision"] == ("process" if speedup < 2.0 else "thread")
    assert art["decision"] == u_unf.GATE_DECISION_EXECUTOR
    assert art["outputs_identical"] is True
    assert all(r["loadavg_before"] and r["loadavg_after"] for r in art["runs"])
    assert art["cohort"]["n_dnms"] == 1230
