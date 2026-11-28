"""Known-answer tests for the truth evaluator, hold-out sealing, row accounting and gates."""

import csv
import json
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pytest

from bench.truth.eval_truth import (
    check_a1_gate,
    check_a2_or_a4_gate,
    evaluate_phased_vcfs,
    split_sealed_views,
)
from bench.truth.rules import snv_indel_passes_truth_qc, sv_passes_truth_qc
from bench.truth.sv_truth import sv_row_passes_qc

KID, DAD, MOM = "KID", "DAD", "MOM"

TSV_FIELDS = [
    "item_id", "stratum", "chrom", "start", "end", "ref", "alt", "kid", "truth_parent",
    "other_parent", "parental_gt_category", "kid_gt", "dad_gt", "mom_gt", "kid_gq", "dad_gq",
    "mom_gq", "kid_ref_ad", "kid_alt_ad", "dad_ref_ad", "dad_alt_ad", "mom_ref_ad", "mom_alt_ad",
    "block_id", "split",
]

# (item_id, stratum, POS, REF, ALT, truth_parent, split, kid FORMAT "GT:UOPS:UET" or None if absent)
PSEUDO_ROWS = [
    ("pseudo_snv_0000", "snv", 1001, "A", "G", DAD, "tune", "1|0:3:0"),       # concordant
    ("pseudo_snv_0001", "snv", 2001, "C", "T", MOM, "tune", "1|0:2:0"),       # discordant
    ("pseudo_snv_0002", "snv", 3001, "G", "A", DAD, "tune", "0/1:4:3"),       # ambiguous (UET 3)
    ("pseudo_snv_0003", "snv", 4001, "T", "C", DAD, "tune", "0/1:-1:-1"),     # unphased
    ("pseudo_indel_0004", "indel", 5001, "AT", "A", MOM, "tune", "0|1:5:2"),  # concordant (UET 2)
    ("pseudo_snv_0005", "snv", 200001, "A", "C", DAD, "holdout", "0|1:1:0"),  # hold-out discordant
    ("pseudo_snv_0006", "snv", 6001, "C", "G", DAD, "tune", None),            # absent from VCF
    ("pseudo_snv_0007", "snv", 7001, "G", "T", DAD, "tune", "1|0:-1:-1"),     # phased GT, UET -1 -> unphased
]

# SV events: (event_id, svtype, truth_parent, split, block_id, rows)
# rows: (row_index, POS, END, kid FORMAT)
SV_EVENTS = [
    ("sv_event_000", "DEL", DAD, "tune", 0, [
        (0, 10001, 12000, "1|0:2:1"),   # concordant row (UET 1)
        (1, 10011, 11990, "0|1:3:0"),   # discordant row -> whole event discordant
    ]),
    ("sv_event_001", "DEL", MOM, "tune", 0, [
        (2, 20001, 25000, "0|1:2:0"),   # concordant UET 0
        (3, 20021, 24990, "0|1:4:2"),   # concordant UET 2 -> event UET 2
    ]),
    ("sv_event_002", "DUP", DAD, "holdout", 1, [
        (4, 210001, 215000, "0/1:3:4"),  # ambiguous allele-balance
    ]),
]

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=22,length=51304566>\n"
    "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
    "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
    "##ALT=<ID=DEL,Description=\"Deletion\">\n"
    "##ALT=<ID=DUP,Description=\"Duplication\">\n"
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
    "##FORMAT=<ID=UOPS,Number=1,Type=Float,Description=\"UOPS\">\n"
    "##FORMAT=<ID=UET,Number=1,Type=Float,Description=\"UET\">\n"
    f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{KID}\t{DAD}\t{MOM}\n"
)
PARENT_FMT = "0/0:-1:-1\t0/1:-1:-1"


def _make_truth(tmp_path, include_missing=False, dup_truth=False, dup_nontruth=False):
    truth = tmp_path / "truth"
    truth.mkdir(parents=True)
    (truth / "blocks.json").write_text(json.dumps({
        "n_blocks": 2, "n_tune_blocks": 1, "n_holdout_blocks": 1,
        "blocks": [
            {"block_id": 0, "chrom": "22", "start": 0, "end": 100000, "split": "tune"},
            {"block_id": 1, "chrom": "22", "start": 150000, "end": 300000, "split": "holdout"},
        ],
    }))

    pseudo_lines = []
    with open(truth / "pseudo_dnms_truth.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=TSV_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for item_id, stratum, pos, ref, alt, parent, split, fmt in PSEUDO_ROWS:
            if fmt is None and not include_missing:
                continue
            w.writerow({
                "item_id": item_id, "stratum": stratum, "chrom": "22", "start": pos - 1,
                "end": pos - 1 + len(ref), "ref": ref, "alt": alt, "kid": KID,
                "truth_parent": parent, "other_parent": MOM if parent == DAD else DAD,
                "parental_gt_category": "(0/1,0/0)", "kid_gt": 1,
                "dad_gt": 1 if parent == DAD else 0, "mom_gt": 1 if parent == MOM else 0,
                "kid_gq": 99, "dad_gq": 99, "mom_gq": 99, "kid_ref_ad": 15, "kid_alt_ad": 15,
                "dad_ref_ad": 15 if parent == DAD else 30, "dad_alt_ad": 15 if parent == DAD else 0,
                "mom_ref_ad": 15 if parent == MOM else 30, "mom_alt_ad": 15 if parent == MOM else 0,
                "block_id": 0 if split == "tune" else 1, "split": split,
            })
            if fmt is not None:
                pseudo_lines.append(f"22\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:UOPS:UET\t{fmt}\t{PARENT_FMT}\n")
    if dup_truth:
        pseudo_lines.insert(1, pseudo_lines[0])
    if dup_nontruth:
        extra = f"22\t9001\t.\tA\tT\t50\tPASS\t.\tGT:UOPS:UET\t0/1:-1:-1\t{PARENT_FMT}\n"
        pseudo_lines += [extra, extra]
    pseudo_lines.sort(key=lambda ln: int(ln.split("\t")[1]))
    pseudo_vcf = tmp_path / "phased_pseudo.vcf"
    pseudo_vcf.write_text(VCF_HEADER + "".join(pseudo_lines))

    events, sv_lines = [], []
    for event_id, svtype, parent, split, block_id, rows in SV_EVENTS:
        ev_rows = []
        for row_index, pos, end, fmt in rows:
            ev_rows.append({
                "row_index": row_index, "chrom": "22", "start": pos - 1, "end": end,
                "ref": "N", "alt": f"<{svtype}>", "svtype": svtype, "truth_parent": parent,
                "parental_gt_category": "(0/1,0/0)", "kid_gq": 50.0, "dad_gq": 50.0, "mom_gq": 50.0,
            })
            sv_lines.append(
                f"22\t{pos}\t.\tN\t<{svtype}>\t50\tPASS\tEND={end};SVTYPE={svtype}\tGT:UOPS:UET\t{fmt}\t{PARENT_FMT}\n"
            )
        events.append({
            "event_id": event_id, "svtype": svtype, "parental_gt_category": "(0/1,0/0)",
            "block_id": block_id, "split": split, "truth_parent": parent, "rows": ev_rows,
        })
    (truth / "sv_truth.json").write_text(json.dumps({"events": events}))
    sv_lines.sort(key=lambda ln: int(ln.split("\t")[1]))
    sv_vcf = tmp_path / "phased_sv.vcf"
    sv_vcf.write_text(VCF_HEADER + "".join(sv_lines))

    ped = tmp_path / "trio.ped"
    ped.write_text(f"F\t{KID}\t{DAD}\t{MOM}\t2\nF\t{DAD}\t0\t0\t1\nF\t{MOM}\t0\t0\t2\n")
    return truth, pseudo_vcf, sv_vcf, ped


def _evaluate(tmp_path, **kw):
    make_kw = {k: kw.pop(k) for k in ("include_missing", "dup_truth", "dup_nontruth") if k in kw}
    truth, pseudo_vcf, sv_vcf, ped = _make_truth(tmp_path, **make_kw)
    return evaluate_phased_vcfs(pseudo_vcf, sv_vcf, truth, ped, verify_manifest=False, **kw)


def _counts(s):
    return {k: s[k] for k in ("n_total", "n_matched", "n_missing", "n_phased", "n_concordant",
                              "n_discordant", "n_ambiguous", "n_unphased")}


def test_known_answer_tune_counts_and_item_outcomes(tmp_path):
    res = _evaluate(tmp_path)
    assert res["splits_computed"] == ["tune"]
    assert set(res["splits"]) == {"tune"}
    gs = res["splits"]["tune"]["gated_strata"]

    assert _counts(gs["snv_pseudo_dnms"]) == {
        "n_total": 5, "n_matched": 5, "n_missing": 0, "n_phased": 2, "n_concordant": 1,
        "n_discordant": 1, "n_ambiguous": 1, "n_unphased": 2,
    }
    assert gs["snv_pseudo_dnms"]["uet_breakdown"] == {
        "-1": 2, "0": 2, "1": 0, "2": 0, "3": 1, "4": 0, "5": 0, "6": 0
    }
    assert _counts(gs["indel_pseudo_dnms"]) == {
        "n_total": 1, "n_matched": 1, "n_missing": 0, "n_phased": 1, "n_concordant": 1,
        "n_discordant": 0, "n_ambiguous": 0, "n_unphased": 0,
    }
    assert _counts(gs["sv_events"]) == {
        "n_total": 2, "n_matched": 2, "n_missing": 0, "n_phased": 2, "n_concordant": 1,
        "n_discordant": 1, "n_ambiguous": 0, "n_unphased": 0,
    }
    sv_rows = res["splits"]["tune"]["descriptive"]["sv_rows_all_informative"]
    assert (sv_rows["n_total"], sv_rows["n_concordant"], sv_rows["n_discordant"]) == (4, 3, 1)

    items = res["item_outcomes"]
    # GT -> parent mapping: 1|0 is paternal, 0|1 is maternal.
    assert items["pseudo_snv_0000"]["called_parent"] == DAD
    assert items["pseudo_snv_0000"]["outcome"] == "concordant"
    assert items["pseudo_snv_0001"]["called_parent"] == DAD
    assert items["pseudo_snv_0001"]["outcome"] == "discordant"
    assert items["pseudo_indel_0004"]["called_parent"] == MOM
    assert items["pseudo_indel_0004"]["outcome"] == "concordant"
    assert (items["pseudo_snv_0002"]["outcome"], items["pseudo_snv_0002"]["uet"]) == ("ambiguous", 3)
    assert items["pseudo_snv_0003"]["outcome"] == "unphased"
    assert items["pseudo_snv_0007"]["outcome"] == "unphased"
    assert items["pseudo_snv_0007"]["called_parent"] is None
    # Event aggregation: any discordant row -> discordant; UET 2 preferred among concordant rows.
    assert (items["sv_event_000"]["outcome"], items["sv_event_000"]["uet"]) == ("discordant", 0)
    assert items["sv_event_000"]["called_parent"] == MOM
    assert (items["sv_event_001"]["outcome"], items["sv_event_001"]["uet"]) == ("concordant", 2)
    assert math.isclose(items["pseudo_snv_0000"]["uops"], 3.0)


def test_default_output_is_sealed(tmp_path):
    res = _evaluate(tmp_path)
    assert set(res["splits"]) == {"tune"}
    assert all(rec["split"] == "tune" for rec in res["item_outcomes"].values())
    assert "pseudo_snv_0005" not in res["item_outcomes"]
    assert "sv_event_002" not in res["item_outcomes"]
    assert "holdout" not in json.dumps(res["splits"])


def test_unsealed_holdout_and_split_views(tmp_path):
    sealed = _evaluate(tmp_path / "a")
    unsealed = _evaluate(tmp_path / "b", splits=("tune", "holdout", "all"))
    ho = unsealed["splits"]["holdout"]["gated_strata"]
    assert (ho["snv_pseudo_dnms"]["n_total"], ho["snv_pseudo_dnms"]["n_discordant"]) == (1, 1)
    assert (ho["sv_events"]["n_total"], ho["sv_events"]["n_ambiguous"]) == (1, 1)
    assert ho["indel_pseudo_dnms"]["n_total"] == 0
    assert unsealed["splits"]["all"]["gated_strata"]["snv_pseudo_dnms"]["n_total"] == 6
    assert unsealed["item_outcomes"]["sv_event_002"]["uet"] == 4

    tune_view, holdout_view = split_sealed_views(unsealed)
    assert tune_view["splits"] == sealed["splits"]
    assert tune_view["item_outcomes"] == sealed["item_outcomes"]
    assert "item_outcomes" not in holdout_view
    assert holdout_view["n_holdout_items"] == 2
    assert len(holdout_view["holdout_item_outcomes_sha256"]) == 64
    assert set(holdout_view["splits"]) == {"holdout", "all"}
    _, with_items = split_sealed_views(unsealed, include_holdout_items=True)
    assert set(with_items["item_outcomes"]) == {"pseudo_snv_0005", "sv_event_002"}

    # A hold-out gate on sealed (tune-only) evaluations must refuse to run.
    with pytest.raises(ValueError):
        check_a2_or_a4_gate(sealed, sealed, split="holdout")


def test_missing_truth_rows_raise_or_are_counted(tmp_path):
    with pytest.raises(ValueError, match="absent from the phased VCFs"):
        _evaluate(tmp_path / "a", include_missing=True)

    res = _evaluate(tmp_path / "b", include_missing=True, allow_missing=True)
    snv = res["splits"]["tune"]["gated_strata"]["snv_pseudo_dnms"]
    assert (snv["n_total"], snv["n_matched"], snv["n_missing"], snv["n_unphased"]) == (6, 5, 1, 2)
    assert res["item_outcomes"]["pseudo_snv_0006"]["outcome"] == "missing"
    # Missing rows are excluded from the UET breakdown rather than counted as UET -1.
    assert snv["uet_breakdown"]["-1"] == 2

    ref = _evaluate(tmp_path / "c")
    a1 = check_a1_gate(res, ref)
    assert not a1["passed"]
    assert any("missing from the phased VCF" in f for f in a1["failures"])
    a2 = check_a2_or_a4_gate(res, ref, split="tune", gate_name="A2")
    assert not a2["passed"]


def test_duplicate_keys(tmp_path):
    with pytest.raises(ValueError, match="more than one phased VCF record"):
        _evaluate(tmp_path / "a", dup_truth=True)
    res = _evaluate(tmp_path / "b", dup_nontruth=True)
    assert res["row_accounting"]["n_duplicate_nontruth_keys"] == 1


def test_a1_requires_item_outcomes_and_same_truth(tmp_path):
    ref = _evaluate(tmp_path)
    assert check_a1_gate(ref, ref)["passed"] is True
    empty = dict(ref)
    empty["item_outcomes"] = {}
    with pytest.raises(ValueError):
        check_a1_gate(empty, ref)
    with pytest.raises(ValueError):
        check_a1_gate(ref, {k: v for k, v in ref.items() if k != "item_outcomes"})

    other_truth = dict(ref)
    other_truth["truth_manifest_sha256"] = "b" * 64
    ref_with_sha = dict(ref)
    ref_with_sha["truth_manifest_sha256"] = "a" * 64
    res = check_a1_gate(other_truth, ref_with_sha)
    assert not res["passed"] and any("truth manifest differs" in f for f in res["failures"])


def _gate_eval(n_phased, n_conc, n_disc):
    strata = {
        "snv_pseudo_dnms": {"n_phased": 500, "n_concordant": 500, "n_discordant": 0, "discordance_rate": 0.0},
        "indel_pseudo_dnms": {
            "n_phased": n_phased, "n_concordant": n_conc, "n_discordant": n_disc,
            "discordance_rate": n_disc / n_phased,
        },
        "sv_events": {"n_phased": 10, "n_concordant": 10, "n_discordant": 0, "discordance_rate": 0.0},
    }
    return {"splits": {"tune": {"gated_strata": strata}}}


def test_a2_a4_rule_choice_straddling_100():
    # Reference below 100, candidate above: the count rule still applies (pre-registered min rule).
    ref = _gate_eval(90, 89, 1)
    cand = _gate_eval(120, 118, 2)  # 1.67% vs 1.11% + 1pp would pass a candidate-based rate rule
    res = check_a2_or_a4_gate(cand, ref, split="tune", gate_name="A2")
    assert res["rules_applied"]["indel_pseudo_dnms"] == "count"
    assert not res["passed"]

    # Both at or above 100: the rate rule applies.
    ref = _gate_eval(110, 109, 1)
    cand = _gate_eval(130, 128, 2)
    res = check_a2_or_a4_gate(cand, ref, split="tune", gate_name="A2")
    assert res["rules_applied"]["indel_pseudo_dnms"] == "rate"
    assert res["passed"]
    cand = _gate_eval(130, 126, 4)  # 3.08% > 0.91% + 1pp
    assert not check_a2_or_a4_gate(cand, ref, split="tune")["passed"]


def test_regen_compare_items_counts_holdout_without_listing():
    from bench.truth.regen_step1 import _compare_items

    ref = {
        "a": {"split": "tune", "outcome": "concordant", "called_parent": DAD, "uet": 0, "uops": 2.0},
        "b": {"split": "tune", "outcome": "unphased", "called_parent": None, "uet": -1, "uops": -1.0},
        "c": {"split": "holdout", "outcome": "concordant", "called_parent": MOM, "uet": 0, "uops": 1.0},
        "d": {"split": "tune", "outcome": "ambiguous", "called_parent": None, "uet": 3, "uops": 2.0},
    }
    other = {
        "A": dict(ref["a"]),
        "B": dict(ref["b"], outcome="concordant", called_parent=DAD, uet=0),
        "C": dict(ref["c"], uops=3.0),
    }
    res = _compare_items(ref, other, id_map={"a": "A", "b": "B", "c": "C"})
    assert res["n_compared"] == {"tune": 2, "holdout": 1}
    assert res["n_mismatched"] == {"tune": 1, "holdout": 1}
    assert res["tune_mismatched_item_ids"] == ["b"]
    assert res["n_unmapped"] == 1
    assert "c" not in json.dumps(res["tune_mismatched_item_ids"])


def test_rules_reject_missing_values():
    nan = float("nan")
    ok, reason = snv_indel_passes_truth_qc(1, 0, 1, nan, 99, 99, 15, 15, 30, 0, 15, 15)
    assert not ok and reason == "trio_gq_missing"
    ok, reason = snv_indel_passes_truth_qc(1, 0, 1, 99, 99, 99, -1, 15, 30, 0, 15, 15)
    assert not ok and reason == "trio_ad_missing"
    assert sv_passes_truth_qc(50.0, nan, 50.0) == (False, "trio_gq_missing")
    assert sv_passes_truth_qc(50.0, float("inf"), 50.0)[0] is False
    assert sv_row_passes_qc(50.0, nan, 50.0) is False
    assert sv_row_passes_qc(20.0, 20.0, 20.0) is True
    assert sv_row_passes_qc(20.0, 19.99, 20.0) is False
