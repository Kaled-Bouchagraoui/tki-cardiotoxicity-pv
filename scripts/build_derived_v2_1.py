"""Build artifacts/derived_metrics_v2_1.json from v2.1 artifacts only.

Reads multi_quarter_results_v2_1.json, cohort_characteristics_v2_1.json,
multi_quarter_lineage_v2_1.json, temporal_stability_v2_1.json and
audit_phase2_data_v2_1.json. Historical (pre-v2.1) FAERS artifacts are read only
to quantify the v2.0 -> v2.1 difference. Structural, ChEMBL and fault-injection
summaries are carried forward unchanged from derived_metrics.json because the
Phase 2 synonym correction does not touch them.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
OUT = ART / "derived_metrics_v2_1.json"

PRIMARY = "pooled_primary_ps_full_faers"
BROAD = ["primary_qt_tdp_broad", "secondary_heart_failure_broad", "secondary_arterial_occlusive_broad"]
NARROW = ["primary_qt_tdp_narrow", "secondary_heart_failure_narrow", "secondary_arterial_occlusive_narrow"]


def _load(name: str):
    return json.loads((ART / name).read_text(encoding="utf-8"))


def _rows(obj):
    return obj if isinstance(obj, list) else obj.get("rows", obj.get("results", []))


def bh_qvalues(p: list[float]) -> list[float]:
    m = len(p)
    order = sorted(range(m), key=lambda i: p[i])
    q = [0.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * m / rank)
        q[i] = prev
    return q


def multiplicity(rows: list[dict]) -> dict:
    valid = [r for r in rows if r.get("chi2_p_value") is not None]
    p = [float(r["chi2_p_value"]) for r in valid]
    q = bh_qvalues(p)
    m = len(valid)
    for r, qq, pp in zip(valid, q, p):
        r["_q"] = qq
        r["_bonf"] = min(1.0, pp * m)
    pos = lambda r: r["ror"] is not None and r["ror"] > 1.0
    tests = [
        {
            "drug": r["drug"],
            "outcome_key": r["outcome_key"],
            "chi2_p_value": float(r["chi2_p_value"]),
            "bh_fdr_q": r["_q"],
            "bonferroni_p": r["_bonf"],
        }
        for r in valid
    ]
    return {
        "tests": tests,
        "m_valid": m,
        "raw_sig": sum(1 for r in valid if float(r["chi2_p_value"]) < 0.05),
        "bh_sig": sum(1 for r in valid if r["_q"] < 0.05),
        "bonf_sig": sum(1 for r in valid if r["_bonf"] < 0.05),
        "raw_sig_positive": sum(1 for r in valid if float(r["chi2_p_value"]) < 0.05 and pos(r)),
        "bh_sig_positive": sum(1 for r in valid if r["_q"] < 0.05 and pos(r)),
        "bonf_sig_positive": sum(1 for r in valid if r["_bonf"] < 0.05 and pos(r)),
    }


def clean(rows: list[dict]) -> list[dict]:
    return [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows]


def main() -> None:
    res = _rows(_load("multi_quarter_results_v2_1.json"))
    old = _rows(_load("multi_quarter_results.json"))
    coh = _load("cohort_characteristics_v2_1.json")
    coh_old = _load("cohort_characteristics.json")
    lin = _load("multi_quarter_lineage_v2_1.json")
    tmp = _load("temporal_stability_v2_1.json")
    p2 = _load("audit_phase2_data_v2_1.json")
    dm = _load("derived_metrics.json")

    ded = lin["deduplication"]
    raw = ded["raw_demo_rows_sum"]
    out: dict = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "purpose": "v2.1-only derived ratios, multiplicity, sparsity, temporal and normalization summaries.",
        "deduplication": {
            "raw_demo_rows": raw,
            "deleted_rows_excluded": ded["demo_rows_excluded_by_deleted"],
            "deleted_pct_of_raw": round(100 * ded["demo_rows_excluded_by_deleted"] / raw, 2),
            "duplicates_removed": ded["cross_quarter_duplicates_removed"],
            "duplicates_pct_of_raw": round(100 * ded["cross_quarter_duplicates_removed"] / raw, 2),
            "retained_unique_cases": ded["dedup_demo_rows"],
            "retained_pct_of_raw": round(100 * ded["dedup_demo_rows"] / raw, 2),
            "deleted_distinct_caseids": ded["deleted_all_distinct_caseids"],
        },
    }

    # v2.0 -> v2.1 normalization effect
    ps_new = {k: v["ps_cases"] for k, v in coh["per_tki_ps"].items()}
    ps_old = {k: v["ps_cases"] for k, v in coh_old["per_tki_ps"].items()}
    delta = {k: ps_new[k] - ps_old[k] for k in ps_new}
    key = lambda r: (r["analysis"], r["drug"], r["outcome_key"])
    old_map = {key(r): r for r in old}
    changed = sum(
        1 for r in res if key(r) in old_map and any(r[c] != old_map[key(r)][c] for c in ("a", "b", "c", "d"))
    )
    out["normalization_v2_1"] = {
        "ps_cases_added_per_drug": delta,
        "ps_cases_added_total": sum(delta.values()),
        "all8_ps_total_v2_1": sum(ps_new.values()),
        "ps_cases_added_pct_of_all8_v2_1": round(100 * sum(delta.values()) / sum(ps_new.values()), 2),
        "result_rows_total": len(res),
        "result_rows_with_changed_2x2_vs_v2_0": changed,
    }

    g = lambda an, drug, ok: next(r for r in res if r["analysis"] == an and r["drug"] == drug and r["outcome_key"] == ok)
    pct = lambda new, old_: round(100 * (new - old_) / old_, 2)
    aoe, qt = "secondary_arterial_occlusive_broad", "primary_qt_tdp_broad"
    cml = "pooled_sens_ps_cml_indi_restricted"
    out["pv_attenuations"] = {
        "asciminib_aoe_ror_full": g(PRIMARY, "ASCIMINIB", aoe)["ror"],
        "asciminib_aoe_ror_cml_indi": g(cml, "ASCIMINIB", aoe)["ror"],
        "asciminib_aoe_ror_pct_attenuation": pct(g(cml, "ASCIMINIB", aoe)["ror"], g(PRIMARY, "ASCIMINIB", aoe)["ror"]),
        "nilotinib_aoe_ror_full": g(PRIMARY, "NILOTINIB", aoe)["ror"],
        "nilotinib_aoe_ror_cml_indi": g(cml, "NILOTINIB", aoe)["ror"],
        "nilotinib_aoe_ror_pct_attenuation": pct(g(cml, "NILOTINIB", aoe)["ror"], g(PRIMARY, "NILOTINIB", aoe)["ror"]),
        "nilotinib_qt_ror_full": g(PRIMARY, "NILOTINIB", qt)["ror"],
        "nilotinib_qt_ror_cml_indi": g(cml, "NILOTINIB", qt)["ror"],
        "nilotinib_qt_ror_pct_change": pct(g(cml, "NILOTINIB", qt)["ror"], g(PRIMARY, "NILOTINIB", qt)["ror"]),
    }

    # multiplicity families
    prim = [r for r in res if r["analysis"] == PRIMARY]
    core = [r for r in prim if r["outcome_key"] in BROAD]
    broad_narrow = [r for r in prim if r["outcome_key"] in BROAD + NARROW]
    allrows = [dict(r) for r in res]
    fam = {
        "core_24_broad_cardiac_ps": multiplicity([dict(r) for r in core]),
        "broad_and_narrow_48_ps": multiplicity([dict(r) for r in broad_narrow]),
        "primary_ps_96": multiplicity([dict(r) for r in prim]),
        "all_480_rows": multiplicity(allrows),
    }
    for name, block in fam.items():
        if name != "core_24_broad_cardiac_ps":
            block.pop("tests", None)
    out["multiplicity"] = fam

    # sparsity
    def sparse(rs: list[dict]) -> dict:
        n = len(rs)
        a_lt5 = [r for r in rs if r["a"] < 5]
        ci = [
            r for r in rs
            if r.get("ror_ci_low") and r.get("ror_ci_high") and r["ror_ci_low"] > 0 and r["ror_ci_high"] / r["ror_ci_low"] > 10
        ]
        return {
            "rows": n,
            "a_lt_5": len(a_lt5),
            "a_lt_5_pct": round(100 * len(a_lt5) / n, 2),
            "a_zero": sum(1 for r in rs if r["a"] == 0),
            "a_1_to_4": sum(1 for r in rs if 0 < r["a"] < 5),
            "expected_lt_5": sum(1 for r in rs if r["expected_count"] is not None and r["expected_count"] < 5),
            "ci_width_ratio_gt_10": len(ci),
            "ci_width_ratio_gt_10_detail": [
                {"drug": r["drug"], "outcome_key": r["outcome_key"], "ratio": round(r["ror_ci_high"] / r["ror_ci_low"], 2)}
                for r in ci
            ],
        }

    out["sparsity"] = {"all_480": sparse(res), "primary_ps_96": sparse(prim), "core_24": sparse(core)}
    for name in ("all_480", "primary_ps_96"):
        out["sparsity"][name].pop("ci_width_ratio_gt_10_detail")

    # temporal
    sp = tmp["signal_persistence_summary"]
    hern = [r for r in sp if r["outcome_key"] == "neg_ctrl_inguinal_hernia"]
    out["temporal_summary_exploratory"] = {
        "total_quarterly_rows": tmp["quarterly_row_count"],
        "total_annual_rows": tmp["annual_row_count"],
        "quarters_partition_sum": tmp["reconciliation"]["sum_12_quarters_n"],
        "annual_partition_sum": tmp["reconciliation"]["sum_4_annual_buckets_n"],
        "annual_buckets_n_cases": tmp["annual_totals"],
        "inguinal_hernia_drugs_with_any_q_ic025_gt_0": sum(1 for r in hern if not r["quarters_ic025_gt_0"].startswith("0/")),
        "inguinal_hernia_drugs_with_any_annual_ic025_gt_0": sum(1 for r in hern if not r["annual_buckets_ic025_gt_0"].startswith("0/")),
        "persistence": {f"{r['drug']}|{r['outcome_key']}": r for r in sp},
    }

    # cross-check: temporal pooled_a (independent code path) vs pipeline PS a
    ck = {"compared": 0, "equal": 0}
    for r in sp:
        ref = next((x for x in prim if x["drug"] == r["drug"] and x["outcome_key"] == r["outcome_key"]), None)
        if ref:
            ck["compared"] += 1
            ck["equal"] += int(ref["a"] == r["pooled_a"])
    out["temporal_vs_pipeline_pooled_a_crosscheck"] = ck

    # independent v2.1 SQL audit summary
    out["independent_sql_audit_v2_1"] = {
        "checks_summary": p2["checks_summary"],
        "dedup_reproduced_exactly": p2["dedup_4224973_reproduced_exactly"],
        "deduplication_reconciliation": p2["deduplication_reconciliation"],
        "primaryid_collision_audit": p2["primaryid_collision_audit"],
        "strata_exact_matched_rows": {
            k: v.get("exact_matched_rows") for k, v in p2["strata_summary"].items()
        },
    }

    # carried forward unchanged
    for k in ("structural_abl1_ratios_and_means", "chembl_herg_coverage", "fault_injection_scope"):
        out[k] = dm[k]

    OUT.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("DERIVED_V2_1_WRITTEN", json.dumps(out["normalization_v2_1"]), json.dumps(ck))


if __name__ == "__main__":
    main()
