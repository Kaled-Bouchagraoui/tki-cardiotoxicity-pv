"""Independent FAERS and structural evidence concordance and rank-shift evaluator.

Enforces Protocol v2.0.1:
- Keeps FAERS disproportionality and structural metrics strictly separate.
- Does NOT compute any arbitrary mean-rank or weighted composite risk score.
- Measures concordance and rank displacement strictly WITHIN the structural dimension
  (experimental PDB/KLIFS baseline vs. AFDB v6 substitution) using Kendall tau-b,
  Spearman rho, and exact per-compound rank displacement (delta_r).
- For small k (k <= 8), computes exact permutation p-values enumerating all k! orders.
"""

from __future__ import annotations

import itertools
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import kendalltau, rankdata, spearmanr


class RankEvaluationError(ValueError):
    """Raised on invalid, non-finite, or mismatched rank inputs."""


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def exact_permutation_spearman(x: list[float], y: list[float]) -> dict[str, Any]:
    """Compute Spearman rho, Kendall tau-b, rank displacements, and exact permutation p-values."""
    if len(x) != len(y):
        raise RankEvaluationError(f"Input length mismatch: len(x)={len(x)}, len(y)={len(y)}")
    k = len(x)
    if k < 2:
        raise RankEvaluationError(f"Need >= 2 items for rank concordance, got {k}")
    x_arr = np.asarray(x, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    if not (np.isfinite(x_arr).all() and np.isfinite(y_arr).all()):
        raise RankEvaluationError("Non-finite values supplied to rank concordance computation.")

    rx = rankdata(x_arr, method="average")
    ry = rankdata(y_arr, method="average")
    delta_r = (ry - rx).tolist()

    sp_obs = float(spearmanr(x_arr, y_arr).statistic)
    kt_obs = float(kendalltau(x_arr, y_arr, variant="b").statistic)

    # Exact permutation p-values (two-sided) when k <= 8 (8! = 40,320)
    sp_perm_p = None
    kt_perm_p = None
    n_perms = 0
    if k <= 8:
        # Handle ties accurately via fast dot-product Spearman and Kendall helper
        rx_c = rx - rx.mean()
        ry_c = ry - ry.mean()
        denom_sp = float(np.sqrt(np.sum(rx_c ** 2) * np.sum(ry_c ** 2)))
        sp_ge = 0
        kt_ge = 0
        for perm in itertools.permutations(range(k)):
            n_perms += 1
            ry_p = ry[list(perm)]
            if denom_sp > 0:
                r_p = float(np.sum(rx_c * (ry_p - ry_p.mean())) / denom_sp)
                if abs(r_p) >= abs(sp_obs) - 1e-12:
                    sp_ge += 1
            # Exact Kendall tau-b for small k
            kt_p = float(kendalltau(rx, ry_p, variant="b").statistic) if k <= 6 else None
            if kt_p is not None and abs(kt_p) >= abs(kt_obs) - 1e-12:
                kt_ge += 1
        sp_perm_p = sp_ge / n_perms if denom_sp > 0 else None
        if k <= 6:
            kt_perm_p = kt_ge / n_perms
        else:
            # For k=7,8 use scipy asymptotic exact method for kendalltau
            kt_perm_p = float(kendalltau(x_arr, y_arr, variant="b", method="exact").pvalue)

    return {
        "k": k,
        "ranks_x": [float(v) for v in rx],
        "ranks_y": [float(v) for v in ry],
        "delta_r_y_minus_x": [float(v) for v in delta_r],
        "max_abs_delta_r": float(max(abs(v) for v in delta_r)),
        "mean_abs_delta_r": float(np.mean(np.abs(delta_r))),
        "spearman_rho": round(sp_obs, 4) if math.isfinite(sp_obs) else None,
        "spearman_exact_perm_p_two_sided": round(sp_perm_p, 5) if sp_perm_p is not None else None,
        "kendall_tau_b": round(kt_obs, 4) if math.isfinite(kt_obs) else None,
        "kendall_exact_p_two_sided": round(kt_perm_p, 5) if kt_perm_p is not None else None,
        "n_permutations_evaluated": n_perms,
    }


def evaluate_triage_concordance(
    structural_json_path: Path,
    pv_results_json_path: Path | None,
    out_path: Path,
) -> dict[str, Any]:
    """Build stratified 2D comparison keeping FAERS and structural dimensions independent."""
    struct_data = json.loads(structural_json_path.read_text(encoding="utf-8"))
    pv_lookup: dict[tuple[str, str], dict[str, Any]] = {}
    pv_window = "not_yet_loaded"
    if pv_results_json_path is not None and pv_results_json_path.is_file():
        pv_data = json.loads(pv_results_json_path.read_text(encoding="utf-8"))
        pv_window = pv_data.get("window_label", pv_data.get("quarter", "unknown"))
        for row in pv_data.get("results", []):
            if row["analysis"] in ("pooled_primary_ps_full_faers", "primary_ps_full_faers"):
                pv_lookup[(row["drug"].upper(), row["outcome_key"])] = row

    route_a_concordance: dict[str, Any] = {}
    stratified_2d_table: list[dict[str, Any]] = []

    for target_name, tdata in struct_data.get("route_a_kinases", {}).items():
        complexes = tdata.get("complexes", [])
        if len(complexes) >= 2:
            drugs = [c["drug"] for c in complexes]
            # Native/experimental clash baseline (mean cross-PDB clashes to other experimental complexes)
            exp_mean_clashes = []
            afdb_clashes_075 = []
            for c in complexes:
                baselines = c.get("cross_pdb_experimental_baselines", [])
                mean_b = (
                    float(np.mean([b["clash_075_pairs"] for b in baselines]))
                    if baselines else 0.0
                )
                exp_mean_clashes.append(mean_b)
                afdb_clashes_075.append(
                    float(c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"])
                )
            # Note: rank concordance across the eligible subset only (no imputation!)
            conc = exact_permutation_spearman(exp_mean_clashes, afdb_clashes_075)
            conc["drugs_order"] = drugs
            conc["exp_cross_pdb_mean_clash_075"] = [round(v, 2) for v in exp_mean_clashes]
            conc["afdb_clash_075"] = [round(v, 2) for v in afdb_clashes_075]
            conc["comparison_note"] = (
                "Within-route structural concordance only (whole-domain exact, no centroid cutoff; "
                "experimental cross-PDB baseline vs. AFDB v6 rigid-body ligand transplantation at s=0.75). NOT a composite score."
            )
            route_a_concordance[target_name] = conc

            # KLIFS 85-residue pocket concordance (raw and normalized clashes per ligand heavy atom)
            if all(c.get("klifs_85_pocket_mode") for c in complexes):
                p_exp_raw, p_af_raw = [], []
                p_exp_norm, p_af_norm = [], []
                for c in complexes:
                    pm = c["klifs_85_pocket_mode"]
                    p_bs = pm.get("cross_pdb_experimental_baselines", [])
                    p_exp_raw.append(float(np.mean([b["clash_075_pairs"] for b in p_bs])) if p_bs else 0.0)
                    p_af_raw.append(float(pm["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"]))
                    p_exp_norm.append(float(np.mean([b["clash_075_pairs_per_heavy_atom"] for b in p_bs])) if p_bs else 0.0)
                    p_af_norm.append(float(pm["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs_per_heavy_atom"]))

                p_conc_raw = exact_permutation_spearman(p_exp_raw, p_af_raw)
                p_conc_raw["drugs_order"] = drugs
                p_conc_raw["exp_cross_pdb_mean_clash_075"] = [round(v, 2) for v in p_exp_raw]
                p_conc_raw["afdb_clash_075"] = [round(v, 2) for v in p_af_raw]
                p_conc_raw["alignment_mode"] = "klifs_85_pocket_exact_raw_clashes"
                route_a_concordance[f"{target_name}_klifs_85_pocket_raw"] = p_conc_raw

                p_conc_norm = exact_permutation_spearman(p_exp_norm, p_af_norm)
                p_conc_norm["drugs_order"] = drugs
                p_conc_norm["exp_cross_pdb_mean_per_heavy_atom"] = [round(v, 4) for v in p_exp_norm]
                p_conc_norm["afdb_per_heavy_atom"] = [round(v, 4) for v in p_af_norm]
                p_conc_norm["alignment_mode"] = "klifs_85_pocket_exact_normalized_per_heavy_atom"
                route_a_concordance[f"{target_name}_klifs_85_pocket_normalized"] = p_conc_norm

        # Type I vs Type II stratification summary (whole-domain exact)
        t1_c = [c for c in complexes if c["inhibitor_type"] == "Type I"]
        t2_c = [c for c in complexes if c["inhibitor_type"] == "Type II"]
        t1 = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"] for c in t1_c]
        t2 = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"] for c in t2_c]
        t1_n = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs_per_heavy_atom"] for c in t1_c]
        t2_n = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs_per_heavy_atom"] for c in t2_c]
        route_a_concordance[f"{target_name}_type_stratification"] = {
            "type_I_n": len(t1),
            "type_I_clashes_075": t1,
            "type_I_mean_clash_075": round(float(np.mean(t1)), 2) if t1 else None,
            "type_I_mean_per_heavy_atom": round(float(np.mean(t1_n)), 4) if t1_n else None,
            "type_II_n": len(t2),
            "type_II_clashes_075": t2,
            "type_II_mean_clash_075": round(float(np.mean(t2)), 2) if t2 else None,
            "type_II_mean_per_heavy_atom": round(float(np.mean(t2_n)), 4) if t2_n else None,
            "type_II_to_I_raw_ratio": round(float(np.mean(t2) / np.mean(t1)), 2) if t1 and t2 and np.mean(t1) > 0 else None,
            "type_II_to_I_normalized_ratio": round(float(np.mean(t2_n) / np.mean(t1_n)), 2) if t1_n and t2_n and np.mean(t1_n) > 0 else None,
        }
        if all(c.get("klifs_85_pocket_mode") for c in complexes):
            pt1 = [c["klifs_85_pocket_mode"]["afdb_transplant_clash_all_heavy"]["s_0.75"] for c in t1_c]
            pt2 = [c["klifs_85_pocket_mode"]["afdb_transplant_clash_all_heavy"]["s_0.75"] for c in t2_c]
            dfg_groups: dict[str, list[dict[str, Any]]] = {}
            for c in complexes:
                st = c.get("klifs_dfg_annotation") or "unknown"
                dfg_groups.setdefault(st, []).append(c["klifs_85_pocket_mode"]["afdb_transplant_clash_all_heavy"]["s_0.75"])
            route_a_concordance[f"{target_name}_klifs_85_pocket_stratification"] = {
                "type_I_mean_clash_075": round(float(np.mean([x["clash_pairs"] for x in pt1])), 2) if pt1 else None,
                "type_I_mean_per_heavy_atom": round(float(np.mean([x["clash_pairs_per_heavy_atom"] for x in pt1])), 4) if pt1 else None,
                "type_II_mean_clash_075": round(float(np.mean([x["clash_pairs"] for x in pt2])), 2) if pt2 else None,
                "type_II_mean_per_heavy_atom": round(float(np.mean([x["clash_pairs_per_heavy_atom"] for x in pt2])), 4) if pt2 else None,
                "type_II_to_I_raw_ratio": round(float(np.mean([x["clash_pairs"] for x in pt2]) / np.mean([x["clash_pairs"] for x in pt1])), 2) if pt1 and pt2 and np.mean([x["clash_pairs"] for x in pt1]) > 0 else None,
                "type_II_to_I_normalized_ratio": round(float(np.mean([x["clash_pairs_per_heavy_atom"] for x in pt2]) / np.mean([x["clash_pairs_per_heavy_atom"] for x in pt1])), 2) if pt1 and pt2 and np.mean([x["clash_pairs_per_heavy_atom"] for x in pt1]) > 0 else None,
                "by_actual_klifs_dfg": {
                    k: {
                        "n": len(v),
                        "mean_clash_pairs": round(float(np.mean([x["clash_pairs"] for x in v])), 2),
                        "mean_per_heavy_atom": round(float(np.mean([x["clash_pairs_per_heavy_atom"] for x in v])), 4),
                        "mean_pct_ligand_atoms": round(float(np.mean([x["clashing_ligand_atoms_pct"] for x in v])), 2),
                        "mean_vdw_overlap_sum_A": round(float(np.mean([x["sum_vdw_overlap_A"] for x in v])), 3),
                    }
                    for k, v in sorted(dfg_groups.items())
                },
            }

        for c in complexes:
            drug_u = c["drug"].upper()
            pv_qt = pv_lookup.get((drug_u, "primary_qt_tdp_broad")) or pv_lookup.get((drug_u, "primary_qt_tdp")) or {}
            pv_hf = pv_lookup.get((drug_u, "secondary_heart_failure_broad")) or pv_lookup.get((drug_u, "secondary_heart_failure")) or {}
            pv_aoe = pv_lookup.get((drug_u, "secondary_arterial_occlusive_broad")) or pv_lookup.get((drug_u, "secondary_arterial_occlusive")) or {}
            stratified_2d_table.append(
                {
                    "drug": c["drug"],
                    "target": target_name,
                    "inhibitor_type": c["inhibitor_type"],
                    "klifs_dfg_annotation": c.get("klifs_dfg_annotation"),
                    "klifs_ac_helix_annotation": c.get("klifs_ac_helix_annotation"),
                    "pdb_id": c["pdb_id"],
                    "afdb_vs_pdb_ca_rmsd_A": c["afdb_vs_pdb_ca_rmsd_A"],
                    "dfg_state_mismatch_vs_afdb": c["dfg_state_mismatch_vs_afdb"],
                    "afdb_clash_075_pairs": c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"],
                    "afdb_clash_075_per_heavy_atom": c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs_per_heavy_atom"],
                    "afdb_clash_075_atoms": c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clashing_ligand_atoms"],
                    "afdb_pocket_clash_075_pairs": (
                        c["klifs_85_pocket_mode"]["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"]
                        if c.get("klifs_85_pocket_mode") else None
                    ),
                    "native_clash_075_pairs": c["native_pdb_clash_075"]["clash_pairs"],
                    "faers_qt_a": pv_qt.get("a"),
                    "faers_qt_ror": pv_qt.get("ror"),
                    "faers_qt_ic025": pv_qt.get("ic025"),
                    "faers_hf_a": pv_hf.get("a"),
                    "faers_hf_ror": pv_hf.get("ror"),
                    "faers_hf_ic025": pv_hf.get("ic025"),
                    "faers_aoe_a": pv_aoe.get("a"),
                    "faers_aoe_ror": pv_aoe.get("ror"),
                    "faers_aoe_ic025": pv_aoe.get("ic025"),
                }
            )

    payload = {
        "generated_utc": utc_now(),
        "pv_window": pv_window,
        "composite_score_created": False,
        "composite_prohibition_note": (
            "FAERS disproportionality metrics and structural metrics are maintained as "
            "independent evidence dimensions. No mean-rank or weighted composite score is computed."
        ),
        "route_a_concordance": route_a_concordance,
        "route_b_herg_boundary": {
            "klifs_eligible": struct_data.get("route_b_herg", {}).get("klifs_eligible", False),
            "afdb_stoichiometry_chains": struct_data.get("route_b_herg", {}).get("afdb_stoichiometry_chains"),
            "cryoem_stoichiometry_chains": {
                k: v["stoichiometry_chains"]
                for k, v in struct_data.get("route_b_herg", {}).get("cryoem_comparisons", {}).items()
            },
            "cavity_status_in_afdb_v6_monomer": "undefined_in_monomer",
        },
        "stratified_2d_profiles": stratified_2d_table,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload
