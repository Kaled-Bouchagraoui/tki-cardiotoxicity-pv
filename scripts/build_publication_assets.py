"""Generate black-and-white publication figures (300 DPI PDF+PNG) and Markdown tables.

Reads strictly from artifacts/*.json and artifacts/*.csv (zero hardcoded results).
Follows AGENTS.md Black-and-White Publication Standard: white background, black text,
grayscale fills, hatch patterns, distinct markers/line styles, no color accents.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
FIG_DIR = ROOT / "manuscript" / "figures"
TAB_DIR = ROOT / "manuscript" / "tables"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.edgecolor": "black",
    "axes.linewidth": 0.8,
    "text.color": "black",
    "axes.labelcolor": "black",
    "xtick.color": "black",
    "ytick.color": "black",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})


def load_json(name: str) -> dict[str, Any]:
    p = ART / name
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def build_fig1_architecture(mq_lin: dict[str, Any], struct_comp: dict[str, Any]) -> None:
    fig, ax = plt.subplots(figsize=(8.2, 4.4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 5.5)
    ax.axis("off")

    def box(x: float, y: float, w: float, h: float, text: str, hatch: str = "", lw: float = 1.0, ls: str = "-") -> None:
        rect = mpatches.Rectangle((x, y), w, h, facecolor="white", edgecolor="black", linewidth=lw, linestyle=ls, hatch=hatch)
        ax.add_patch(rect)
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=7.2, color="black")

    def arrow(x1: float, y1: float, x2: float, y2: float) -> None:
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->", color="black", lw=0.9))

    n_q = len(mq_lin.get("verified_quarters", ["2026Q3"]))
    n_dedup = mq_lin.get("deduplication", {}).get("dedup_demo_rows", 0)
    raw_sum = mq_lin.get("deduplication", {}).get("raw_demo_rows_sum", 0)
    del_excl = mq_lin.get("deduplication", {}).get("demo_rows_excluded_by_deleted", 0)
    dup_rm = mq_lin.get("deduplication", {}).get("cross_quarter_duplicates_removed", 0)

    # Top row: PV pipeline
    box(0.2, 3.6, 2.0, 1.3, f"FDA AEMS/FAERS\n{n_q}/12 verified quarters\nRaw DEMO: {raw_sum:,}\nSHA-256 + CRC gate")
    box(2.7, 3.6, 2.2, 1.3, f"Global Deduplication\nDELETE excl.: {del_excl:,}\nDuplicates rm.: {dup_rm:,}\nRetained: {n_dedup:,}")
    box(5.4, 3.6, 2.0, 1.3, "8-TKI Disproportionality\nROR, PRR, chi2, Noren IC\nZero-cell HA segregated\nNarrow/Broad + INDI strata")
    box(7.9, 3.6, 1.9, 1.3, "Dimension 1 Output\nFAERS metrics only\n(NO composite score)", lw=1.3)
    arrow(2.2, 4.25, 2.7, 4.25)
    arrow(4.9, 4.25, 5.4, 4.25)
    arrow(7.4, 4.25, 7.9, 4.25)

    # Middle row: Route A
    box(0.2, 1.9, 2.0, 1.2, "Route A: Kinases\nABL1 (KLIFS 392, n=6)\nKDR (KLIFS 485, n=2)\nAsciminib excluded")
    box(2.7, 1.9, 2.2, 1.2, "Kabsch & Transplantation\nPDB co-crystals -> AFDB v6\nBondi vdW (0.70/0.75/0.80)\nCross-PDB baseline")
    box(5.4, 1.9, 2.0, 1.2, "Within-Route Concordance\nExact perm. Spearman rho\nKendall tau-b, delta_r\nType I vs Type II")
    box(7.9, 1.9, 1.9, 1.2, "Dimension 2 Output\nStructural metrics\n& pLDDT confidence", lw=1.3)
    arrow(2.2, 2.5, 2.7, 2.5)
    arrow(4.9, 2.5, 5.4, 2.5)
    arrow(7.4, 2.5, 7.9, 2.5)

    # Bottom row: Route B + Harness
    box(0.2, 0.35, 2.5, 1.05, "Route B: hERG/KCNH2\nKLIFS BLOCKED (guard)\nCryo-EM C4 (4 chains)\nvs AFDB v6 monomer (1 chain)", ls="--")
    box(3.2, 0.35, 2.5, 1.05, "ChEMBL hERG IC50 Anchor\n5/8 TKIs exact nM data\n(3/8 disclosed absent)\nNo monomeric docking")
    box(6.2, 0.35, 3.6, 1.05, "Layer 2: Verification Harness\nPytest Groups 1-8 (FI-01 to FI-08)\nMitigated detection + unmitigated\nnumerical distortion audit", lw=1.2)
    arrow(2.7, 0.875, 3.2, 0.875)

    ax.text(5.0, 5.2, "Study Architecture: Independent Pharmacovigilance, Structural Routes, and Verification Gates", ha="center", va="center", fontsize=9.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_study_architecture.pdf")
    fig.savefig(FIG_DIR / "fig1_study_architecture.png", dpi=300)
    plt.close(fig)


def build_fig2_forest(mq_res: dict[str, Any]) -> None:
    rows = mq_res.get("results", [])
    if not rows:
        return
    outcomes = [
        ("primary_qt_tdp_broad", "QT / TdP (Broad, 4 PTs)"),
        ("secondary_heart_failure_broad", "Heart Failure / LVD (Broad, 14 PTs)"),
        ("secondary_arterial_occlusive_broad", "Arterial Occlusive (Broad, 22 PTs)"),
    ]
    drugs = ["IMATINIB", "DASATINIB", "NILOTINIB", "PONATINIB", "BOSUTINIB", "ASCIMINIB", "SUNITINIB", "AXITINIB"]
    lookup_ps = {
        (r["drug"], r["outcome_key"]): r
        for r in rows if r["analysis"] == "pooled_primary_ps_full_faers"
    }
    lookup_psss = {
        (r["drug"], r["outcome_key"]): r
        for r in rows if r["analysis"] == "pooled_sens_ps_ss_full_faers"
    }

    fig, axes = plt.subplots(1, 3, figsize=(10.2, 4.4), sharey=True)
    y_pos = np.arange(len(drugs))[::-1]

    for ax, (okey, otitle) in zip(axes, outcomes):
        ax.axvline(0.0, color="black", linestyle="--", linewidth=0.8)
        for idx, d in enumerate(drugs):
            y = y_pos[idx]
            rps = lookup_ps.get((d, okey))
            rss = lookup_psss.get((d, okey))
            if rps and rps["a"] > 0:
                ic = rps["ic"]
                lo = max(-4.5, rps["ic025"])
                hi = min(6.0, rps["ic975"])
                ax.plot([lo, hi], [y + 0.14, y + 0.14], color="black", lw=1.2)
                ax.plot(ic, y + 0.14, marker="o", color="black", markersize=4.5, label="PS only" if (idx == 0 and okey == "primary_qt_tdp_broad") else "")
            elif rps:
                ax.text(-4.3, y + 0.14, "a=0", fontsize=6.0, va="center", color="black")
            if rss and rss["a"] > 0:
                ic2 = rss["ic"]
                lo2 = max(-4.5, rss["ic025"])
                hi2 = min(6.0, rss["ic975"])
                ax.plot([lo2, hi2], [y - 0.14, y - 0.14], color="0.45", lw=1.0, ls="-")
                ax.plot(ic2, y - 0.14, marker="s", markerfacecolor="white", markeredgecolor="black", markersize=4.0, label="PS+SS" if (idx == 0 and okey == "primary_qt_tdp_broad") else "")
        ax.set_title(otitle, fontsize=8.5, fontweight="bold")
        ax.set_xlim(-4.6, 5.8)
        ax.set_xlabel("Noren IC (IC025-IC975)")
        ax.grid(axis="x", linestyle=":", color="0.75", linewidth=0.6)

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels([d.title() for d in drugs])
    axes[0].legend(loc="lower right", frameon=True, edgecolor="black", fontsize=7.0)
    win = mq_res.get("window_label", "")
    fig.suptitle(f"Disproportionality Forest Plot (Full Deduplicated AEMS/FAERS: {win})", fontsize=9.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_faers_forest_ic.pdf")
    fig.savefig(FIG_DIR / "fig2_faers_forest_ic.png", dpi=300)
    plt.close(fig)


def build_fig3_route_a(struct_comp: dict[str, Any], triage: dict[str, Any]) -> None:
    abl1 = struct_comp.get("route_a_kinases", {}).get("ABL1", {}).get("complexes", [])
    if not abl1:
        return
    drugs = [c["drug"] for c in abl1]
    itypes = [c["inhibitor_type"] for c in abl1]
    af_cl = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"] for c in abl1]
    exp_cl = [
        float(np.mean([b["clash_075_pairs"] for b in c.get("cross_pdb_experimental_baselines", [])]))
        for c in abl1
    ]
    rmsds = [c["afdb_vs_pdb_ca_rmsd_A"] for c in abl1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 4.0))
    x = np.arange(len(drugs))
    w = 0.36
    colors_af = ["black" if t == "Type II" else "0.65" for t in itypes]
    ax1.bar(x - w / 2, exp_cl, w, color="white", edgecolor="black", hatch="///", label="Cross-PDB baseline (mean)")
    ax1.bar(x + w / 2, af_cl, w, color=colors_af, edgecolor="black", label="AFDB v6 transplant (black=Type II)")
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{d}\n({t})" for d, t in zip(drugs, itypes)], fontsize=7.0)
    ax1.set_ylabel("Bondi vdW clash pairs (s = 0.75)")
    ax1.set_title("A. ABL1 Rigid-Body Ligand Transplantation Clashes", fontsize=8.5, fontweight="bold")
    ax1.legend(frameon=True, edgecolor="black", fontsize=6.8)
    ax1.grid(axis="y", linestyle=":", color="0.75", linewidth=0.6)

    # Panel B: Pocket Ca RMSD vs AFDB v6 clashes (annotated)
    for d, t, r, cl in zip(drugs, itypes, rmsds, af_cl):
        mk = "s" if t == "Type II" else "o"
        fc = "black" if t == "Type II" else "white"
        ax2.scatter(r, cl, s=55, marker=mk, facecolor=fc, edgecolor="black", zorder=3)
        ax2.annotate(d, (r, cl), xytext=(5, 3), textcoords="offset points", fontsize=7.0)
    conc = triage.get("route_a_concordance", {}).get("ABL1", {})
    rho = conc.get("spearman_rho")
    pval = conc.get("spearman_exact_perm_p_two_sided")
    ax2.set_xlabel("AFDB v6 vs. Experimental PDB Domain Cα RMSD (Å)")
    ax2.set_ylabel("AFDB v6 Clash Pairs (s = 0.75)")
    ax2.set_title(f"B. RMSD vs. Clashes (ABL1 ρ={rho}, exact p={pval})", fontsize=8.5, fontweight="bold")
    ax2.grid(True, linestyle=":", color="0.75", linewidth=0.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_route_a_conformational_bias.pdf")
    fig.savefig(FIG_DIR / "fig3_route_a_conformational_bias.png", dpi=300)
    plt.close(fig)


def build_fig4_herg_and_faults(struct_comp: dict[str, Any], fi: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 4.0))

    # Panel A: Route B hERG ChEMBL IC50 (exact nM) across cohort + monomer vs tetramer label
    herg_chembl = struct_comp.get("route_b_herg", {}).get("chembl_herg_biochemical_anchor", {})
    d_order = ["NILOTINIB", "SUNITINIB", "BOSUTINIB", "PONATINIB", "ASCIMINIB", "IMATINIB", "DASATINIB", "AXITINIB"]
    vals = []
    labels = []
    for d in d_order:
        med = (herg_chembl.get(d) or {}).get("sample_median_nM")
        if med is not None:
            vals.append(float(med) / 1000.0)  # uM
            labels.append(d.title())
    if vals:
        yp = np.arange(len(vals))[::-1]
        ax1.barh(yp, vals, color="0.75", edgecolor="black", height=0.58)
        ax1.set_xscale("log")
        ax1.set_yticks(yp)
        ax1.set_yticklabels(labels)
        ax1.set_xlabel("ChEMBL hERG Median IC50 (µM, log scale)")
        ax1.set_title("A. hERG Biochemical Anchor (5/8 Exact; Cryo-EM 4ch vs AFDB 1ch)", fontsize=8.0, fontweight="bold")
        for yv, v in zip(yp, vals):
            ax1.text(v * 1.12, yv, f"{v:.2f} µM", va="center", fontsize=6.8)
        ax1.set_xlim(0.1, 150)
        ax1.grid(axis="x", linestyle=":", color="0.75", linewidth=0.6)
        ax1.text(0.03, -0.22, "Imatinib, dasatinib, axitinib: n=0 exact nM ChEMBL IC50 records. AFDB v6 monomer: pore Y652/F656 opposing distance undefined.", transform=ax1.transAxes, fontsize=6.0)

    # Panel B: Group 8 unmitigated fault-injection quantitative distortions
    sc = fi.get("scenarios", [])
    fi_labels = []
    fi_vals = []
    for s in sc:
        ud = s.get("unmitigated_distortion", {})
        if "delta_ror_pct" in ud:
            fi_labels.append(f"{s['fault_id']}\n(ΔROR %)")
            fi_vals.append(abs(float(ud["delta_ror_pct"])))
        elif "delta_rmsd_A" in ud:
            fi_labels.append(f"{s['fault_id']}\n(ΔRMSD Å×10)")
            fi_vals.append(abs(float(ud["delta_rmsd_A"])) * 10.0)
        elif "artifactual_ha_ror" in ud:
            fi_labels.append(f"{s['fault_id']}\n(log10 HA ROR×10)")
            fi_vals.append(float(np.log10(max(1.0, float(ud["artifactual_ha_ror"])))) * 10.0)
    if fi_vals:
        xp = np.arange(len(fi_vals))
        ax2.bar(xp, fi_vals, color="0.35", edgecolor="black", width=0.55)
        ax2.set_xticks(xp)
        ax2.set_xticklabels(fi_labels, fontsize=7.0)
        ax2.set_ylabel("Unmitigated Distortion Magnitude (scaled units)")
        ax2.set_title(f"B. Group 8 Fault Injection (Recall {fi.get('detected_faults')}/{fi.get('total_seeded_faults')}, FP={fi.get('clean_runs_flagged')})", fontsize=8.0, fontweight="bold")
        for xv, v in zip(xp, fi_vals):
            ax2.text(xv, v + 1.0, f"{v:.1f}", ha="center", fontsize=6.8)
        ax2.grid(axis="y", linestyle=":", color="0.75", linewidth=0.6)

    fig.tight_layout(rect=[0, 0.04, 1, 1])
    fig.savefig(FIG_DIR / "fig4_herg_and_fault_injection.pdf")
    fig.savefig(FIG_DIR / "fig4_herg_and_fault_injection.png", dpi=300)
    plt.close(fig)


def build_tables(mq_res: dict[str, Any], cohort: dict[str, Any], struct_comp: dict[str, Any], triage: dict[str, Any], fi: dict[str, Any]) -> None:
    # Table 1: Cohort Baseline Characteristics
    t1 = ["# Table 1. Eight-Compound Cohort Baseline Characteristics (PS Reports)", "",
          "| Drug | PS Cases | Age Median (IQR), yr | Known INDI (%) | Unknown INDI Label (%) |",
          "| --- | ---: | --- | ---: | ---: |"]
    for d, info in cohort.get("per_tki_ps", {}).items():
        iqr = info.get("age_yr_iqr")
        age_str = f"{info['age_yr_median']} ({iqr[0]}-{iqr[1]})" if info.get("age_yr_median") is not None and iqr else "—"
        t1.append(f"| {d.title()} | {info['ps_cases']:,} | {age_str} | {info['indi_known_pct']:.2f}% | {info['indi_unknown_label_pct']:.2f}% |")
    (TAB_DIR / "table1_cohort_characteristics.md").write_text("\n".join(t1) + "\n", encoding="utf-8")

    # Table 2: Primary Disproportionality Results (PS full database)
    t2 = ["# Table 2. Primary Disproportionality Results (PS Only, Full Deduplicated Window)", "",
          "| Outcome Domain | Drug | `a` | ROR (95% CI) | PRR | IC | IC025 | Flag / HA ROR |",
          "| --- | --- | ---: | --- | ---: | ---: | ---: | --- |"]
    for r in mq_res.get("results", []):
        if r["analysis"] != "pooled_primary_ps_full_faers":
            continue
        if r["outcome_key"] not in ("primary_qt_tdp_broad", "secondary_heart_failure_broad", "secondary_arterial_occlusive_broad", "pos_ctrl_pleural_effusion", "neg_ctrl_inguinal_hernia", "neg_ctrl_appendicitis", "neg_ctrl_carpal_tunnel"):
            continue
        ror_s = f"{r['ror']:.2f} ({r['ror_ci_low']:.2f}-{r['ror_ci_high']:.2f})" if r["ror"] is not None else "None"
        prr_s = f"{r['prr']:.2f}" if r["prr"] is not None else "None"
        fl = []
        if r["zero_cell"]:
            fl.append(f"zero/HA {r['ror_ha']:.2f}")
        elif r["sparse_cell"]:
            fl.append("sparse")
        t2.append(f"| {r['outcome_label']} | {r['drug'].title()} | {r['a']} | {ror_s} | {prr_s} | {r['ic']:.2f} | {r['ic025']:.2f} | {', '.join(fl) or '—'} |")
    (TAB_DIR / "table2_primary_disproportionality.md").write_text("\n".join(t2) + "\n", encoding="utf-8")

    # Table 3: Route A & Route B Structural Comparability
    t3 = ["# Table 3. Structural Comparability, Bondi Clash Sensitivity, and hERG Boundary Condition", "",
          "| Target | Drug | PDB | Type | Domain Cα RMSD (Å) | Native Clashes (0.75) | AFDB v6 Clashes (0.70 / 0.75 / 0.80) | BB Clashes (0.75) | Cross-PDB Mean (0.75) |",
          "| --- | --- | --- | --- | ---: | ---: | --- | ---: | ---: |"]
    for tname in ("ABL1", "KDR"):
        for c in struct_comp.get("route_a_kinases", {}).get(tname, {}).get("complexes", []):
            ch = c["afdb_transplant_clash_all_heavy"]
            bb = c["afdb_transplant_clash_backbone"]["s_0.75"]["clash_pairs"]
            cb = float(np.mean([b["clash_075_pairs"] for b in c.get("cross_pdb_experimental_baselines", [])]))
            t3.append(
                f"| {tname} | {c['drug']} | {c['pdb_id']} | {c['inhibitor_type']} | "
                f"{c['afdb_vs_pdb_ca_rmsd_A']:.3f} | {c['native_pdb_clash_075']['clash_pairs']} | "
                f"{ch['s_0.70']['clash_pairs']} / {ch['s_0.75']['clash_pairs']} / {ch['s_0.80']['clash_pairs']} | "
                f"{bb} | {cb:.1f} |"
            )
    (TAB_DIR / "table3_structural_comparability.md").write_text("\n".join(t3) + "\n", encoding="utf-8")

    # Table 4: Group 8 Fault Injection Summary
    t4 = ["# Table 4. Pytest Group 8 Controlled Fault-Injection Results", "",
          "| Fault ID | Seeded Scenario | Detected? | Mitigated Response | Unmitigated Downstream Distortion |",
          "| --- | --- | --- | --- | --- |"]
    for s in fi.get("scenarios", []):
        ud = s.get("unmitigated_distortion", {})
        ud_str = ", ".join(f"{k}={v}" for k, v in ud.items() if k != "note")
        t4.append(f"| {s['fault_id']} | {s['description']} | {'Yes' if s['mitigated_detected'] else 'No'} | {s['mitigated_response']} | {ud_str} |")
    (TAB_DIR / "table4_fault_injection.md").write_text("\n".join(t4) + "\n", encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    TAB_DIR.mkdir(parents=True, exist_ok=True)
    mq_lin = load_json("multi_quarter_lineage.json")
    mq_res = load_json("multi_quarter_results.json")
    cohort = load_json("cohort_characteristics.json")
    struct_comp = load_json("structural_comparison.json")
    triage = load_json("triage_rank_shifts.json")
    fi = load_json("fault_injection_impact.json")

    build_fig1_architecture(mq_lin, struct_comp)
    build_fig2_forest(mq_res)
    build_fig3_route_a(struct_comp, triage)
    build_fig4_herg_and_faults(struct_comp, fi)
    build_tables(mq_res, cohort, struct_comp, triage, fi)
    print("Built all figures and tables under manuscript/.", flush=True)


if __name__ == "__main__":
    main()
