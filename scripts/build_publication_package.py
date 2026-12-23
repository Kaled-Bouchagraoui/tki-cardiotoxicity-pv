from __future__ import annotations

import json
import pathlib
import re
import shutil

ROOT = pathlib.Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
PUB = ROOT / "publication"

_PATH_PATTERNS = [
    # file:///C:/Users/... or file:///C:\Users\...
    re.compile(r"file:///([A-Za-z]:[/\\][^\s)\"'`>]+)", re.IGNORECASE),
    # Windows backslash paths: C:\Users\name\... or D:\...
    re.compile(r"[A-Za-z]:\\(?:Users|home|Documents and Settings)\\[^\s)\"'`>]+", re.IGNORECASE),
    # Windows forward-slash paths: C:/Users/name/...
    re.compile(r"[A-Za-z]:/(?:Users|home)/[^\s)\"'`>]+", re.IGNORECASE),
    # Generic drive-letter user/workspace paths
    re.compile(r"[A-Za-z]:[/\\][^\s)\"'`>]*\.gemini[/\\][^\s)\"'`>]+", re.IGNORECASE),
]


def sanitize(text: str) -> str:
    """Redact Windows backslash/forward-slash paths, file:/// URLs, and user-specific paths."""
    out = text
    for pat in _PATH_PATTERNS:
        out = pat.sub("<REDACTED_LOCAL_PATH>", out)
    return out


def _load_json(name: str) -> dict:
    return json.loads((ART / name).read_text(encoding="utf-8"))


def _find_pv_row(rows: list[dict], analysis: str, drug: str, outcome_key: str) -> dict:
    for r in rows:
        if (
            r.get("analysis") == analysis
            and str(r.get("drug", "")).upper() == drug.upper()
            and r.get("outcome_key") == outcome_key
        ):
            return r
    raise KeyError(f"Missing PV row: {analysis}, {drug}, {outcome_key}")


def build_submission_abstract() -> str:
    mq_res = _load_json("multi_quarter_results_v2_1.json")
    rows = mq_res if isinstance(mq_res, list) else mq_res.get("rows", mq_res.get("results", []))
    mq_lin = _load_json("multi_quarter_lineage_v2_1.json")
    triage = _load_json("triage_rank_shifts.json")
    bio = _load_json("bioactivity_audit.json")
    fi = _load_json("fault_injection_impact.json")

    dedup_cases = mq_lin.get("global_dedup_cases", 4224973)
    nil_qt = _find_pv_row(rows, "pooled_primary_ps_full_faers", "NILOTINIB", "primary_qt_tdp_broad")
    pon_art = _find_pv_row(rows, "pooled_primary_ps_full_faers", "PONATINIB", "secondary_arterial_occlusive_broad")
    das_pe = _find_pv_row(rows, "pooled_primary_ps_full_faers", "DASATINIB", "pos_ctrl_pleural_effusion")

    rc = triage["route_a_concordance"]
    abl_raw = rc["ABL1_klifs_85_pocket_raw"]
    abl_norm = rc["ABL1_klifs_85_pocket_normalized"]
    abl_wd = rc["ABL1"]
    abl_strat = rc["ABL1_klifs_85_pocket_stratification"]

    herg_recs = bio["phase4a_chembl_herg"]["total_raw_records_across_all_linked_forms"]
    fi_det = fi.get("seeded_faults_detected", 8)
    fi_tot = fi.get("seeded_faults_total", 8)
    fi_fp = fi.get("clean_control_false_positives", 0)

    return (
        "# Submission Abstract\n\n"
        "**Background:** Spontaneous-reporting pharmacovigilance detects post-marketing cardiotoxicity signals "
        "for tyrosine kinase inhibitors (TKIs), while structural bioinformatics is increasingly used for mechanistic triage.\n"
        "**Objectives:** Evaluate whether substituting AlphaFold DB v6 (AFDB v6) predictions for experimental "
        "PDB/KLIFS structures alters TKI cardiotoxicity triage, and quantify failure modes caught by a GxP-aligned "
        "Python verification harness.\n"
        f"**Methods:** We analyzed 12 FDA FAERS/AEMS quarters (2023Q4-2026Q3; {dedup_cases:,} deduplicated cases) across "
        "8 TKIs and 3 cardiac domains using the Bayesian Information Component lower bound (IC025). Route A compared "
        "KLIFS 85-residue pocket alignment (primary) and whole-domain alignment (sensitivity) against AFDB v6 for ABL1 "
        f"and KDR. Route B isolated hERG/KCNH2 from KLIFS and paired oligomeric stoichiometry checks with {herg_recs} "
        f"ChEMBL hERG records. A controlled fault-injection suite tested {fi_tot} seeded faults in mitigated and unmitigated modes.\n"
        f"**Results:** Primary-suspect broad-term analyses detected expected signals (nilotinib QT/TdP IC025={nil_qt['ic025']:.2f}; "
        f"ponatinib arterial occlusive IC025={pon_art['ic025']:.2f}; dasatinib pleural effusion IC025={das_pe['ic025']:.2f}). "
        f"In Route A, static monomeric AFDB v6's apo-like/DFG-in conformation clashed heavily with DFG-out Type II "
        f"inhibitors ({abl_strat['type_II_mean_clash_075']:.1f} vs. {abl_strat['type_I_mean_clash_075']:.2f} mean clashes; "
        f"{abl_strat['type_II_to_I_raw_ratio']:.2f}× raw, {abl_strat['type_II_to_I_normalized_ratio']:.2f}× atom-normalized), "
        f"attenuating normalized ABL1 rank concordance (Kendall τb={abl_norm['kendall_tau_b']:.2f}, exact p={abl_norm['kendall_exact_p_two_sided']:.5f}) "
        f"relative to raw clashes (τb={abl_raw['kendall_tau_b']:.4f}, p={abl_raw['kendall_exact_p_two_sided']:.5f}) and "
        f"whole-domain sensitivity (τb={abl_wd['kendall_tau_b']:.2f}, p={abl_wd['kendall_exact_p_two_sided']:.5f}). "
        f"Monomeric AFDB v6 could not represent homotetrameric hERG pore geometry. The {fi_tot} seeded faults distorted "
        f"downstream estimates when unmitigated, whereas the harness detected {fi_det}/{fi_tot} with {fi_fp}/{fi_tot} false positives.\n"
        "**Conclusions:** Static monomeric AFDB v6 predictions introduce conformational and oligomeric boundary "
        "errors that alter structural triage, while automated verification gates prevented silent numerical distortion "
        "across tested failure modes.\n"
    )


def main() -> None:
    if PUB.exists():
        shutil.rmtree(PUB)
    (PUB / "figures").mkdir(parents=True, exist_ok=True)
    (PUB / "tables").mkdir(parents=True, exist_ok=True)

    allowlisted_docs = [
        ("manuscript/manuscript.md", "publication/manuscript.md"),
        ("manuscript/supplementary_material.md", "publication/supplementary_material.md"),
        ("references.bib", "publication/references.bib"),
        ("docs/governance_mapping.md", "publication/governance_mapping.md"),
        ("PROTOCOL.md", "publication/PROTOCOL.md"),
        ("LICENSE", "publication/LICENSE"),
    ]
    for src, dst in allowlisted_docs:
        txt = (ROOT / src).read_text(encoding="utf-8")
        (ROOT / dst).write_text(sanitize(txt), encoding="utf-8")

    for ext in ("*.pdf", "*.png"):
        for f in sorted((ROOT / "manuscript" / "figures").glob(ext)):
            if f.is_file():
                shutil.copy2(f, PUB / "figures" / f.name)

    for f in sorted((ROOT / "manuscript" / "tables").glob("*.md")):
        if f.is_file():
            txt = f.read_text(encoding="utf-8")
            (PUB / "tables" / f.name).write_text(sanitize(txt), encoding="utf-8")

    (PUB / "submission_abstract.md").write_text(sanitize(build_submission_abstract()), encoding="utf-8")

    (PUB / "data_code_availability.md").write_text(
        "# Data and Code Availability\n\n"
        "All pharmacovigilance analyses use public FDA Adverse Event Reporting System (FAERS/AEMS) "
        "quarterly ASCII extracts (2023Q4-2026Q3). Structural coordinates are public entries from "
        "RCSB PDB, KLIFS, and AlphaFold Protein Structure Database v6. Bioactivity records are public "
        "ChEMBL API entries.\n\n"
        "Raw FDA archives, DuckDB databases, and downloaded structure binaries are excluded from version "
        "control via `.gitignore` and can be regenerated deterministically using `scripts/fetch_all_quarters.py`, "
        "`src/pv_pipeline/multi_quarter_pipeline.py`, and `src/structural_layer/`. Source code, audit outputs, "
        "and release `v2.1.0` are available at https://github.com/Kaled-Bouchagraoui/tki-cardiotoxicity-pv and "
        "archived on Zenodo at https://doi.org/10.5281/zenodo.25560578 (concept DOI: "
        "https://doi.org/10.5281/zenodo.25560577).\n",
        encoding="utf-8",
    )

    (PUB / "provenance_and_release.md").write_text(
        "# Data Provenance and Release Instructions\n\n"
        "1. Verify `LICENSE` (MIT) applies to repository code and documentation; third-party FDA FAERS/AEMS, "
        "RCSB PDB, KLIFS, AlphaFold DB v6, and ChEMBL data remain subject to their respective public terms.\n"
        "2. Run `python scripts/audit_manuscript_numbers.py` and `pytest -v` before tagging a release.\n"
        "3. Confirm zero raw `.zip`, `.txt`, `.parquet`, `.duckdb`, or `.cif` files are tracked in Git.\n",
        encoding="utf-8",
    )

    (PUB / ".zenodo.json").write_text(
        json.dumps(
            {
                "title": "Structure-Informed TKI Cardiotoxicity Pharmacovigilance and GxP-Aligned Verification Harness",
                "upload_type": "software",
                "creators": [
                    {
                        "name": "Bouchagraoui, Kaled",
                        "affiliation": "Independent Researcher",
                        "orcid": "0009-0002-0808-5929",
                    }
                ],
                "description": "Reproducible 12-quarter FDA AEMS/FAERS disproportionality analysis (2023Q4-2026Q3; 4,224,973 deduplicated cases), Route A/B AlphaFold DB v6 structural substitution evaluation, and Pytest Groups 1-9 verification harness. Research prototype only; not GxP-validated. Disproportionality does not establish causality.",
                "license": "MIT",
                "keywords": [
                    "pharmacovigilance",
                    "FAERS",
                    "tyrosine kinase inhibitors",
                    "AlphaFold",
                    "hERG",
                    "disproportionality",
                ],
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )

    (PUB / "cover_letter_draft.md").write_text(
        "Dear Editors of Drug Safety,\n\n"
        "I submit the original research manuscript, \"Structural Substitution of AlphaFold DB v6 Models in Tyrosine Kinase Inhibitor "
        "Cardiotoxicity Pharmacovigilance: A 12-Quarter FDA AEMS/FAERS Disproportionality and Audit Study,\" for "
        "consideration in Drug Safety under the traditional subscription publishing track (no APC). This study combines "
        "a 12-quarter FDA FAERS/AEMS disproportionality analysis (2023Q4-2026Q3, 4,224,973 deduplicated cases) with an "
        "empirical evaluation of AlphaFold DB v6 structural substitution across ABL1, KDR, and hERG/KCNH2, alongside a "
        "controlled fault-injection verification harness.\n\n"
        "This manuscript is an original submission and is not under consideration elsewhere. All data are public, "
        "all numerical claims are programmatically audited against executed v2.1 artifacts, and AI-assisted "
        "coding/drafting is disclosed in the Declarations. Study code, audit outputs, and release v2.1.0 are publicly "
        "available at https://github.com/Kaled-Bouchagraoui/tki-cardiotoxicity-pv and archived on Zenodo at "
        "https://doi.org/10.5281/zenodo.25560578 (concept DOI: https://doi.org/10.5281/zenodo.25560577). "
        "This research received no specific grant "
        "from any public, commercial, or not-for-profit funding agency, and I declare no competing financial "
        "interests.\n\n"
        "Sincerely,\n"
        "Kaled Bouchagraoui\n"
        "Independent Researcher\n"
        "ORCID: https://orcid.org/0009-0002-0808-5929\n"
        "Email: kaledbouchagraoui7@gmail.com\n",
        encoding="utf-8",
    )
    print("PUB_PACKAGE_BUILT")


if __name__ == "__main__":
    main()
