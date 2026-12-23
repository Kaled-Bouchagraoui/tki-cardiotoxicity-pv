"""Assemble manuscript/supplementary_material.md as a self-contained document (version 2.1).

All content is read from repository artifacts or embedded below; the output has no relative
links to local files. Run after build_publication_assets.py and after the final pytest run.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"
OUT = ROOT / "manuscript" / "supplementary_material.md"

READUS = [
    (1, "Title", "Identify the disproportionality analysis, database, drugs, and events", "Manuscript title", "Reported"),
    (2, "Abstract", "Structured background, objectives, methods, results, conclusions", "Manuscript Abstract", "Reported"),
    (3, "Rationale", "Clinical and scientific rationale and research gap", "Introduction, paragraphs 1 to 3", "Reported"),
    (4, "Objectives", "Prespecified primary and secondary objectives", "Abstract; Protocol v2.1, section 1", "Reported"),
    (5, "Study design", "Retrospective disproportionality design and database branding transition", "Methods, Study design (AEMS transition on March 11, 2026)", "Reported"),
    (6, "Data source and window", "Database, version, extraction dates, exact coverage", "Methods; 2023Q4 to 2026Q3 (12 of 12 quarters); Section S5", "Reported"),
    (7, "Data cleaning and deduplication", "Archive checks, cumulative DELETE removal, deduplication keys, tie-breaking", "Methods; Figure 1; Results, first paragraph", "Reported"),
    (8, "Linkage keys", "Composite join (primaryid, source_quarter) and collision audit", "Methods; Results, second paragraph", "Reported"),
    (9, "Drug exposure and normalization", "Active-ingredient mapping, role codes (PS, PS+SS), unmapped variants", "Methods, Cohort; Phase 2 audit added three salt or combination strings (102 PS cases) in version 2.1", "Reported"),
    (10, "Outcome definitions", "Exact PT groupings, non-SMQ statement, broad and narrow sets", "Methods, Outcome definitions", "Reported"),
    (11, "Comparators", "Background selection (full database, all-8 TKI, CML 6-TKI, RCC 2-TKI, indication-restricted)", "Methods, Statistics", "Reported"),
    (12, "Controls", "Positive benchmark and retired or active negative controls", "Methods, Outcome definitions; Results, Controls", "Reported"),
    (13, "Statistical metrics", "ROR, PRR, Pearson chi-square, Norén IC and IC025, exact gamma cross-check, zero-cell policy", "Methods, Statistics", "Reported"),
    (14, "Multiplicity and sparsity", "Descriptive BH-FDR, Bonferroni, and sparse-cell reporting", "Results, Multiplicity and sparsity; Table 2", "Reported"),
    (15, "Temporal analysis", "Exploratory stability across quarters and years", "Results, Exploratory temporal stability; Figure 5; Supplementary Table S2", "Reported"),
    (16, "Baseline characteristics", "Cohort counts, age, sex, serious outcomes, indication completeness", "Results, Cohort characteristics; Table 1", "Reported"),
    (17, "Flow and counts", "Raw to deduplicated case reconciliation", "Results, first paragraph; Figure 1 (4,893,575 to 4,224,973 cases)", "Reported"),
    (18, "Primary and sensitivity results", "Point estimates with 95% CI and stratum comparisons", "Results; Table 2; version 2.1 results (480 rows, seven strata)", "Reported"),
    (19, "Missing data handling", "Unknown indication, blank active ingredient, missing structural pairs (no imputation)", "Table 1; Methods; Discussion", "Reported"),
    (20, "Biases and limitations", "Under-reporting, notoriety, channeling, non-SMQ sets, mouse PDB entries, benchmark scope", "Limitations", "Reported"),
    (21, "Causal-inference guard", "Explicit statement against causality, incidence, or clinical relative risk", "Abstract; Introduction; Discussion; Limitations", "Reported"),
    (22, "Protocol registration", "Internal prespecified protocol and post-freeze addendum", "Protocol v2.1; Git tag milestone-2-freeze (no public registry)", "Disclosed"),
    (23, "Data and code availability", "Public data sources, SHA-256 manifests, repository exclusions", "Data and Code Availability", "Reported"),
    (24, "AI assistance and provenance", "Transparent disclosure of automated coding, drafting, and auditing", "Methods, AI assistance disclosure", "Reported"),
]


def j(name: str):
    return json.loads((ART / name).read_text(encoding="utf-8"))


def esc(s: object) -> str:
    return str(s if s not in (None, "") else "-").replace("|", "/").replace("\n", " ")


def table(header: list[str], rows: list[list[object]]) -> str:
    lines = ["| " + " | ".join(header) + " |", "| " + " | ".join("---" for _ in header) + " |"]
    lines += ["| " + " | ".join(esc(c) for c in r) + " |" for r in rows]
    return "\n".join(lines)


def embed_table_file(name: str) -> str:
    text = (ROOT / "manuscript" / "tables" / name).read_text(encoding="utf-8").strip().splitlines()
    title = text[0].lstrip("# ").strip()
    body = [ln for ln in text[1:] if ln.strip()]
    return f"**{title}**\n\n" + "\n".join(body)


def governance_block() -> str:
    text = (ROOT / "docs" / "governance_mapping.md").read_text(encoding="utf-8").splitlines()
    out = []
    for ln in text[1:]:
        if ln.startswith("## "):
            ln = "**" + ln[3:].strip() + "**"
        out.append(ln)
    return "\n".join(out).strip()


def main() -> None:
    clo = j("audit_failure_closure.json")
    lin = j("multi_quarter_lineage_v2_1.json")
    p2 = j("audit_phase2_data_v2_1.json")
    ver = j("verification_results.json")
    s = clo["summary"]

    parts = [
        "**Structural Substitution of AlphaFold DB v6 Models in Tyrosine Kinase Inhibitor Cardiotoxicity Pharmacovigilance: A 12-Quarter FDA AEMS/FAERS Disproportionality and Audit Study**",
        "",
        "Kaled Bouchagraoui (Independent Researcher; ORCID: https://orcid.org/0009-0002-0808-5929)",
        "",
        "# Supplementary Material",
        "",
    ]
    parts += [
        "## S1. Completed READUS-PV (2024) Reporting Checklist",
        "",
        "Items follow Fusaroli et al. (2024a, 2024b). Items outside the scope of an observational disproportionality study are marked explicitly instead of omitted.",
        "",
        table(["Item", "Domain", "Requirement", "Location in manuscript", "Status"], [list(r) for r in READUS]),
        "",
        "## S2. CIOMS WG XIV (2025) and ALCOA+ Governance Mapping",
        "",
        governance_block(),
        "",
        "## S3. Audit Failure Closure Matrix",
        "",
        f"The independent audit recorded {s['total_original_failures']} original failed checks. Closure status: {s['resolved']} resolved, {s['accepted_limitation']} accepted limitations, {s['unresolved']} unresolved. Historical records are preserved unchanged in the repository.",
        "",
        table(
            ["Check", "Original finding", "Root cause", "Correction", "Evidence", "Regression test", "Status"],
            [
                [
                    c["check_id"],
                    c.get("original_finding") or "Recorded under the check identifier; see root cause",
                    c["root_cause"],
                    c["correction_implemented"],
                    c["evidence_supporting_correction"],
                    c["regression_test"].split("::")[-1],
                    c["final_status"].title(),
                ]
                for c in clo["closures"]
            ],
        ),
        "",
        "## S4. Supplementary Tables",
        "",
        embed_table_file("tableS1_chembl_herg_assay_level.md"),
        "",
        embed_table_file("tableS2_temporal_persistence.md"),
        "",
        "## S5. Data Lineage and Verification Summary",
        "",
        "**Supplementary Table S3. FAERS/AEMS quarterly lineage (version 2.1). Row counts are raw extract rows per file; DELETE rows are the cumulative deletion lists.**",
        "",
    ]
    rc = p2["quarterly_raw_row_counts"]
    rows = []
    for q in lin["verified_quarters"]:
        sha = lin["quarter_checksums"][q]
        r = rc[q]
        rows.append([q, f"{sha[:32]} {sha[32:]}", r["demo"], r["drug"], r["reac"], r["outc"], r["indi"], r["deleted"]])
    parts += [
        table(["Quarter", "ZIP SHA-256", "DEMO", "DRUG", "REAC", "OUTC", "INDI", "DELETE"], rows),
        "",
        f"**Supplementary Table S4. Pytest verification summary ({ver['summary']['total']} tests, {ver['summary']['passed']} passed, {ver['summary']['failed']} failed, {ver['summary']['skipped']} skipped).** Passing these tests does not constitute GxP validation.",
        "",
    ]
    groups: dict[str, list[dict]] = {}
    for rec in ver["records"]:
        groups.setdefault(rec["test_group"], []).append(rec)
    parts.append(
        table(
            ["Group", "Tests", "Passed", "Failed", "Skipped"],
            [
                [g, len(v), sum(r["status"] == "PASSED" for r in v), sum(r["status"] == "FAILED" for r in v), sum(r["status"] == "SKIPPED" for r in v)]
                for g, v in sorted(groups.items())
            ],
        )
    )
    parts += ["", table(["Test", "Group", "Status"], [[r["test_name"].split("::")[-1], r["test_group"].split(":")[0], r["status"].title()] for r in ver["records"]]), ""]

    text = "\n".join(parts)
    text = re.sub(r"\n{3,}", "\n\n", text)
    OUT.write_text(text, encoding="utf-8")
    print("SUPPLEMENT_WRITTEN", len(text.split()), "words")


if __name__ == "__main__":
    main()
