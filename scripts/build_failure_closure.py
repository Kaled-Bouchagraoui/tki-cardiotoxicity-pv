"""Build formal Phase 1 failure closure matrix from audited artifacts."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ART = ROOT / "artifacts"


def main() -> None:
    iar = json.loads((ART / "independent_audit_results.json").read_text(encoding="utf-8"))
    fail_checks = {c["check_id"]: c for c in iar["checks"] if c["status"] == "FAIL"}

    closure_rows = [
        {
            "check_id": "STR-03_KLIFS_HUMAN_SPECIES_COVERAGE",
            "original_finding": fail_checks["STR-03_KLIFS_HUMAN_SPECIES_COVERAGE"].get("notes") or fail_checks["STR-03_KLIFS_HUMAN_SPECIES_COVERAGE"].get("claim", ""),
            "root_cause": "1IEP (imatinib) and 3OXZ (ponatinib) were deposited as Mus musculus Abl1 (UniProt P00520, KLIFS kinase_ID=532) rather than Homo sapiens ABL1 (P00519, KLIFS kinase_ID=392).",
            "correction_implemented": "Queried both Human (392) and Mouse (532) KLIFS endpoints in src/structural_layer/fetch_structures.py; preserved original Mus musculus species and P00520 attribution; verified 85/85 KLIFS pocket sequence identity to P00519; restricted conclusions to local pocket geometry.",
            "evidence_supporting_correction": "artifacts/audit_phase3_structural.json (STR-04A/STR-04B: seq_mis=0 across all 85 pocket residues); artifacts/structural_comparison.json.",
            "regression_test": "tests/test_06_structural_integrity.py::test_route_a_klifs_species_and_pocket_integrity",
            "final_status": "ACCEPTED LIMITATION",
        },
        {
            "check_id": "STR-03C_M2_MISSING_KLIFS_ANNOTATIONS",
            "original_finding": fail_checks["STR-03C_M2_MISSING_KLIFS_ANNOTATIONS"].get("notes", ""),
            "root_cause": "KLIFS API read timeout (30s) during Milestone 2 fetch_structures.py left klifs_dfg_annotation and klifs_ac_helix_annotation as null.",
            "correction_implemented": "Added retry/cache handling across Human ABL1 (392), Mouse Abl1 (532), and Human KDR (485) with chain-matched lookup (3CS9 chain A, 4WA9 chain B) in src/structural_layer/fetch_structures.py.",
            "evidence_supporting_correction": "artifacts/structural_comparison.json now populates non-null KLIFS DFG and aC_helix annotations for all 8/8 Route A PDB complexes.",
            "regression_test": "tests/test_06_structural_integrity.py::test_route_a_klifs_species_and_pocket_integrity",
            "final_status": "RESOLVED",
        },
        {
            "check_id": "STR-04B_ORGANISM_UNIPROT_CONCORDANCE",
            "original_finding": fail_checks["STR-04B_ORGANISM_UNIPROT_CONCORDANCE"].get("notes", ""),
            "root_cause": "1IEP and 3OXZ map to Mus musculus P00520 rather than Homo sapiens P00519.",
            "correction_implemented": "Recorded exact organism (Mus musculus) and UniProt (P00520) metadata per PDB complex; verified 85/85 KLIFS pocket residue identity to human P00519; explicitly prohibited describing 1IEP/3OXZ as human experimental structures.",
            "evidence_supporting_correction": "artifacts/audit_phase3_structural.json; PROTOCOL.md v2.1; manuscript/manuscript.md Methods and Results.",
            "regression_test": "tests/test_06_structural_integrity.py::test_route_a_klifs_species_and_pocket_integrity",
            "final_status": "ACCEPTED LIMITATION",
        },
        {
            "check_id": "STR-06_CENTROID_10A_CUTOFF_SENSITIVITY",
            "original_finding": fail_checks["STR-06_CENTROID_10A_CUTOFF_SENSITIVITY"].get("notes", ""),
            "root_cause": "count_bondi_clashes() defaulted to cutoff_from_centroid_A=10.0, clipping distal heavy atoms of 5 extended TKI ligands (>10.0 A radius from centroid) across 29 clash evaluations.",
            "correction_implemented": "Changed count_bondi_clashes() default to cutoff_from_centroid_A=None (full-receptor exact Euclidean distance evaluation) in src/structural_layer/route_a_kinases.py and regenerated structural_comparison.json and triage_rank_shifts.json.",
            "evidence_supporting_correction": "artifacts/structural_comparison.json matches Phase 3 exact values identically (1IEP 45->54, 3CS9 43->45, 3OXZ 58->66, 3UE4 0->1, 4AG8 1->2 at whole-domain s=0.75).",
            "regression_test": "tests/test_06_structural_integrity.py::test_bondi_clash_no_10a_centroid_clipping",
            "final_status": "RESOLVED",
        },
        {
            "check_id": "STR-07_GEOM_10P5A_VS_ACTUAL_KLIFS_DFG",
            "original_finding": fail_checks["STR-07_GEOM_10P5A_VS_ACTUAL_KLIFS_DFG"].get("notes", ""),
            "root_cause": "A 10.5 A DFG-Phe CZ to aC-helix Glu CB distance heuristic misclassified 3UE4 (7.42 A) and 4WA9 (8.15 A) as DFG-in_like, whereas KLIFS classifies both as DFG=out-like.",
            "correction_implemented": "Replaced heuristic primacy with actual KLIFS DFG and aC_helix annotations as the primary conformational classification; retained geometric distance strictly as a descriptive secondary measurement.",
            "evidence_supporting_correction": "artifacts/structural_comparison.json; PROTOCOL.md v2.1; manuscript/manuscript.md.",
            "regression_test": "tests/test_06_structural_integrity.py::test_route_a_klifs_species_and_pocket_integrity",
            "final_status": "RESOLVED",
        },
        {
            "check_id": "STR-07B_KDR_TYPE_LABEL_VS_KLIFS_DFG",
            "original_finding": fail_checks["STR-07B_KDR_TYPE_LABEL_VS_KLIFS_DFG"].get("notes", ""),
            "root_cause": "Conflated pharmacological inhibitor class (Type I) with experimental crystal conformation (KLIFS DFG=out, aC_helix=in) for KDR complexes 4AGD (sunitinib) and 4AG8 (axitinib).",
            "correction_implemented": "Separated pharmacological inhibitor class (Type I/Type II) from experimentally observed KLIFS DFG and aC_helix state across all tables, JSON outputs, and manuscript text.",
            "evidence_supporting_correction": "artifacts/structural_comparison.json; manuscript/tables/table3_structural_comparability.md.",
            "regression_test": "tests/test_06_structural_integrity.py::test_route_a_klifs_species_and_pocket_integrity",
            "final_status": "RESOLVED",
        },
        {
            "check_id": "P4A_CHEMBL_HERG_DASATINIB",
            "original_finding": fail_checks["P4A_CHEMBL_HERG_DASATINIB"].get("notes", ""),
            "root_cause": "Milestone 2 queried ChEMBL parent CHEMBL1421 only, missing 8 hERG (CHEMBL240) records linked to child/hydrate form CHEMBL5416410 (including 4 exact-nM IC50s).",
            "correction_implemented": "Expanded ChEMBL hERG audit to all linked forms, capturing all 33 records across 10 documents and 26 assays; updated structural_comparison.json, Figure 4A, Table 5, and manuscript (6/8 TKIs with exact IC50s).",
            "evidence_supporting_correction": "artifacts/bioactivity_audit.json; manuscript/tables/table5_chembl_herg_assay_level.md.",
            "regression_test": "tests/test_06_structural_integrity.py::test_route_b_herg_all_linked_chembl_records",
            "final_status": "RESOLVED",
        },
        {
            "check_id": "P4B_SOURCE_REGISTER_TOTAL",
            "original_finding": fail_checks["P4B_SOURCE_REGISTER_TOTAL"].get("notes", ""),
            "root_cause": "Unquoted commas inside PubChem URLs (S12-S15) broke RFC-4180 CSV parsing, and S17 reflected parent-only CHEMBL1421 hERG count=0.",
            "correction_implemented": "Quoted S12-S15 URLs in docs/source_register.csv and updated S17 with CHEMBL5416410 hERG records.",
            "evidence_supporting_correction": "csv.reader confirms 51/51 valid 9-column rows in docs/source_register.csv (0 malformed lines).",
            "regression_test": "tests/test_01_provenance_schema.py::test_source_register_csv_valid",
            "final_status": "RESOLVED",
        },
    ]

    summary = {
        "total_original_failures": len(closure_rows),
        "resolved": sum(1 for r in closure_rows if r["final_status"] == "RESOLVED"),
        "accepted_limitation": sum(1 for r in closure_rows if r["final_status"] == "ACCEPTED LIMITATION"),
        "unresolved": sum(1 for r in closure_rows if r["final_status"] == "UNRESOLVED"),
    }
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "summary": summary,
        "closures": closure_rows,
    }
    (ART / "audit_failure_closure.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")

    md = [
        "# Audit Failure Closure Matrix",
        "",
        f"**Generated (UTC):** {payload['generated_utc']}",
        f"**Summary:** {summary['total_original_failures']} original failures — {summary['resolved']} `RESOLVED`, {summary['accepted_limitation']} `ACCEPTED LIMITATION`, {summary['unresolved']} `UNRESOLVED`.",
        "",
        "| Check ID | Original Finding | Root Cause | Correction Implemented | Supporting Evidence | Regression Test | Final Status |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in closure_rows:
        md.append(
            f"| `{r['check_id']}` | {r['original_finding']} | {r['root_cause']} | "
            f"{r['correction_implemented']} | {r['evidence_supporting_correction']} | "
            f"`{r['regression_test']}` | **{r['final_status']}** |"
        )
    (ART / "audit_failure_closure.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("Wrote audit_failure_closure.json and audit_failure_closure.md:", summary)


if __name__ == "__main__":
    main()
