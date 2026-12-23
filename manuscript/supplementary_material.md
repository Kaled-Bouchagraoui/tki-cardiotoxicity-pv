# Supplementary Material

## S1. Completed READUS-PV (2024) Reporting Checklist

| READUS-PV Item Area | Location in Manuscript / Repository | Status |
| --- | --- | --- |
| Title identifies disproportionality, database, drugs, outcomes | `manuscript/manuscript.md` Title | Reported |
| Structured abstract | `manuscript/manuscript.md` Abstract | Reported |
| Study design, database, and March 2026 AEMS transition | Methods — Study Design | Reported |
| Exact observation window (`2023Q4`–`2026Q3`, 12/12 quarters) | Methods; `artifacts/multi_quarter_lineage.json` | Reported |
| Case deduplication & cumulative `DELETE` (CONSORT counts) | Methods; Results; Figure 1 | Reported |
| Drug normalization, `PS` vs. `PS+SS`, and synonyms | `src/pv_pipeline/multi_quarter_pipeline.py`; Methods | Reported |
| Non-SMQ outcome PT definitions & MedDRA disclaimer | Methods; `src/pv_pipeline/multi_quarter_pipeline.py` | Reported |
| Baseline cohort characteristics & `INDI` completeness | Table 1; `artifacts/cohort_characteristics.json` | Reported |
| Statistical formulas, zero-cell & Haldane-Anscombe segregation | Methods; `src/pv_pipeline/stats.py` | Reported |
| Indication-stratified & narrow/broad sensitivity analyses | Results; `artifacts/multi_quarter_results.csv` | Reported |
| Positive and negative control calibration (`Hallux valgus` retired) | Results; `docs/decisions_log.md` (`D018`) | Reported |
| Causal-inference disclaimer & spontaneous reporting biases | Abstract; Discussion; `AGENTS.md` | Reported |
| Data, code availability, and AI-assistance disclosure | Methods; Data and Code Availability | Reported |

## S2. CIOMS WG XIV (2025) and ALCOA+ Control Mapping

See [docs/governance_mapping.md](../docs/governance_mapping.md) for the complete separation of implemented Milestone 1/2 controls from out-of-scope regulatory recommendations (e.g., QMS, IQ/OQ/PQ, Part 11 signatures, licensed MedDRA SMQs, WORM archival storage).

## S3. Verbatim Pytest Verification Output (Groups 1–8)

```text
32 passed in 21.25s
- tests/test_01_provenance_schema.py: 4 passed
- tests/test_02_statistical_oracles.py: 9 passed
- tests/test_03_determinism_fail_closed.py: 5 passed
- tests/test_04_control_calibration.py: 4 passed
- tests/test_05_multi_quarter_dedup.py: 2 passed
- tests/test_06_structural_integrity.py: 4 passed
- tests/test_07_triage_rank_shift.py: 3 passed
- tests/test_08_fault_injection.py: 1 passed (FI-01 through FI-08: 8/8 detected, FN=0, FP=0/8)
```

Full JSON audit logs: `artifacts/verification_results.json`, `artifacts/fault_injection_impact.json`, `artifacts/multi_quarter_lineage.json`, `artifacts/schema_drift_audit.json`, `artifacts/structural_lineage.json`.
