# Governance Mapping (Protocol v2.0.1)

Passing automated pytest checks and maintaining SHA-256 lineage manifests does **not** constitute formal GxP validation, certification, or compliance. No QMS, VMP, IQ/OQ/PQ, or independent audit has been executed.

## Seven CIOMS Working Group XIV (2025) Principles

Reference: CIOMS Working Group XIV, *Artificial Intelligence in Pharmacovigilance* (2025, DOI: `10.56759/cdob6397`).

| Principle | Implemented Prototype Control | Gap / Out-of-Scope Recommendation |
| --- | --- | --- |
| 1. Risk-based approach | Dual-route separation (Route A kinases vs. Route B non-kinase `hERG`), strict non-causality scope, Group 8 fault-injection prioritizing high-impact silent distortions (`FI-01`–`FI-08`) | Formal regulatory risk classification and QMS escalation workflow |
| 2. Human oversight | No automated causal or clinical action decisions; independent FAERS and structural dimensions (no composite score); explicit static-clash and pLDDT interpretation guards | Independent clinical safety board / qualified person (QPPV) review |
| 3. Validity and robustness | Closed-form/`scipy` statistical oracles, Kabsch rigid-body oracle, exact permutation p-values, Bondi vdW sensitivity (`0.70`/`0.75`/`0.80`), narrow/broad PT and indication sensitivities, Group 8 recall/FP/FN | External validation in independent databases (VigiBase, EudraVigilance) and prospective studies |
| 4. Transparency | Complete `source_register.csv`, `decisions_log.md` (`D001`–`D024`), unadjusted ROR/PRR segregated from Haldane-Anscombe `+0.5`, explicit missing-structure labels, AI-assistance disclosure | Licensed MedDRA dictionary & validated SMQ access |
| 5. Data privacy | Uses exclusively public, de-identified FDA AEMS/FAERS quarterly ASCII extracts; no patient-identifiable data or external uploads | Formal DPIA / HIPAA/GDPR governance if linked to EHR data |
| 6. Fairness and equity | Reports demographics (`sex`, `age`, `reporter_country`) in `cohort_characteristics.json`; explicit missingness reporting (`INDI` 46% known for dasatinib vs. >81% others) | Subpopulation equity stratification across under-represented geographies and ancestries |
| 7. Governance and accountability | Git history, immutable SHA-256 manifests (`input_lineage.json`, `multi_quarter_lineage.json`, `structural_lineage.json`), automated number audit (`audit_manuscript_numbers.py`) | Institutional CSV/IQ/OQ/PQ, Part 11 e-signatures, tamper-evident audit server |

## ALCOA+ Summary

- **Attributable:** Git commits, source register URLs/PMIDs/DOIs, software versions in JSON outputs.
- **Legible:** UTF-8 Markdown, CSV, JSON, BibTeX, ZSTD Parquet, B&W vector figures.
- **Contemporaneous:** UTC ISO-8601 timestamps on downloads, API checks, pipeline runs, and pytest logs.
- **Original:** Raw FDA zips untouched under `data/raw/` with SHA-256 and `zipfile.testzip()` CRC verification (`Accept-Encoding: identity`).
- **Accurate:** Independent statistical/geometric oracles, raw-to-Parquet row reconciliation, automated manuscript number audit.
- **Complete:** Cumulative `DELETE` union, cross-quarter deduplication, `prod_ai`/`INDI`/structural eligibility missingness disclosed.
- **Consistent:** Deterministic tie-breaks (`caseversion`, `fda_dt`, `primaryid`, `source_quarter`), schema-drift audit across quarters.
- **Enduring / Available:** Locked `pyproject.toml`/`.python-version`, `download_state.json` checkpointing, zero-budget public endpoints (gap: no WORM archive).

## READUS-PV (2024) Alignment

References: Fusaroli et al. (2024), *Drug Safety* 47(6):575–584 (`10.1007/s40264-024-01421-9`) and 47(6):585–599 (`10.1007/s40264-024-01423-7`). Detailed item-by-item table with exact manuscript section/table locations is compiled in `manuscript/supplementary_material.md` during Phase 4.
