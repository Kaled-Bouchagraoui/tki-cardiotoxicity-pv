# Governance Mapping (Protocol v2.1)

Passing automated pytest checks and maintaining SHA-256 lineage manifests does not constitute formal GxP validation, certification, or compliance. No QMS, VMP, IQ/OQ/PQ, or external audit has been executed.

## Seven CIOMS Working Group XIV (2025) Principles

Reference: CIOMS Working Group XIV, Artificial Intelligence in Pharmacovigilance (2025, DOI 10.56759/cdob6397).

| Principle | Implemented prototype control | Gap or out-of-scope recommendation |
| --- | --- | --- |
| 1. Risk-based approach | Dual-route separation (Route A kinases and Route B non-kinase hERG), strict non-causality scope, controlled fault injection prioritizing high-impact silent distortions (FI-01 to FI-08) | Formal regulatory risk classification and QMS escalation workflow |
| 2. Human oversight | No automated causal or clinical decisions; independent FAERS and structural dimensions with no composite score; explicit static-clash and pLDDT interpretation guards | Independent clinical safety board or qualified person (QPPV) review |
| 3. Validity and robustness | Closed-form and SciPy statistical oracles, Kabsch rigid-body oracle, exact permutation p-values, Bondi vdW sensitivity (0.70, 0.75, 0.80), narrow and broad PT sets, indication-restricted sensitivities, independent SQL re-execution of all 480 result rows, seeded-fault recall, false-positive and false-negative reporting | External validation in independent databases (VigiBase, EudraVigilance) and prospective studies |
| 4. Transparency | Complete source register, decisions log (D001 to D030), unadjusted ROR and PRR segregated from Haldane-Anscombe +0.5 values, explicit missing-structure labels, AI-assistance disclosure | Licensed MedDRA dictionary and validated SMQ access |
| 5. Data privacy | Uses only public, de-identified FDA AEMS/FAERS quarterly ASCII extracts; no patient-identifiable data and no external uploads of data | Formal data-protection impact assessment (HIPAA/GDPR) if linked to EHR data |
| 6. Fairness and equity | Reports sex, age, and reporter country for every cohort and discloses indication-label completeness per drug (Table 1) | Subpopulation equity stratification across under-represented geographies and ancestries |
| 7. Governance and accountability | Git history with tagged freeze, SHA-256 manifests (input lineage, multi-quarter lineage, structural lineage), automated number audit restricted to version 2.1 artifacts | Institutional CSV and IQ/OQ/PQ, Part 11 electronic signatures, tamper-evident audit server |

## ALCOA+ Summary

- Attributable: Git commits, source register URLs, PMIDs and DOIs, and software versions recorded in JSON outputs.
- Legible: UTF-8 Markdown, CSV, JSON, BibTeX, ZSTD Parquet, and black-and-white vector figures.
- Contemporaneous: UTC ISO-8601 timestamps on downloads, API checks, pipeline runs, and pytest records.
- Original: Raw FDA archives are kept unmodified under data/raw with SHA-256 and zip CRC verification (Accept-Encoding: identity).
- Accurate: Independent statistical and geometric oracles, raw-to-Parquet row reconciliation, independent SQL re-execution, and an automated manuscript number audit.
- Complete: Cumulative DELETE union, cross-quarter deduplication, and disclosure of active-ingredient, indication, and structural-eligibility missingness.
- Consistent: Deterministic tie-breaks (case version, FDA date, primary identifier, source quarter) and a schema-drift audit across all quarters.
- Enduring and available: Locked pyproject.toml and Python version, download-state checkpointing, public zero-cost endpoints (gap: no write-once archive).
