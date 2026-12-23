# Detailed Study Protocol — Structure-Informed TKI Cardiotoxicity Pharmacovigilance

**Document Version:** 1.0 (Milestone 1, 2026-12-22)  
**Companion contract:** [`../PROTOCOL.md`](../PROTOCOL.md)  
**Reporting alignment:** READUS-PV (Fusaroli et al., 2024; `10.1007/s40264-024-01421-9`, `10.1007/s40264-024-01423-7`).  
**Governance status:** Internal research prototype. **Not** GxP-validated, GxP-certified, or GxP-compliant.

## 1. Scientific Rationale and Problem Statement

BCR-ABL1 tyrosine kinase inhibitors (TKIs) have altered the prognosis of Philadelphia chromosome-positive leukemias, yet carry distinct cardiovascular safety liabilities reflected in FDA prescribing information (Singh et al., 2020; `10.1016/j.ijcard.2020.05.077`). Post-marketing pharmacovigilance via FDA FAERS identifies reporting disproportionality signals, but spontaneous reporting data alone cannot distinguish pharmacological plausibility from confounding, channeling, or stimulated reporting.

Predicted protein structures from AlphaFold Protein Structure Database (AFDB) v6 expand structural coverage beyond experimental crystal and cryo-EM models (Varadi et al., 2024; Bohu\v{s} et al., 2026). However, structural substitution introduces biological failure modes: kinase pockets vary substantially across DFG-in/DFG-out conformations, and monomeric AlphaFold models of oligomeric ion channels do not assemble functional pore cavities. This study separates two distinct structural evidence routes to test whether substituting AFDB v6 for experimental references alters TKI cardiotoxicity signal triage.

## 2. Verified Drug Cohort and Target Bioactivity Context

All drug identifiers and bioactivity record counts below were retrieved live on 2026-12-22 (see `artifacts/preflight_report.json` and `docs/source_register.csv`):

| Drug | RxCUI | PubChem CID | MW | InChIKey | ChEMBL ID | ABL1 IC50 (n) | KDR IC50 (n) | hERG IC50 (n) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Imatinib | 282388 | 5291 | 493.6 | `KTUFNOKKBVMGRW-UHFFFAOYSA-N` | CHEMBL941 | 72 | 2 | 0 |
| Dasatinib | 475342 | 3062316 | 488.0 | `ZBNZXTGUTAYRHI-UHFFFAOYSA-N` | CHEMBL1421* | 35 | 0 | 0 |
| Nilotinib | 662281 | 644241 | 529.5 | `HHZIURLSWUIHRB-UHFFFAOYSA-N` | CHEMBL255863 | 52 | 0 | 3 |
| Ponatinib | 1364347 | 24826799 | 532.6 | `PHXJVRSECIGDHY-UHFFFAOYSA-N` | CHEMBL1171837 | 37 | 8 | 2 |

\*`CHEMBL1421` (`DASATINIB ANHYDROUS`) is the canonical parent molecule of `CHEMBL5416410`. IC50 counts reflect exact-relation (`=`), `nM`-unit ChEMBL records returned by the live query (`target_chembl_id`: ABL1=`CHEMBL1862`, KDR=`CHEMBL279`, hERG=`CHEMBL240`). Zero returned records in ChEMBL does not imply absence of activity in other databases, salt forms, or assay units (`Ki`, `% inhibition`, non-exact `>` bounds).

**Indication heterogeneity and confounding:** FDA drug labels show overlapping Ph+ CML and Ph+ ALL indications, alongside imatinib indications outside CML/ALL (e.g., GIST, dermatofibrosarcoma protuberans, hypereosinophilic syndromes; inspect full label text in Milestone 2) and ponatinib's later-line/resistant positioning (T315I-positive or refractory disease). Because baseline cardiovascular risk differs by disease, age, and prior TKI exposure, **do not assume identical patient populations**. Milestone 1 quantifies `INDI.indi_pt` completeness and top indications per TKI before deciding whether indication-restricted active-comparator sensitivity analysis is defensible.

## 3. Dual-Route Structural Comparability Framework

| Route | Target (HGNC / UniProt) | Experimental Reference | Predicted Model | KLIFS Eligible? | Key Biological Comparability Constraint |
| --- | --- | --- | --- | --- | --- |
| Route A | ABL1 (`P00519`) | RCSB PDB (87 entries; reps `1IEP`, `2GQG`, `3CS9`, `3OXZ`, 2.10–2.40 Å); KLIFS `kinase_ID=392` (165 structures) | `AF-P00519-F1-model_v6` | Yes | Single AFDB conformation cannot cover both DFG-in (Type I) and DFG-out (Type II) inhibitor pockets |
| Route A | VEGFR2/KDR (`P35968`) | RCSB PDB (54 entries; reps `3WZE`, `4ASD`, `3VHE`, 1.55–2.03 Å); KLIFS `kinase_ID=485` (63 structures) | `AF-P35968-F1-model_v6` | Yes | Loop flexibility and ligand-induced fit in activation/P-loop regions |
| Route B | hERG/KCNH2 (`Q12809`) | RCSB cryo-EM tetramers (23 total entries; reps `5VA1`, `5VA2`, `5VA3`, 3.7–4.0 Å; Wang & MacKinnon, 2017) | `AF-Q12809-F1-model_v6` | **No** (excluded) | Monomeric AFDB chain lacks homotetrameric pore/inner cavity assembly required for canonical drug block |

**Interpretation rules:**
- AlphaFold pLDDT is strictly a local residue coordinate confidence metric. It must never be interpreted as a drug-binding score, cardiotoxicity predictor, or clinical validation metric.
- Structural descriptors serve only as a triage/plausibility layer alongside pharmacovigilance data and cannot independently establish drug-induced cardiotoxicity.

## 4. Outcomes, MedDRA PT Disclaimer, and Control Rationale

No proprietary MedDRA dictionary is licensed, embedded, or redistributed in this repository. All outcomes are defined by **investigator-curated MedDRA Preferred Term (PT) strings** matched case-insensitively against `REAC.pt` values present in FDA FAERS `2026Q3`. These are **not** validated Standardised MedDRA Queries (SMQs) (cf. Mozzicato, 2007; `10.2165/00002018-200730070-00009`).

1. **Primary outcome:** QT prolongation and Torsade de Pointes.
2. **Secondary outcome 1:** Heart failure and left ventricular dysfunction.
3. **Secondary outcome 2:** Arterial occlusive and ischemic events.
4. **Positive controls:** Dasatinib–`Pleural effusion` (non-cardiac FDA-labeled benchmark), nilotinib–QT/TdP (boxed warning), and ponatinib–arterial occlusive events (boxed warning).
5. **Negative controls:** `Inguinal hernia` and `Hallux valgus` are proposed mechanical/orthopedic outcomes lacking known ABL1/KDR/hERG mechanisms. Residual confounding by age, sex, or malignancy/surgery surveillance remains possible. Their single-quarter FAERS counts will be assessed empirically in Milestone 1 before finalizing Milestone 2 negative controls.

## 5. Data Source, Deduplication, and Missingness Plan

- **Extract:** Latest complete public FDA FAERS quarterly ASCII archive verified at execution time (`faers_ascii_2026q3.zip`, `Last-Modified: Wed, 28 Oct 2026 20:28:53 GMT`).
- **Storage:** Raw `.zip` and extracted `.txt` stored strictly under `data/raw/` (git-ignored). Converted to ZSTD-compressed Parquet under `data/processed/2026q3/` (git-ignored) using DuckDB.
- **Integrity:** SHA-256 recorded for the archive and every extracted file in `artifacts/input_lineage.json`; raw line counts reconciled against DuckDB row counts.
- **Deduplication:** Exclude all `caseid` in `DELETE*.txt`; retain one row per `caseid` in `DEMO*.txt` ordered by `TRY_CAST(caseversion AS BIGINT) DESC NULLS LAST`, normalized `fda_dt DESC NULLS LAST`, `TRY_CAST(primaryid AS BIGINT) DESC NULLS LAST`.
- **Missing data:** Report missing/blank rates for `prod_ai`, `drugname` fallback count, `role_cod` distribution, `indi_pt` presence per TKI, and `REAC.pt` presence.

## 6. Statistical Methods and Limitations

Exact 2×2 disproportionality metrics:
- ROR and 95% Wald CI (Rothman et al., 2004).
- PRR, 95% Wald CI, and Pearson chi-square (1 df) (Evans et al., 2001).
- Separate Haldane-Anscombe (`+0.5`) columns when `zero_cell = True` (never silently substituted).
- WHO-UMC Norén et al. (2013) shrunk `IC` and `IC025`, cross-checked against the exact `Gamma(a + 0.5, rate = E + 0.5)` 2.5th percentile in log2 space.

**Known limitations:** Spontaneous reporting lacks true exposure denominators; under-reporting, Weber effect, notoriety bias, indication confounding, co-medication confounding, and incomplete follow-up prevent causal inference, incidence estimation, or direct clinical risk comparison between TKIs.

## 7. Milestone 1 Stop Condition

Milestone 1 stops after verifying live sources, processing FAERS `2026Q3`, running all 4 pytest verification groups, recording verbatim output, and issuing `artifacts/pilot_report.md` with a zero-budget feasibility assessment. No multi-quarter scaling or manuscript drafting occurs in Milestone 1.
