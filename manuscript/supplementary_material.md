**Structural Substitution of AlphaFold DB v6 Models in Tyrosine Kinase Inhibitor Cardiotoxicity Pharmacovigilance: A 12-Quarter FDA AEMS/FAERS Disproportionality and Audit Study**

Kaled Bouchagraoui (Independent Researcher; ORCID: https://orcid.org/0009-0002-0808-5929)

# Supplementary Material

## S1. Completed READUS-PV (2024) Reporting Checklist

Items follow Fusaroli et al. (2024a, 2024b). Items outside the scope of an observational disproportionality study are marked explicitly instead of omitted.

| Item | Domain | Requirement | Location in manuscript | Status |
| --- | --- | --- | --- | --- |
| 1 | Title | Identify the disproportionality analysis, database, drugs, and events | Manuscript title | Reported |
| 2 | Abstract | Structured background, objectives, methods, results, conclusions | Manuscript Abstract | Reported |
| 3 | Rationale | Clinical and scientific rationale and research gap | Introduction, paragraphs 1 to 3 | Reported |
| 4 | Objectives | Prespecified primary and secondary objectives | Abstract; Protocol v2.1, section 1 | Reported |
| 5 | Study design | Retrospective disproportionality design and database branding transition | Methods, Study design (AEMS transition on March 11, 2026) | Reported |
| 6 | Data source and window | Database, version, extraction dates, exact coverage | Methods; 2023Q4 to 2026Q3 (12 of 12 quarters); Section S5 | Reported |
| 7 | Data cleaning and deduplication | Archive checks, cumulative DELETE removal, deduplication keys, tie-breaking | Methods; Figure 1; Results, first paragraph | Reported |
| 8 | Linkage keys | Composite join (primaryid, source_quarter) and collision audit | Methods; Results, second paragraph | Reported |
| 9 | Drug exposure and normalization | Active-ingredient mapping, role codes (PS, PS+SS), unmapped variants | Methods, Cohort; Phase 2 audit added three salt or combination strings (102 PS cases) in version 2.1 | Reported |
| 10 | Outcome definitions | Exact PT groupings, non-SMQ statement, broad and narrow sets | Methods, Outcome definitions | Reported |
| 11 | Comparators | Background selection (full database, all-8 TKI, CML 6-TKI, RCC 2-TKI, indication-restricted) | Methods, Statistics | Reported |
| 12 | Controls | Positive benchmark and retired or active negative controls | Methods, Outcome definitions; Results, Controls | Reported |
| 13 | Statistical metrics | ROR, PRR, Pearson chi-square, Norén IC and IC025, exact gamma cross-check, zero-cell policy | Methods, Statistics | Reported |
| 14 | Multiplicity and sparsity | Descriptive BH-FDR, Bonferroni, and sparse-cell reporting | Results, Multiplicity and sparsity; Table 2 | Reported |
| 15 | Temporal analysis | Exploratory stability across quarters and years | Results, Exploratory temporal stability; Figure 5; Supplementary Table S2 | Reported |
| 16 | Baseline characteristics | Cohort counts, age, sex, serious outcomes, indication completeness | Results, Cohort characteristics; Table 1 | Reported |
| 17 | Flow and counts | Raw to deduplicated case reconciliation | Results, first paragraph; Figure 1 (4,893,575 to 4,224,973 cases) | Reported |
| 18 | Primary and sensitivity results | Point estimates with 95% CI and stratum comparisons | Results; Table 2; version 2.1 results (480 rows, seven strata) | Reported |
| 19 | Missing data handling | Unknown indication, blank active ingredient, missing structural pairs (no imputation) | Table 1; Methods; Discussion | Reported |
| 20 | Biases and limitations | Under-reporting, notoriety, channeling, non-SMQ sets, mouse PDB entries, benchmark scope | Limitations | Reported |
| 21 | Causal-inference guard | Explicit statement against causality, incidence, or clinical relative risk | Abstract; Introduction; Discussion; Limitations | Reported |
| 22 | Protocol registration | Internal prespecified protocol and post-freeze addendum | Protocol v2.1; Git tag milestone-2-freeze (no public registry) | Disclosed |
| 23 | Data and code availability | Public data sources, SHA-256 manifests, repository exclusions | Data and Code Availability | Reported |
| 24 | AI assistance and provenance | Transparent disclosure of automated coding, drafting, and auditing | Methods, AI assistance disclosure | Reported |

## S2. CIOMS WG XIV (2025) and ALCOA+ Governance Mapping

Passing automated pytest checks and maintaining SHA-256 lineage manifests does not constitute formal GxP validation, certification, or compliance. No QMS, VMP, IQ/OQ/PQ, or external audit has been executed.

**Seven CIOMS Working Group XIV (2025) Principles**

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

**ALCOA+ Summary**

- Attributable: Git commits, source register URLs, PMIDs and DOIs, and software versions recorded in JSON outputs.
- Legible: UTF-8 Markdown, CSV, JSON, BibTeX, ZSTD Parquet, and black-and-white vector figures.
- Contemporaneous: UTC ISO-8601 timestamps on downloads, API checks, pipeline runs, and pytest records.
- Original: Raw FDA archives are kept unmodified under data/raw with SHA-256 and zip CRC verification (Accept-Encoding: identity).
- Accurate: Independent statistical and geometric oracles, raw-to-Parquet row reconciliation, independent SQL re-execution, and an automated manuscript number audit.
- Complete: Cumulative DELETE union, cross-quarter deduplication, and disclosure of active-ingredient, indication, and structural-eligibility missingness.
- Consistent: Deterministic tie-breaks (case version, FDA date, primary identifier, source quarter) and a schema-drift audit across all quarters.
- Enduring and available: Locked pyproject.toml and Python version, download-state checkpointing, public zero-cost endpoints (gap: no write-once archive).

## S3. Audit Failure Closure Matrix

The independent audit recorded 8 original failed checks. Closure status: 6 resolved, 2 accepted limitations, 0 unresolved. Historical records are preserved unchanged in the repository.

| Check | Original finding | Root cause | Correction | Evidence | Regression test | Status |
| --- | --- | --- | --- | --- | --- | --- |
| STR-03_KLIFS_HUMAN_SPECIES_COVERAGE | Recorded under the check identifier; see root cause | 1IEP (imatinib) and 3OXZ (ponatinib) were deposited as Mus musculus Abl1 (UniProt P00520, KLIFS kinase_ID=532) rather than Homo sapiens ABL1 (P00519, KLIFS kinase_ID=392). | Queried both Human (392) and Mouse (532) KLIFS endpoints in src/structural_layer/fetch_structures.py; preserved original Mus musculus species and P00520 attribution; verified 85/85 KLIFS pocket sequence identity to P00519; restricted conclusions to local pocket geometry. | artifacts/audit_phase3_structural.json (STR-04A/STR-04B: seq_mis=0 across all 85 pocket residues); artifacts/structural_comparison.json. | test_route_a_klifs_species_and_pocket_integrity | Accepted Limitation |
| STR-03C_M2_MISSING_KLIFS_ANNOTATIONS | Recorded under the check identifier; see root cause | KLIFS API read timeout (30s) during Milestone 2 fetch_structures.py left klifs_dfg_annotation and klifs_ac_helix_annotation as null. | Added retry/cache handling across Human ABL1 (392), Mouse Abl1 (532), and Human KDR (485) with chain-matched lookup (3CS9 chain A, 4WA9 chain B) in src/structural_layer/fetch_structures.py. | artifacts/structural_comparison.json now populates non-null KLIFS DFG and aC_helix annotations for all 8/8 Route A PDB complexes. | test_route_a_klifs_species_and_pocket_integrity | Resolved |
| STR-04B_ORGANISM_UNIPROT_CONCORDANCE | Recorded under the check identifier; see root cause | 1IEP and 3OXZ map to Mus musculus P00520 rather than Homo sapiens P00519. | Recorded exact organism (Mus musculus) and UniProt (P00520) metadata per PDB complex; verified 85/85 KLIFS pocket residue identity to human P00519; explicitly prohibited describing 1IEP/3OXZ as human experimental structures. | artifacts/audit_phase3_structural.json; PROTOCOL.md v2.1; manuscript/manuscript.md Methods and Results. | test_route_a_klifs_species_and_pocket_integrity | Accepted Limitation |
| STR-06_CENTROID_10A_CUTOFF_SENSITIVITY | Recorded under the check identifier; see root cause | count_bondi_clashes() defaulted to cutoff_from_centroid_A=10.0, clipping distal heavy atoms of 5 extended TKI ligands (>10.0 A radius from centroid) across 29 clash evaluations. | Changed count_bondi_clashes() default to cutoff_from_centroid_A=None (full-receptor exact Euclidean distance evaluation) in src/structural_layer/route_a_kinases.py and regenerated structural_comparison.json and triage_rank_shifts.json. | artifacts/structural_comparison.json matches Phase 3 exact values identically (1IEP 45->54, 3CS9 43->45, 3OXZ 58->66, 3UE4 0->1, 4AG8 1->2 at whole-domain s=0.75). | test_bondi_clash_no_10a_centroid_clipping | Resolved |
| STR-07_GEOM_10P5A_VS_ACTUAL_KLIFS_DFG | Recorded under the check identifier; see root cause | A 10.5 A DFG-Phe CZ to aC-helix Glu CB distance heuristic misclassified 3UE4 (7.42 A) and 4WA9 (8.15 A) as DFG-in_like, whereas KLIFS classifies both as DFG=out-like. | Replaced heuristic primacy with actual KLIFS DFG and aC_helix annotations as the primary conformational classification; retained geometric distance strictly as a descriptive secondary measurement. | artifacts/structural_comparison.json; PROTOCOL.md v2.1; manuscript/manuscript.md. | test_route_a_klifs_species_and_pocket_integrity | Resolved |
| STR-07B_KDR_TYPE_LABEL_VS_KLIFS_DFG | Recorded under the check identifier; see root cause | Conflated pharmacological inhibitor class (Type I) with experimental crystal conformation (KLIFS DFG=out, aC_helix=in) for KDR complexes 4AGD (sunitinib) and 4AG8 (axitinib). | Separated pharmacological inhibitor class (Type I/Type II) from experimentally observed KLIFS DFG and aC_helix state across all tables, JSON outputs, and manuscript text. | artifacts/structural_comparison.json; manuscript/tables/table3_structural_comparability.md. | test_route_a_klifs_species_and_pocket_integrity | Resolved |
| P4A_CHEMBL_HERG_DASATINIB | Related ChEMBL form(s) contain 8 additional hERG records not under CHEMBL1421: {'CHEMBL5416410': 8} (all-linked exact-nM IC50=4) | Milestone 2 queried ChEMBL parent CHEMBL1421 only, missing 8 hERG (CHEMBL240) records linked to child/hydrate form CHEMBL5416410 (including 4 exact-nM IC50s). | Expanded ChEMBL hERG audit to all linked forms, capturing all 33 records across 10 documents and 26 assays; updated structural_comparison.json, Figure 4A, Table 5, and manuscript (6/8 TKIs with exact IC50s). | artifacts/bioactivity_audit.json; manuscript/tables/table5_chembl_herg_assay_level.md. | test_route_b_herg_all_linked_chembl_records | Resolved |
| P4B_SOURCE_REGISTER_TOTAL | 4 CSV formatting issue(s) detected (unquoted commas in URL fields S12-S15). Details in artifacts/source_claim_audit.json | Unquoted commas inside PubChem URLs (S12-S15) broke RFC-4180 CSV parsing, and S17 reflected parent-only CHEMBL1421 hERG count=0. | Quoted S12-S15 URLs in docs/source_register.csv and updated S17 with CHEMBL5416410 hERG records. | csv.reader confirms 51/51 valid 9-column rows in docs/source_register.csv (0 malformed lines). | test_source_register_csv_valid | Resolved |

## S4. Supplementary Tables

**Supplementary Table S1. Complete All-Linked ChEMBL hERG (CHEMBL240) Assay-Level Records Across Eight TKIs**

| Drug | Record Form | Role | Assay ID (Type) | Type (Rel) | Values (Units) | n | Document (Year) | PMID / DOI |
| --- | --- | --- | --- | --- | --- | ---: | --- | --- |
| Asciminib | `CHEMBL4208229` | Parent | `CHEMBL4200746` (B) | IC50 (>) | 30000.0 (nM) | 1 | `CHEMBL4196169` (2018) | PMID:30137981 / 10.1021/acs.jmedchem.8b01040 |
| Asciminib | `CHEMBL4208229` | Parent | `CHEMBL4200760` (B) | IC50 (=) | 26000.0 (nM) | 1 | `CHEMBL4196169` (2018) | PMID:30137981 / 10.1021/acs.jmedchem.8b01040 |
| Asciminib | `CHEMBL4208229` | Parent | `CHEMBL4200762` (B) | Inhibition (=) | -1.0 (%) | 1 | `CHEMBL4196169` (2018) | PMID:30137981 / 10.1021/acs.jmedchem.8b01040 |
| Asciminib | `CHEMBL4208229` | Parent | `CHEMBL4200763` (B) | Inhibition (=) | 15.0 (%) | 1 | `CHEMBL4196169` (2018) | PMID:30137981 / 10.1021/acs.jmedchem.8b01040 |
| Axitinib | `CHEMBL1289926` | Parent | `CHEMBL5291828` (F) | AC50 (>) | 30000.0 (nM) | 1 | `CHEMBL5291721` (2023) | PMID:37468498 / 10.1038/s41467-023-40064-9 |
| Bosutinib | `CHEMBL288441` | Parent | `CHEMBL5291828` (F) | AC50 (=) | 1385.6 (nM) | 1 | `CHEMBL5291721` (2023) | PMID:37468498 / 10.1038/s41467-023-40064-9 |
| Bosutinib | `CHEMBL288441` | Parent | `CHEMBL5375739` (T) | IC50 (=) | 1010.0 (nM) | 1 | `CHEMBL5370690` (2023) | PMID:38116407 / 10.1021/acsmedchemlett.3c00479 |
| Bosutinib | `CHEMBL288441` | Parent | `CHEMBL5375740` (T) | Inhibition (=) | 52.0 (%) | 1 | `CHEMBL5370690` (2023) | PMID:38116407 / 10.1021/acsmedchemlett.3c00479 |
| Bosutinib | `CHEMBL288441` | Parent | `CHEMBL5375741` (T) | Inhibition (=) | 93.0 (%) | 1 | `CHEMBL5370690` (2023) | PMID:38116407 / 10.1021/acsmedchemlett.3c00479 |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL3430325` (F) | IC50 (=) | 15848.93 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL3430694` (F) | IC50 (=) | 50118.72 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL3430726` (F) | IC50 (=) | 50118.72 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL4807664` (B) | Inhibition (=) | 6.0 (%) | 1 | `CHEMBL4806967` (2020) | — |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL4807665` (B) | Inhibition (=) | 36.0 (%) | 1 | `CHEMBL4806967` (2020) | — |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL4807666` (B) | Inhibition (=) | 77.0 (%) | 1 | `CHEMBL4806967` (2020) | — |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL4807667` (B) | IC50 (=) | 14300.0 (nM) | 1 | `CHEMBL4806967` (2020) | — |
| Dasatinib | `CHEMBL5416410` | Salt/Child | `CHEMBL5291828` (F) | AC50 (=) | 27985.9 (nM) | 1 | `CHEMBL5291721` (2023) | PMID:37468498 / 10.1038/s41467-023-40064-9 |
| Imatinib | `CHEMBL941` | Parent | `CHEMBL1909190` (B) | IC50 (—) | Qualitative | 1 | `CHEMBL1909046` (—) | — |
| Imatinib | `CHEMBL941` | Parent | `CHEMBL1909190` (B) | Ki (—) | Qualitative | 1 | `CHEMBL1909046` (—) | — |
| Nilotinib | `CHEMBL255863` | Parent | `CHEMBL3430341` (F) | IC50 (=) | 125.89 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Nilotinib | `CHEMBL255863` | Parent | `CHEMBL3430710` (F) | IC50 (=) | 63095.73 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Nilotinib | `CHEMBL255863` | Parent | `CHEMBL3430740` (F) | pIC50 (—) | Qualitative | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Nilotinib | `CHEMBL255863` | Parent | `CHEMBL4605649` (B) | IC50 (=) | 450.0 (nM) | 1 | `CHEMBL4602709` (2020) | PMID:32292555 / 10.1021/acsmedchemlett.9b00612 |
| Nilotinib | `CHEMBL255863` | Parent | `CHEMBL5291828` (F) | AC50 (=) | 2300.0 (nM) | 1 | `CHEMBL5291721` (2023) | PMID:37468498 / 10.1038/s41467-023-40064-9 |
| Ponatinib | `CHEMBL1171837` | Parent | `CHEMBL4605649` (B) | IC50 (=) | 770.0 (nM) | 1 | `CHEMBL4602709` (2020) | PMID:32292555 / 10.1021/acsmedchemlett.9b00612 |
| Ponatinib | `CHEMBL1171837` | Parent | `CHEMBL5039672` (T) | IC50 (=) | 8000.0 (nM) | 1 | `CHEMBL5038588` (2021) | PMID:34011155 / 10.1021/acs.jmedchem.1c00082 |
| Ponatinib | `CHEMBL1171837` | Parent | `CHEMBL5291828` (F) | AC50 (=) | 7599.9 (nM) | 1 | `CHEMBL5291721` (2023) | PMID:37468498 / 10.1038/s41467-023-40064-9 |
| Sunitinib | `CHEMBL535` | Parent | `CHEMBL3296755` (B) | IC50 (=) | 500.0 (nM) | 1 | `CHEMBL3286339` (2014) | PMID:24904961 / 10.1016/j.ejmech.2014.05.051 |
| Sunitinib | `CHEMBL535` | Parent | `CHEMBL3430349` (F) | IC50 (=) | 251.19 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Sunitinib | `CHEMBL535` | Parent | `CHEMBL3430718` (F) | IC50 (=) | 10000.0 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Sunitinib | `CHEMBL535` | Parent | `CHEMBL3430745` (F) | IC50 (=) | 7943.28 (nM) | 1 | `CHEMBL3430320` (2014) | PMID:25087753 / 10.1016/j.vascn.2014.07.002 |
| Sunitinib | `CHEMBL535` | Parent | `CHEMBL4007981` (B) | IC50 (=) | 500.0 (nM) | 1 | `CHEMBL4007390` (2017) | PMID:28038328 / 10.1016/j.ejmech.2016.12.038 |
| Sunitinib | `CHEMBL535` | Parent | `CHEMBL5291828` (F) | AC50 (=) | 581.7 (nM) | 1 | `CHEMBL5291721` (2023) | PMID:37468498 / 10.1038/s41467-023-40064-9 |

**Supplementary Table S2. Exploratory Temporal Signal Persistence (2023Q4-2026Q3, PS Only)**

*All temporal outputs are EXPLORATORY descriptive stability checks.*
| Outcome | Drug | Pooled `a` | Qs IC025>0 | Qs `a<5` | Annual IC025>0 | Annual `a` (23Q4 / 24 / 25 / 26Q1-Q3) |
| --- | --- | ---: | --- | ---: | --- | --- |
| QT/TdP (Broad) | Imatinib | 16 | 0/12 | 12 | 0/4 | 1 / 4 / 7 / 4 |
| QT/TdP (Broad) | Dasatinib | 3 | 0/12 | 12 | 0/4 | 0 / 1 / 1 / 1 |
| QT/TdP (Broad) | Nilotinib | 50 | 8/12 | 8 | 3/4 | 3 / 15 / 14 / 18 |
| QT/TdP (Broad) | Ponatinib | 2 | 0/12 | 12 | 0/4 | 0 / 1 / 1 / 0 |
| QT/TdP (Broad) | Bosutinib | 1 | 0/12 | 12 | 0/4 | 0 / 0 / 1 / 0 |
| QT/TdP (Broad) | Asciminib | 9 | 0/12 | 12 | 0/4 | 1 / 2 / 5 / 1 |
| QT/TdP (Broad) | Sunitinib | 2 | 0/12 | 12 | 0/4 | 1 / 0 / 0 / 1 |
| QT/TdP (Broad) | Axitinib | 0 | 0/12 | 12 | 0/4 | 0 / 0 / 0 / 0 |
| HF/LVD (Broad) | Imatinib | 110 | 6/12 | 3 | 3/4 | 4 / 45 / 32 / 29 |
| HF/LVD (Broad) | Dasatinib | 58 | 1/12 | 6 | 1/4 | 5 / 32 / 11 / 10 |
| HF/LVD (Broad) | Nilotinib | 41 | 2/12 | 10 | 2/4 | 2 / 14 / 17 / 8 |
| HF/LVD (Broad) | Ponatinib | 47 | 3/12 | 7 | 3/4 | 3 / 16 / 19 / 9 |
| HF/LVD (Broad) | Bosutinib | 40 | 2/12 | 10 | 4/4 | 12 / 12 / 10 / 6 |
| HF/LVD (Broad) | Asciminib | 20 | 0/12 | 12 | 0/4 | 3 / 6 / 7 / 4 |
| HF/LVD (Broad) | Sunitinib | 15 | 1/12 | 12 | 0/4 | 3 / 2 / 6 / 4 |
| HF/LVD (Broad) | Axitinib | 21 | 0/12 | 12 | 0/4 | 4 / 8 / 7 / 2 |
| AOE (Broad) | Imatinib | 174 | 5/12 | 0 | 4/4 | 21 / 49 / 54 / 50 |
| AOE (Broad) | Dasatinib | 60 | 0/12 | 5 | 0/4 | 3 / 28 / 18 / 11 |
| AOE (Broad) | Nilotinib | 313 | 12/12 | 0 | 4/4 | 22 / 121 / 99 / 71 |
| AOE (Broad) | Ponatinib | 129 | 8/12 | 0 | 3/4 | 5 / 53 / 52 / 19 |
| AOE (Broad) | Bosutinib | 68 | 6/12 | 4 | 3/4 | 7 / 24 / 21 / 16 |
| AOE (Broad) | Asciminib | 122 | 9/12 | 0 | 4/4 | 9 / 29 / 45 / 39 |
| AOE (Broad) | Sunitinib | 21 | 1/12 | 11 | 0/4 | 2 / 6 / 4 / 9 |
| AOE (Broad) | Axitinib | 80 | 3/12 | 3 | 2/4 | 11 / 30 / 18 / 21 |
| Pleural Effusion | Imatinib | 160 | 11/12 | 1 | 3/4 | 4 / 50 / 63 / 43 |
| Pleural Effusion | Dasatinib | 406 | 12/12 | 0 | 4/4 | 37 / 207 / 86 / 76 |
| Pleural Effusion | Nilotinib | 51 | 7/12 | 7 | 3/4 | 3 / 17 / 16 / 15 |
| Pleural Effusion | Ponatinib | 23 | 3/12 | 11 | 2/4 | 2 / 11 / 9 / 1 |
| Pleural Effusion | Bosutinib | 59 | 11/12 | 5 | 4/4 | 6 / 26 / 15 / 12 |
| Pleural Effusion | Asciminib | 38 | 4/12 | 10 | 3/4 | 3 / 11 / 15 / 9 |
| Pleural Effusion | Sunitinib | 9 | 1/12 | 12 | 0/4 | 2 / 2 / 2 / 3 |
| Pleural Effusion | Axitinib | 7 | 0/12 | 12 | 0/4 | 1 / 4 / 1 / 1 |
| Inguinal Hernia | Imatinib | 6 | 0/12 | 12 | 0/4 | 0 / 2 / 2 / 2 |
| Inguinal Hernia | Dasatinib | 1 | 0/12 | 12 | 0/4 | 0 / 0 / 0 / 1 |
| Inguinal Hernia | Nilotinib | 1 | 0/12 | 12 | 0/4 | 1 / 0 / 0 / 0 |
| Inguinal Hernia | Ponatinib | 1 | 0/12 | 12 | 0/4 | 0 / 1 / 0 / 0 |
| Inguinal Hernia | Bosutinib | 1 | 0/12 | 12 | 0/4 | 0 / 0 / 0 / 1 |
| Inguinal Hernia | Asciminib | 1 | 0/12 | 12 | 0/4 | 0 / 0 / 0 / 1 |
| Inguinal Hernia | Sunitinib | 2 | 0/12 | 12 | 0/4 | 0 / 1 / 0 / 1 |
| Inguinal Hernia | Axitinib | 0 | 0/12 | 12 | 0/4 | 0 / 0 / 0 / 0 |

## S5. Data Lineage and Verification Summary

**Supplementary Table S3. FAERS/AEMS quarterly lineage (version 2.1). Row counts are raw extract rows per file; DELETE rows are the cumulative deletion lists.**

| Quarter | ZIP SHA-256 | DEMO | DRUG | REAC | OUTC | INDI | DELETE |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2023Q4 | 7e6b72848ed670900eaf78d24983c845 f077091f71ffa7b9c310d590faebac62 | 415379 | 1920732 | 1500033 | 327797 | 1115961 | 2940 |
| 2024Q1 | 12a086c473666c2c323c13ae82e0cf33 3ac2c8e63538ec5488054fcad5d5ae18 | 406184 | 1909327 | 1445416 | 295044 | 1186115 | 4530 |
| 2024Q2 | 5d4d58828916a3823ae12c97d64d2849 723d964793e4d1e436d98833f72ff05b | 397119 | 1888937 | 1445044 | 291572 | 1187626 | 5409 |
| 2024Q3 | c13ce123e26e12d1533ebf494e482e7a e697d18b7169b9627f8b576a75111030 | 405513 | 1907293 | 1431718 | 288275 | 1177133 | 4969 |
| 2024Q4 | 3866a1ccc5b08fcbc35c333239efd651 ca08fa861244ac90f73d46ca5b17ab59 | 410849 | 2030938 | 1472750 | 308960 | 1219759 | 4661 |
| 2025Q1 | 51c1dc440733fbbb0b6913b5382ce5b9 a3510642a0c6bfd6239d26aa18346b69 | 400514 | 2008162 | 1432926 | 304027 | 1205861 | 5732 |
| 2025Q2 | e731a72f1c85b79c5d86706d9f8708cc 2f4cef75c0a9caac7c28074da02a9074 | 393130 | 1829056 | 1340666 | 295583 | 1136665 | 6371 |
| 2025Q3 | a02b89ba6bc56e7c8c197f44389f1d3a 816fe1bc2c1374b70a50dacf3d7012c3 | 438512 | 2148451 | 1535133 | 343251 | 1310274 | 4947 |
| 2025Q4 | 1a31e6fdedd7442ffb0cd9d0dc8d2d27 ee738e5ee2da34e629d82e47f8d418b6 | 385288 | 1815349 | 1349105 | 289721 | 1168789 | 4497 |
| 2026Q1 | ed36733361701ed5cf9bf240be4a360a 765126e9ca06b3e5fd3fae7fe2ae5813 | 397224 | 1703210 | 1330675 | 291580 | 1139940 | 6135 |
| 2026Q2 | 90213500721ecaf976ee45d8ad04aa2d bb80861d93c87fef67ccaf515919bf2a | 422459 | 1627225 | 1394751 | 303705 | 1124333 | 4217 |
| 2026Q3 | 8e08c7280389f3b18497646f267c0d1c 74127cc19e0e2922be4808ef700b9d33 | 421404 | 1582986 | 1362203 | 287715 | 1073897 | 4215 |

**Supplementary Table S4. Pytest verification summary (38 tests, 38 passed, 0 failed, 0 skipped).** Passing these tests does not constitute GxP validation.

| Group | Tests | Passed | Failed | Skipped |
| --- | --- | --- | --- | --- |
| Group 1: Provenance, Schema & SHA-256 Integrity | 5 | 5 | 0 | 0 |
| Group 2: Statistical Oracles | 9 | 9 | 0 | 0 |
| Group 3: Determinism & Fail-Closed Handling | 5 | 5 | 0 | 0 |
| Group 4: Control Calibration (LIVE FAERS) | 2 | 2 | 0 | 0 |
| Group 4: Control Calibration (SYNTHETIC) | 2 | 2 | 0 | 0 |
| Group 5: Multi-Quarter Deduplication | 2 | 2 | 0 | 0 |
| Group 6: Structural Integrity & Oracles | 7 | 7 | 0 | 0 |
| Group 7: Triage Rank-Shift & Concordance | 3 | 3 | 0 | 0 |
| Group 8: Controlled Fault Injection | 1 | 1 | 0 | 0 |
| Group 9: Publication Package QA | 2 | 2 | 0 | 0 |

| Test | Group | Status |
| --- | --- | --- |
| test_preflight_report_and_dual_route_separation | Group 1 | Passed |
| test_input_lineage_manifest_completeness | Group 1 | Passed |
| test_raw_archive_and_extracted_files_sha256_integrity | Group 1 | Passed |
| test_processed_parquet_schemas_and_row_counts | Group 1 | Passed |
| test_source_register_csv_valid | Group 1 | Passed |
| test_exact_ror_prr_chi2_against_closed_form_and_scipy | Group 2 | Passed |
| test_noren_2013_shrunk_ic_and_ic025_oracle | Group 2 | Passed |
| test_zero_cell_no_silent_substitution | Group 2 | Passed |
| test_sparse_cell_flag_without_ha_when_nonzero | Group 2 | Passed |
| test_null_independence_table_yields_unity_and_zero_chi2 | Group 2 | Passed |
| test_invalid_counts_fail_closed[args0] | Group 2 | Passed |
| test_invalid_counts_fail_closed[args1] | Group 2 | Passed |
| test_invalid_counts_fail_closed[args2] | Group 2 | Passed |
| test_invalid_counts_fail_closed[args3] | Group 2 | Passed |
| test_disproportionality_is_deterministic_across_repeated_runs | Group 3 | Passed |
| test_tampered_sha256_fails_closed | Group 3 | Passed |
| test_missing_file_sha256_fails_closed | Group 3 | Passed |
| test_missing_required_column_fails_closed | Group 3 | Passed |
| test_nan_and_inf_and_string_counts_fail_closed | Group 3 | Passed |
| test_synthetic_positive_control_signal_detection | Group 4 | Passed |
| test_synthetic_negative_control_null_behavior | Group 4 | Passed |
| test_live_faers_positive_controls_direction_and_integrity | Group 4 | Passed |
| test_live_faers_negative_controls_non_elevation_and_sparsity | Group 4 | Passed |
| test_synthetic_cross_quarter_dedup_and_cumulative_delete | Group 5 | Passed |
| test_live_multi_quarter_dedup_uniqueness | Group 5 | Passed |
| test_kabsch_rmsd_exact_rigid_body_oracle | Group 6 | Passed |
| test_herg_klifs_routing_fails_closed | Group 6 | Passed |
| test_kabsch_shape_mismatch_and_nan_fail_closed | Group 6 | Passed |
| test_structural_files_sha256_and_herg_stoichiometry | Group 6 | Passed |
| test_bondi_clash_no_10a_centroid_clipping | Group 6 | Passed |
| test_route_a_klifs_species_and_pocket_integrity | Group 6 | Passed |
| test_route_b_herg_all_linked_chembl_records | Group 6 | Passed |
| test_exact_permutation_spearman_and_kendall_oracles | Group 7 | Passed |
| test_rank_evaluation_fails_closed_on_nan_or_mismatch | Group 7 | Passed |
| test_triage_artifact_has_no_mean_rank_composite_and_protects_plddt | Group 7 | Passed |
| test_group8_controlled_fault_injection_suite | Group 8 | Passed |
| test_sanitize_redacts_all_four_local_path_formats | Group 9 | Passed |
| test_license_and_zenodo_metadata_present_and_consistent | Group 9 | Passed |
