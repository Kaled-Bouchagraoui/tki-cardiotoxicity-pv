# Structural Substitution of AlphaFold DB v6 Models in Tyrosine Kinase Inhibitor Cardiotoxicity Pharmacovigilance: A 12-Quarter FDA AEMS/FAERS Disproportionality and Audit Study

**Author:** Kaled Bouchagraoui  
**Running Head:** AlphaFold DB v6 Structural Substitution in TKI Cardiotoxicity Pharmacovigilance  
**Affiliation:** Independent Researcher  
**ORCID:** https://orcid.org/0009-0002-0808-5929  
**Corresponding Author:** kaledbouchagraoui7@gmail.com  
**Funding:** This research received no specific grant from any public, commercial, or not-for-profit funding agency.  
**Competing Interests:** The author declares no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

## Abstract

**Background:** Spontaneous-reporting pharmacovigilance detects post-marketing cardiotoxicity signals for tyrosine kinase inhibitors (TKIs), while structural bioinformatics is increasingly used for mechanistic triage.
**Objectives:** Evaluate whether substituting AlphaFold DB v6 (AFDB v6) predictions for experimental PDB/KLIFS structures alters TKI cardiotoxicity triage, and quantify failure modes caught by a GxP-aligned Python verification harness.
**Methods:** We analyzed 12 FDA FAERS/AEMS quarters (2023Q4-2026Q3; 4,224,973 deduplicated cases) across 8 TKIs and 3 cardiac domains using the Bayesian Information Component lower bound (IC025). Route A compared KLIFS 85-residue pocket alignment (primary) and whole-domain alignment (sensitivity) against AFDB v6 for ABL1 and KDR. Route B isolated hERG/KCNH2 from KLIFS and paired oligomeric stoichiometry checks with 33 ChEMBL hERG records. A controlled fault-injection suite tested 8 seeded faults in mitigated and unmitigated modes.
**Results:** Primary-suspect broad-term analyses detected expected signals (nilotinib QT/TdP IC025=2.90; ponatinib arterial occlusive IC025=1.65; dasatinib pleural effusion IC025=4.85). In Route A, static monomeric AFDB v6's apo-like/DFG-in conformation clashed heavily with DFG-out Type II inhibitors (54.0 vs. 3.67 mean clashes; 14.73× raw, 11.13× atom-normalized), attenuating normalized ABL1 rank concordance (Kendall τb=0.60, exact p=0.13611) relative to raw clashes (τb=0.9661, p=0.00556) and whole-domain sensitivity (τb=1.00, p=0.00278). Monomeric AFDB v6 could not represent homotetrameric hERG pore geometry. The 8 seeded faults distorted downstream estimates when unmitigated, whereas the harness detected 8/8 with 0/8 false positives.
**Conclusions:** Static monomeric AFDB v6 predictions introduce conformational and oligomeric boundary errors that alter structural triage, while automated verification gates prevented silent numerical distortion across tested failure modes.

## Key Points

- Replacing experimental PDB/KLIFS kinase pockets with static monomeric AlphaFold DB v6 models raised rigid-body clashes for DFG-out Type II ABL1 inhibitors by 14.73× raw (11.13× per ligand heavy atom), shifting normalized triage rankings (Kendall τb = 0.60, exact p = 0.13611).
- Monomeric AlphaFold DB v6 lacked the four-chain hERG pore cavity needed for opposing channel distances, and restricting arterial occlusive analyses to chronic myeloid leukemia reports attenuated asciminib reporting odds ratios from 4.02 to 1.13.
- Automated verification caught all 8 seeded pipeline faults with 0 false positives alongside real download corruptions and a 10.0 Å cutoff defect; this prototype is not regulatory GxP validation, and spontaneous reports do not establish causality.

---

## Introduction

Small-molecule tyrosine kinase inhibitors (TKIs) targeting BCR-ABL1 and VEGFR2/KDR carry distinct cardiovascular risk profiles, including QT interval prolongation, heart failure, and arterial occlusive events [1]. Spontaneous reporting systems such as the US FDA Adverse Event Reporting System (FAERS), transitioned to FDA Adverse Event Monitoring System (AEMS) branding on March 11, 2026, support post-marketing disproportionality screening but cannot establish causality, clinical incidence, or true relative risk.

Predicted protein structures from the AlphaFold Protein Structure Database (AFDB) v6 extend three-dimensional coverage beyond experimental X-ray and cryo-EM repositories [2, 3]. Two structural failure modes arise when static AFDB v6 models replace experimental references for small-molecule cardiotoxicity triage. First, protein kinases adopt multiple activation-loop states (`DFG=in`, `out-like`, `out`), so a single predicted conformation misrepresents Type II inhibitors bound to `DFG=out` pockets. Second, hERG (`KCNH2`), the primary QT-prolongation off-target, is a homotetrameric potassium ion channel excluded from kinase pocket databases such as KLIFS [4, 5]. Standard AFDB v6 entries distribute monomeric chains lacking the inter-subunit pore cavity.

This study follows `PROTOCOL.md` v2.1 (audit-reconciled addendum to v2.0.1) across three independent components: (1) a 12-quarter FDA AEMS/FAERS disproportionality analysis of eight TKIs with exploratory temporal stability, (2) dual-route 3D structural substitution testing separating KLIFS-eligible kinases from non-kinase hERG, and (3) a Python verification harness with independent Phase 1–6 auditing. This software is a research prototype and is not GxP-validated, GxP-certified, or GxP-compliant.

---

## Methods

### Study Design, Data Source, Deduplication, and Independent SQL Audit

This retrospective observational study followed READUS-PV reporting guidelines [6, 7] and analyzed 12 consecutive public FDA AEMS/FAERS quarterly ASCII extracts (`2023Q4`–`2026Q3`) [8], spanning the March 11, 2026 AEMS transition. Sequential downloads used `Accept-Encoding: identity` and byte-range continuation (`curl.exe -C -`) to prevent gzip/range stream corruption documented during Milestone 1 (`D009`). Every archive passed `zipfile.testzip()` CRC checks and SHA-256 hashing before streaming conversion from `$`-delimited ASCII to ZSTD Parquet via PyArrow (`quote_char=False`, `escape_char=False`). An automated schema-drift audit compared columns across all 12 quarters for `DEMO`, `DRUG`, `REAC`, `OUTC`, and `INDI`.

Headerless quarterly `DELETE` files were unioned into a cumulative distinct `caseid` table (`deleted_all.parquet`), removing matching `caseid`s globally. Remaining `DEMO` rows were deduplicated by `caseid` in DuckDB, retaining row 1 ordered by `TRY_CAST(caseversion AS BIGINT) DESC`, `fda_dt DESC`, `TRY_CAST(primaryid AS BIGINT) DESC`, and `source_quarter DESC`. Child tables (`DRUG`, `REAC`, `OUTC`, `INDI`) joined retained cases on the composite key `(primaryid, source_quarter)`. An independent audit script (`scripts/audit_phase2_data.py`, importing no pipeline modules) reproduced deduplication, collision counts, and all 480 stratum rows from raw quarterly Parquet files.

### Cohort, Outcome Definitions, Statistics, and Exploratory Temporal Analysis

Eight FDA-approved oral TKIs formed the cohort: six BCR-ABL1 inhibitors (`imatinib`, `dasatinib`, `nilotinib`, `ponatinib`, `bosutinib`, `asciminib`) and two VEGFR2/KDR inhibitors (`sunitinib`, `axitinib`). Identifiers (RxNorm CUIs, PubChem CIDs, parent ChEMBL IDs, and openFDA labels) were verified live. Matching inspected `DRUG.prod_ai` first (trimmed, uppercased) with `DRUG.drugname` fallback only when `prod_ai` was blank.

Outcomes used investigator-curated MedDRA Preferred Term (PT) lists verified against `REAC.pt`. These are not validated Standardised MedDRA Queries (SMQs) [9], and no proprietary MedDRA dictionary is redistributed:
- **QT prolongation / TdP (primary):** broad (4 PTs) vs. narrow (2 PTs: `Electrocardiogram QT prolonged`, `Torsade de pointes`).
- **Heart failure / LVD (secondary):** broad (14 PTs) vs. narrow (4 PTs).
- **Arterial occlusive / ischemic (secondary):** broad (22 PTs) vs. narrow (5 PTs).
- **Positive benchmark:** `Pleural effusion` for dasatinib.
- **Negative controls:** `Hallux valgus` was retired after yielding `0` cases across `421,401` reports in `2026Q3` (`D018`). Primary negative controls were `Inguinal hernia`, `Appendicitis`, and `Carpal tunnel syndrome`, with `Umbilical hernia` and `Lipoma` as exploratory diagnostics.

Case-level 2×2 tables yielded Reporting Odds Ratio (ROR) with 95% Wald CI [10], Proportional Reporting Ratio (PRR) with Pearson χ² (1 df) [11], and WHO-UMC shrunk Information Component (IC, IC025, IC975) [12, 13], cross-checked against exact `Gamma(a+0.5, rate=E+0.5)` 2.5th percentiles. Zero-cell tables kept `None` for unadjusted ROR/PRR and segregated Haldane-Anscombe (`+0.5`) values into separate flagged columns. Seven strata were executed: full-database `PS`, full-database `PS+SS`, all-8 TKI, CML 6-TKI, RCC 2-TKI, CML `INDI`-restricted, and RCC `INDI`-restricted. The statistical unit was the unique `(drug, outcome_domain)` pair within one stratum; repeated pairs across strata or structures were never pooled as independent.

An independent audit (`scripts/audit_phase4_5_bio_stats.py`) recomputed all 480 rows, evaluated descriptive Benjamini-Hochberg FDR and Bonferroni sensitivities on Pearson χ² p-values across `m=24`, `48`, `96`, and `466` valid tests, and flagged sparse cells (`a<5`, `E<5`, Wald CI width ratio `>10`). An exploratory temporal analysis (`scripts/audit_phase6_temporal.py`) partitioned the `4,224,973` cases by retained `source_quarter` across 12 quarters (`2023Q4`–`2026Q3`) and 4 annual buckets (`2023Q4`, `2024`, `2025`, `2026 Q1–Q3`).

### Dual-Route Structural Analysis, ChEMBL hERG Audit, and Verification Harness

Structure files were SHA-256 hashed (`artifacts/structural_lineage.json`). No arbitrary mean-rank or weighted composite combining FAERS and structural metrics was permitted.

- **Route A (`ABL1`, `KDR`):** `Asciminib` (allosteric myristoyl-pocket STAMP inhibitor, PDB `8SSN`/`5MO4`) was excluded as an allosteric myristoyl-pocket site. Six `ABL1` co-crystals (`1IEP` imatinib, `2GQG` dasatinib, `3CS9` nilotinib, `3OXZ` ponatinib, `3UE4` bosutinib, `4WA9` chain B axitinib) and two `KDR` co-crystals (`4AGD` sunitinib, `4AG8` axitinib) were superposed onto `AF-P00519-F1-model_v6.cif` and `AF-P35968-F1-model_v6.cif` via Kabsch Cα alignment in two modes: (1) whole-domain (`ABL1` `240–500`, `KDR` `830–1170`) and (2) prespecified KLIFS 85-residue pocket mappings retrieved live from KLIFS (`kinase_ID=392` human ABL1, `532` mouse Abl1 for `1IEP`/`3OXZ`, `485` human KDR). All 85 pocket residues matched `100%` between every PDB (including mouse `1IEP`/`3OXZ`) and human AFDB v6 CIFs. Following the Phase 3 audit catch (`STR-06`), `count_bondi_clashes` was corrected to evaluate exact all-receptor distances (`cutoff_from_centroid_A=None`) instead of a `10.0 Å` centroid cutoff. Bondi vdW clashes (d_ij < s × (r_vdW,i + r_vdW,j), `s=0.75` primary; `0.70`, `0.80` sensitivity) were reported as raw clash pairs, normalized pairs per ligand heavy atom, percentage of clashing ligand heavy atoms, and continuous vdW overlap sum/maximum (Å), alongside native-PDB self-checks and cross-PDB baselines. Live KLIFS `DFG` and `αC-helix` annotations were recorded directly alongside the geometric `10.5 Å` `DFG-Phe CZ` to `αC-helix Glu CB` heuristic. Within-route concordance used exact permutation Spearman `ρ` and Kendall `τb` (`k!`) plus per-compound `Δr`. Rigid-body clashes quantify static geometric mismatch only, never binding incompatibility.
- **Route B (`hERG`/`KCNH2`, `Q12809`):** A fail-closed guard (`StructuralRoutingError`) blocked KLIFS routing. Cryo-EM biological assemblies (`5VA1`, `5VA2`, `5VA3`) were expanded via `gemmi.make_assembly` (`C4` symmetry) and compared against monomeric `AF-Q12809-F1-model_v6.cif` (distinct from separately distributed multimer datasets) on pore RMSD (`545–670`), binding residues (`T623`, `S624`, `V625`, `Y652`, `F656`), opposing-subunit distances (`Y652–Y652`, `F656–F656`), and pLDDT/PAE. Live ChEMBL auditing queried `CHEMBL240` across all `standard_type`s, relations, units, and linked parent/salt forms for all 8 TKIs, linking `document_chembl_id` to DOI/PMID/journal/year.

Pytest Groups 1–9 verified provenance/SHA-256/schemas (Group 1), statistical oracles (Group 2), determinism and fail-closed errors (Group 3), control calibration (Group 4), cross-quarter deduplication (Group 5), structural integrity/Kabsch/KLIFS-guard/stoichiometry (Group 6), exact permutation rank oracles and no-composite enforcement (Group 7), seeded fault injection (`FI-01`–`FI-08`, Group 8), and publication package QA/path sanitization (Group 9), mapped to ALCOA+ data integrity [14], Good Machine Learning Practice [15], and CIOMS Working Group XIV principles [16]. Fault-injection scope is audited explicitly in Table 4.

### AI-Assistance Disclosure

An automated coding assistant drafted code, audit scripts, and manuscript prose under human-authored study instructions. Every reported numerical value traces programmatically to executed JSON/CSV artifacts checked by `scripts/audit_manuscript_numbers.py`.

---

## Results

### Data Acquisition, Independent Audit, and Cohort Characteristics

All 12 quarters (`2023Q4`–`2026Q3`) passed CRC, SHA-256, and row-count checks with zero schema drift (`distinct_schemas = 1` across `DEMO`, `DRUG`, `REAC`, `OUTC`, `INDI`). CRC checking recovered corrupted byte-range resumes on `2024Q4` (two restarts), `2025Q2` (one restart), and `2025Q3` (one restart). Global deduplication processed `4,893,575` raw `DEMO` rows, excluded `27,088` rows (`0.55%`) matching `58,402` distinct cumulative deleted `caseid`s (`58,623` raw deleted rows), and removed `641,514` cross-quarter duplicates (`13.11%`), retaining `4,224,973` unique cases (`86.34%`) (Figure 1).

Independent DuckDB SQL reproduced `4,224,973` identically (`total == distinct caseid == distinct primaryid`, `0` retained deleted `caseid`s, `0` symmetric-difference rows vs. stored Parquet, `24/24` checks `PASS`) and matched all `480` `v2.1` rows across all 7 strata with `0` discrepancies. Raw `DEMO` contained `132` `primaryid`s spanning multiple quarters (`0` mapped to multiple `caseid`s) and `123` top-rank ties broken by `source_quarter DESC`; joining on `primaryid` alone would have added `+929` `DRUG`, `+406` `REAC`, `+106` `OUTC`, and `+458` `INDI` rows (`0` core `PS` broad 2×2 diffs). Data-quality checks recorded `0` multi-TKI `PS` overlaps, `2` within-quarter `caseid` duplicates, and `3` salt/combination `prod_ai` strings (`PONATINIB\PONATINIB HYDROCHLORIDE`: `97` `PS` cases; `NILOTINIB HYDROCHLORIDE ANHYDROUS`: `4` `PS`; `SUNITINIB MALEATE`: `1` `PS`; `102` total, `0.43%` of `23,456` all-8 TKI `PS` cases) that were verified and incorporated into `TKI_SYNONYMS_8` in `v2.1` (`artifacts/audit_failure_closure.json`).

Primary suspect (`PS`) `v2.1` cohort counts were: imatinib `6,272` (median age `61.0` yr, IQR `45.0–72.0`; known `INDI` `84.5%`), dasatinib `4,914` (`59.0` yr, `45.0–70.0`; `72.43%`), axitinib `2,750` (`66.0` yr, `59.0–73.0`; `49.05%`), ponatinib `2,252` (`56.0` yr, `42.8–67.0`; `89.83%`), nilotinib `2,177` (`58.0` yr, `46.0–69.0`; `77.63%`), asciminib `2,149` (`63.0` yr, `48.0–74.0`; `65.01%`), bosutinib `1,649` (`68.0` yr, `58.0–76.0`; `64.58%`), and sunitinib `1,293` (`63.0` yr, `54.0–70.0`; `74.01%`) (Table 1).

### Disproportionality, Multiplicity, Sparsity, and Exploratory Temporal Stability

Pooled case totals across `4,224,973` deduplicated reports were: QT/TdP broad `8,507` (narrow `8,027`), heart failure/LVD broad `29,873` (narrow `23,735`), arterial occlusive broad `62,344` (narrow `23,228`), pleural effusion `10,367`, inguinal hernia `1,099`, appendicitis `2,222`, and carpal tunnel syndrome `2,621` (Table 2; Figure 2).

- **QT prolongation / TdP (broad, `PS` full database):** Nilotinib showed `a=50`, ROR `11.71` (`8.84–15.52`), IC `3.37`, IC025 `2.90` (BH-FDR `q<0.05` and Bonferroni `p<0.05`), persisting in narrow 2-PT sensitivity (`a=44`, ROR `10.89`, `8.07–14.69`, IC025 `2.76`) and CML `INDI`-restriction (`a=46`, ROR `15.63`, `9.04–27.02`, IC025 `1.77`; `+33.41%` ROR change). The other seven TKIs had IC025 `≤ 0` (asciminib `a=9`, ROR `2.09`, `1.08–4.02`, IC025 `-0.16`, `E=4.33`; axitinib `a=0`, `E=5.54`).
- **Heart failure / LVD (broad, `PS` full database):** Positive IC025 occurred for bosutinib (`a=40`, ROR `3.49`, `2.55–4.78`, IC025 `1.21`), ponatinib (`a=47`, ROR `3.00`, `2.24–4.00`, IC025 `1.05`), imatinib (`a=110`, ROR `2.51`, `2.08–3.03`, IC025 `0.99`), nilotinib (`a=41`, ROR `2.70`, `1.98–3.68`, IC025 `0.87`), and dasatinib (`a=58`, ROR `1.68`, `1.30–2.18`, IC025 `0.30`).
- **Arterial occlusive / ischemic (broad, `PS` full database):** Strongest signals occurred for nilotinib (`a=313`, ROR `11.26`, `9.99–12.70`, IC025 `3.08`), ponatinib (`a=129`, ROR `4.06`, `3.40–4.85`, IC025 `1.65`), and asciminib (`a=122`, ROR `4.02`, `3.35–4.83`, IC025 `1.63`). Under CML `INDI`-restriction, nilotinib attenuated `-57.89%` yet stayed elevated (`a=244`, ROR `4.74`, `3.99–5.64`, IC025 `1.30`), whereas asciminib attenuated `-71.98%` to null (`a=77`, ROR `1.13`, `0.88–1.44`, IC025 `-0.24`).
- **Controls:** Dasatinib–pleural effusion showed `a=406`, ROR `38.07` (`34.32–42.21`), IC025 `4.85`. Among 24 primary negative-control pairs, `appendicitis` (`0/8`) and `carpal tunnel syndrome` (`0/8`) produced zero IC025 `>0` signals, while `inguinal hernia` yielded `1/8` (`imatinib`: `a=6`, ROR `3.69`, `1.66–8.25`, IC025 `0.19`).
- **Multiplicity and sparsity (`m=24`, `48`, `96`, `466`):** In the `24` core broad cardiac `PS` tests, `15` had raw `p<0.05` (`13` positive), `15` survived BH-FDR `q<0.05` (`13` positive), and `12` survived Bonferroni `p<0.05` (`12` positive; dropping dasatinib, asciminib, and axitinib QT). Across all `480` stratum rows (`m=466` valid χ²), `204` were raw-significant, `164` BH-FDR, and `111` Bonferroni. Sparse counts were frequent: `234/480` (`48.75%`) had `a<5` (`109` zero, `125` `1–4`), `232` had `E<5`, and `114` had Wald CI width ratio `>10`. Within core `24`, `5/24` (`20.83%`) had `a<5` and `3` had CI ratio `>10` (bosutinib QT `50.47`, sunitinib QT `16.03`, ponatinib QT `16.01`).
- **Exploratory temporal stability (`2023Q4`–`2026Q3`):** Exact partition summed to `4,224,973` (`2023Q4`: `338,980`, `2024`: `1,337,545`, `2025`: `1,379,057`, `2026 Q1–Q3`: `1,169,391`). Nilotinib QT/TdP broad showed `IC025>0` in `8/12` quarters and `3/4` annual buckets; nilotinib AOE broad in `12/12` quarters and `4/4` buckets; ponatinib AOE broad in `8/12` and `3/4`; dasatinib pleural effusion in `12/12` and `4/4`; and inguinal hernia in `0/12` and `0/4` for all 8 TKIs (Supplementary Table S2; Figure 5).

### Route A Dual-Mode Alignment, Live KLIFS Annotations, and Cutoff Fix

In `ABL1`, `AF-P00519-F1-model_v6.cif` had domain median pLDDT `95.94` (IQR `6.57`, min `55.5`, `4.98%` `<70`), mean PAE `4.17 Å`, and `DFG-Phe382` to `Glu286` distance `9.61 Å` (`DFG-in-like`). Native experimental complexes all exhibited `0` exact clashes at `s=0.75`.

Pre-audit Milestone 2 clipped clashes in `29` evaluations because 5 ligands exceeded a `10.0 Å` centroid radius (`1IEP` `11.321 Å`, `3UE4` `10.903 Å`, `3OXZ` `10.844 Å`, `3CS9` `10.172 Å`, `2GQG` `10.114 Å`). Removing the cutoff increased exact whole-domain `s=0.75` counts: `1IEP` `45→54`, `3CS9` `43→45`, `3OXZ` `58→66`, `3UE4` `0→1`, `4WA9` `7` (unchanged), `2GQG` `0` (unchanged), and `4AG8` `1→2`. Live KLIFS retrieval populated all 8/8 PDBs, revealing three methodological corrections: `1IEP` and `3OXZ` are *Mus musculus* Abl1 (`P00520`, KLIFS `532`, though 85/85 pocket residues match human `P00519`); `3UE4` (`7.42 Å`) and `4WA9` (`8.15 Å`) are KLIFS `DFG=out-like`/`αC-helix=in` despite the `10.5 Å` heuristic calling them `DFG-in-like`; and KDR `4AGD`/`4AG8` are KLIFS `DFG=out`/`αC-helix=in` despite historical `Type I` labels (Table 3; Figure 3).

Comparing whole-domain exact vs. prespecified KLIFS 85-residue pocket exact alignment at `s=0.75`:
- **Whole-domain exact (`ABL1`):** Type II `DFG=out` mean `55.0` pairs (`1.4352` pairs/heavy atom; `45.28%` atoms; `86.498 Å` overlap sum) vs. Type I mean `2.67` pairs (`0.0926`/atom; `5.69%`; `2.916 Å`), giving raw ratio `20.62×` and normalized ratio `15.50×` (`ρ=1.0`, `p=0.00278`; `τb=1.0`, `p=0.00278`; max `|Δr|=0.0`).
- **KLIFS 85-residue pocket exact (`ABL1`):** DFG-out RMSD dropped `-46.79%` for `1IEP` (`4.980→2.650 Å`) and `-47.46%` for `3CS9` (`5.023→2.639 Å`). Type II mean `54.0` pairs (`1.4082`/atom; `41.76%`; `85.741 Å`) vs. Type I `3.67` pairs (`0.1265`/atom; `9.08%`; `4.466 Å`) attenuated raw ratio to `14.73×` (`-28.60%` vs. whole-domain) and normalized ratio to `11.13×` (`-28.18%`). Stratified by actual KLIFS `DFG` state: `in` (`n=1`, dasatinib) `1.0` pair (`0.0303`/atom), `out-like` (`n=2`, bosutinib/axitinib) `5.0` pairs (`0.1746`/atom), `out` (`n=3`, imatinib/nilotinib/ponatinib) `54.0` pairs (`1.4082`/atom). Raw pocket rank concordance remained high (`ρ=0.9856`, `p=0.00556`; `τb=0.9661`, max `|Δr|=0.5`), whereas normalized clashes/heavy-atom attenuated to `ρ=0.8286` (`p=0.05833`), `τb=0.60` (`p=0.13611`), max `|Δr|=1.0`.
- **`KDR` (`AF-P35968-F1-model_v6.cif`, median pLDDT `83.81`, mean PAE `11.74 Å`, `DFG-in-like` `8.46 Å`):** Both `DFG=out` complexes had minimal exact clashes (`4AGD` sunitinib: `0` pairs; `4AG8` axitinib: `2` pairs whole-domain and pocket; `k=2`, descriptive only, `p=1.0`).

### Route B hERG Oligomeric Boundary and All-Linked ChEMBL Audit

Cryo-EM biological assemblies (`5VA1`, `5VA2`, `5VA3`) expanded to 4 chains (`C4` symmetry), with opposing `Y652–Y652` distances of `16.41`, `15.63`, and `15.90 Å` and `F656–F656` distances of `17.35`, `17.05`, and `17.60 Å`. Single-chain pore RMSD to `AF-Q12809-F1-model_v6.cif` (pore median pLDDT `89.59`, mean PAE `4.99 Å`) was `0.967–1.134 Å`, while opposing pore distances remained undefined in monomer (Figure 4A).

Live all-linked ChEMBL auditing (`CHEMBL240`) retrieved `33` records across `10` documents and `26` assays (Supplementary Table S1). Parent-only exact-nM `IC50` queries captured `5/8` TKIs (nilotinib `450.0 nM`, `n=3`; sunitinib `500.0 nM`, `n=5`; bosutinib `1010.0 nM`, `n=1`; ponatinib `4385.0 nM`, `n=2`; asciminib `26000.0 nM`, `n=1`). Including linked forms added dasatinib (`CHEMBL5416410`, child of `CHEMBL1421`): `8` records including `4` exact-nM `IC50` (`14300.0`, `15848.93`, `50118.72`, `50118.72 nM`; median `32.98 µM`), `1` `AC50` (`27985.9 nM`), and `3` `% Inhibition` (`6%`, `36%`, `77%`), raising exact-IC50 coverage to `6/8` TKIs. Imatinib (`CHEMBL941`) had `2` qualitative records (`IC50`/`Ki`, null numeric value; `"< 50% @ 10 uM"`), and axitinib (`CHEMBL1289926`) had `1` censored `AC50 > 30000.0 nM`.

### Verification Harness, Fault-Injection Scope, and Independent Audit Summary

All 39 pytest tests across Groups 1–9 passed (`0` failed, `0` skipped). Group 8 detected `8/8` seeded faults (recall `1.0`, false negatives `0`, false positives `0/8`). Unmitigated distortions reached `+20.0%` ROR (`FI-02`), `+6.8` ROR (`FI-03`), `-70.59%` ROR (`FI-04`), artifactual Haldane-Anscombe ROR `5976.33` (`FI-06`), and `7.394 Å` RMSD error (`FI-08`) (Table 4; Figure 4B). Audit classification showed `4/8` scenarios (`FI-01`, `FI-05`, `FI-06`, `FI-07`) invoke production unit guards directly, `3/8` (`FI-02`, `FI-03`, `FI-04`) execute DuckDB SQL deduplication, cumulative `DELETE` exclusion, and `role_cod` filtering on deterministic Parquet fixtures, and `1/8` (`FI-08`) invokes the Kabsch residue-correspondence guard (`AlignmentCorrespondenceError`). Across all 6 independent audit phases (`64` checks total), original statuses were `56 PASS`, `8 FAIL`, and `0 NOT VERIFIED`; `references.bib` passed `16/16` live checks, and `docs/source_register.csv` formatting defects (`S12`–`S15`) plus `S17` were repaired in Phase 7 (`artifacts/independent_audit_report.md`).

---

## Discussion

Dual-mode auditing separated two mechanisms behind AFDB v6 clash inflation in `ABL1`. Removing the `10.0 Å` centroid cutoff restored clipped clashes on extended ligands, and shifting from whole-domain to prespecified KLIFS 85-residue pocket alignment reduced DFG-out RMSD by nearly half (`-46.79%` for `1IEP`, `-47.46%` for `3CS9`) while attenuating the Type II/Type I clash ratio from `20.62×` to `14.73×` raw (`15.50×` to `11.13×` normalized per ligand heavy atom). Normalizing by ligand size also weakened within-route concordance from `ρ=0.9856` (`p=0.00556`) to `ρ=0.8286` (`p=0.05833`), showing that raw clash totals partly reflect ligand heavy-atom count (`37–39` atoms for Type II vs. `28–36` for Type I). Actual KLIFS annotations exposed further classification limits: `3UE4` and `4WA9` occupy `DFG=out-like` conformations rather than true `DFG=in`, and both `KDR` structures (`4AGD`, `4AG8`) are `DFG=out` despite ATP/hinge-proximal low clash counts. Static steric clashes reflect rigid-body conformational mismatch only, never binding incompatibility or clinical risk.

In Route B, pore pLDDT `89.59` and single-chain RMSD `0.967–1.134 Å` mask the absent homotetrameric pore. All-linked ChEMBL retrieval also corrected a parent-only omission for dasatinib (`CHEMBL5416410`, median `IC50` `32.98 µM`, ~73-fold less potent than nilotinib `450.0 nM`), aligning weakly with the absence of an elevated QT/TdP signal for dasatinib (`a=3`, `IC025=-3.64`) versus nilotinib (`a=50`, `IC025=2.90`).

Empirical disproportionality results demonstrate why indication restriction, multiplicity checks, and negative controls remain mandatory. Asciminib arterial occlusive reporting attenuated `-71.98%` to null under CML `INDI` restriction (`ROR 4.02 → 1.13`, `IC025 1.63 → -0.24`), consistent with prior-line switching from nilotinib or ponatinib. Imatinib showed a modest `inguinal hernia` signal in pooled data (`a=6`, `ROR=3.69`, `IC025=0.19`), though `0/12` quarters and `0/4` annual buckets reached `IC025>0` in exploratory temporal analysis. Multiple-comparison adjustments provide descriptive sensitivity only because Pearson χ² assumes independent observations and `E≥5`, both violated in sparse spontaneous reports.

Limitations include absence of drug-exposure denominators, reporting biases (under-reporting, notoriety bias, Weber effect), substantial `INDI` missingness (`49.05%` known for axitinib), non-SMQ curated PT lists, mouse species for `1IEP`/`3OXZ`, small `k` in Route A (`k=6` ABL1, `k=2` KDR), rigid-body static modeling, and limited synthetic scope of Group 8 fault tests. Automated tests and independent audits do not constitute regulatory GxP validation.

---

## Declarations

- **Funding:** This research received no specific grant from any public, commercial, or not-for-profit funding agency.
- **Conflicts of Interest:** Kaled Bouchagraoui declares no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.
- **Ethics Approval and Consent to Participate:** Not applicable. This study used exclusively public, de-identified post-marketing spontaneous-reporting data (FDA AEMS/FAERS) and public structural/bioactivity databases; institutional review board approval and informed consent were not required.
- **Author Contributions:** Kaled Bouchagraoui conceived the study, defined the protocol and audit specifications, reviewed all outputs, and approved the final manuscript.
- **Data and Code Availability:** Public sources are FDA AEMS/FAERS quarterly ASCII archives (`https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html`), RCSB PDB, KLIFS, AlphaFold DB v6, ChEMBL, PubChem, RxNorm, and openFDA. Raw binaries and structures are excluded from Git via `.gitignore`; SHA-256 manifests, scripts, tests, audit outputs (`artifacts/independent_audit_results.json`, `artifacts/independent_audit_report.md`, `artifacts/derived_metrics_v2_1.json`), and tables are hosted at `https://github.com/Kaled-Bouchagraoui/tki-cardiotoxicity-pv` and archived for release `v2.1.0` on Zenodo (`https://doi.org/10.5281/zenodo.25560578`; concept DOI `https://doi.org/10.5281/zenodo.25560577`).
- **AI-Assistance Disclosure:** An automated coding assistant drafted code, audit scripts, and manuscript prose under human-authored study instructions. Every reported numerical value traces programmatically to executed JSON/CSV artifacts checked by `scripts/audit_manuscript_numbers.py`.

## References

<!-- REFERENCES:START -->

1. Singh AP, Umbarkar P, Tousif S, Lal H (2020) Cardiotoxicity of the BCR-ABL1 tyrosine kinase inhibitors: Emphasis on ponatinib. International Journal of Cardiology 316:214–221. https://doi.org/10.1016/j.ijcard.2020.05.077

2. Varadi M, Bertoni D, Magana P, Paramval U, Pidruchna I, Radhakrishnan M, Tsenkov M, Nair S, Mirdita M, Yeo J, Kovalevskiy O, Tunyasuvunakool K, Laydon A, Žídek A, Tomlinson H, Hariharan D, Abrahamson J, Green T, Jumper J, Birney E, Steinegger M, Hassabis D, Velankar S (2024) AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. Nucleic Acids Research 52(D1):D368–D375. https://doi.org/10.1093/nar/gkad1011

3. Bohuš L, Svoboda T, Schindler O (2026) Analysis of structural errors in the AlphaFold DB v4 and v6. Journal of Cheminformatics 18(1):217. https://doi.org/10.1186/s13321-026-01285-4

4. Kanev GK, de Graaf C, Westerman BA, de Esch IJP, Kooistra AJ (2021) KLIFS: an overhaul after the first 5 years of supporting kinase research. Nucleic Acids Research 49(D1):D562–D569. https://doi.org/10.1093/nar/gkaa895

5. Wang W, MacKinnon R (2017) Cryo-EM Structure of the Open Human Ether-à-go-go-Related K(+) Channel hERG. Cell 169(3):422–430.e10. https://doi.org/10.1016/j.cell.2017.03.048

6. Fusaroli M, Salvo F, Begaud B, AlShammari TM, Bate A, Battini V, Brueckner A, Candore G, Carnovale C, Crisafulli S, Cutroneo PM, Dolladille C, Drici MD, Faillie JL, Goldman A, Hauben M, Herdeiro MT, Mahaux O, Manlik K, Montastruc F, Noguchi Y, Norén GN, Noseda R, Onakpoya IJ, Pariente A, Poluzzi E, Salem M, Sartori D, Trinh NTH, Tuccori M, van Hunsel F, van Puijenbroek E, Raschi E, Khouri C (2024a) The Reporting of a Disproportionality Analysis for Drug Safety Signal Detection Using Individual Case Safety Reports in PharmacoVigilance (READUS-PV): Development and Statement. Drug Safety 47(6):575–584. https://doi.org/10.1007/s40264-024-01421-9

7. Fusaroli M, Salvo F, Begaud B, AlShammari TM, Bate A, Battini V, Brueckner A, Candore G, Carnovale C, Crisafulli S, Cutroneo PM, Dolladille C, Drici MD, Faillie JL, Goldman A, Hauben M, Herdeiro MT, Mahaux O, Manlik K, Montastruc F, Noguchi Y, Norén GN, Noseda R, Onakpoya IJ, Pariente A, Poluzzi E, Salem M, Sartori D, Trinh NTH, Tuccori M, van Hunsel F, van Puijenbroek E, Raschi E, Khouri C (2024b) The REporting of A Disproportionality Analysis for DrUg Safety Signal Detection Using Individual Case Safety Reports in PharmacoVigilance (READUS-PV): Explanation and Elaboration. Drug Safety 47(6):585–599. https://doi.org/10.1007/s40264-024-01423-7

8. U.S. Food and Drug Administration (2026) FDA Adverse Event Reporting System (FAERS) Quarterly Data Extract Files. https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html. Accessed 2026-12-22; latest complete ASCII extract verified: 2026Q3.

9. Mozzicato P (2007) Standardised MedDRA queries: their role in signal detection. Drug Safety 30(7):617–619. https://doi.org/10.2165/00002018-200730070-00009

10. Rothman KJ, Lanes S, Sacks ST (2004) The reporting odds ratio and its advantages over the proportional reporting ratio. Pharmacoepidemiology and Drug Safety 13(8):519–523. https://doi.org/10.1002/pds.1001

11. Evans SJW, Waller PC, Davis S (2001) Use of proportional reporting ratios (PRRs) for signal generation from spontaneous adverse drug reaction reports. Pharmacoepidemiology and Drug Safety 10(6):483–486. https://doi.org/10.1002/pds.677

12. Bate A, Lindquist M, Edwards IR, Olsson S, Orre R, Lansner A, De Freitas RM (1998) A Bayesian neural network method for adverse drug reaction signal generation. European Journal of Clinical Pharmacology 54(4):315–321. https://doi.org/10.1007/s002280050466

13. Norén GN, Hopstadius J, Bate A (2013) Shrinkage observed-to-expected ratios for robust and transparent large-scale pattern discovery. Statistical Methods in Medical Research 22(1):57–69. https://doi.org/10.1177/0962280211403604

14. U.S. Food and Drug Administration (2018) Data Integrity and Compliance With Drug CGMP: Questions and Answers. https://www.fda.gov/regulatory-information/search-fda-guidance-documents/data-integrity-and-compliance-drug-cgmp-questions-and-answers. Accessed 2026-12-22; HTTP 200 verified.

15. U.S. Food and Drug Administration (2021) Good Machine Learning Practice for Medical Device Development: Guiding Principles. https://www.fda.gov/medical-devices/software-medical-device-samd/good-machine-learning-practice-medical-device-development-guiding-principles. Accessed 2026-12-22; HTTP 200 verified.

16. The Council for International Organizations of Medical Sciences (CIOMS) (2025) Artificial Intelligence in Pharmacovigilance (Report of CIOMS Working Group XIV). CIOMS. https://doi.org/10.56759/cdob6397

<!-- REFERENCES:END -->

## Figure Legends

- **Figure 1.** Study architecture, dual-route structural separation (Route A KLIFS-eligible kinases vs. Route B non-kinase `hERG/KCNH2`), and 12-quarter FDA AEMS/FAERS deduplication flow (`4,893,575` raw `DEMO` rows to `4,224,973` unique cases).
- **Figure 2.** Disproportionality forest plot (`IC` with `IC025`–`IC975` interval) across eight TKIs and three cardiac outcome domains (`PS` vs. `PS+SS`, full deduplicated `2023Q4`–`2026Q3` window).
- **Figure 3.** Route A `ABL1` structural model substitution (`AF-P00519-F1-model_v6.cif` vs. experimental PDBs), comparing whole-domain and KLIFS 85-residue pocket Cα RMSD, Bondi vdW clashes (`s=0.75`) stratified by Type I vs. Type II inhibitors, and rank displacement.
- **Figure 4.** (A) Route B `hERG/KCNH2` homotetrameric cryo-EM (`5VA1`, `5VA2`, `5VA3`) vs. monomeric AFDB v6 stoichiometry gap paired with all-linked ChEMBL `IC50` values. (B) Group 8 unmitigated fault-injection numerical distortion (`FI-01`–`FI-08`).
- **Figure 5.** Exploratory quarterly `IC` with 95% interval (`PS` only, `2023Q4`–`2026Q3`) for nilotinib QT/TdP (broad), ponatinib arterial occlusive (broad), dasatinib pleural effusion (positive benchmark), and imatinib inguinal hernia (negative control); open circles and dotted bars denote sparse quarters (`a < 5`).
