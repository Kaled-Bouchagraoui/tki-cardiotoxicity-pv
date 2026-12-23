# Structural Substitution of AlphaFold DB v6 Models in Tyrosine Kinase Inhibitor Cardiotoxicity Pharmacovigilance: A 12-Quarter FDA AEMS/FAERS Disproportionality and Fault-Injection Study

## Abstract

**Background:** Post-marketing pharmacovigilance detects adverse-event reporting disproportionality, yet structural models are increasingly added to triage drug-safety signals. Substituting static monomeric AlphaFold Protein Structure Database (AFDB) v6 predictions for experimental crystal or cryo-EM structures may introduce conformational or oligomeric errors masked by high local confidence scores (pLDDT).

**Objectives:** To evaluate whether replacing experimental PDB/KLIFS kinase pockets (Route A: ABL1, KDR) and cryo-EM homotetrameric hERG/KCNH2 channels (Route B) with AFDB v6 models alters structural concordance and ligand-transplantation clash profiles across eight tyrosine kinase inhibitors (TKIs), paired with 12-quarter FDA AEMS/FAERS disproportionality analysis and a controlled fault-injection verification harness.

**Methods:** Twelve consecutive FDA AEMS/FAERS quarterly ASCII extracts (`2023Q4`–`2026Q3`) were verified with SHA-256 and CRC checks, audited for schema drift across the March 11, 2026 AEMS transition, and globally deduplicated in DuckDB. Disproportionality (ROR, PRR, Pearson χ², Norén shrunk IC/IC025) was estimated for imatinib, dasatinib, nilotinib, ponatinib, bosutinib, asciminib, sunitinib, and axitinib across curated non-SMQ MedDRA Preferred Term (PT) groupings for QT prolongation/Torsade de Pointes (TdP), heart failure/left ventricular dysfunction (LVD), and arterial occlusive events, plus positive and negative controls. Route A performed Kabsch superposition and rigid-body ligand transplantation with Bondi van der Waals clash evaluation (`s=0.75` primary; `0.70`, `0.80` sensitivity) against cross-PDB baselines. Route B excluded hERG from KLIFS and compared cryo-EM biological assemblies (`5VA1`, `5VA2`, `5VA3`) against monomeric `AF-Q12809-F1-model_v6.cif`, anchored with ChEMBL hERG IC50 records. Pharmacovigilance and structural dimensions remained independent with no composite score. Pytest Groups 1–8 verified integrity, mathematical oracles, determinism, control calibration, and eight seeded fault-injection scenarios (`FI-01`–`FI-08`).

**Results:** Global deduplication reduced `4,893,575` raw `DEMO` rows (`27,088` deleted; `641,514` duplicates) to `4,224,973` unique cases with zero schema drift across all 12 quarters. For QT/TdP (`PS`, full database, `8,507` cases), nilotinib showed the sole elevated lower bound (`a=50`, ROR `11.74`, 95% CI `8.86–15.55`, IC025 `2.90`), concordant with its ChEMBL hERG median IC50 (`450.0 nM`) and CML indication-restricted comparator (ROR `15.59`, IC025 `1.77`). For arterial occlusive events (`62,344` cases), nilotinib (`a=313`, ROR `11.29`, IC025 `3.08`), asciminib (`a=122`, ROR `4.02`, IC025 `1.63`), and ponatinib (`a=120`, ROR `3.94`, IC025 `1.60`) exceeded null; asciminib attenuated to null under CML indication restriction (`a=77`, ROR `1.14`, IC025 `-0.22`). In Route A ABL1 (`k=6`), AFDB v6 (`pLDDT` median `95.94`, mean PAE `4.17 Å`) retained high rank concordance with cross-PDB experimental clash baselines (Spearman `ρ=0.9856`, exact permutation `p=0.00556`; Kendall `τ_b=0.9661`), yet inflated rigid-body clashes for Type II DFG-out inhibitors (mean `48.67` pairs; imatinib `45`, nilotinib `43`, ponatinib `58`) relative to Type I DFG-in inhibitors (mean `2.33` pairs; dasatinib `0`, bosutinib `0`, axitinib `7`). In Route B, cryo-EM assemblies contained 4 pore chains (`Y652–Y652` opposing `15.63–16.41 Å`; `F656–F656` `17.05–17.60 Å`), whereas AFDB v6 provided 1 monomeric chain (`undefined_in_monomer`). All 32 pytest tests passed; Group 8 detected `8/8` seeded faults (false negatives `0`, false positives `0/8`), preventing unmitigated distortions up to `+50.0%` ROR (`FI-02`), `-39.37%` ROR (`FI-04`), artifactual Haldane-Anscombe ROR `5976.33` (`FI-06`), and `7.394 Å` RMSD error (`FI-08`).

**Conclusions:** Static AFDB v6 kinase models preserve within-route clash ranking against mismatched experimental pockets yet generate severe absolute clashes for Type II DFG-out inhibitors despite high pLDDT. Standard AFDB v6 hERG monomers lack the homotetrameric pore required for channel drug-block modeling. Separating structural evidence from spontaneous-reporting metrics and applying automated verification gates prevents silent methodological errors.

---

## Introduction

Small-molecule tyrosine kinase inhibitors (TKIs) targeting BCR-ABL1 and VEGFR2/KDR carry heterogeneous cardiovascular risk profiles, including QT interval prolongation, heart failure, and arterial occlusive events (Singh et al., 2020). Spontaneous reporting systems such as the US FDA Adverse Event Reporting System (FAERS)—transitioned to FDA Adverse Event Monitoring System (AEMS) branding on March 11, 2026—provide scalable post-marketing disproportionality screening but cannot distinguish true pharmacological signals from confounding, channeling, or stimulated reporting.

Predicted protein structures from the AlphaFold Protein Structure Database (AFDB) v6 extend three-dimensional coverage beyond experimental X-ray and cryo-EM repositories (Varadi et al., 2024; Bohuš et al., 2026). Two biological failure modes arise when static AFDB v6 models replace experimental references for small-molecule cardiotoxicity triage (distinct from kinase–substrate phosphorylation resources). First, protein kinases adopt multiple activation-loop states (DFG-in vs. DFG-out); a single predicted pocket conformation can misrepresent Type II inhibitors that stabilize the DFG-out cavity. Second, the primary QT-prolongation off-target, hERG (`KCNH2`), is a homotetrameric potassium ion channel excluded from kinase pocket databases such as KLIFS (Kanev et al., 2021; Wang and MacKinnon, 2017). Standard AFDB v6 entries distribute monomeric chains that do not form the tetrameric pore cavity.

This study integrates three components under a prespecified protocol (`PROTOCOL.md` v2.0.1): (1) a 12-quarter FDA AEMS/FAERS disproportionality analysis of eight TKIs, (2) dual-route 3D structural substitution testing separating KLIFS-eligible kinases from non-kinase hERG, and (3) a lightweight GxP-aligned Python verification harness with controlled fault injection. The software is a research prototype and is not GxP-validated, GxP-certified, or GxP-compliant.

---

## Methods

### Study Design, Data Source, and Schema-Drift Audit

This retrospective observational study used 12 consecutive public FDA AEMS/FAERS quarterly ASCII extracts from `2023Q4` through `2026Q3`. Downloads used sequential HTTP requests with `Accept-Encoding: identity` and byte-range continuation (`curl.exe -C -`) to prevent gzip/range stream corruption documented during Milestone 1 (`D009`). Each archive underwent `zipfile.testzip()` CRC verification and SHA-256 hashing before streaming conversion from `$`-delimited ASCII to ZSTD-compressed Parquet using PyArrow (`quote_char=False`, `escape_char=False`), reconciling every Parquet table row count against raw line counts. Headerless quarterly `DELETE` files were parsed with explicit blank-line and numeric `caseid` validation.

An automated schema-drift audit compared column names and counts across all 12 quarters for `DEMO`, `DRUG`, `REAC`, `OUTC`, and `INDI` before cross-quarter pooling, spanning the March 11, 2026 FDA AEMS launch.

### Global Deduplication and Drug Normalization

Quarterly `DELETE` files were unioned into a cumulative distinct `caseid` table (`deleted_all.parquet`). All matching `caseid`s were removed from the pooled `DEMO` union. Remaining cases were deduplicated globally by `caseid` in DuckDB, retaining row 1 ordered by `TRY_CAST(caseversion AS BIGINT) DESC`, `fda_dt DESC`, `TRY_CAST(primaryid AS BIGINT) DESC`, and `source_quarter DESC`.

Eight FDA-approved oral TKIs formed the pharmacovigilance cohort: six BCR-ABL1 inhibitors (`imatinib`, `dasatinib`, `nilotinib`, `ponatinib`, `bosutinib`, `asciminib`) and two VEGFR2/KDR inhibitors (`sunitinib`, `axitinib`). Identifiers (RxNorm CUIs, PubChem CIDs, canonical parent ChEMBL IDs, and openFDA labels) were verified live via public APIs. Drug strings matched `DRUG.prod_ai` first (trimmed, uppercased) with `DRUG.drugname` fallback only when `prod_ai` was blank.

### Outcome Definitions, Controls, and Statistical Analysis

Outcomes used investigator-curated MedDRA Preferred Term (PT) strings verified directly against `REAC.pt` values. They are not proprietary Standardised MedDRA Queries (SMQs) (Mozzicato, 2007), and no proprietary MedDRA dictionary is redistributed. Both broad and narrow sets were evaluated:
- **QT prolongation / TdP (primary):** broad (4 PTs) vs. narrow (2 PTs: `Electrocardiogram QT prolonged`, `Torsade de pointes`).
- **Heart failure / LVD (secondary):** broad (14 PTs) vs. narrow (4 PTs).
- **Arterial occlusive / ischemic (secondary):** broad (22 PTs) vs. narrow (5 PTs).
- **Positive benchmark:** `Pleural effusion` for dasatinib.
- **Negative controls:** `Hallux valgus` was retired after yielding `0` cases across all `421,401` reports in `2026Q3` (`D018`). Primary negative controls were `Inguinal hernia`, `Appendicitis`, and `Carpal tunnel syndrome`, with `Umbilical hernia` and `Lipoma` kept as exploratory diagnostics.

Case-level 2×2 contingency tables generated Reporting Odds Ratio (ROR) with 95% Wald CI (Rothman et al., 2004), Proportional Reporting Ratio (PRR) with Pearson χ² (1 df) (Evans et al., 2001), and WHO-UMC shrunk Information Component (IC, IC025, IC975) (Norén et al., 2013), cross-checked against the exact `Gamma(a+0.5, rate=E+0.5)` 2.5th percentile. Zero-cell tables retained `None` for unadjusted ROR/PRR and segregated Haldane-Anscombe (`+0.5`) estimates into separate flagged columns. Seven prespecified strata were executed: full-database `PS`, full-database `PS+SS`, all-8 TKI comparator, CML 6-TKI comparator, RCC 2-TKI comparator, CML `INDI`-restricted, and RCC `INDI`-restricted.

The statistical unit was the unique `(drug, outcome_domain)` pair within one stratum. Repeated pairs across strata, outcomes, or PDB structures were never pooled as independent.

### Dual-Route Structural Analysis and Independent Concordance

Structure files were downloaded and SHA-256 hashed (`artifacts/structural_lineage.json`). No arbitrary mean-rank or weighted composite combining FAERS and structural metrics was constructed.

- **Route A (`ABL1` `P00519`, KLIFS `392`; `KDR` `P35968`, KLIFS `485`):** `Asciminib` (allosteric myristoyl-pocket STAMP inhibitor, PDB `8SSN`/`5MO4`) was excluded as `structurally_ineligible_allosteric_site`. Six `ABL1` co-crystals (Type II: `1IEP` imatinib, `3CS9` nilotinib, `3OXZ` ponatinib; Type I: `2GQG` dasatinib, `3UE4` bosutinib, `4WA9` axitinib) and two `KDR` co-crystals (`4AGD` sunitinib, `4AG8` axitinib) were superposed onto `AF-P00519-F1-model_v6.cif` and `AF-P35968-F1-model_v6.cif` using Kabsch alignment over shared kinase-domain Cα atoms. Co-crystallized ligand heavy atoms were rigidly transplanted using the same rotation and translation. Steric clashes satisfied $d_{ij} < s \times (r_{\text{vdW},i} + r_{\text{vdW},j})$ using Bondi radii at `s=0.75` (primary) and `0.70`, `0.80` (sensitivity), split by all-heavy-atom vs. backbone-only, alongside native-PDB self-checks and cross-PDB experimental baselines. Rigid-body clashes quantify static geometric mismatch only, not binding incompatibility. DFG-in/out geometry used `DFG-Phe CZ` to `αC-helix Glu CB` distance (`ABL1` `Phe382`/`Glu286`; `KDR` `Phe1047`/`Glu885`), empirically calibrated against KLIFS annotations (`<10.5 Å` DFG-in; `≥10.5 Å` DFG-out). Within-route concordance between cross-PDB mean clashes and AFDB v6 clashes used Spearman `ρ`, Kendall `τ_b`, and exact permutation p-values (`k!`) plus per-compound rank displacement (`Δr`).
- **Route B (`hERG`/`KCNH2`, `Q12809`):** A fail-closed guard (`StructuralRoutingError`) blocked KLIFS routing. Cryo-EM biological assemblies (`5VA1`, `5VA2`, `5VA3`) were expanded via `gemmi.make_assembly` (`C4` symmetry) and compared against monomeric `AF-Q12809-F1-model_v6.cif` (standard AFDB v6 monomer, explicitly distinct from separately distributed multimer datasets). Single-chain pore RMSD (`545–670`), canonical drug-binding residues (`T623`, `S624`, `V625`, `Y652`, `F656`), opposing-subunit distances (`Y652–Y652`, `F656–F656`), pLDDT/PAE confidence, and ChEMBL exact-relation (`=`, `nM`) hERG IC50 anchors were recorded.

### Verification Harness and AI Disclosure

Pytest Groups 1–8 tested provenance/SHA-256/schemas (Group 1), statistical oracles (Group 2), determinism and fail-closed errors (Group 3), synthetic and live control calibration (Group 4), cross-quarter deduplication (Group 5), structural integrity/Kabsch/KLIFS-guard/stoichiometry (Group 6), exact permutation rank oracles and no-composite enforcement (Group 7), and controlled fault injection (`FI-01`–`FI-08`, Group 8) run in both mitigated detection mode and sandboxed unmitigated distortion mode. AI-assisted coding and manuscript drafting were performed with an automated coding assistant under human-authored study instructions; all numerical results derive solely from executed Python scripts audited by `scripts/audit_manuscript_numbers.py`.

---

## Results

### Data Acquisition, Deduplication, and Cohort Characteristics

All 12 quarters (`2023Q4`–`2026Q3`) passed CRC, SHA-256, and row-count checks with zero schema drift (`distinct_schemas = 1` across `DEMO`, `DRUG`, `REAC`, `OUTC`, and `INDI`). Automated CRC checking detected and recovered corrupted byte-range resumes on `2024Q4` (two restarts), `2025Q2` (one restart), and `2025Q3` (one restart). Global deduplication processed `4,893,575` raw `DEMO` rows, excluded `27,088` rows matching `58,402` cumulative deleted `caseid`s, and removed `641,514` cross-quarter duplicates, leaving `4,224,973` unique cases (Figure 1).

Primary suspect (`PS`) cohort counts were: imatinib `6,272` (median age `61.0` yr, IQR `45.0–72.0`; known `INDI` `84.5%`), dasatinib `4,914` (`59.0` yr, `45.0–70.0`; `72.43%`), axitinib `2,750` (`66.0` yr, `59.0–73.0`; `49.05%`), nilotinib `2,173` (`58.0` yr, `46.0–69.0`; `77.59%`), ponatinib `2,155` (`56.0` yr, `42.2–67.0`; `90.12%`), asciminib `2,149` (`63.0` yr, `48.0–74.0`; `65.01%`), bosutinib `1,649` (`68.0` yr, `58.0–76.0`; `64.58%`), and sunitinib `1,292` (`63.0` yr, `54.0–70.0`; `74.07%`) (Table 1).

### Disproportionality Signals and Sensitivity Analyses

Pooled case totals across `4,224,973` deduplicated reports were: QT/TdP broad `8,507` (narrow `8,027`), heart failure/LVD broad `29,873` (narrow `23,735`), arterial occlusive broad `62,344` (narrow `23,228`), pleural effusion `10,367`, inguinal hernia `1,099`, appendicitis `2,222`, and carpal tunnel syndrome `2,621` (Table 2; Figure 2).

- **QT prolongation / TdP (broad, `PS` full database):** Nilotinib showed `a=50`, ROR `11.74` (`8.86–15.55`), IC `3.37`, IC025 `2.90`. Narrow 2-PT sensitivity remained similar (`a=44`, ROR `10.91`, `8.09–14.72`, IC025 `2.76`). In the CML `INDI`-restricted subset, nilotinib retained `a=46`, ROR `15.59` (`9.02–26.96`), IC025 `1.77`. The other seven TKIs had IC025 `<= 0` (asciminib `a=9`, ROR `2.09`, `1.08–4.02`, IC025 `-0.16`; axitinib `a=0`).
- **Heart failure / LVD (broad, `PS` full database):** Positive IC025 occurred for bosutinib (`a=40`, ROR `3.49`, `2.55–4.78`, IC025 `1.21`), ponatinib (`a=44`, ROR `2.93`, `2.17–3.95`, IC025 `1.00`), imatinib (`a=110`, ROR `2.51`, `2.08–3.03`, IC025 `0.99`), nilotinib (`a=41`, ROR `2.70`, `1.98–3.68`, IC025 `0.87`), and dasatinib (`a=58`, ROR `1.68`, `1.30–2.18`, IC025 `0.30`).
- **Arterial occlusive / ischemic (broad, `PS` full database):** Strongest signals occurred for nilotinib (`a=313`, ROR `11.29`, `10.01–12.73`, IC025 `3.08`), asciminib (`a=122`, ROR `4.02`, `3.35–4.83`, IC025 `1.63`), and ponatinib (`a=120`, ROR `3.94`, `3.28–4.74`, IC025 `1.60`). Under CML `INDI`-restriction, nilotinib remained elevated (`a=244`, ROR `4.85`, `4.07–5.77`, IC025 `1.31`), whereas asciminib attenuated to null (`a=77`, ROR `1.14`, `0.89–1.46`, IC025 `-0.22`).
- **Positive and negative controls:** Dasatinib–pleural effusion showed `a=406`, ROR `38.07` (`34.32–42.21`), IC025 `4.85`. Across the 24 primary negative-control pairs, `appendicitis` (`0/8`) and `carpal tunnel syndrome` (`0/8`) yielded zero elevated IC025 signals, whereas `inguinal hernia` yielded `1/8` (`imatinib`: `a=6`, ROR `3.69`, `1.66–8.25`, IC025 `0.19`).

### Route A Kinase Pocket Comparison and Ligand Transplantation

In `ABL1`, `AF-P00519-F1-model_v6.cif` had domain median pLDDT `95.94` (IQR `6.57`, min `55.5`, `4.98%` `<70`), mean PAE `4.17 Å`, and `DFG-Phe382` to `Glu286` distance `9.61 Å` (`DFG-in_like`). Native experimental complexes all exhibited `0` clashes at `s=0.75`. Rigid-body transplantation into `AF-P00519-F1-model_v6.cif` produced markedly higher clashes for Type II DFG-out complexes (`imatinib` `1IEP`: `45` pairs, RMSD `4.980 Å`; `nilotinib` `3CS9`: `43` pairs, RMSD `5.023 Å`; `ponatinib` `3OXZ`: `58` pairs, RMSD `2.512 Å`; mean `48.67` pairs) than for Type I DFG-in complexes (`dasatinib` `2GQG`: `0` pairs, RMSD `1.647 Å`; `bosutinib` `3UE4`: `0` pairs, RMSD `1.421 Å`; `axitinib` `4WA9`: `7` pairs, RMSD `1.673 Å`; mean `2.33` pairs) (Table 3; Figure 3). Within-route clash rank concordance between cross-PDB experimental baselines and AFDB v6 remained high (`k=6`, `720` exact permutations): Spearman `ρ=0.9856` (`p=0.00556`), Kendall `τ_b=0.9661` (`p=0.00556`), max `|Δr|=0.5`.

In `KDR` (`AF-P35968-F1-model_v6.cif`, median pLDDT `83.81`, mean PAE `11.74 Å`, `DFG-in_like` `8.46 Å`), both eligible Type I co-crystals showed minimal AFDB v6 clashes (`sunitinib` `4AGD`: `0` pairs, RMSD `1.465 Å`; `axitinib` `4AG8`: `1` pair, RMSD `1.445 Å`; `k=2`, underpowered for rank inference).

### Route B hERG/KCNH2 Oligomeric Boundary Condition

Cryo-EM biological assemblies (`5VA1`, `5VA2`, `5VA3`) each expanded to 4 pore-forming chains via `C4` symmetry, with opposing `Y652–Y652` distances of `16.41`, `15.63`, and `15.90 Å` and `F656–F656` distances of `17.35`, `17.05`, and `17.60 Å`. Single-chain pore RMSD to `AF-Q12809-F1-model_v6.cif` (pore median pLDDT `89.59`, mean PAE `4.99 Å`) was `0.967–1.134 Å`, yet opposing inter-subunit pore distances were `undefined_in_monomer` because AFDB v6 contains 1 chain only (Figure 4A). ChEMBL exact-relation (`=`, `nM`) hERG IC50 records existed for 5 of 8 TKIs: nilotinib `450.0 nM` (`n=3`), sunitinib `500.0 nM` (`n=5`), bosutinib `1010.0 nM` (`n=1`), ponatinib `4385.0 nM` (`n=2`), and asciminib `26000.0 nM` (`n=1`).

### Verification Harness and Controlled Fault Injection

All 32 pytest tests across Groups 1–8 passed (`21.25 s`, `0` failed, `0` skipped, `0` errors). Group 8 detected `8/8` seeded faults (recall `1.0`, false negatives `0`, false positives `0/8` on clean runs). When unmitigated in the sandbox, seeded faults produced substantial distortion: `+50.0%` ROR (`FI-02`, 5 duplicated target-event cases), `+0.9778` ROR (`FI-03`, 2 omitted `DELETE` cases), `-39.37%` ROR (`FI-04`, 50 concomitant rows misclassified as `PS`), artifactual Haldane-Anscombe ROR `5976.33` on a double-zero cell (`FI-06`), and `7.394 Å` RMSD jump (`FI-08`, permuted atom correspondence) (Table 4; Figure 4B).

---

## Discussion

Substituting monomeric AFDB v6 models for experimental PDB/KLIFS kinase complexes produced two distinct effects in `ABL1`. First, absolute steric clashes increased 20.9-fold for Type II DFG-out inhibitors (mean `48.67` pairs) versus Type I DFG-in inhibitors (mean `2.33` pairs), despite median domain pLDDT `95.94`. Second, relative clash ranking stayed nearly identical to cross-PDB experimental baselines (`ρ=0.9856`, `p=0.00556`), showing that rigid-body clash inflation reflects conformational mismatch against any single DFG-in state rather than unique failure of AlphaFold relative to crystal structures. Rigid-body clashes must not be misread as proof of reduced binding affinity or safety.

In Route B, high pore-domain pLDDT (`89.59`) and low single-chain RMSD (`0.967–1.134 Å`) hide the absence of the homotetrameric pore required for canonical hERG drug block. Standard AFDB v6 monomers should not serve as standalone ion-channel structural triage inputs; biochemical IC50 data (where available) anchored QT/TdP interpretation more directly, with nilotinib (`450.0 nM`) showing the strongest clinical reporting signal (`IC025=2.90`).

Two empirical pharmacovigilance findings illustrate the necessity of indication stratification and negative-control testing. First, asciminib showed elevated arterial occlusive reporting in the full database (`ROR=4.02`, `IC025=1.63`), yet attenuated to null in the CML `INDI`-restricted comparator (`ROR=1.14`, `IC025=-0.22`), consistent with channeling and prior-line switching from nilotinib or ponatinib. Second, imatinib showed a modest signal for `inguinal hernia` (`a=6`, `ROR=3.69`, `IC025=0.19`), illustrating residual surveillance or demographic confounding even in a mechanical negative control.

Limitations include absence of true drug-exposure denominators, reporting biases (under-reporting, notoriety bias, Weber effect), substantial `INDI` missingness (`49.05%` known for axitinib), lack of licensed MedDRA SMQs, small `k` in Route A (`k=6` ABL1, `k=2` KDR), and absence of flexible/induced-fit structural modeling. Automated verification tests do not constitute regulatory GxP validation.

---

## Data and Code Availability

All data sources are public: FDA AEMS/FAERS quarterly ASCII archives (`https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html`), RCSB PDB, KLIFS, AlphaFold DB v6, ChEMBL, PubChem, RxNorm, and openFDA. Raw archives and structure files are excluded from Git via `.gitignore`; SHA-256 lineage manifests, scripts, tests, and audit outputs reside in `tki-cardiotoxicity-pv/`.

## References

References are maintained in `references.bib` and verified in `docs/source_register.csv` (`S01`–`S50`): Fusaroli et al. (2024a, `10.1007/s40264-024-01421-9`), Fusaroli et al. (2024b, `10.1007/s40264-024-01423-7`), Norén et al. (2013, `10.1177/0962280211403604`), Bate et al. (1998, `10.1007/s002280050466`), Evans et al. (2001, `10.1002/pds.677`), Rothman et al. (2004, `10.1002/pds.1001`), Mozzicato (2007, `10.2165/00002018-200730070-00009`), Kanev et al. (2021, `10.1093/nar/gkaa895`), Varadi et al. (2024, `10.1093/nar/gkad1011`), Bohuš et al. (2026, `10.1186/s13321-026-01285-4`), Wang and MacKinnon (2017, `10.1016/j.cell.2017.03.048`), Singh et al. (2020, `10.1016/j.ijcard.2020.05.077`), and CIOMS Working Group XIV (2025, `10.56759/cdob6397`).
