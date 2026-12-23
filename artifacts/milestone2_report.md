# Milestone 2 Technical Report

**Project:** Structure-Informed TKI Cardiotoxicity Pharmacovigilance (Layer 1) and GxP-Aligned Verification Harness (Layer 2)  
**Observation Window:** 12 complete FDA AEMS/FAERS quarters (`2023Q4`–`2026Q3`, zero missing quarters)  
**Execution Date:** 2026-12-22 (UTC)  
**Status:** Complete; all 32 pytest tests across Groups 1–8 passed (`0` failed, `0` skipped, `0` errors)

This repository is not GxP-validated, GxP-certified, or GxP-compliant. Disproportionality estimates measure spontaneous reporting associations only and do not establish incidence, clinical relative risk, or causality.

## 1. Data Acquisition, Schema Drift, and Global Deduplication

All 12 official quarterly ASCII archives (`2023Q4`–`2026Q3`) passed `Accept-Encoding: identity` download, `zipfile.testzip()` CRC checks, SHA-256 hashing, and 100% raw-ASCII-to-ZSTD-Parquet row reconciliation. During download, automated CRC checks caught and cleanly recovered corrupted byte-range resumes on `2024Q4` (two restarts), `2025Q2` (one restart), and `2025Q3` (one restart).

- **Schema drift across the March 11, 2026 FDA AEMS transition:** Zero drift detected (`distinct_schemas = 1`, `drift_detected = False`) across `DEMO`, `DRUG`, `REAC`, `OUTC`, and `INDI` for all 12 quarters (`artifacts/schema_drift_audit.json`).
- **Global deduplication (`artifacts/multi_quarter_lineage.json`):**
  - Raw `DEMO` rows summed across 12 quarters: `4,893,575`
  - Distinct deleted `caseid`s in cumulative `DELETE`: `58,402`
  - `DEMO` rows excluded by cumulative `DELETE`: `27,088`
  - Cross-quarter duplicates removed: `641,514`
  - Final deduplicated unique cases: **`4,224,973`**

## 2. Eight-Compound Cohort and Disproportionality Findings

Primary suspect (`PS`) case counts across the 12-quarter pool: Imatinib `6,272`, Dasatinib `4,914`, Axitinib `2,750`, Nilotinib `2,173`, Ponatinib `2,155`, Asciminib `2,149`, Bosutinib `1,649`, Sunitinib `1,292`.

Known indication (`INDI`) completeness varied widely (`90.12%` ponatinib, `84.5%` imatinib, `77.59%` nilotinib, `74.07%` sunitinib, `72.43%` dasatinib, `65.01%` asciminib, `64.58%` bosutinib, `49.05%` axitinib).

Key `PS` full-database signals (`artifacts/multi_quarter_results.json`, 480 total rows across 7 strata):
- **QT prolongation / TdP (broad, 4 PTs, `8,507` cases):** Nilotinib `a=50`, `ROR=11.74` (`8.86–15.55`), `IC=3.37`, `IC025=2.90`. All other 7 TKIs had `IC025 <= 0`. In the CML `INDI`-restricted subset, nilotinib retained `a=46`, `ROR=15.59` (`9.02–26.96`), `IC025=1.77`.
- **Heart failure / LVD (broad, 14 PTs, `29,873` cases):** Positive `IC025` for bosutinib (`a=40`, `ROR=3.49`, `IC025=1.21`), ponatinib (`a=44`, `ROR=2.93`, `IC025=1.00`), imatinib (`a=110`, `ROR=2.51`, `IC025=0.99`), nilotinib (`a=41`, `ROR=2.70`, `IC025=0.87`), and dasatinib (`a=58`, `ROR=1.68`, `IC025=0.30`).
- **Arterial occlusive / ischemic (broad, 22 PTs, `62,344` cases):** Nilotinib `a=313`, `ROR=11.29` (`10.01–12.73`), `IC025=3.08`; asciminib `a=122`, `ROR=4.02` (`3.35–4.83`), `IC025=1.63`; ponatinib `a=120`, `ROR=3.94` (`3.28–4.74`), `IC025=1.60`. In the CML `INDI`-restricted comparator, nilotinib stayed elevated (`a=244`, `ROR=4.85`, `IC025=1.31`), whereas asciminib attenuated to null (`a=77`, `ROR=1.14`, `0.89–1.46`, `IC025=-0.22`).
- **Positive benchmark (`Pleural effusion`, `10,367` cases):** Dasatinib `a=406`, `ROR=38.07` (`34.32–42.21`), `IC025=4.85`.
- **Negative controls (retired `Hallux valgus` excluded):** `Appendicitis` (`2,222` total cases; `0/8` TKIs with `IC025 > 0`), `Carpal tunnel syndrome` (`2,621` total cases; `0/8` with `IC025 > 0`), `Inguinal hernia` (`1,099` total cases; `1/8` with `IC025 > 0`: imatinib `a=6`, `ROR=3.69`, `IC025=0.19`).

## 3. Dual-Route Structural Findings (`artifacts/structural_comparison.json`)

- **Route A (`ABL1`, `AF-P00519-F1-model_v6.cif`, domain median pLDDT `95.94`, mean PAE `4.17 Å`):**
  - Type II (DFG-out) complexes (`1IEP` imatinib, `3CS9` nilotinib, `3OXZ` ponatinib) yielded `45`, `43`, and `58` AFDB v6 Bondi vdW clashes at `s=0.75` (mean `48.67`; native clashes `0` each), with domain Cα RMSD `4.980`, `5.023`, and `2.512 Å`.
  - Type I (DFG-in) complexes (`2GQG` dasatinib, `3UE4` bosutinib, `4WA9` axitinib) yielded `0`, `0`, and `7` AFDB v6 clashes (mean `2.33`), with RMSD `1.647`, `1.421`, and `1.673 Å`.
  - Within-route rank concordance (`k=6`, `720` exact permutations) comparing cross-PDB experimental mean clashes vs. AFDB v6 clashes was high: Spearman `ρ=0.9856` (`p=0.00556`), Kendall `τ_b=0.9661` (`p=0.00556`), maximum `|Δr|=0.5`.
- **Route A (`KDR`, `AF-P35968-F1-model_v6.cif`, median pLDDT `83.81`, mean PAE `11.74 Å`):** `4AGD` sunitinib (`0` clashes, RMSD `1.465 Å`) and `4AG8` axitinib (`1` clash, RMSD `1.445 Å`); `k=2`, underpowered for rank inference.
- **Route B (`hERG`/`KCNH2`, `AF-Q12809-F1-model_v6.cif`, excluded from KLIFS):** Cryo-EM biological assembly 1 (`5VA1`, `5VA2`, `5VA3`) formed 4-chain homotetramers with opposing `Y652–Y652` distances of `16.41`, `15.63`, and `15.90 Å` and `F656–F656` distances of `17.35`, `17.05`, and `17.60 Å`. Standard AFDB v6 provided 1 monomeric chain only (`undefined_in_monomer` for inter-subunit distances). Exact ChEMBL `hERG` IC50 medians were available for 5 of 8 TKIs (nilotinib `450.0 nM`, sunitinib `500.0 nM`, bosutinib `1010.0 nM`, ponatinib `4385.0 nM`, asciminib `26000.0 nM`); 0 exact nM records returned for imatinib, dasatinib, and axitinib.

## 4. Verification Harness Summary (Pytest Groups 1–8)

- Total tests: `32 passed in 21.25s` (`0` failed, `0` skipped, `0` errors).
- Group 8 controlled fault injection (`FI-01`–`FI-08`, `artifacts/fault_injection_impact.json`): detection rate `8/8` (`1.0`), false negatives `0`, false positives `0/8` (`0.0`). Unmitigated distortions reached `ΔROR = +50.0%` (`FI-02`), `ΔROR = -39.37%` (`FI-04`), artifactual `HA ROR = 5976.33` (`FI-06`), and `ΔRMSD = 7.394 Å` (`FI-08`).
