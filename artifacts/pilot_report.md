# Milestone 1 Pilot Report

**Project:** Structure-Informed TKI Cardiotoxicity Pharmacovigilance (Layer 1) and GxP-Aligned Verification Harness (Layer 2)  
**Milestone:** 1 — Study Design, Live Source Verification, Single-Quarter FAERS Pilot, and Initial Verification Harness  
**Execution Date:** 2026-12-22 (UTC)  
**Dataset:** FDA FAERS Quarterly ASCII Extract `2026Q3` (`faers_ascii_2026q3.zip`)  
**Status:** Complete; stopped at Milestone 1 boundary (no multi-quarter scaling or manuscript drafted)

> **Governance Disclaimer:** This project is an independent computational research prototype. It is **not** GxP-validated, GxP-certified, or GxP-compliant. Passing automated pytest tests documents software verification mapped to selected ALCOA+ and CIOMS Working Group XIV principles, not formal regulatory validation. Disproportionality metrics describe spontaneous reporting associations only and cannot establish incidence, clinical relative risk, or causality.

---

## 1. What Was Implemented

1. **Repository and reproducible environment:** Directory layout created under `tki-cardiotoxicity-pv/` with local Git repository, `.gitignore` excluding raw FDA extracts and Parquet/DuckDB binaries, `pyproject.toml`, and `.python-version` pinned to `3.12`. Installed via `uv`: Python `3.12.10`, `duckdb 2.0.1`, `pandas 3.1.2`, `pyarrow 27.0.0`, `scipy 1.18.1`, `requests 2.34.2`, `pytest 9.2.0`.
2. **Live endpoint and literature preflight (`scripts/preflight_check.py`, `scripts/supplement_preflight.py`):** Verified FDA FAERS index and `2026Q3` URL, RxNorm, PubChem, ChEMBL (including canonical parent `CHEMBL1421` for dasatinib), openFDA drug labels, KLIFS, RCSB PDB, AlphaFold DB v6, PubMed/Crossref bibliographic records, and seven regulatory/governance URLs. Full JSON written to `artifacts/preflight_report.json`.
3. **FAERS acquisition and integrity (`src/pv_pipeline/download.py`, `src/verification_harness/integrity.py`):** Stream-downloading with `Accept-Encoding: identity`, safe zip extraction, SHA-256 hashing of archive and extracted files, raw line counting, and fail-closed schema validation.
4. **Ingestion and FDA deduplication (`src/pv_pipeline/ingest.py`):** Streaming PyArrow CSV (`delimiter='$'`, `quote_char=False`, `escape_char=False`) to ZSTD-compressed Parquet with exact raw-line reconciliation, explicit blank-line handling for headerless `Deleted/DELETE26Q3.txt`, and DuckDB deduplication by `caseid` (`caseversion DESC`, `fda_dt DESC`, `primaryid DESC`).
5. **Normalization and outcome extraction (`src/pv_pipeline/normalize.py`):** Verified TKI synonym matching (`prod_ai` primary, `drugname` fallback when `prod_ai` is blank) and investigator-curated MedDRA Preferred Term groupings matched case-insensitively against `REAC.pt` (explicitly non-SMQ).
6. **Statistical engine (`src/pv_pipeline/stats.py`):** Reporting Odds Ratio (ROR) and 95% Wald CI, Proportional Reporting Ratio (PRR) and 95% Wald CI, Pearson chi-square (1 df) with p-value, explicit `zero_cell` and `sparse_cell` (`min < 5`) flags, separate Haldane-Anscombe (`+0.5`) columns never silently substituted, and WHO-UMC Norén et al. (2013) shrunk `IC`, `IC025`, `IC975`, plus exact Gamma posterior 2.5th percentile cross-check (`ic025_gamma_exact`).
7. **Verification harness (`src/verification_harness/`, `tests/`):** Four pytest groups covering provenance/SHA-256/schema integrity, independent statistical oracles, determinism and fail-closed handling, and separated synthetic vs. live FAERS control calibration. Structured JSON audit output written to `artifacts/verification_results.json`.
8. **Protocol and governance documentation:** `AGENTS.md`, `README.md`, `PROTOCOL.md`, `docs/study_protocol.md`, `docs/source_register.csv` (44 verified sources), `docs/decisions_log.md` (D001–D012), `docs/governance_mapping.md`, and `references.bib` (16 verified entries).

---

## 2. Live Source and Structural Endpoint Verification

| Resource | Verified Result | Notes |
| --- | --- | --- |
| FDA FAERS `2026Q3` | HTTP 200 (`Last-Modified: Wed, 28 Oct 2026 20:28:53 GMT`) | Latest complete quarter listed on FDA index page |
| RxNorm / PubChem / openFDA | All 4 TKIs resolved | Imatinib `282388`/`5291`, Dasatinib `475342`/`3062316`, Nilotinib `662281`/`644241`, Ponatinib `1364347`/`24826799` |
| ChEMBL | All 4 TKIs resolved | `CHEMBL941`, `CHEMBL1421` (parent of `CHEMBL5416410`), `CHEMBL255863`, `CHEMBL1171837` |
| Route A — ABL1 (`P00519`) | KLIFS `kinase_ID=392` (165 structures); RCSB 87 entries; AFDB `v6` | Reps verified: `1IEP`, `2GQG`, `3CS9`, `3OXZ` (X-ray, 2.10–2.40 Å) |
| Route A — KDR (`P35968`) | KLIFS `kinase_ID=485` (63 structures); RCSB 54 entries; AFDB `v6` | Reps verified: `3WZE`, `4ASD`, `3VHE` (X-ray, 1.55–2.03 Å) |
| Route B — hERG/KCNH2 (`Q12809`) | Explicitly **excluded** from KLIFS; RCSB 23 entries; AFDB `v6` | Cryo-EM tetramer reps: `5VA1`, `5VA2`, `5VA3` (3.7–4.0 Å); AFDB is monomeric only |
| Governance URLs (7 checked) | All HTTP 200 | FDA FAERS, openFDA, FDA GMLP, CIOMS WG XIV, READUS-PV, FDA Data Integrity, ICH E2 |

Two initial ChEMBL API requests (`dasatinib`, `nilotinib`) timed out at 25 s during `preflight_check.py` and succeeded on retry via `scripts/supplement_preflight.py` (45 s timeout). Initial `bate_1998` title query returned 0 hits and was resolved to PMID `9696956` (`10.1007/s002280050466`). Both events are preserved in the execution record.

---

## 3. FAERS 2026Q3 Acquisition, Ingestion, and Missing-Data Diagnostics

### Archive and Deduplication Lineage

- **Source URL:** `https://fis.fda.gov/content/Exports/faers_ascii_2026q3.zip`
- **Archive size:** `62,624,514` bytes (`59.72` MB)
- **Archive SHA-256:** `8e08c7280389f3b18497646f267c0d1c74127cc19e0e2922be4808ef700b9d33`
- **Deduplication (`DEMO26Q3.txt`):** `421,404` raw rows → `2` rows matched `Deleted/DELETE26Q3.txt` (`4,215` distinct historical deleted `caseid`s) → `1` duplicate row removed → **`421,401` deduplicated cases**.

| FAERS Table | Source Rows (Raw − Header) | Parquet Rows | Reconciliation | ZSTD Parquet Size (MB) |
| --- | ---: | ---: | --- | ---: |
| `DEMO26Q3.txt` | 421,404 | 421,404 | Exact match | 9.88 |
| `DRUG26Q3.txt` | 1,582,986 | 1,582,986 | Exact match | 21.51 |
| `REAC26Q3.txt` | 1,362,203 | 1,362,203 | Exact match | 5.99 |
| `OUTC26Q3.txt` | 287,715 | 287,715 | Exact match | 1.47 |
| `INDI26Q3.txt` | 1,073,897 | 1,073,897 | Exact match | 4.72 |
| `DELETE26Q3.txt` (headerless) | 4,215 non-blank (1 blank skipped) | 4,215 distinct | Exact match | 0.02 |
| `demo_dedup.parquet` | — | 421,401 | Unique `caseid` & `primaryid` | 7.99 |

### Missingness and Drug-Role Diagnostics

- Cases missing `REAC.pt`: `0` of `421,401` (`0.00%`).
- `DRUG` rows in deduplicated cases: `1,582,966`.
- `prod_ai` missing/blank: `39,004` rows (`2.46%`). `drugname` missing: `0` rows.
- TKI rows matched via `drugname` fallback (blank `prod_ai`): `4` rows (`NILOTINIB HYDROCHLORIDE HYDRATE`, role `C`).
- Quarter `role_cod` distribution: `C=626,133`, `PS=525,588`, `SS=421,905`, `I=8,937`, `DN=403`.

| TKI | `PS` Cases | `SS` Cases | `C` Cases | `I` Cases | Known `INDI` (`PS`) | Known `INDI` % | `Unknown indication` Label | Missing `INDI` Row |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Imatinib | 509 | 124 | 41 | 1 | 435 | 85.46% | 39 | 35 |
| Dasatinib | 230 | 89 | 44 | 0 | 106 | 46.09% | 87 | 37 |
| Nilotinib | 240 | 72 | 25 | 7 | 201 | 83.75% | 17 | 22 |
| Ponatinib | 70 | 36 | 25 | 0 | 57 | 81.43% | 8 | 5 |

Top indications reflect substantial clinical heterogeneity: Imatinib includes `Chronic myeloid leukaemia` (`n=258`) and `Gastrointestinal stromal tumour` (`n=89`); Ponatinib includes `Chronic myeloid leukaemia` (`n=29`) and `Philadelphia positive acute lymphocytic leukaemia` (`n=13`); Dasatinib has only `46.09%` known indications (`87` labeled `'Product used for unknown indication'`). Consequently, an indication-restricted active-comparator analysis was deferred to Milestone 2.

---

## 4. Executed Disproportionality Results (FAERS 2026Q3)

All values below originate verbatim from `artifacts/pilot_results.json` (`112` rows across three analyses). Unadjusted `ROR`/`PRR` are `None` whenever any 2×2 cell equals zero; Haldane-Anscombe (`+0.5`) values (`HA ROR`) are shown separately only when `zero_cell=True`.

### Primary Analysis — Primary Suspect (`PS`) Only, Full FAERS 2026Q3 (`N = 421,401`)

| Outcome Domain (Curated Non-SMQ) | Drug | `a` | `b` | `c` | `d` | ROR (95% CI) | PRR | Chi-sq | IC | IC025 | Flag / HA ROR |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- |
| Primary: QT / TdP | Imatinib | 3 | 506 | 712 | 420,180 | 3.50 (1.12–10.91) | 3.48 | 5.30 | 1.36 | -0.71 | sparse |
| Primary: QT / TdP | Dasatinib | 0 | 230 | 715 | 420,456 | None | None | 0.39 | -0.83 | -11.16 | zero / HA 1.27 |
| Primary: QT / TdP | Nilotinib | 8 | 232 | 707 | 420,454 | 20.51 (10.10–41.65) | 19.86 | 141.89 | 3.23 | 2.02 | — |
| Primary: QT / TdP | Ponatinib | 0 | 70 | 715 | 420,616 | None | None | 0.12 | -0.31 | -10.63 | zero / HA 4.17 |
| Primary: QT / TdP | All 4 TKIs | 11 | 1,038 | 704 | 419,648 | 6.32 (3.47–11.49) | 6.26 | 47.96 | 2.33 | 1.31 | — |
| Secondary: Heart failure / LVD | Imatinib | 9 | 500 | 2,819 | 418,073 | 2.67 (1.38–5.17) | 2.64 | 9.20 | 1.28 | 0.14 | — |
| Secondary: Heart failure / LVD | Dasatinib | 5 | 225 | 2,823 | 418,348 | 3.29 (1.36–8.00) | 3.24 | 7.80 | 1.43 | -0.13 | — |
| Secondary: Heart failure / LVD | Nilotinib | 3 | 237 | 2,825 | 418,336 | 1.87 (0.60–5.86) | 1.86 | 1.21 | 0.73 | -1.34 | sparse |
| Secondary: Heart failure / LVD | Ponatinib | 2 | 68 | 2,826 | 418,505 | 4.36 (1.07–17.78) | 4.26 | 5.02 | 1.37 | -1.23 | sparse |
| Secondary: Arterial occlusive | Imatinib | 20 | 489 | 5,933 | 414,959 | 2.86 (1.83–4.48) | 2.79 | 23.17 | 1.41 | 0.66 | — |
| Secondary: Arterial occlusive | Dasatinib | 2 | 228 | 5,951 | 415,220 | 0.61 (0.15–2.46) | 0.62 | 0.49 | -0.58 | -3.18 | sparse |
| Secondary: Arterial occlusive | Nilotinib | 33 | 207 | 5,920 | 415,241 | 11.18 (7.74–16.16) | 9.78 | 262.45 | 3.11 | 2.53 | — |
| Secondary: Arterial occlusive | Ponatinib | 8 | 62 | 5,945 | 415,386 | 9.02 (4.32–18.83) | 8.10 | 50.43 | 2.51 | 1.30 | — |
| Pos. control: Pleural effusion | Dasatinib | 25 | 205 | 1,035 | 420,136 | 49.50 (32.54–75.32) | 44.23 | 1034.04 | 4.56 | 3.89 | — |
| Pos. control: Pleural effusion | Imatinib | 15 | 494 | 1,045 | 419,847 | 12.20 (7.27–20.46) | 11.87 | 147.56 | 3.12 | 2.25 | — |
| Pos. control: Pleural effusion | Nilotinib | 6 | 234 | 1,054 | 420,107 | 10.22 (4.53–23.03) | 9.99 | 48.39 | 2.56 | 1.14 | — |
| Pos. control: Pleural effusion | Ponatinib | 1 | 69 | 1,059 | 420,272 | 5.75 (0.80–41.45) | 5.68 | 3.87 | 1.15 | -2.63 | sparse |
| Neg. control: Inguinal hernia | All 4 TKIs | 0 | 1,049 | 104 | 420,248 | None | None | 0.26 | -0.60 | -10.93 | zero / HA 1.92 |
| Neg. control: Hallux valgus | All 4 TKIs | 0 | 1,049 | 0 | 420,352 | None | None | None | 0.00 | -10.32 | zero / HA 400.53 |
| Neg. control (supp.): Umbilical hernia | All 4 TKIs | 0 | 1,049 | 79 | 420,273 | None | None | 0.20 | -0.48 | -10.80 | zero / HA 2.52 |
| Neg. control (supp.): Lipoma | All 4 TKIs | 0 | 1,049 | 57 | 420,295 | None | None | 0.14 | -0.36 | -10.68 | zero / HA 3.48 |

Notably, silent Haldane-Anscombe substitution on zero-count `Hallux valgus` cells produces extreme artifactual estimates (e.g., `HA ROR = 5,976.33` for ponatinib), demonstrating directly why keeping adjusted estimates separated and flagged is critical.

### Sensitivity Highlights (`PS + SS` Full FAERS and Within-Class TKI Comparator)

| Analysis | Outcome | Drug | `a` | ROR (95% CI) | IC | IC025 |
| --- | --- | --- | ---: | --- | ---: | ---: |
| `PS+SS` full FAERS | QT / TdP | Nilotinib | 10 | 19.81 (10.51–37.36) | 3.35 | 2.28 |
| `PS+SS` full FAERS | Heart failure / LVD | Imatinib | 19 | 4.62 (2.92–7.30) | 2.04 | 1.27 |
| `PS+SS` full FAERS | Arterial occlusive | Ponatinib | 16 | 12.44 (7.30–21.18) | 3.05 | 2.20 |
| `PS+SS` full FAERS | Arterial occlusive | Nilotinib | 44 | 11.58 (8.41–15.94) | 3.18 | 2.68 |
| `PS+SS` full FAERS | Pleural effusion | Dasatinib | 36 | 52.18 (36.69–74.21) | 4.81 | 4.25 |
| Within-class TKI (`PS`) | QT / TdP | Nilotinib | 8 | 9.26 (2.44–35.20) | 1.49 | 0.28 |
| Within-class TKI (`PS`) | Arterial occlusive | Nilotinib | 33 | 4.14 (2.47–6.95) | 1.17 | 0.59 |
| Within-class TKI (`PS`) | Arterial occlusive | Ponatinib | 8 | 2.17 (0.99–4.75) | 0.85 | -0.36 |
| Within-class TKI (`PS`) | Pleural effusion | Dasatinib | 25 | 4.42 (2.44–8.00) | 1.24 | 0.57 |

Complete 112-row output is stored in `artifacts/pilot_results.json` and `artifacts/pilot_results.csv`.

---

## 5. Verification Harness Results (Verbatim Terminal Output)

All four pytest groups ran against genuine FAERS `2026Q3` data and passed without weakening any assertion. Structured records are saved in `artifacts/verification_results.json`.

```text
============================= test session starts =============================
platform win32 -- Python 3.12.10, pytest-9.2.0, pluggy-1.7.0 -- C:\Users\KALED.BOUCHAGRAOUI\.gemini\antigravity\scratch\tki-cardiotoxicity-pv\.venv\Scripts\python.exe
cachedir: .pytest_cache
rootdir: C:\Users\KALED.BOUCHAGRAOUI\.gemini\antigravity\scratch\tki-cardiotoxicity-pv
configfile: pyproject.toml
testpaths: tests
collecting ... collected 22 items

tests/test_01_provenance_schema.py::test_preflight_report_and_dual_route_separation PASSED [  4%]
tests/test_01_provenance_schema.py::test_input_lineage_manifest_completeness PASSED [  9%]
tests/test_01_provenance_schema.py::test_raw_archive_and_extracted_files_sha256_integrity PASSED [ 13%]
tests/test_01_provenance_schema.py::test_processed_parquet_schemas_and_row_counts PASSED [ 18%]
tests/test_02_statistical_oracles.py::test_exact_ror_prr_chi2_against_closed_form_and_scipy PASSED [ 22%]
tests/test_02_statistical_oracles.py::test_noren_2013_shrunk_ic_and_ic025_oracle PASSED [ 27%]
tests/test_02_statistical_oracles.py::test_zero_cell_no_silent_substitution PASSED [ 31%]
tests/test_02_statistical_oracles.py::test_sparse_cell_flag_without_ha_when_nonzero PASSED [ 36%]
tests/test_02_statistical_oracles.py::test_null_independence_table_yields_unity_and_zero_chi2 PASSED [ 40%]
tests/test_02_statistical_oracles.py::test_invalid_counts_fail_closed[args0] PASSED [ 45%]
tests/test_02_statistical_oracles.py::test_invalid_counts_fail_closed[args1] PASSED [ 50%]
tests/test_02_statistical_oracles.py::test_invalid_counts_fail_closed[args2] PASSED [ 54%]
tests/test_02_statistical_oracles.py::test_invalid_counts_fail_closed[args3] PASSED [ 59%]
tests/test_03_determinism_fail_closed.py::test_disproportionality_is_deterministic_across_repeated_runs PASSED [ 63%]
tests/test_03_determinism_fail_closed.py::test_tampered_sha256_fails_closed PASSED [ 68%]
tests/test_03_determinism_fail_closed.py::test_missing_file_sha256_fails_closed PASSED [ 72%]
tests/test_03_determinism_fail_closed.py::test_missing_required_column_fails_closed PASSED [ 77%]
tests/test_03_determinism_fail_closed.py::test_nan_and_inf_and_string_counts_fail_closed PASSED [ 81%]
tests/test_04_control_calibration.py::test_synthetic_positive_control_signal_detection PASSED [ 86%]
tests/test_04_control_calibration.py::test_synthetic_negative_control_null_behavior PASSED [ 90%]
tests/test_04_control_calibration.py::test_live_faers_positive_controls_direction_and_integrity PASSED [ 95%]
tests/test_04_control_calibration.py::test_live_faers_negative_controls_non_elevation_and_sparsity PASSED [100%]

============================= 22 passed in 5.73s ==============================
```

---

## 6. Issues Encountered and Resolved During Execution

No final tests failed. Three real operational failure modes occurred and were resolved before completion (logged in `docs/decisions_log.md`):

1. **Archive corruption from gzip/byte-range mismatch (D009):** Resuming a partial `requests` download with `curl.exe -C -` failed zip decompression (`zlib.error: invalid code lengths set`) because FDA returns `Content-Encoding: gzip`. Re-downloaded cleanly from byte 0 with `Accept-Encoding: identity`; verified zero CRC errors and SHA-256.
2. **DuckDB 2.0.1 `read_csv` stall on Windows (D010):** `duckdb.read_csv` with empty `quote`/`escape` stalled >3 minutes on `DEMO26Q3.txt`. Switched raw ASCII parsing to streaming PyArrow CSV (`0.34 s` for `DEMO26Q3.txt`) and kept DuckDB for all downstream Parquet SQL operations.
3. **ChEMBL API transient timeouts and parent mapping (D004):** `dasatinib` and `nilotinib` timed out at 25 s initially; retried successfully. Initial `dasatinib` match (`CHEMBL5416410`) was resolved to canonical parent `CHEMBL1421` (`DASATINIB ANHYDROUS`).

---

## 7. Remaining Scientific Uncertainties

1. **Single-quarter sparsity:** Only `70` `PS` ponatinib cases and `230`–`509` cases for the other TKIs exist in `2026Q3`. Rare outcomes (`Torsade de pointes`, `Hallux valgus` n=0) cannot be reliably characterized without multi-quarter pooling.
2. **Negative control selection:** `Hallux valgus` yielded `0` cases in the entire quarter; `Inguinal hernia` (`104`), `Umbilical hernia` (`79`), and `Lipoma` (`57`) yielded `0` TKI cases. Multi-quarter counts will determine whether `Inguinal hernia` suffices or whether an alternative non-TKI-associated condition is needed.
3. **Indication confounding:** `IMATINIB` contains substantial non-leukemia use (GIST `n=89`), `PONATINIB` enriches later-line/Ph+ ALL patients, and `DASATINIB` lacks known indication in `53.91%` of `PS` reports.
4. **Within-quarter vs. cross-quarter deduplication:** `DELETE26Q3.txt` contains `4,215` historical deleted IDs, only `2` of which appeared in `2026Q3`. Full multi-quarter ingestion must apply cross-quarter `caseid` deduplication and cumulative `DELETE` files across all quarters.
5. **Non-SMQ outcome definitions:** Investigator-curated PT lists are not licensed MedDRA SMQs; sensitivity to narrower vs. broader PT definitions should be tested in Milestone 2.
6. **Structural comparability:** Full 3D alignment of AFDB v6 vs. PDB/KLIFS kinase conformations (DFG-in/DFG-out) and monomeric AFDB v6 vs. tetrameric hERG cryo-EM cavities remains unexecuted until Milestone 2.

---

## 8. Zero-Budget Feasibility Assessment

The full multi-quarter study is **feasible within a zero-budget constraint**:

- **Compute & storage:** One FAERS quarter compressed to `43.59 MB` ZSTD Parquet (`~51.6 MB` including `demo_dedup.parquet`) and processed end-to-end in `60 s` on a standard Windows workstation. Scaling to 16–20 quarters (~4–5 years) requires `<1.2 GB` Parquet storage and minutes of DuckDB processing—no cloud compute or paid APIs needed.
- **Data access:** All required resources (FDA FAERS ASCII archives, openFDA, RxNorm, PubChem, ChEMBL, RCSB PDB, KLIFS, AlphaFold DB v6, PubMed/Crossref) are publicly accessible without subscription fees.
- **Main operational constraint:** FDA's Qlik download endpoint exhibits modest throughput and intermittent connection resets; automated multi-quarter acquisition must use `Accept-Encoding: identity` with byte-range retries and SHA-256/CRC validation.
- **License constraint:** Proprietary MedDRA dictionaries and SMQs cannot be bundled without a license; the study must continue using disclosed investigator-curated PT lists matched against public FAERS `REAC.pt` values.
