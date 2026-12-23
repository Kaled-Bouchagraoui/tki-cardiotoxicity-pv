# Study Protocol — Milestone 2 Specification (Version 2.1, Audit-Reconciled)

**Title:** Structure-Informed TKI Cardiotoxicity Pharmacovigilance (Layer 1) and Software Verification Harness (Layer 2): 12-Quarter FDA AEMS/FAERS Evaluation

**Version:** 2.1 (2026-12-23; audit-reconciled addendum to v2.0.1 locked 2026-12-22 prior to `milestone-2-freeze` commit `fc24d944cb04c30aa8e9088ebc89deb714c8f945`). Records independent audit findings across Phases 1–6: removal of `10.0 A` centroid clash cutoff, addition of exact KLIFS 85-residue pocket alignment alongside whole-domain alignment, actual live KLIFS `DFG`/`aC_helix`/species annotations (including Mouse Abl1 `1IEP`/`3OXZ` and KDR `DFG=out` `4AGD`/`4AG8`), all-linked ChEMBL hERG `CHEMBL5416410` records, exploratory Phase 6 temporal stability, descriptive multiplicity/sparsity audits, and synthetic fault-benchmark scope clarifications.

**Milestone 1 baseline preserved:** `faers_ascii_2026q3.zip` (`62,624,514` bytes, SHA-256 `8e08c7280389f3b18497646f267c0d1c74127cc19e0e2922be4808ef700b9d33`), `421,401` deduplicated cases, `22/22` passing pytest assertions (Groups 1–4).

---

## 1. Research Questions and Prespecified Hypotheses

- **Primary research question:** Across 12 consecutive FDA AEMS/FAERS quarters (`2023Q4`–`2026Q3`), does substituting AlphaFold DB v6 predicted structures for experimental references—evaluated separately via Route A (PDB/KLIFS kinase pockets for `ABL1` `P00519` and `KDR` `P35968`) and Route B (cryo-EM homotetrameric `hERG/KCNH2` `Q12809` vs. monomeric `AF-Q12809-F1-model_v6.cif`)—alter within-route structural concordance and triage rankings for an eight-compound TKI cohort, and what seeded failure modes and numerical distortions does a pytest verification harness (Groups 1–8) catch?
- **Type I (DFG-in) vs. Type II (DFG-out) conformational bias hypothesis (Route A):** Substituting static monomeric AlphaFold DB v6 structures for experimental PDB/KLIFS complexes inflates Bondi vdW rigid-body transplantation clashes and shifts structural ranks more strongly for Type II (DFG-out) inhibitors (`Imatinib`, `Nilotinib`, `Ponatinib`) than for Type I (DFG-in) inhibitors (`Dasatinib`, `Bosutinib`, `Axitinib`).
- **Secondary questions:**
  1. How do disproportionality signals shift across `PS` vs. `PS+SS`, full-database vs. pooled 8-TKI vs. indication-stratified (`CML` 6-TKI, `RCC` 2-TKI) comparators, `INDI`-restricted subsets, and narrow vs. broad curated non-SMQ MedDRA PT sets?
  2. How do primary negative controls (`Inguinal hernia`, `Appendicitis`, `Carpal tunnel syndrome`) behave compared with retired `Hallux valgus`?
  3. What detection rate (recall), false-negative count, false-positive rate, and unmitigated downstream numerical distortion (`ΔROR`, `ΔIC025`, `ΔRMSD`, `Δclash_count`, `Δr`) does pytest Group 8 (`FI-01`–`FI-08`) measure?

---

## 2. FDA AEMS / FAERS Transition and 12-Quarter Window (`2023Q4`–`2026Q3`)

FDA launched the **FDA Adverse Event Monitoring System (AEMS)** on March 11, 2026, replacing legacy FAERS branding while retaining legacy `faers_ascii_YYYYqN.zip` quarterly ASCII extract conventions across `2023Q4`–`2026Q3`. All 12 official archive URLs returned HTTP 200 on 2026-12-22:

| Quarter | Official URL | `Last-Modified` (Verified 2026-12-22) |
| --- | --- | --- |
| `2023Q4` | `https://fis.fda.gov/content/Exports/faers_ascii_2023Q4.zip` | `Mon, 22 Jan 2024 20:52:34 GMT` |
| `2024Q1` | `https://fis.fda.gov/content/Exports/faers_ascii_2024q1.zip` | `Tue, 23 Apr 2024 17:08:29 GMT` |
| `2024Q2` | `https://fis.fda.gov/content/Exports/faers_ascii_2024q2.zip` | `Tue, 30 Jul 2024 14:40:55 GMT` |
| `2024Q3` | `https://fis.fda.gov/content/Exports/faers_ascii_2024q3.zip` | `Wed, 30 Oct 2024 17:59:06 GMT` |
| `2024Q4` | `https://fis.fda.gov/content/Exports/faers_ascii_2024Q4.zip` | `Tue, 28 Jan 2025 16:05:50 GMT` |
| `2025Q1` | `https://fis.fda.gov/content/Exports/faers_ascii_2025q1.zip` | `Mon, 28 Apr 2025 20:58:54 GMT` |
| `2025Q2` | `https://fis.fda.gov/content/Exports/faers_ascii_2025q2.zip` | `Tue, 29 Jul 2025 13:16:07 GMT` |
| `2025Q3` | `https://fis.fda.gov/content/Exports/faers_ascii_2025q3.zip` | `Thu, 30 Oct 2025 19:14:16 GMT` |
| `2025Q4` | `https://fis.fda.gov/content/Exports/faers_ascii_2025Q4.zip` | `Tue, 27 Jan 2026 21:51:33 GMT` |
| `2026Q1` | `https://fis.fda.gov/content/Exports/faers_ascii_2026q1.zip` | `Tue, 28 Apr 2026 14:50:31 GMT` |
| `2026Q2` | `https://fis.fda.gov/content/Exports/faers_ascii_2026q2.zip` | `Thu, 30 Jul 2026 20:59:44 GMT` |
| `2026Q3` | `https://fis.fda.gov/content/Exports/faers_ascii_2026q3.zip` | `Wed, 28 Oct 2026 20:28:53 GMT` |

**Per-quarter verification & schema-drift check:** Download sequentially with `Accept-Encoding: identity` (D009), verify `zipfile.testzip()` CRC and SHA-256 checksum, stream via PyArrow CSV (`delimiter='$'`, `quote_char=False`, `escape_char=False`) into ZSTD Parquet with 100% raw-row reconciliation, and audit column names, column counts, and `DELETE` header/headerless format into `artifacts/schema_drift_audit.json` before global DuckDB deduplication. If any quarter exhausts clean retries (`failed_exhausted`), execute on the verified subset only and label every downstream output `"PROVISIONAL_PARTIAL_WINDOW: missing <quarters>"`.

**Global cross-quarter deduplication:** Union all verified quarterly `deleted.parquet` tables into `deleted_all.parquet` (`SELECT DISTINCT caseid`), exclude matching `caseid`s globally, and retain row 1 per `caseid` ordered by `TRY_CAST(TRIM(caseversion) AS BIGINT) DESC NULLS LAST`, `TRIM(fda_dt) DESC NULLS LAST`, `TRY_CAST(TRIM(primaryid) AS BIGINT) DESC NULLS LAST`, `source_quarter DESC`.

---

## 3. Verified Eight-Compound Cohort and Drug × Target Eligibility Matrix

All identifiers and ChEMBL exact-relation (`=`, `nM`) IC50 sample summaries were verified live on 2026-12-22 (`artifacts/preflight_report.json` and `artifacts/added_tkis_preflight.json`). Zero returned records in ChEMBL does not imply absence of activity in other databases, salt forms, or assay types.

| Drug | RxCUI | PubChem CID | ChEMBL Parent | Indication Stratum | ABL1 IC50 (`n`, med nM) | KDR IC50 (`n`, med nM) | hERG IC50 (`n`, med nM) | Route A: `ABL1` (KLIFS 392) | Route A: `KDR` (KLIFS 485) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Imatinib | 282388 | 5291 | `CHEMBL941` | CML 6-TKI | 72 (211.0) | 2 (26493.0) | 0 (—) | Eligible (`1IEP`, Type II) | `missing_experimental_complex` |
| Dasatinib | 475342 | 3062316 | `CHEMBL1421` | CML 6-TKI | 35 (0.65) | 0 (—) | 0 (—) | Eligible (`2GQG`, Type I) | `missing_experimental_complex` |
| Nilotinib | 662281 | 644241 | `CHEMBL255863` | CML 6-TKI | 52 (28.9) | 0 (—) | 3 (450.0) | Eligible (`3CS9`, Type II) | `missing_experimental_complex` |
| Ponatinib | 1364347 | 24826799 | `CHEMBL1171837` | CML 6-TKI | 37 (1.04) | 8 (1.9) | 2 (4385.0) | Eligible (`3OXZ`, Type II) | `missing_experimental_complex` |
| Bosutinib | 1307619 | 5328940 | `CHEMBL288441` | CML 6-TKI | 14 (258.0) | 0 (—) | 1 (1010.0) | Eligible (`3UE4`, Type I) | `missing_experimental_complex` |
| Asciminib | 2584304 | 72165228 | `CHEMBL4208229` | CML 6-TKI | 2 (8.25) | 0 (—) | 1 (26000.0) | `structurally_ineligible_allosteric_site` (STAMP PDB `8SSN`/`5MO4`) | `structurally_ineligible_allosteric_site` |
| Sunitinib | 357977 | 5329102 | `CHEMBL535` | RCC 2-TKI | 3 (504.0) | 67 (28.5) | 5 (500.0) | `missing_experimental_complex` | Eligible (`4AGD`, Type I) |
| Axitinib | 1242999 | 6450551 | `CHEMBL1289926` | RCC 2-TKI | 8 (1.8) | 7 (0.2) | 0 (—) | Eligible (`4WA9`, Type I) | Eligible (`4AG8`, Type I) |

Missing or ineligible structural pairs are never imputed, replaced with zero, or assigned penalty ranks.

---

## 4. Analytical Strata, Statistical Unit, and Non-Independence

- **Statistical unit:** Unique `(drug, outcome_domain)` pair within one prespecified analysis stratum. Repeated observations across strata, correlated outcome domains, or multiple PDB structures are never pooled as independent observations.
- **Prespecified FAERS/AEMS strata:**
  1. `pooled_primary_ps_full_faers` (`PS`, full deduplicated window)
  2. `pooled_sens_ps_ss_full_faers` (`PS+SS`, full deduplicated window)
  3. `pooled_sens_ps_all8_tki` (within-class 8-TKI comparator, `PS`)
  4. `pooled_sens_ps_cml_6tki` (CML/BCR-ABL 6-TKI comparator, `PS`)
  5. `pooled_sens_ps_rcc_2tki` (RCC/VEGFR 2-TKI comparator, `PS`)
  6. `pooled_sens_ps_cml_indi_restricted` (`INDI` restricted to CML terms, `PS`)
  7. `pooled_sens_ps_rcc_indi_restricted` (`INDI` restricted to RCC terms, `PS`)
- **Curated non-SMQ outcome sets:** Narrow and broad PT sets for QT/TdP (2 vs. 4 PTs), heart failure/LVD (4 vs. 14 PTs), and arterial occlusive/ischemic events (5 vs. 22 PTs). No proprietary MedDRA dictionaries are redistributed.
- **Controls:** Positive benchmark `Dasatinib–Pleural effusion`. Retired negative control: `Hallux valgus` (`n=0` in `2026Q3`, D018). Primary negative controls: `Inguinal hernia`, `Appendicitis`, `Carpal tunnel syndrome`. Exploratory: `Umbilical hernia`, `Lipoma`.
- **Independent evidence dimensions:** FAERS disproportionality (`IC025`, `ROR`, `PRR`, chi-square, separate Haldane-Anscombe `+0.5` on `zero_cell=True`) and structural descriptors stay strictly separate. **No mean-rank or weighted composite score is permitted.**
- **Small-$k$ concordance:** Exact permutation p-values enumerating all $k!$ permutations ($k \le 8$) for Spearman $\rho$ and Kendall $\tau_b$, plus exact per-compound rank displacement ($\Delta r_i = r_{i,\text{AFDB}} - r_{i,\text{exp}}$) within the structurally eligible subset only.

---

## 5. Route A Ligand Transplantation and Route B hERG Boundary Condition

- **Route A (`ABL1`, `KDR`):** Dual-mode Kabsch C$\alpha$ superposition onto `AF-P00519-F1-model_v6.cif` / `AF-P35968-F1-model_v6.cif`: (1) whole-domain range (`ABL1` `240–500`, `KDR` `830–1170`) and (2) prespecified KLIFS 85-residue pocket mapping retrieved live from KLIFS (`kinase_ID=392` Human ABL1, `532` Mouse Abl1 for `1IEP`/`3OXZ`, `485` Human KDR). Symmetric exclusion of missing residues; heavy-atom rigid-body ligand transplantation (no hydrogens, altloc `A`/blank). **v2.1 fix:** Default `cutoff_from_centroid_A=None` computes exact all-receptor distances (removing the Milestone 2 `10.0 A` cutoff that clipped 5 extended ligands). Reports raw clash pairs, normalized clash pairs per ligand heavy atom, percentage of ligand heavy atoms clashing, and continuous Bondi vdW overlap sum/max (Å) at $s=0.70, 0.75, 0.80$, alongside actual KLIFS `DFG`/`aC_helix` annotations (disclosing `10.5 A` heuristic mismatches on `3UE4`/`4WA9` `out-like` and KDR `4AGD`/`4AG8` `out`). Static clashes measure geometric mismatch only, never binding incompatibility or clinical risk.
- **Route B (`hERG`/`KCNH2`, `Q12809`):** Boundary-condition test strictly blocked from KLIFS (`StructuralRoutingError`). Standard AFDB `v6` monomer (`AF-Q12809-F1-model_v6.cif`; distinct from separately distributed multimer datasets) compared against cryo-EM homotetramers (`5VA1`, `5VA2`, `5VA3`): chain stoichiometry (1 vs. 4), single-subunit pore alignment (`T623`, `S624`, `V625`, `Y652`, `F656`), opposing-subunit distances marked `undefined_in_monomer`, anchored with all-linked ChEMBL `hERG` (`CHEMBL240`) assay-level records across parent and salt/child forms (`33` records, `6/8` TKIs with exact-nM `IC50` including dasatinib `CHEMBL5416410`). AlphaFold pLDDT/PAE are local coordinate confidence metrics only.

---

## 6. Pytest Verification Groups 1–8 (Including Fault Injection)

Groups 1–4 preserve all 22 Milestone 1 assertions unchanged. Groups 5–8 add:
- **Group 5:** Synthetic cross-quarter dedup + cumulative `DELETE` oracle and live global uniqueness check.
- **Group 6:** SHA-256 verification of all CIF/PAE files, Kabsch rigid-body oracle (`RMSD < 1e-9 Å`), fail-closed `StructuralRoutingError` for `KCNH2`/hERG, and stoichiometry audit (4 cryo-EM vs. 1 AFDB v6 chain).
- **Group 7:** Exact permutation Spearman $\rho$/Kendall $\tau_b$ oracle, fail-closed NaN/length checks, and no-mean-rank-composite / no-toxicity-pLDDT key guard.
- **Group 8 (`FI-01`–`FI-08`):** Controlled fault injection in isolated temporary/synthetic sandboxes run in both mitigated mode (detection rate/recall, false negatives, false-positive rate on clean control runs) and unmitigated mode (exact silent numerical distortion: $\Delta\text{ROR}$, $\Delta\text{IC}_{025}$, $\Delta\text{RMSD}$, $\Delta\text{clash\_count}$, $\Delta r$). Saved to `artifacts/fault_injection_impact.json`. **Scope note:** `FI-01`, `FI-05`, `FI-06`, and `FI-07` invoke production unit guards directly; `FI-02`, `FI-03`, and `FI-04` execute DuckDB SQL deduplication, cumulative `DELETE` exclusion, and `role_cod` filtering on deterministic Parquet fixtures; `FI-08` invokes the Kabsch residue-correspondence guard (`AlignmentCorrespondenceError`). Passing Group 8 does not establish end-to-end GxP CSV validation, semantic MedDRA error detection, or confounding control.

---

## 7. v2.1 Post-Freeze Audit Addenda (2026-12-23)

- **Exploratory temporal stability (Phase 6):** Quarterly (`2023Q4`–`2026Q3`, `672` rows) and annual (`2023Q4_standalone`, `2024_full`, `2025_full`, `2026_Q1_Q3_partial`, `224` rows) `PS` disproportionality summaries added strictly as `EXPLORATORY` descriptive checks (`artifacts/temporal_stability.json`).
- **Descriptive multiplicity and sparsity audit (Phase 5C):** Benjamini-Hochberg FDR and Bonferroni adjustments reported descriptively across `m=24`, `48`, `96`, and `466` Pearson chi-square tests alongside sparse-event (`a<5`, `E<5`, Wald CI width ratio `>10`) flags.
- **Residual `prod_ai` synonym variants documented (Phase 2):** Three unmapped `prod_ai` strings containing canonical INNs (`PONATINIB\PONATINIB HYDROCHLORIDE`: `97` `PS` cases; `NILOTINIB HYDROCHLORIDE ANHYDROUS`: `4` `PS` cases; `SUNITINIB MALEATE`: `1` `PS` case) remain outside the locked synonym dictionary and are disclosed in Limitations without altering Milestone 2 counts.
