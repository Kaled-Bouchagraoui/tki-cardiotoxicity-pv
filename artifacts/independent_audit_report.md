# Independent Publication Audit Report (Phases 1–6 and Phase 7 Reconciliation)

**Repository:** `tki-cardiotoxicity-pv`  
**Frozen baseline:** Commit `fc24d944cb04c30aa8e9088ebc89deb714c8f945`, tag `milestone-2-freeze`, branch `audit/milestone2-pub`  
**Audit totals (original independent audit, preserved verbatim):** 64 checks across Phases 1–6 (`56 PASS`, `8 FAIL`, `0 NOT VERIFIED`).  
**Phase 7 disposition of original `FAIL` findings:** `4` resolved in code/data (`STR-03C`, `STR-06`, `P4A_CHEMBL_HERG_DASATINIB`, `P4B_SOURCE_REGISTER_TOTAL`) and `4` documented and reconciled in artifacts/manuscript (`STR-03`, `STR-04B`, `STR-07`, `STR-07B`).

This report records every finding from Phases 1–6, including defects discovered in Milestone 2 outputs. Automated verification and independent audits do not constitute regulatory GxP validation, certification, or compliance.

---

## Summary by Phase

| Phase | PASS | FAIL | NOT VERIFIED | Key Findings |
| --- | ---: | ---: | ---: | --- |
| Phase 1 — Freeze | 1 | 0 | 0 | 77 files committed, 0 raw binaries staged, 21 artifact SHA-256 hashes recorded |
| Phase 2 — Data Audit | 24 | 0 | 0 | `4,224,973` cases and all 7 strata / 480 rows reproduced identically via independent DuckDB SQL |
| Phase 3 — Structural Audit | 8 | 6 | 0 | Caught `10.0 A` centroid cutoff clipping (29 cases), missing KLIFS annotations, Mouse `1IEP`/`3OXZ` species, `10.5 A` DFG heuristic mismatch, and KDR `DFG=out` labeling |
| Phase 4 & 5 — Bioactivity, Source & Stats | 22 | 2 | 0 | Caught dasatinib `CHEMBL5416410` (8 hERG records, 4 exact IC50s), `S12`–`S15` unquoted CSV commas, `S17` omission; `references.bib` 16/16 PASS; 480/480 stats exact |
| Phase 6 — Temporal Stability (`EXPLORATORY`) | 1 | 0 | 0 | Exact partition summing to `4,224,973` across 12 quarters (`672` rows) and 4 annual buckets (`224` rows) |
| **Total** | **56** | **8** | **0** | All 8 original `FAIL` items traced and remediated or reconciled |

---

## Phase 1 — Freeze (`1 PASS / 0 FAIL / 0 NOT VERIFIED`)

- `P1_FREEZE_AND_BRANCH` (`PASS`): Milestone 2 state was committed at `fc24d944cb04c30aa8e9088ebc89deb714c8f945`, tagged `milestone-2-freeze`, and branched to `audit/milestone2-pub` with zero raw `.zip`, `.txt`, `.parquet`, `.duckdb`, or `.cif` binaries staged. Environment versions (Python `3.12.10`, 27 packages) and 21 SHA-256 checksums are recorded in `artifacts/freeze_manifest.json`.

---

## Phase 2 — Independent Data Audit (`24 PASS / 0 FAIL / 0 NOT VERIFIED`)

Standalone DuckDB SQL (`scripts/audit_phase2_data.py`, zero imports from `multi_quarter_pipeline.py`) audited all 12 quarterly Parquet folders (`72` files):

- **Deduplication (`P2-03`–`P2-10`, all `PASS`):** `4,893,575` raw `DEMO` rows minus `27,088` rows matching `58,402` distinct cumulative deleted `caseid`s (`58,623` raw deleted rows) minus `641,514` cross-quarter duplicates yielded exactly `4,224,973` retained rows (`total == distinct caseid == distinct primaryid`). Zero retained `caseid`s appeared in the deleted union. Symmetric difference against stored `pooled_m2/demo_dedup_all.parquet` was `0`.
- **Composite join key (`P2-11`–`P2-13`, all `PASS`):** `multi_quarter_pipeline.py` joins `DRUG`, `REAC`, `OUTC`, and `INDI` on `(primaryid, source_quarter)`. Raw `DEMO` contained `132` `primaryid`s spanning multiple quarters (`0` mapped to multiple `caseid`s) and `123` top-rank ties broken by `source_quarter DESC`. Joining on `primaryid` alone would have added `+929` `DRUG`, `+406` `REAC`, `+106` `OUTC`, and `+458` `INDI` rows (sensitivity check found `0` diffs in core `PS` broad 2×2 counts).
- **Contingency tables (`P2-14`–`P2-16` and 7 stratum checks, all `PASS`):** All 12 pooled outcome totals, all 8 per-TKI `PS` counts, and all `480` rows across all 7 strata (`96`, `96`, `96`, `72`, `24`, `72`, `24`) matched `artifacts/multi_quarter_results.json` with `0` discrepancies.
- **Data-quality observations (`P2-17`, `PASS`, documented in Limitations):** `0` multi-TKI `PS` overlap cases; `2` within-quarter `caseid` duplicates; `3` uncaptured `prod_ai` strings containing canonical INNs (`PONATINIB\PONATINIB HYDROCHLORIDE`: `97` `PS` cases; `NILOTINIB HYDROCHLORIDE ANHYDROUS`: `4` `PS` cases; `SUNITINIB MALEATE`: `1` `PS` case; `102` total, `0.44%` of `23,354` all-8 TKI `PS` cases).

---

## Phase 3 — Structural Audit (`8 PASS / 6 FAIL / 0 NOT VERIFIED`)

Live KLIFS API responses (`structures_list`, `interactions_match_residues`, `structure_get_pocket`) and RCSB REST metadata were retrieved for all 8 Route A PDBs (`data/structures/klifs_audit_cache/`, gitignored). All 17 local CIF/PAE SHA-256 hashes matched `structural_lineage.json` (`STR-00` `PASS`). All 85 KLIFS pocket residues matched `100%` (`seq_mis=0`) between every PDB (including mouse `1IEP`/`3OXZ`) and human AFDB v6 CIFs (`STR-02` `PASS`). All 8 ligand CCD formulas and heavy-atom counts matched RCSB (`STR-04` `PASS`).

### Original `FAIL` Items and Phase 7 Resolution

1. **`STR-06_CENTROID_10A_CUTOFF_SENSITIVITY` (`FAIL` -> `RESOLVED_IN_PHASE7`):** `route_a_kinases.py` used a `10.0 A` radius cutoff from ligand centroid, clipping clashes in `29` evaluations because 5 ligands exceed `10.0 A` radius (`1IEP` `11.321 A`, `3UE4` `10.903 A`, `3OXZ` `10.844 A`, `3CS9` `10.172 A`, `2GQG` `10.114 A`). At whole-domain `s=0.75`, exact all-receptor counts changed: `1IEP` `45 -> 54`, `3CS9` `43 -> 45`, `3OXZ` `58 -> 66`, `3UE4` `0 -> 1`, `4AG8` `1 -> 2`. Fix: `cutoff_from_centroid_A=None` is now the default; rebuilt `structural_comparison.json` and `triage_rank_shifts.json` match Phase 3 exact values identically.
2. **`STR-03C_M2_MISSING_KLIFS_ANNOTATIONS` (`FAIL` -> `RESOLVED_IN_PHASE7`):** Milestone 2 `structural_comparison.json` recorded `null` for all 8 KLIFS annotations. Fix: rebuilt artifact now stores live `klifs_kinase_id`, `klifs_species`, `klifs_structure_id`, `klifs_resolution_A`, `klifs_dfg_annotation`, and `klifs_ac_helix_annotation` for all 8/8 PDBs.
3. **`STR-03_KLIFS_HUMAN_SPECIES_COVERAGE` and `STR-04B_ORGANISM_UNIPROT_CONCORDANCE` (`FAIL` -> `DOCUMENTED_AND_RECONCILED`):** `1IEP` (imatinib) and `3OXZ` (ponatinib) are *Mus musculus* Abl1 (`P00520`, KLIFS `kinase_ID=532`), absent from human `kinase_ID=392` queries. Both share 85/85 identical KLIFS pocket residues with human `ABL1` (`P00519`). Species and KLIFS IDs are now explicitly reported in `structural_comparison.json`, Table 3, `PROTOCOL.md` v2.1, and the manuscript.
4. **`STR-07_GEOM_10P5A_VS_ACTUAL_KLIFS_DFG` (`FAIL` -> `DOCUMENTED_AND_RECONCILED`):** The `10.5 A` `DFG-Phe CZ` to `aC-helix Glu CB` heuristic labeled `3UE4` (`7.42 A`) and `4WA9` (`8.15 A`) as `DFG-in_like`, whereas live KLIFS classifies both as `DFG=out-like`, `aC_helix=in`. Note `3CS9` reports `resolution=0` in KLIFS versus `2.21 A` in RCSB (`STR-03B` `PASS`).
5. **`STR-07B_KDR_TYPE_LABEL_VS_KLIFS_DFG` (`FAIL` -> `DOCUMENTED_AND_RECONCILED`):** `4AGD` (sunitinib) and `4AG8` (axitinib) carried Milestone 2 label `Type I`, whereas KLIFS classifies both `DFG=out`, `aC_helix=in` (low clashes vs. `DFG-in_like` AFDB `8.46 A` reflect ATP/hinge-proximal ligand binding: `4AGD` `0` pairs, `4AG8` `2` pairs exact).

### Whole-Domain vs. KLIFS 85-Residue Pocket Alignment (`STR-08` `PASS`)

Direction persisted (`Type II > Type I`), magnitude attenuated, and DFG-out RMSD dropped substantially (`1IEP` `4.980 -> 2.650 A`, `-46.79%`; `3CS9` `5.023 -> 2.639 A`, `-47.46%`):

- **Whole-domain exact (`s=0.75`):** Type II mean `55.0` pairs (`1.4352`/HA, `45.28%` atoms, `86.498 A` overlap sum) vs. Type I `2.67` pairs (`0.0926`/HA, `5.69%`, `2.916 A`); ratio `20.62x` raw, `15.50x` normalized; concordance `rho=1.0` (`p=0.00278`), `tau_b=1.0` (`p=0.00278`), max `|dr|=0.0`.
- **KLIFS 85-res pocket exact (`s=0.75`):** Type II mean `54.0` pairs (`1.4082`/HA, `41.76%` atoms, `85.741 A` overlap sum) vs. Type I `3.67` pairs (`0.1265`/HA, `9.08%`, `4.466 A`); ratio `14.73x` raw, `11.13x` normalized; raw concordance `rho=0.9856` (`p=0.00556`), `tau_b=0.9661` (`p=0.00556`), max `|dr|=0.5`; **normalized clashes/heavy-atom concordance drops to `rho=0.8286` (`p=0.05833`), `tau_b=0.60` (`p=0.13611`), max `|dr|=1.0`.**
- **By actual KLIFS `DFG` state (pocket exact `s=0.75`):** `in` (`n=1`, dasatinib) `1.0` pair (`0.0303`/HA); `out-like` (`n=2`, bosutinib/axitinib) `5.0` pairs (`0.1746`/HA); `out` (`n=3`, imatinib/nilotinib/ponatinib) `54.0` pairs (`1.4082`/HA).

### Route B hERG (`STR-09` `PASS`)

`assert_klifs_eligible` blocked `KCNH2`, `hERG`, `Q12809`, and `AF-Q12809-F1`. KLIFS returned HTTP 400 / no entries for `5VA1`, `5VA2`, and `5VA3`. `AF-Q12809-F1-model_v6.cif` remained monomeric (1 chain), while C4 assemblies of `5VA1`/`5VA2`/`5VA3` expanded to 4 chains reproducing pore RMSDs (`0.967`/`1.060`/`1.134 A`) and `Y652`/`F656` opposing distances identically.

---

## Phase 4 & 5 — Bioactivity, Source, Statistical & Verification Audit (`22 PASS / 2 FAIL / 0 NOT VERIFIED`)

### Phase 4A — Live ChEMBL hERG (`CHEMBL240`) Across All Linked Forms

Querying all `standard_type`s, relations, units, and linked parent/salt forms returned `33` raw records / `33` assay-level rows across `10` documents and `26` assays (`Table 5`):

- **`P4A_CHEMBL_HERG_DASATINIB` (`FAIL` -> `RESOLVED_IN_PHASE7`):** Parent `CHEMBL1421` (`DASATINIB ANHYDROUS`) has `0` records, but linked child form `CHEMBL5416410` (`parent_chembl_id=CHEMBL1421`) holds `8` hERG records: `4` exact-nM `IC50` (`14300.0`, `15848.93`, `50118.72`, `50118.72 nM`; median `32983.825 nM` / `32.98 uM`), `1` `AC50` (`27985.9 nM`, PMID `37468498`), and `3` `% Inhibition` (`6%`, `36%`, `77%`).
- **Other 7 TKIs (`PASS`, omitted non-exact records now disclosed):** Imatinib (`CHEMBL941`): `0` exact `IC50`, `2` qualitative records (`IC50`/`Ki`, null numeric value; `"Inhibition < 50% @ 10 uM..."`). Axitinib (`CHEMBL1289926`): `0` exact `IC50`, `1` censored `AC50 > 30000.0 nM` (PMID `37468498`). Nilotinib (`5` total, `3` exact `IC50`), ponatinib (`3` total, `2` exact `IC50`), bosutinib (`4` total, `1` exact `IC50`), asciminib (`4` total, `1` exact `IC50` plus `IC50 > 30000 nM`), sunitinib (`6` total, `5` exact `IC50`). Total TKIs with exact-nM `IC50` rose from `5/8` (parent-only) to `6/8` (all-linked), with `8/8` having at least one hERG record of any type.

### Phase 4B — Reference and Source Register Audit

- `references.bib`: `16 PASS / 0 FAIL / 0 NOT VERIFIED`.
- `docs/source_register.csv` (`P4B_SOURCE_REGISTER_TOTAL` `FAIL` -> `RESOLVED_IN_PHASE7`): Original audit logged `49 PASS / 1 FAIL` (`S17` omission of `CHEMBL5416410`) and `4` RFC-4180 CSV formatting defects (unquoted commas in PubChem URLs `S12`–`S15`). In Phase 7, `S12`–`S15` URLs were quoted and `S16`–`S19`/`S45`–`S48` updated; Python `csv.reader` confirms `51/51` rows (header + 50 entries) with `9` columns and `0` malformed lines.

### Phase 5 — Independent Permutation, Fault-Injection Scope, Multiplicity & Sparsity

- **Phase 5A (`3/3 PASS`):** Independent pure-`numpy`/`scipy` enumeration of all `6!=720` permutations reproduced Milestone 2 `ABL1` (`rho=0.9856`, `p=0.00556`; `tau_b=0.9661`, `p=0.00556`) and `KDR` (`k=2`, `p=1.0`, descriptive only) with `0` mismatches and `composite_score_created==False`.
- **Phase 5B (`8/8 PASS`):** `FI-01`–`FI-08` reproduced identically in mitigated and unmitigated modes. Audit scope classification: `4` scenarios (`FI-01`, `FI-05`, `FI-06`, `FI-07`) invoke production unit guards directly; `3` (`FI-02`, `FI-03`, `FI-04`) are synthetic post-hoc count checks (do not execute `multi_quarter_pipeline.py` SQL); `1` (`FI-08`) uses a synthetic 20-point RMSD threshold (does not invoke `route_a_kinases.py` mmCIF correspondence guards). Benchmark scope does not establish end-to-end GxP CSV validation, semantic MedDRA coding error detection, or confounding control.
- **Phase 5C (`3/3 PASS`):** Independent recomputation of all `480` rows (`ROR`, `PRR`, Pearson chi-square, p-value, `IC`, `IC025`, `IC975`, exact Gamma `IC025`) returned `0` mismatches. Descriptive multiplicity sensitivity (Pearson chi-square):
  - Core `8x3=24` broad cardiac tests (`PS` full): raw `15` (`13` positive), BH-FDR `q<0.05`: `15` (`13` positive), Bonferroni `p<0.05`: `12` (`12` positive; dropped dasatinib, asciminib, axitinib QT).
  - All `8x6=48` cardiac tests: raw `31` (`27` pos), BH `28` (`25` pos), Bonferroni `23` (`23` pos).
  - All `8x12=96` `PS` full tests: raw `41` (`37` pos), BH `33` (`33` pos), Bonferroni `29` (`29` pos).
  - Full `480` matrix (`m=466` valid): raw `205` (`125` pos), BH `162` (`108` pos), Bonferroni `110` (`81` pos).
  - Sparsity: `234/480` (`48.75%`) had `a<5` (`109` zero, `125` `1..4`), `232` had `E<5`, `114` had Wald CI width ratio `>10`. Core `24`: `5/24` (`20.83%`) `a<5` (`1` zero: axitinib QT `a=0`), `5` `E<5`, `3` CI ratio `>10` (bosutinib QT `50.47`, sunitinib QT `16.03`, ponatinib QT `16.01`). Negative controls with `IC025>0`: imatinib inguinal hernia (`a=6`, `ROR=3.695`, `IC025=0.194`).

---

## Phase 6 — Exploratory Temporal Stability (`1 PASS / 0 FAIL / 0 NOT VERIFIED`, `EXPLORATORY`)

All outputs in `artifacts/temporal_stability.json` are explicitly labeled `EXPLORATORY` descriptive stability checks (no causality or incidence claims). Exact partition check passed: `sum_12_quarters == sum_4_annual == 4,224,973` (`2023Q4_standalone=338,980`, `2024_full=1,337,545`, `2025_full=1,379,057`, `2026_Q1_Q3_partial=1,169,391`; `672` quarterly rows, `224` annual rows). Selected persistence counts (`PS`, `IC025>0`):

- Nilotinib QT/TdP broad: `8/12` quarters, `3/4` annual buckets (`a=50`).
- Nilotinib AOE broad: `12/12` quarters, `4/4` annual buckets (`a=313`).
- Ponatinib AOE broad: `8/12` quarters, `3/4` annual buckets (`a=120`).
- Dasatinib pleural effusion benchmark: `12/12` quarters, `4/4` annual buckets (`a=406`).
- Inguinal hernia negative control: `0/12` quarters and `0/4` annual buckets across all 8 TKIs.
