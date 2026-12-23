# Decisions Log

Chronological record of scientific, methodological, and engineering decisions during Milestone 1.

## D001 — Dual-Route Structural Framing (2026-12-22)
- **Context:** Provisional primary outcome is QT prolongation / Torsade de Pointes (mechanistically linked to hERG/KCNH2, a non-kinase tetrameric potassium ion channel excluded from KLIFS), whereas the original research question named PDB/KLIFS kinase pockets (ABL1, VEGFR2/KDR).
- **Decision:** Retain QT prolongation / TdP as the primary outcome and refine the primary research question into two explicit structural routes: Route A (ABL1 and VEGFR2/KDR kinases via PDB/KLIFS vs. AlphaFold DB v6) and Route B (hERG/KCNH2 non-kinase ion channel via cryo-EM tetrameric PDB vs. monomeric AlphaFold DB v6, explicitly excluded from KLIFS).
- **Consequence:** Preserves the original study objective while preventing scientifically invalid routing of hERG through a kinase pocket database.

## D002 — Milestone 1 Structural Implementation Boundary (2026-12-22)
- **Context:** Full 3D pocket alignment and docking/interaction fingerprinting require downloading multiple CIF/PDB files and selecting conformational state benchmarks.
- **Decision:** In Milestone 1, verify live API endpoints, exact accessions, KLIFS structure counts, and AlphaFold DB v6 availability in `scripts/preflight_check.py`. Defer full 3D alignment and triage rank-shift scoring to Milestone 2.

## D003 — Selection of Latest Complete FAERS Quarter (`2026Q3`) (2026-12-22)
- **Context:** Direct parsing of `https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html` listed `faers_ascii_2026q3.zip` as the newest complete quarterly ASCII extract (`Last-Modified: Wed, 28 Oct 2026 20:28:53 GMT`, HTTP 200).
- **Decision:** Use `2026Q3` for the single-quarter Milestone 1 pilot. Note URL casing differs across quarters (`2026q3` lowercase vs. `2025Q4` uppercase), so discovery parses URLs verbatim from the FDA index page.

## D004 — Canonical ChEMBL Parent Mapping for Dasatinib (2026-12-22)
- **Context:** Initial ChEMBL query `pref_name__iexact=DASATINIB&limit=1` returned `CHEMBL5416410` rather than the anhydrous parent with bioactivity annotations.
- **Decision:** Resolved `molecule_hierarchy.parent_chembl_id` directly via ChEMBL API and recorded canonical parent `CHEMBL1421` (`DASATINIB ANHYDROUS`, ABL1 IC50 n=35) alongside `CHEMBL5416410`.

## D005 — Comparator Background and Drug Role Definitions (2026-12-22)
- **Decision:** Primary analysis uses `role_cod = 'PS'` (Primary Suspect) against the full deduplicated FAERS `2026Q3` quarter. Prespecified sensitivity analyses: (1) `PS + SS` against full FAERS `2026Q3`; (2) within-class TKI comparator (`PS` only, each TKI vs. the other 3 TKIs); (3) indication-restricted subset if `INDI.indi_pt` completeness and comparability permit.

## D006 — Statistical Conventions and Zero-Cell Policy (2026-12-22)
- **Decision:** Implement WHO-UMC Norén et al. (2013) shrunk `IC` and `IC025` (plus exact Gamma posterior 2.5th percentile cross-check). Report unadjusted exact ROR, PRR, and Pearson chi-square (1 df) when all 2×2 cells > 0. When any cell is zero, set unadjusted ROR/PRR to `None`, set `zero_cell = True`, and report Haldane-Anscombe (`+0.5`) adjusted values in separate columns without silent substitution.

## D007 — Control Calibration Strategy (2026-12-22)
- **Decision:** Use FDA-labeled positive controls (dasatinib–pleural effusion as non-cardiac benchmark, nilotinib–QT prolongation/TdP, ponatinib–arterial occlusive events). Assess proposed negative controls (inguinal hernia, hallux valgus) both biologically and empirically in `2026Q3`; evaluate higher-count mechanical negative control only if counts are near-zero. Separate deterministic synthetic calibration tests (`@pytest.mark.synthetic`) from live single-quarter FAERS empirical checks (`@pytest.mark.live_faers`) in Test Group 4.

## D008 — Python 3.12 Environment Pinning (2026-12-22)
- **Context:** Default `uv sync` selected CPython 3.14.9, whereas the study specifies Python 3.12.
- **Decision:** Pinned `.python-version` to `3.12` and installed packages sequentially into `.venv` to avoid saturating constrained download bandwidth.

## D009 — Gzip/Byte-Range Download Corruption Caught by Integrity Check (2026-12-22)
- **Context:** The first `faers_ascii_2026q3.zip` download resumed a partial Python `requests` file (2.47 MB) using `curl.exe -C -`. Extraction failed with `zlib.error: Error -3 while decompressing data: invalid code lengths set`. Live `GET` header inspection revealed FDA's Qlik endpoint returns `Content-Encoding: gzip`, causing `requests` to decompress bytes on the fly while `curl.exe -C -` appended raw compressed bytes.
- **Decision:** Deleted the corrupted archive, re-downloaded cleanly from byte 0 using `curl.exe -H "Accept-Encoding: identity" -C -` (62,624,514 bytes, SHA-256 `8e08c7280389f3b18497646f267c0d1c74127cc19e0e2922be4808ef700b9d33`), verified zero CRC errors across all archive members, and added `"Accept-Encoding": "identity"` to `src/pv_pipeline/download.py`.

## D010 — PyArrow Streaming Ingestion After DuckDB 2.0.1 `read_csv` Hang (2026-12-22)
- **Context:** `duckdb 2.0.1` `read_csv(..., delim='$', quote='', escape='')` stalled for >3 minutes on `ASCII/DEMO26Q3.txt` (even single-threaded), whereas raw line counting took 0.22 s. Additionally, `Deleted/DELETE26Q3.txt` was discovered to be headerless with a blank first line followed by numeric `caseid` strings.
- **Decision:** Switched raw `$`-delimited ASCII parsing in `src/pv_pipeline/ingest.py` to streaming `pyarrow.csv.open_csv(..., delimiter='$', quote_char=False, escape_char=False)` writing ZSTD-compressed Parquet (0.34 s for `DEMO26Q3.txt`), with exact raw-line-count reconciliation and explicit blank-line handling for `DELETE26Q3.txt`. DuckDB executes all downstream deduplication, joins, and contingency-table aggregations directly over Parquet.

## D011 — Empirical Drug Synonym Additions from FAERS 2026Q3 (2026-12-22)
- **Context:** Direct inspection of `DRUG26Q3.txt` revealed real marketed names and salt variants beyond initial baseline labels: `IMKELDI` (imatinib oral solution), `DANZITEN` (nilotinib, 73 PS cases), `NILOTINIB HYDROCHLORIDE MONOHYDRATE` (3 SS rows), and `NILOTINIB HYDROCHLORIDE HYDRATE` (4 concomitant rows with blank `prod_ai`), plus `IMATINIB.` (trailing period, 1 SS row).
- **Decision:** Added these observed exact tokens to `TKI_SYNONYMS` in `src/pv_pipeline/normalize.py` and tracked `drugname` fallback matches explicitly (4 matched TKI rows in `2026Q3`).

## D012 — Single-Quarter Negative Control Sparsity Assessment (2026-12-22)
- **Context:** Direct querying of `REAC26Q3.txt` across all 421,401 deduplicated cases returned: `Inguinal hernia` n=104, `Hallux valgus` n=0, `Umbilical hernia` n=79, and `Lipoma` n=57. Across all four TKIs combined (`PS` and `PS+SS`), all four mechanical negative controls had `a=0` in `2026Q3`.
- **Decision:** Retained `Inguinal hernia` and `Hallux valgus` in primary outputs and Test Group 4, and logged `Umbilical hernia` and `Lipoma` as supplemental candidates. Documented clearly that `Hallux valgus` lacks statistical power in a single FAERS quarter and requires multi-quarter pooling (or evaluation of a higher-frequency mechanical/non-pharmacological control) in Milestone 2. Note that `Cataract` (n=1,417) was inspected and rejected as a TKI negative control candidate because ocular toxicity, corticosteroid co-medication, and age confounding could produce non-null associations.

## D013 — Milestone 2 Expansion to 12 FAERS Quarters (`2023Q4`–`2026Q3`) (2026-12-22)
- **Context:** Revised Milestone 2 protocol requires greater rare-event statistical power and seasonal stability than a 4-quarter window.
- **Decision:** Expand observation window to 12 consecutive quarters (`2023Q4`–`2026Q3`). All 12 official FDA URLs verified HTTP 200 live on 2026-12-22 (noting uppercase `Q` in `Q4` filenames and lowercase `q` in `Q1`–`Q3`). Every quarter requires `Accept-Encoding: identity` download, SHA-256 checksum, `zipfile.testzip()` CRC check, and `ASC_NTS.pdf`/`Readme.pdf` inspection prior to ingestion. Not yet downloaded.

## D014 — Eight-Compound PV Cohort Separated from Structurally Eligible Subset (2026-12-22)
- **Context:** Expanding to 8 compounds (`imatinib`, `dasatinib`, `nilotinib`, `ponatinib`, `bosutinib`, `asciminib`, `sunitinib`, `axitinib`; all `2026Q3` `PS` counts verified locally) broadens both BCR-ABL1 and VEGFR2/KDR coverage.
- **Decision:** Explicitly separate the 8-compound PV cohort from the Route A KLIFS ATP-pocket structural subset. `Asciminib` (`PS=279` in `2026Q3`) binds the allosteric myristoyl (STAMP) pocket and is **excluded** from KLIFS ATP-pocket structural transplantation while remaining in the PV active-comparator cohort. `Bosutinib`, `sunitinib`, and `axitinib` require live RCSB/KLIFS co-crystal verification before Milestone 2 structural execution.

## D015 — Non-Independence, Missing Structural Evidence, and Prohibition of Mean-Rank Composite (2026-12-22)
- **Decision:** Primary statistical unit is the unique `(drug, outcome_domain)` pair within a single analysis stratum. Repeated observations across sensitivity strata, outcomes, or PDB structures are never pooled as independent. Missing structural evidence is never imputed or penalized with arbitrary zeros. FAERS disproportionality and structural descriptors remain strictly independent dimensions; no arbitrary mean-rank or weighted composite score is permitted. Small-$k$ ($k \le 8$) rank concordance uses exact permutation p-values and exact per-compound $\Delta r_i$.

## D016 — Experimental Ligand Transplantation and Steric Clash Sensitivity Protocol (2026-12-22)
- **Decision:** Prespecify UniProt-numbered KLIFS 85-residue pocket C$\alpha$ Kabsch alignment, symmetric omission of missing residues, and heavy-atom rigid-body ligand transplantation. Clash threshold: $d_{ij} < s \times (r_{\text{vdW},i} + r_{\text{vdW},j})$ (Bondi radii, primary $s=0.75$, sensitivity $s=0.70, 0.80$, backbone vs. all-heavy-atom, and cross-PDB experimental-to-experimental baseline). Static clashes measure geometric mismatch only, not proof of binding incompatibility.

## D017 — hERG/KCNH2 AFDB v6 Monomer vs. Separately Distributed Multimer Distinction (2026-12-22)
- **Decision:** Route B (`KCNH2`/`Q12809`) remains strictly independent of KLIFS (`StructuralRoutingError` guard). Prespecify exact standard AlphaFold DB `v6` monomeric entry (`AF-Q12809-F1-model_v6.cif`), explicitly distinguished from any separately distributed multimer/oligomer datasets. Evaluate oligomeric comparability against experimental cryo-EM homotetramers (`5VA1`, `5VA2`, `5VA3`), marking inter-subunit pore distances `undefined_in_monomer`.

## D018 — Retirement of `Hallux valgus` and Replacement Negative Controls (2026-12-22)
- **Decision:** Retire `Hallux valgus` (`n=0` in `2026Q3`) from Milestone 2 negative controls. Retain `Inguinal hernia` (`n=104`) and add `Appendicitis` (`n=258`) and `Carpal tunnel syndrome` (`n=237`) as primary negative controls (with `Umbilical hernia` `n=79` and `Lipoma` `n=57` kept as exploratory diagnostics), explicitly documenting potential confounding caveats (e.g., edema/fluid-retention checks for carpal tunnel syndrome; age/immunosuppression for appendicitis).

## D019 — Pytest Group 8 Controlled Fault-Injection Specification (2026-12-22)
- **Decision:** Prespecify `tests/test_08_fault_injection.py` with 8 seeded fault scenarios (`FI-01`–`FI-08`) run on isolated temporary/synthetic fixtures, measuring seeded-fault detection rate (recall), false-negative count, false-positive rate on clean control runs, and downstream numerical distortion ($\Delta \text{ROR}$, $\Delta \text{IC}_{025}$, $\Delta \text{RMSD}$, $\Delta \text{clash\_count}$, $\Delta r$).

## D020 — Protocol v2.0.1 Live 8-TKI Verification and Drug × Target Eligibility Matrix (2026-12-22)
- **Context:** Live API queries (`scripts/verify_added_tkis.py`, saved to `artifacts/added_tkis_preflight.json`) resolved RxNorm, PubChem, ChEMBL canonical parent IDs, openFDA labels, and RCSB co-crystals for all four added TKIs (`bosutinib` `CHEMBL288441` / `3UE4`; `asciminib` `CHEMBL4208229` / allosteric `8SSN`, `5MO4`; `sunitinib` `CHEMBL535` / KDR `4AGD`; `axitinib` `CHEMBL1289926` / ABL1 `4WA9` & KDR `4AG8`).
- **Decision:** Locked Drug × Target eligibility matrix in `PROTOCOL.md` v2.0.1: `ABL1` ATP-pocket subset $n=6$ (3 Type II: imatinib, nilotinib, ponatinib; 3 Type I: dasatinib, bosutinib, axitinib); `KDR` ATP-pocket subset $n=2$ (sunitinib, axitinib). `Asciminib` explicitly marked `structurally_ineligible_allosteric_site`; missing kinase co-crystals marked `missing_experimental_complex`.

## D021 — FDA AEMS Transition and 12-Quarter Schema-Drift Audit (2026-12-22)
- **Context:** FDA launched the FDA Adverse Event Monitoring System (AEMS) on March 11, 2026, retaining legacy `faers_ascii_YYYYqN.zip` extract conventions across `2023Q4`–`2026Q3`.
- **Decision:** Documented AEMS transition explicitly in Protocol v2.0.1 and implemented per-quarter schema-drift auditing (`artifacts/schema_drift_audit.json`) across `DEMO`, `DRUG`, `REAC`, `OUTC`, `INDI`, and `DELETE` before global DuckDB deduplication.

## D022 — Indication-Stratified Within-Class Comparators (2026-12-22)
- **Decision:** Added CML 6-TKI (`imatinib`, `dasatinib`, `nilotinib`, `ponatinib`, `bosutinib`, `asciminib`) and RCC 2-TKI (`sunitinib`, `axitinib`) within-class comparators alongside All-8 TKI and `INDI`-restricted sensitivities to reduce cross-indication confounding.

## D023 — Route B hERG ChEMBL Biochemical Anchor (2026-12-22)
- **Decision:** Paired Route B oligomeric boundary-condition findings (`AF-Q12809-F1-model_v6.cif` monomer vs. cryo-EM `5VA1`/`5VA2`/`5VA3` tetramers) with verified ChEMBL exact-relation (`=`, `nM`) `hERG` IC50 records across the 8-TKI cohort (5/8 with exact records; 3/8 disclosed as absent in this query without implying inactivity).

## D024 — `fetch_all_quarters.py` Path Bug Fix and DNS-Safe Retry Policy (2026-12-22)
- **Context:** Initial `scripts/fetch_all_quarters.py` used `ROOT = Path(__file__).resolve().parents[2]` (writing to `scratch/data/raw/` instead of `tki-cardiotoxicity-pv/data/raw/`) and wiped partial `.part` files on DNS `curl rc=6` exhaustion.
- **Decision:** Corrected `ROOT = parents[1]`, preserved partial `faers_ascii_2024q1.zip.part`, updated retry logic so only CRC/zlib failures trigger clean restarts from byte 0, and relaunched with verified `2026Q3` pre-seeded.

## D025 — Pre-Publication Freeze and Independent Multi-Agent Audit (2026-12-23)
- **Context:** Prior to publication-grade submission, Milestone 2 was frozen at commit `fc24d944cb04c30aa8e9088ebc89deb714c8f945` (tag `milestone-2-freeze`, branch `audit/milestone2-pub`, manifest `artifacts/freeze_manifest.json`) and audited independently across data SQL, structural alignment, ChEMBL/sources, statistics/fault-injection, and exploratory temporal stability.
- **Decision:** Preserved all original `PASS`/`FAIL`/`NOT VERIFIED` findings verbatim (`56 PASS`, `8 FAIL`, `0 NOT VERIFIED`) in `artifacts/independent_audit_results.json` and `artifacts/independent_audit_report.md` without hiding defects.

## D026 — Removal of `10.0 A` Centroid Cutoff Bug and Addition of KLIFS 85-Residue Pocket Mode (2026-12-23)
- **Context:** Phase 3 audit (`STR-06`) identified that `count_bondi_clashes` clipped clashes in 29 evaluations because 5 co-crystallized ligands exceed `10.0 A` radius from centroid (`1IEP` `11.321 A`, `3UE4` `10.903 A`, `3OXZ` `10.844 A`, `3CS9` `10.172 A`, `2GQG` `10.114 A`).
- **Decision:** Changed `cutoff_from_centroid_A` default in `src/structural_layer/route_a_kinases.py` to `None` (exact all-receptor distances), added normalized clash metrics (`clash_pairs_per_heavy_atom`, `clashing_ligand_atoms_pct`, `sum_vdw_overlap_A`), implemented dual-mode KLIFS 85-residue pocket alignment alongside whole-domain alignment, and rebuilt `artifacts/structural_comparison.json` and `artifacts/triage_rank_shifts.json`.

## D027 — Live KLIFS `DFG`, `aC_helix`, and Species Reconciliation (2026-12-23)
- **Context:** Phase 3 audit (`STR-03`, `STR-03C`, `STR-04B`, `STR-07`, `STR-07B`) found `null` KLIFS annotations in Milestone 2 outputs, *Mus musculus* species for `1IEP`/`3OXZ` (`P00520`, KLIFS `kinase_ID=532`), `DFG=out-like` for `3UE4`/`4WA9` (called `DFG-in_like` by the `10.5 A` heuristic), and `DFG=out`/`aC_helix=in` for KDR `4AGD`/`4AG8` (labeled `Type I`).
- **Decision:** Updated `fetch_structures.py` to query both Human `392` and Mouse `532` (plus KDR `485`) with explicit preferred chains (`3CS9` chain A, `4WA9` chain B), populated live annotations for all 8/8 PDBs, and flagged heuristic-vs-KLIFS mismatches explicitly in code and manuscript.

## D028 — All-Linked ChEMBL hERG Records and `source_register.csv` RFC-4180 Fix (2026-12-23)
- **Context:** Phase 4A found that dasatinib parent `CHEMBL1421` has `0` hERG records, whereas linked child form `CHEMBL5416410` carries `8` records (`4` exact-nM `IC50`: `14300.0`–`50118.72 nM`, median `32.98 uM`). Phase 4B found unquoted commas in PubChem URLs `S12`–`S15` breaking naive CSV parsing.
- **Decision:** Quoted URLs `S12`–`S15`, updated `S16`–`S19`/`S45`–`S48`, populated `structural_comparison.json` and Figure 4A with all-linked exact-nM `IC50` coverage (`6/8` TKIs), and added the complete 33-row assay-level table (`Table 5`).

## D029 — Multiplicity, Sparsity, Synthetic Benchmark Scope, and Exploratory Temporal Stability (2026-12-23)
- **Context:** Phases 5 and 6 quantified multiple-comparison sensitivities (core `24`: raw `15`, BH-FDR `15`, Bonferroni `12`), sparse-event rates (`48.75%` of `480` rows have `a<5`), Group 8 guard scope (`4` production unit guards vs. `4` synthetic checks), and quarterly/annual `PS` temporal persistence (`artifacts/temporal_stability.json`).
- **Decision:** Reported all temporal analyses strictly as `EXPLORATORY`, disclosed multiplicity/sparsity limits and `prod_ai` uncaptured variants (`102` `PS` cases), and recorded `FI-01`–`FI-08` guard scope verbatim in Table 4 and Methods/Discussion.

## D030 — Single-Source Derived Metrics and Publication Asset Rebuild (2026-12-23)
- **Decision:** Created `artifacts/derived_metrics.json` via `scripts/build_audit_synthesis.py` so derived ratios, fold changes, and attenuations trace programmatically to executed JSON artifacts, updated `scripts/build_publication_assets.py` (B&W Figures 1–4, Tables 1–6), and re-audited all manuscript numbers via `scripts/audit_manuscript_numbers.py`.

