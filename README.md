# tki-cardiotoxicity-pv

Structure-Informed TKI Cardiotoxicity Pharmacovigilance (Layer 1) and GxP-Aligned Verification Harness (Layer 2).

Archive: Zenodo Concept DOI [10.5281/zenodo.25560577](https://doi.org/10.5281/zenodo.25560577) (v2.1.0: [10.5281/zenodo.25560578](https://doi.org/10.5281/zenodo.25560578); see [CITATION.cff](CITATION.cff)).

## Summary

This repository evaluates whether substituting static monomeric AlphaFold DB v6 (AFDB v6) predictions for experimental PDB/KLIFS structures alters tyrosine kinase inhibitor (TKI) cardiotoxicity triage across 12 FDA AEMS/FAERS quarters (`2023Q4`–`2026Q3`), paired with an automated Python verification harness and controlled fault-injection benchmark.

- **Pharmacovigilance (`v2.1`):** `4,893,575` raw `DEMO` rows deduplicated to `4,224,973` unique cases (`27,088` rows matching `58,402` distinct cumulative deleted `caseid`s excluded; `641,514` cross-quarter duplicates removed) across eight oral TKIs (imatinib, dasatinib, nilotinib, ponatinib, bosutinib, asciminib, sunitinib, axitinib) and three cardiac outcome domains using investigator-curated MedDRA PT lists (not validated SMQs).
  - Primary-suspect (`PS`) broad-term examples: nilotinib QT/TdP `a=50`, ROR `11.71` (`8.84–15.52`), IC025 `2.90`; ponatinib arterial occlusive `a=129`, ROR `4.06` (`3.40–4.85`), IC025 `1.65`; dasatinib pleural effusion (positive benchmark) `a=406`, ROR `38.07` (`34.32–42.21`), IC025 `4.85`.
  - Asciminib arterial occlusive disproportionality attenuated from ROR `4.02` (`IC025 1.63`) in full database to ROR `1.13` (`0.88–1.44`, `IC025 -0.24`) under CML `INDI`-restriction.
  - Primary negative controls: appendicitis (`0/8` positive IC025) and carpal tunnel syndrome (`0/8`); inguinal hernia (`1/8`, imatinib `a=6`, ROR `3.69`, `IC025 0.19`; `0/12` quarters positive).
- **Structural Route A (`ABL1`, `KDR`):** Static monomeric AFDB v6 (`AF-P00519-F1-model_v6.cif`, `DFG-in-like`) clashed heavily with `DFG=out` Type II ABL1 inhibitors under prespecified KLIFS 85-residue pocket alignment (`54.0` vs. `3.67` mean clashes at `s=0.75`; `14.73×` raw, `11.13×` atom-normalized), attenuating normalized rank concordance to Kendall `τb=0.60` (exact `p=0.13611`) compared with raw clashes (`τb=0.9661`, `p=0.00556`) and whole-domain sensitivity (`τb=1.00`, `p=0.00278`). Note that PDB `1IEP` and `3OXZ` are *Mus musculus* Abl1 (`P00520`, KLIFS `532`, 85/85 pocket residues identical to human `P00519`), and `asciminib` is excluded as an allosteric myristoyl-pocket inhibitor.
- **Structural Route B (`hERG`/`KCNH2`):** Isolated from KLIFS via a fail-closed guard (`StructuralRoutingError`). Monomeric `AF-Q12809-F1-model_v6.cif` lacks homotetrameric `C4` pore geometry (`5VA1`, `5VA2`, `5VA3`; opposing `Y652–Y652` `15.63–16.41 Å`, `F656–F656` `17.05–17.60 Å`). All-linked ChEMBL `CHEMBL240` auditing captured `33` records across `10` documents and `26` assays (including dasatinib salt form `CHEMBL5416410`, median `IC50` `32.98 µM`, raising exact-IC50 coverage to `6/8` TKIs).
- **Verification Harness (Groups 1–9):** `39/39` pytest tests pass locally (`33/33` offline tests in GitHub Actions CI, excluding `6` data-dependent tests that require gitignored local FDA/PDB/AFDB binaries). Group 8 detected `8/8` seeded faults (`0/8` false positives): `FI-01`, `FI-05`, `FI-06`, and `FI-07` invoke production unit guards directly; `FI-02`, `FI-03`, and `FI-04` execute DuckDB SQL deduplication, cumulative `DELETE` exclusion, and `role_cod` filtering on deterministic Parquet fixtures; and `FI-08` invokes the Kabsch residue-correspondence guard (`AlignmentCorrespondenceError`).

## Disclaimers and AI Disclosure

- **Not GxP-validated:** This repository is an independent research prototype. It is **not** GxP-validated, GxP-certified, or GxP-compliant. Passing automated pytest checks reflects software verification mapped to selected ALCOA+ and CIOMS Working Group XIV principles, not regulatory computerised system validation.
- **No causal claims:** FAERS/AEMS disproportionality metrics measure spontaneous reporting associations only and do not establish incidence, clinical relative risk, or causality.
- **Structural interpretation:** AlphaFold pLDDT is a coordinate confidence score, not a binding or toxicity score. Rigid-body steric clashes measure static geometric mismatch only, never binding incompatibility.
- **AI assistance:** An automated coding assistant drafted code, audit scripts, and manuscript prose under human-authored study instructions. All reported numbers trace programmatically to executed JSON/CSV artifacts verified by `scripts/audit_manuscript_numbers.py`.

## Environment Setup

Pinned to Python 3.12 (`.python-version`) and managed with `uv` (`pyproject.toml`):

```bash
# macOS / Linux / Windows (uv)
uv sync --python 3.12 --frozen
```

## Reproduction Steps

### macOS / Linux

```bash
# 1. Verify live endpoints, drug identifiers, structural accessions, and references
uv run python scripts/preflight_check.py

# 2. Download verified FDA AEMS/FAERS quarters (2023Q4-2026Q3) with Accept-Encoding: identity
uv run python scripts/fetch_all_quarters.py

# 3. Convert verified ZIPs to ZSTD Parquet and run multi-quarter pipeline
uv run python scripts/convert_verified_zips.py
uv run python -m pv_pipeline.multi_quarter_pipeline

# 4. Run structural analyses (Route A and Route B) and concordance evaluation
uv run python -m structural_layer.fetch_structures
uv run python -m structural_layer.route_a_kinases
uv run python -m structural_layer.route_b_herg
uv run python -m triage_eval.triage_comparison

# 5. Run independent audits, rebuild figures/tables/package/exports, and run pytest
uv run python scripts/audit_phase2_data.py
uv run python scripts/audit_phase3_structural.py
uv run python scripts/audit_phase4_5_bio_stats.py
uv run python scripts/audit_phase6_temporal.py
uv run python scripts/build_publication_assets.py
uv run python scripts/build_publication_package.py
uv run python scripts/export_submission_files.py
uv run python scripts/audit_manuscript_numbers.py
uv run pytest -v
```

### Windows (PowerShell)

```powershell
# 1. Verify live endpoints, drug identifiers, structural accessions, and references
.venv\Scripts\python.exe scripts\preflight_check.py

# 2. Download verified FDA AEMS/FAERS quarters (2023Q4-2026Q3) with Accept-Encoding: identity
.venv\Scripts\python.exe scripts\fetch_all_quarters.py

# 3. Convert verified ZIPs to ZSTD Parquet and run multi-quarter pipeline
.venv\Scripts\python.exe scripts\convert_verified_zips.py
.venv\Scripts\python.exe -m pv_pipeline.multi_quarter_pipeline

# 4. Run structural analyses (Route A and Route B) and concordance evaluation
.venv\Scripts\python.exe -m structural_layer.fetch_structures
.venv\Scripts\python.exe -m structural_layer.route_a_kinases
.venv\Scripts\python.exe -m structural_layer.route_b_herg
.venv\Scripts\python.exe -m triage_eval.triage_comparison

# 5. Run independent audits, rebuild figures/tables/package/exports, and run pytest
.venv\Scripts\python.exe scripts\audit_phase2_data.py
.venv\Scripts\python.exe scripts\audit_phase3_structural.py
.venv\Scripts\python.exe scripts\audit_phase4_5_bio_stats.py
.venv\Scripts\python.exe scripts\audit_phase6_temporal.py
.venv\Scripts\python.exe scripts\build_publication_assets.py
.venv\Scripts\python.exe scripts\build_publication_package.py
.venv\Scripts\python.exe scripts\export_submission_files.py
.venv\Scripts\python.exe scripts\audit_manuscript_numbers.py
.venv\Scripts\python.exe -m pytest -v
```

Raw FDA archives (`data/raw/`), processed Parquet tables (`data/processed/`), DuckDB files, and downloaded structure binaries (`data/structures/`) are excluded from Git via `.gitignore`. Third-party public data remain subject to their respective source terms (FDA, RCSB PDB, KLIFS, AlphaFold DB v6, ChEMBL).

## Repository Structure

```text
tki-cardiotoxicity-pv/
├── AGENTS.md                   # Binding writing, B&W, integrity, and Git rules
├── LICENSE                     # MIT license for repository code and docs
├── PROTOCOL.md                 # Study contract (v2.1)
├── README.md
├── pyproject.toml              # Python 3.12 dependencies (uv)
├── references.bib              # 16 Crossref/HTTP-verified references
├── docs/                       # Study protocol, source register, decisions log, governance mapping
├── src/
│   ├── pv_pipeline/            # FAERS/AEMS download, ingest, normalize, stats, multi-quarter pipeline
│   ├── structural_layer/       # Route A kinases (KLIFS) & Route B hERG/KCNH2 isolation
│   ├── triage_eval/            # Exact permutation concordance & rank displacement
│   └── verification_harness/   # Integrity checks, audit log, control definitions
├── scripts/                    # Fetch, conversion, audits, asset/package/export builders
├── tests/                      # Pytest Groups 1–9 (39 tests)
├── artifacts/                  # Executed JSON/CSV/MD audit outputs and lineage manifests
├── manuscript/                 # Source manuscript, supplement, figures, and tables
└── publication/                # Allowlisted, sanitized submission package & .zenodo.json
```

## Key Documents

- Study protocol: [PROTOCOL.md](PROTOCOL.md)
- Verified source register and bibliography: [docs/source_register.csv](docs/source_register.csv), [references.bib](references.bib)
- Governance mapping and decisions log: [docs/governance_mapping.md](docs/governance_mapping.md), [docs/decisions_log.md](docs/decisions_log.md)
- Independent audit report and failure closure: [artifacts/independent_audit_report.md](artifacts/independent_audit_report.md), [artifacts/audit_failure_closure.md](artifacts/audit_failure_closure.md)
- Manuscript and supplementary material: [manuscript/manuscript.md](manuscript/manuscript.md), [manuscript/supplementary_material.md](manuscript/supplementary_material.md)

## Author

Kaled Bouchagraoui, Independent Researcher  
ORCID: https://orcid.org/0009-0002-0808-5929  
Email: kaledbouchagraoui7@gmail.com  
License: MIT (code and documentation)
