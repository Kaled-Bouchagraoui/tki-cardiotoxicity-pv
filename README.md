# tki-cardiotoxicity-pv

Structure-Informed TKI Cardiotoxicity Pharmacovigilance (Layer 1) and GxP-Aligned Verification Harness (Layer 2).

## Status

Milestone 1 complete (2026-12-22): study protocol drafted, live endpoints and primary literature verified, one genuine FDA FAERS quarterly ASCII extract (`2026Q3`) downloaded and processed (`421,401` deduplicated cases), disproportionality metrics calculated across three analytical views (`112` rows), lineage manifest written, and all four pytest verification groups passed (`22 passed in 5.73s`).

Multi-quarter scaling, 3D structural pocket alignment/scoring (Milestone 2), and manuscript drafting have not started.

## Disclaimer

This repository is an independent research prototype. It is **not** GxP-validated, GxP-certified, or GxP-compliant. Passing automated pytest checks reflects software verification aligned with selected ALCOA+ and CIOMS Working Group XIV principles, not regulatory computerised system validation. FAERS disproportionality metrics measure spontaneous reporting associations only and do not establish incidence, clinical relative risk, or causality.

## Environment Setup

Pinned to Python 3.12 (`.python-version`) and managed with `uv` (`pyproject.toml`):

```powershell
uv sync --python 3.12
```

Installed runtime versions verified in `artifacts/input_lineage.json`: Python `3.12.10`, `duckdb 2.0.1`, `pandas 3.1.2`, `pyarrow 27.0.0`, `scipy 1.18.1`, `requests 2.34.2`, `pytest 9.2.0`.

## Reproducing Milestone 1

```powershell
# 1. Verify live endpoints, drug identifiers, structural accessions, and references
.venv\Scripts\python.exe scripts\preflight_check.py

# 2. Download/extract FAERS 2026Q3 (use Accept-Encoding: identity for safe range resumes)
.venv\Scripts\python.exe -m pv_pipeline.download

# 3. Ingest ASCII -> ZSTD Parquet, deduplicate, normalize, and compute statistics
.venv\Scripts\python.exe -m pv_pipeline.pipeline

# 4. Run all four pytest verification groups
.venv\Scripts\python.exe -m pytest -v
```

Raw FDA archives (`data/raw/`), processed Parquet tables (`data/processed/`), and DuckDB files are excluded from Git via `.gitignore` and must never be committed.

## Repository Structure

```text
tki-cardiotoxicity-pv/
├── AGENTS.md
├── README.md
├── PROTOCOL.md
├── pyproject.toml
├── references.bib
├── docs/
│   ├── study_protocol.md
│   ├── source_register.csv
│   ├── decisions_log.md
│   └── governance_mapping.md
├── scripts/
│   ├── preflight_check.py
│   └── supplement_preflight.py
├── src/
│   ├── pv_pipeline/
│   │   ├── download.py
│   │   ├── ingest.py
│   │   ├── normalize.py
│   │   ├── stats.py
│   │   └── pipeline.py
│   └── verification_harness/
│       ├── integrity.py
│       ├── audit_log.py
│       └── controls.py
├── tests/
│   ├── conftest.py
│   ├── test_01_provenance_schema.py
│   ├── test_02_statistical_oracles.py
│   ├── test_03_determinism_fail_closed.py
│   └── test_04_control_calibration.py
└── artifacts/
    ├── preflight_report.json
    ├── input_lineage.json
    ├── pilot_results.json
    ├── pilot_results.csv
    ├── verification_results.json
    └── pilot_report.md
```

## Key Outputs

- Study contract and full protocol: [PROTOCOL.md](PROTOCOL.md), [docs/study_protocol.md](docs/study_protocol.md)
- Verified source register and bibliography: [docs/source_register.csv](docs/source_register.csv), [references.bib](references.bib)
- Governance mapping and decisions log: [docs/governance_mapping.md](docs/governance_mapping.md), [docs/decisions_log.md](docs/decisions_log.md)
- Milestone 1 pilot report: [artifacts/pilot_report.md](artifacts/pilot_report.md)
