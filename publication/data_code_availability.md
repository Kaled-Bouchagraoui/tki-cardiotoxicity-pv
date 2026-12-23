# Data and Code Availability

All pharmacovigilance analyses use public FDA Adverse Event Reporting System (FAERS/AEMS) quarterly ASCII extracts (2023Q4-2026Q3). Structural coordinates are public entries from RCSB PDB, KLIFS, and AlphaFold Protein Structure Database v6. Bioactivity records are public ChEMBL API entries.

Raw FDA archives, DuckDB databases, and downloaded structure binaries are excluded from version control via `.gitignore` and can be regenerated deterministically using `scripts/fetch_all_quarters.py`, `src/pv_pipeline/multi_quarter_pipeline.py`, and `src/structural_layer/`.
