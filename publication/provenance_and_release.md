# Data Provenance and Release Instructions

1. Verify `LICENSE` (MIT) applies to repository code and documentation; third-party FDA FAERS/AEMS, RCSB PDB, KLIFS, AlphaFold DB v6, and ChEMBL data remain subject to their respective public terms.
2. Run `python scripts/audit_manuscript_numbers.py` and `pytest -v` before tagging a release.
3. Confirm zero raw `.zip`, `.txt`, `.parquet`, `.duckdb`, or `.cif` files are tracked in Git.
