# AGENTS.md

Binding rules for writing, code, data integrity, and presentation in `tki-cardiotoxicity-pv`.

## 1. Zero AI Language and Zero Filler Rule
- Write concise scientific prose suitable for *Drug Safety* or *CPT: Pharmacometrics & Systems Pharmacology*.
- **Banned words and phrases:** *delve, underscore, pivotal, tapestry, landscape, realm, robust* (permitted only when referring to formal statistical or CIOMS WG XIV validity/robustness), *leverage, utilize* (write *use*), *facilitate, comprehensive, meticulous, groundbreaking, paradigm, synergy, interplay, multifaceted, nuanced, paramount, holistic, actionable, game-changer, illuminate, shed light on, it is worth noting, notably, importantly, furthermore* (as a mechanical opener), *moreover* (as a mechanical opener), *in conclusion, overall, serves as a testament to, paves the way for, bridges the gap*.
- **No em dashes:** Do not use em dashes (`—`) in prose, headings, titles, READMEs, release notes, or public posts. Use commas, colons, parentheses, or separate sentences instead.
- **No meta-prose or throat-clearing:** Never announce what a paragraph is about to cover. Open with the direct fact, method, count, estimate, or limitation.
- **No padding, repetition, or promotional language:** Remove any sentence that adds no verifiable fact, method detail, number, or limitation.
- **Style:** Active voice, concrete verbs, exact counts, point estimates with 95% confidence or credibility intervals, and short declarative sentences. Distinguish observed counts, statistical estimates, and biological hypotheses explicitly.
- **Transparent AI disclosure:** Do not attempt to evade AI detectors or conceal AI assistance. Disclose AI-assisted coding and drafting plainly in Methods/Acknowledgments.

## 2. Black-and-White Publication Standard
- White background, black text, grayscale/black-and-white line styles and hatch patterns, plain scientific headings, and conventional black-rule tables.
- No color accents, gradients, icons, badges, rounded cards, or infographic layouts.

## 3. Zero-Fabrication and Regulatory Integrity Rules
1. Every numerical claim in reports, tables, or manuscript files must trace programmatically to an executed JSON/CSV file in `artifacts/`.
2. Never cite an unverified DOI, PMID, URL, or database identifier. Record every newly verified source in `docs/source_register.csv` and `references.bib`.
3. Never treat prior chat text or unverified third-party lists as scientific sources.
4. Never claim FAERS/AEMS disproportionality establishes causality, incidence, or clinical relative risk.
5. Never describe this repository as GxP-validated, GxP-certified, or GxP-compliant. Passing automated pytest checks reflects software verification mapped to selected ALCOA+ and CIOMS WG XIV principles, not regulatory validation.
6. Never route `hERG`/`KCNH2` (`Q12809`) through KLIFS; it is a non-kinase voltage-gated potassium ion channel.
7. Never describe investigator-curated MedDRA Preferred Term lists as validated Standardised MedDRA Queries (SMQs), and do not redistribute proprietary MedDRA dictionaries.
8. Never silently substitute synthetic data, mock responses, or Haldane-Anscombe `+0.5` continuity corrections for missing or zero-cell unadjusted estimates. Mark unit-test fixtures with `@pytest.mark.synthetic`.
9. Never interpret AlphaFold pLDDT as a drug-binding score, toxicity score, or clinical validation measure, and never interpret rigid-body steric clashes as proof of biological binding incompatibility.
10. Record every failed download, API error, timeout, or test failure verbatim. Never weaken failing assertions.

## 4. Data Handling and Git Rules
- Never commit raw FDA archives (`.zip`), extracted ASCII files (`.txt`), DuckDB files (`.duckdb`), Parquet files (`.parquet`), or downloaded structure binaries (`.cif`, `.pdb`, `data/structures/`).
- Record SHA-256 checksums for every downloaded archive, extracted file, and structure file.
- Manage Python 3.12 dependencies with `uv` and `pyproject.toml`.

## 5. Preserved Milestone 1 Baselines
- Do not re-download `faers_ascii_2026q3.zip` (SHA-256 `8e08c7280389f3b18497646f267c0d1c74127cc19e0e2922be4808ef700b9d33`).
- Do not modify or weaken any of the 22 passing Milestone 1 pytest tests (Groups 1–4).
