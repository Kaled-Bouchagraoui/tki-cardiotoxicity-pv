# Table 4. Pytest Group 8 Controlled Fault-Injection Results and Scope

| Fault ID | Seeded Scenario | Guard Scope | Detected? | Unmitigated Downstream Distortion |
| --- | --- | --- | --- | --- |
| FI-01 | 1-byte corruption in raw archive/table copy | Direct production unit guard (verify_sha256) | Yes | Halted before ingestion (1-byte SHA-256 mismatch) |
| FI-02 | Duplicated drug-event caseid retained without DuckDB ROW_NUMBER deduplication | DuckDB SQL deduplication guard on deterministic Parquet fixture | Yes | +1 case; ΔROR +3.4 (+20.0%); ΔIC025 +0.2092 |
| FI-03 | Deleted caseids (1, 2) omitted from DuckDB cumulative DELETE exclusion | DuckDB SQL cumulative DELETE LEFT JOIN guard on Parquet fixture | Yes | +2 cases; ΔROR +6.8; ΔIC025 +0.7798 |
| FI-04 | 10 concomitant (C) non-event rows misclassified as PS in DuckDB DRUG table | DuckDB SQL role_cod='PS' filter on deterministic Parquet fixture | Yes | +10 b-cells; ΔROR -12.0 (-70.59%); ΔIC025 -0.737 |
| FI-05 | Non-kinase ion channel hERG/KCNH2 routed to KLIFS kinase pipeline | Direct production unit guard (assert_klifs_eligible) | Yes | Blocked non-kinase routing to KLIFS |
| FI-06 | Silent Haldane-Anscombe +0.5 substituted on double-zero cell (ponatinib/hallux valgus scale) | Direct production unit guard (zero-cell segregation) | Yes | Artifactual HA ROR 5,976.33 vs. Norén IC025 -10.32 |
| FI-07 | Negative/NaN count injected into 2x2 contingency table | Direct production unit guard (input validation) | Yes | Blocked negative/NaN table input |
| FI-08 | Permuted residue/atom correspondence in Kabsch alignment before ligand transplantation | Residue-correspondence & RMSD guard (AlignmentCorrespondenceError) | Yes | ΔRMSD 7.394 Å; Δclash pairs 0 |
