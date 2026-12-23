# Table 4. Pytest Group 8 Controlled Fault-Injection Results and Scope

| Fault ID | Seeded Scenario | Guard Scope | Detected? | Unmitigated Downstream Distortion |
| --- | --- | --- | --- | --- |
| FI-01 | 1-byte corruption in raw archive/table copy | Direct production unit guard (verify_sha256) | Yes | Halted before ingestion (1-byte SHA-256 mismatch) |
| FI-02 | 5 duplicated drug-event caseids retained without deduplication | Synthetic post-hoc count check (no pipeline SQL) | Yes | +5 cases; ΔROR +2.44 (+50.0%); ΔIC025 +0.52 |
| FI-03 | 2 deleted caseids omitted from cumulative DELETE exclusion | Synthetic post-hoc count check (no pipeline SQL) | Yes | Retained stale caseversion; ΔROR +0.9778 |
| FI-04 | 50 concomitant (C) non-event rows misclassified as PS | Synthetic post-hoc count check (no role_cod data) | Yes | Included secondary-suspect cases; ΔROR -39.37% |
| FI-05 | Non-kinase ion channel hERG/KCNH2 routed to KLIFS kinase pipeline | Direct production unit guard (assert_klifs_eligible) | Yes | Blocked non-kinase routing to KLIFS |
| FI-06 | Silent Haldane-Anscombe +0.5 substituted on double-zero cell (ponatinib/hallux valgus scale) | Direct production unit guard (zero-cell segregation) | Yes | Artifactual HA ROR 5,976.33 vs. Norén IC025 -10.32 |
| FI-07 | Negative/NaN count injected into 2x2 contingency table | Direct production unit guard (input validation) | Yes | Blocked negative/NaN table input |
| FI-08 | Permuted residue/atom correspondence in Kabsch alignment before ligand transplantation | Synthetic 20-pt RMSD threshold (no mmCIF guard) | Yes | ΔRMSD 7.394 Å; Δclash pairs 0 |
