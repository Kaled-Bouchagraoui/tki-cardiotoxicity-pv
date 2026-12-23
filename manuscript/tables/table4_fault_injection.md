# Table 4. Pytest Group 8 Controlled Fault-Injection Results

| Fault ID | Seeded Scenario | Detected? | Mitigated Response | Unmitigated Downstream Distortion |
| --- | --- | --- | --- | --- |
| FI-01 | 1-byte corruption in raw archive/table copy | Yes | IntegrityError: SHA-256 mismatch for C:\Users\KALED.BOUCHAGRAOUI\AppData\Local\Temp\pytest-of-KA | metric=provenance_integrity |
| FI-02 | 5 duplicated drug-event caseids retained without deduplication | Yes | Deduplication uniqueness guard rejects duplicate caseid (delta_N=5) | delta_a=5, delta_ror=2.4444, delta_ror_pct=50.0, delta_ic025=0.52 |
| FI-03 | 2 deleted caseids omitted from cumulative DELETE exclusion | Yes | Cumulative DELETE audit rejects retained deleted caseids | delta_a=2, delta_ror=0.9778, delta_ic025=0.2477 |
| FI-04 | 50 concomitant (C) non-event rows misclassified as PS | Yes | Role distribution audit detects shifted PS/C counts | delta_b=50, delta_ror=-1.9246, delta_ror_pct=-39.37, delta_ic025=-0.5146 |
| FI-05 | Non-kinase ion channel hERG/KCNH2 routed to KLIFS kinase pipeline | Yes | StructuralRoutingError: KLIFS routing forbidden for non-kinase ion channel target 'KCNH2'. Route hERG/KC | metric=biological_validity |
| FI-06 | Silent Haldane-Anscombe +0.5 substituted on double-zero cell (ponatinib/hallux valgus scale) | Yes | Unadjusted ROR kept None; HA ROR segregated and flagged zero_cell=True | artifactual_ha_ror=5976.33, noren_ic025=-10.32 |
| FI-07 | Negative/NaN count injected into 2x2 contingency table | Yes | ContingencyTableError: Contingency cell 'a' must be >= 0, got -5 | metric=undefined_math |
| FI-08 | Permuted residue/atom correspondence in Kabsch alignment before ligand transplantation | Yes | Correspondence RMSD jump detected (7.39 A vs 1.99e-15 A) | delta_rmsd_A=7.394, delta_clash_pairs=0 |
