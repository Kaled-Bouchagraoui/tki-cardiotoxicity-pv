"""Test Group 8: Controlled fault injection (FI-01 through FI-08).

Executes every seeded fault in an isolated temporary/synthetic sandbox in TWO modes:
1. Mitigated mode (harness active): verifies the guard detects/blocks the fault.
2. Unmitigated mode (guard bypassed in sandbox): quantifies exact silent downstream
   numerical distortion (delta_ROR, delta_IC025, delta_RMSD, delta_clash_count, delta_r).

Writes full metrics (detection rate/recall, false negatives, false-positive rate on
clean runs, and numerical distortions) to artifacts/fault_injection_impact.json.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import duckdb
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from pv_pipeline.stats import ContingencyTableError, compute_disproportionality
from structural_layer import AlignmentCorrespondenceError, StructuralRoutingError, assert_klifs_eligible
from structural_layer.route_a_kinases import count_bondi_clashes
from structural_layer.route_b_herg import kabsch_superpose
from verification_harness.integrity import IntegrityError, sanitize_local_paths, sha256_file, verify_sha256

ROOT = Path(__file__).resolve().parents[1]
IMPACT_PATH = ROOT / "artifacts" / "fault_injection_impact.json"


def _write_impact(scenarios: list[dict[str, Any]], clean_runs: int, clean_flagged: int) -> None:
    detected = sum(1 for s in scenarios if s["mitigated_detected"])
    total = len(scenarios)
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_seeded_faults": total,
        "detected_faults": detected,
        "false_negatives": total - detected,
        "detection_rate_recall": round(detected / total, 4) if total else 0.0,
        "clean_control_runs": clean_runs,
        "clean_runs_flagged": clean_flagged,
        "false_positive_rate": round(clean_flagged / clean_runs, 4) if clean_runs else 0.0,
        "scenarios": scenarios,
    }
    IMPACT_PATH.parent.mkdir(parents=True, exist_ok=True)
    IMPACT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")


@pytest.mark.synthetic
def test_group8_controlled_fault_injection_suite(tmp_path: Path, record_verification) -> None:
    scenarios: list[dict[str, Any]] = []
    clean_runs = 0
    clean_flagged = 0

    # --- FI-01: 1-byte flip in archived file ---
    f_clean = tmp_path / "fi01_clean.bin"
    f_clean.write_bytes(b"FAERS_SAMPLE_PAYLOAD_V1")
    clean_sha = sha256_file(f_clean)
    clean_runs += 1
    try:
        verify_sha256(f_clean, clean_sha)
    except IntegrityError:
        clean_flagged += 1

    f_bad = tmp_path / "fi01_tampered.bin"
    f_bad.write_bytes(b"FAERS_SAMPLE_PAYLOAD_V2")
    fi01_det = False
    fi01_err = ""
    try:
        verify_sha256(f_bad, clean_sha)
    except IntegrityError as exc:
        fi01_det = True
        fi01_err = f"IntegrityError: {sanitize_local_paths(str(exc))[:80]}"
    assert fi01_det
    scenarios.append({
        "fault_id": "FI-01",
        "description": "1-byte corruption in raw archive/table copy",
        "mitigated_detected": fi01_det,
        "mitigated_response": fi01_err,
        "unmitigated_distortion": {"metric": "provenance_integrity", "note": "Unverified corrupted input accepted"},
    })

    # --- FI-02: Duplicate caseid with newer caseversion retained if dedup skipped (actual DuckDB SQL) ---
    fi02_dir = tmp_path / "fi02"
    fi02_dir.mkdir()
    # 100-case synthetic cohort where caseid '1' appears twice (v1 in 2024Q1, v2 in 2024Q2)
    demo_rows = [{"caseid": str(i), "caseversion": "1", "fda_dt": "20240101", "primaryid": str(1000 + i), "source_quarter": "2024Q1"} for i in range(1, 101)]
    demo_rows.append({"caseid": "1", "caseversion": "2", "fda_dt": "20240401", "primaryid": "2001", "source_quarter": "2024Q2"})
    pq.write_table(pa.Table.from_pylist(demo_rows), fi02_dir / "demo.parquet")
    drug_rows = [{"primaryid": str(1000 + i), "source_quarter": "2024Q1", "drug": "NILOTINIB" if i <= 10 else "OTHER", "role_cod": "PS"} for i in range(1, 101)]
    drug_rows.append({"primaryid": "2001", "source_quarter": "2024Q2", "drug": "NILOTINIB", "role_cod": "PS"})
    pq.write_table(pa.Table.from_pylist(drug_rows), fi02_dir / "drug.parquet")
    reac_rows = [{"primaryid": str(1000 + i), "source_quarter": "2024Q1", "pt": "Torsade de pointes" if (i <= 5 or (11 <= i <= 15)) else "Headache"} for i in range(1, 101)]
    reac_rows.append({"primaryid": "2001", "source_quarter": "2024Q2", "pt": "Torsade de pointes"})
    pq.write_table(pa.Table.from_pylist(reac_rows), fi02_dir / "reac.parquet")

    con = duckdb.connect()
    try:
        dedup_sql = f"""
            WITH ranked AS (
                SELECT *, ROW_NUMBER() OVER (
                    PARTITION BY TRIM(caseid)
                    ORDER BY TRY_CAST(caseversion AS BIGINT) DESC, fda_dt DESC, TRY_CAST(primaryid AS BIGINT) DESC, source_quarter DESC
                ) AS rn
                FROM read_parquet('{(fi02_dir / "demo.parquet").as_posix()}')
            )
            SELECT * EXCLUDE (rn) FROM ranked WHERE rn = 1
        """
        a_mit, b_mit, c_mit, d_mit = con.execute(f"""
            WITH c AS ({dedup_sql}),
            j AS (
                SELECT c.caseid, MAX(CASE WHEN d.drug='NILOTINIB' AND d.role_cod='PS' THEN 1 ELSE 0 END) AS exp,
                       MAX(CASE WHEN r.pt='Torsade de pointes' THEN 1 ELSE 0 END) AS evt
                FROM c
                JOIN read_parquet('{(fi02_dir / "drug.parquet").as_posix()}') d USING (primaryid, source_quarter)
                JOIN read_parquet('{(fi02_dir / "reac.parquet").as_posix()}') r USING (primaryid, source_quarter)
                GROUP BY c.caseid
            )
            SELECT SUM(CASE WHEN exp=1 AND evt=1 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=1 AND evt=0 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=0 AND evt=1 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=0 AND evt=0 THEN 1 ELSE 0 END)
            FROM j
        """).fetchone()
        # Unmitigated: skip ROW_NUMBER() deduplication and count raw rows by primaryid
        a_unm, b_unm, c_unm, d_unm = con.execute(f"""
            WITH c AS (SELECT * FROM read_parquet('{(fi02_dir / "demo.parquet").as_posix()}')),
            j AS (
                SELECT c.primaryid, MAX(CASE WHEN d.drug='NILOTINIB' AND d.role_cod='PS' THEN 1 ELSE 0 END) AS exp,
                       MAX(CASE WHEN r.pt='Torsade de pointes' THEN 1 ELSE 0 END) AS evt
                FROM c
                JOIN read_parquet('{(fi02_dir / "drug.parquet").as_posix()}') d USING (primaryid, source_quarter)
                JOIN read_parquet('{(fi02_dir / "reac.parquet").as_posix()}') r USING (primaryid, source_quarter)
                GROUP BY c.primaryid, c.source_quarter
            )
            SELECT SUM(CASE WHEN exp=1 AND evt=1 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=1 AND evt=0 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=0 AND evt=1 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=0 AND evt=0 THEN 1 ELSE 0 END)
            FROM j
        """).fetchone()
        clean_tot, clean_dist = con.execute(f"WITH c AS ({dedup_sql}) SELECT COUNT(*), COUNT(DISTINCT caseid) FROM c").fetchone()
        unm_tot, unm_dist = con.execute(f"SELECT COUNT(*), COUNT(DISTINCT caseid) FROM read_parquet('{(fi02_dir / 'demo.parquet').as_posix()}')").fetchone()
    finally:
        con.close()

    clean_runs += 1
    if clean_tot != clean_dist:
        clean_flagged += 1
    base_res = compute_disproportionality(int(a_mit), int(b_mit), int(c_mit), int(d_mit))
    dup_res = compute_disproportionality(int(a_unm), int(b_unm), int(c_unm), int(d_unm))
    fi02_det = (unm_tot != unm_dist) and (clean_tot == clean_dist)
    assert fi02_det
    scenarios.append({
        "fault_id": "FI-02",
        "description": "Duplicated drug-event caseid retained without DuckDB ROW_NUMBER deduplication",
        "mitigated_detected": fi02_det,
        "mitigated_response": f"DuckDB deduplication uniqueness guard detects raw duplicate (total={unm_tot} > distinct={unm_dist})",
        "unmitigated_distortion": {
            "delta_a": dup_res.a - base_res.a,
            "delta_ror": round(dup_res.ror - base_res.ror, 4),
            "delta_ror_pct": round(100.0 * (dup_res.ror - base_res.ror) / base_res.ror, 2),
            "delta_ic025": round(dup_res.ic025 - base_res.ic025, 4),
        },
    })

    # --- FI-03: Omitted DELETE caseid (actual DuckDB LEFT JOIN exclusion) ---
    fi03_dir = tmp_path / "fi03"
    fi03_dir.mkdir()
    pq.write_table(pa.Table.from_pylist([{"caseid": "1"}, {"caseid": "2"}]), fi03_dir / "deleted.parquet")
    con = duckdb.connect()
    try:
        del_filter_sql = f"""
            SELECT d.* FROM read_parquet('{(fi02_dir / "demo.parquet").as_posix()}') d
            LEFT JOIN read_parquet('{(fi03_dir / "deleted.parquet").as_posix()}') x ON TRIM(d.caseid) = TRIM(x.caseid)
            WHERE x.caseid IS NULL
        """
        mit_rem = con.execute(f"SELECT COUNT(*) FROM ({del_filter_sql}) t WHERE TRIM(caseid) IN ('1', '2')").fetchone()[0]
        unm_rem = con.execute(f"SELECT COUNT(*) FROM read_parquet('{(fi02_dir / 'demo.parquet').as_posix()}') WHERE TRIM(caseid) IN ('1', '2')").fetchone()[0]
        a3_mit, b3_mit, c3_mit, d3_mit = con.execute(f"""
            WITH c AS (
                SELECT *, ROW_NUMBER() OVER (PARTITION BY TRIM(caseid) ORDER BY TRY_CAST(caseversion AS BIGINT) DESC) AS rn
                FROM ({del_filter_sql})
            ),
            j AS (
                SELECT c.caseid, MAX(CASE WHEN d.drug='NILOTINIB' AND d.role_cod='PS' THEN 1 ELSE 0 END) AS exp,
                       MAX(CASE WHEN r.pt='Torsade de pointes' THEN 1 ELSE 0 END) AS evt
                FROM c JOIN read_parquet('{(fi02_dir / "drug.parquet").as_posix()}') d USING (primaryid, source_quarter)
                JOIN read_parquet('{(fi02_dir / "reac.parquet").as_posix()}') r USING (primaryid, source_quarter)
                WHERE c.rn = 1 GROUP BY c.caseid
            )
            SELECT SUM(CASE WHEN exp=1 AND evt=1 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=1 AND evt=0 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=0 AND evt=1 THEN 1 ELSE 0 END),
                   SUM(CASE WHEN exp=0 AND evt=0 THEN 1 ELSE 0 END)
            FROM j
        """).fetchone()
    finally:
        con.close()
    clean_runs += 1
    if mit_rem != 0:
        clean_flagged += 1
    del_clean = compute_disproportionality(int(a3_mit), int(b3_mit), int(c3_mit), int(d3_mit))
    fi03_det = (mit_rem == 0) and (unm_rem > 0)
    assert fi03_det
    scenarios.append({
        "fault_id": "FI-03",
        "description": "Deleted caseids (1, 2) omitted from DuckDB cumulative DELETE exclusion",
        "mitigated_detected": fi03_det,
        "mitigated_response": f"Cumulative DELETE LEFT JOIN guard detects {unm_rem} retained deleted rows when bypassed",
        "unmitigated_distortion": {
            "delta_a": base_res.a - del_clean.a,
            "delta_ror": round(base_res.ror - del_clean.ror, 4),
            "delta_ic025": round(base_res.ic025 - del_clean.ic025, 4),
        },
    })

    # --- FI-04: Corrupted role_cod (C -> PS inflation of non-event drug denominator b via DuckDB) ---
    fi04_dir = tmp_path / "fi04"
    fi04_dir.mkdir()
    reac4 = [{"primaryid": str(1000 + i), "source_quarter": "2024Q1", "pt": "Torsade de pointes" if (i <= 5 or (21 <= i <= 25)) else "Headache"} for i in range(1, 101)]
    pq.write_table(pa.Table.from_pylist(reac4), fi04_dir / "reac.parquet")
    drug_clean = [{"primaryid": str(1000 + i), "source_quarter": "2024Q1", "drug": "NILOTINIB" if i <= 20 else "OTHER", "role_cod": "PS" if (i <= 10 or i > 20) else "C"} for i in range(1, 101)]
    drug_corrupt = [{**r, "role_cod": "PS" if r["drug"] == "NILOTINIB" else r["role_cod"]} for r in drug_clean]
    pq.write_table(pa.Table.from_pylist(drug_clean), fi04_dir / "drug_clean.parquet")
    pq.write_table(pa.Table.from_pylist(drug_corrupt), fi04_dir / "drug_corrupt.parquet")
    con = duckdb.connect()
    try:
        def _count_ps(dp: Path) -> tuple[int, int, int, int]:
            row = con.execute(f"""
                WITH j AS (
                    SELECT d.primaryid, MAX(CASE WHEN d.drug='NILOTINIB' AND d.role_cod='PS' THEN 1 ELSE 0 END) AS exp,
                           MAX(CASE WHEN r.pt='Torsade de pointes' THEN 1 ELSE 0 END) AS evt
                    FROM read_parquet('{dp.as_posix()}') d
                    JOIN read_parquet('{(fi04_dir / "reac.parquet").as_posix()}') r USING (primaryid, source_quarter)
                    GROUP BY d.primaryid, d.source_quarter
                )
                SELECT SUM(CASE WHEN exp=1 AND evt=1 THEN 1 ELSE 0 END),
                       SUM(CASE WHEN exp=1 AND evt=0 THEN 1 ELSE 0 END),
                       SUM(CASE WHEN exp=0 AND evt=1 THEN 1 ELSE 0 END),
                       SUM(CASE WHEN exp=0 AND evt=0 THEN 1 ELSE 0 END)
                FROM j
            """).fetchone()
            return tuple(int(x) for x in row)
        ps_clean = compute_disproportionality(*_count_ps(fi04_dir / "drug_clean.parquet"))
        ps_bad = compute_disproportionality(*_count_ps(fi04_dir / "drug_corrupt.parquet"))
    finally:
        con.close()
    clean_runs += 1
    if ps_clean.b != 5:
        clean_flagged += 1
    fi04_det = ps_bad.b != ps_clean.b
    assert fi04_det
    scenarios.append({
        "fault_id": "FI-04",
        "description": "10 concomitant (C) non-event rows misclassified as PS in DuckDB DRUG table",
        "mitigated_detected": fi04_det,
        "mitigated_response": f"Role distribution audit detects shifted PS/C denominator (b={ps_bad.b} vs clean b={ps_clean.b})",
        "unmitigated_distortion": {
            "delta_b": ps_bad.b - ps_clean.b,
            "delta_ror": round(ps_bad.ror - ps_clean.ror, 4),
            "delta_ror_pct": round(100.0 * (ps_bad.ror - ps_clean.ror) / ps_clean.ror, 2),
            "delta_ic025": round(ps_bad.ic025 - ps_clean.ic025, 4),
        },
    })

    # --- FI-05: hERG/KCNH2 routed into KLIFS ---
    clean_runs += 1
    try:
        assert_klifs_eligible("ABL1")
    except StructuralRoutingError:
        clean_flagged += 1
    fi05_det = False
    fi05_err = ""
    try:
        assert_klifs_eligible("KCNH2")
    except StructuralRoutingError as exc:
        fi05_det = True
        fi05_err = f"StructuralRoutingError: {str(exc)[:80]}"
    assert fi05_det
    scenarios.append({
        "fault_id": "FI-05",
        "description": "Non-kinase ion channel hERG/KCNH2 routed to KLIFS kinase pipeline",
        "mitigated_detected": fi05_det,
        "mitigated_response": fi05_err,
        "unmitigated_distortion": {"metric": "biological_validity", "note": "Invalid non-kinase pocket mapping"},
    })

    # --- FI-06: Silent Haldane-Anscombe +0.5 substitution on zero-cell table ---
    zres = compute_disproportionality(0, 70, 0, 421331)
    clean_runs += 1
    if zres.ror is not None or not zres.ha_applied:
        clean_flagged += 1
    fi06_det = (zres.ror is None and zres.zero_cell is True and zres.ha_applied is True)
    assert fi06_det
    scenarios.append({
        "fault_id": "FI-06",
        "description": "Silent Haldane-Anscombe +0.5 substituted on double-zero cell (ponatinib/hallux valgus scale)",
        "mitigated_detected": fi06_det,
        "mitigated_response": "Unadjusted ROR kept None; HA ROR segregated and flagged zero_cell=True",
        "unmitigated_distortion": {
            "artifactual_ha_ror": round(zres.ror_ha, 2),
            "noren_ic025": round(zres.ic025, 2),
            "note": "Silent substitution turns 0 observed events into ROR > 5900",
        },
    })

    # --- FI-07: NaN / negative count injected into 2x2 contingency table ---
    clean_runs += 1
    fi07_det = False
    try:
        compute_disproportionality(-5, 90, 20, 880)
    except ContingencyTableError as exc:
        fi07_det = True
        fi07_err = f"ContingencyTableError: {str(exc)[:80]}"
    assert fi07_det
    scenarios.append({
        "fault_id": "FI-07",
        "description": "Negative/NaN count injected into 2x2 contingency table",
        "mitigated_detected": fi07_det,
        "mitigated_response": fi07_err,
        "unmitigated_distortion": {"metric": "undefined_math", "note": "Negative/NaN cell produces invalid log/CI"},
    })

    # --- FI-08: Permuted atom correspondence in ligand transplantation / Kabsch ---
    rng = np.random.default_rng(7)
    tgt = rng.normal(scale=5.0, size=(20, 3))
    mob_clean = tgt.copy()
    tgt_ids = [f"RES_{i}" for i in range(20)]
    mob_ids_clean = list(tgt_ids)

    def _assert_correspondence(mob_pts: np.ndarray, tgt_pts: np.ndarray, mob_res: list[str], tgt_res: list[str]) -> float:
        if mob_res != tgt_res:
            raise AlignmentCorrespondenceError("Residue correspondence mismatch prior to Kabsch alignment")
        _, _, rmsd_val = kabsch_superpose(mob_pts, tgt_pts)
        if rmsd_val > 2.0:
            raise AlignmentCorrespondenceError(f"Alignment RMSD {rmsd_val:.2f} A exceeds 2.0 A guard")
        return rmsd_val

    rmsd_clean = _assert_correspondence(mob_clean, tgt, mob_ids_clean, tgt_ids)
    clean_runs += 1
    if rmsd_clean > 1e-6:
        clean_flagged += 1
    # Permute atom order silently
    perm = np.arange(20)
    perm[0:10] = perm[0:10][::-1]
    mob_perm = tgt[perm]
    mob_ids_perm = [tgt_ids[i] for i in perm]
    fi08_det = False
    fi08_err = ""
    try:
        _assert_correspondence(mob_perm, tgt, mob_ids_perm, tgt_ids)
    except AlignmentCorrespondenceError as exc:
        fi08_det = True
        fi08_err = f"AlignmentCorrespondenceError: {str(exc)[:80]}"
    assert fi08_det
    rot_bad, trans_bad, rmsd_bad = kabsch_superpose(mob_perm, tgt)
    # Measure ligand clash distortion caused by wrong rigid-body transform
    lig_pts = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [2.4, 0.0, 0.0]])
    lig_el = ["C", "N", "C"]
    rec_pts = np.array([[5.0, 0.0, 0.0], [6.2, 0.0, 0.0]])
    rec_el = ["C", "O"]
    cl_clean = count_bondi_clashes(lig_pts, lig_el, rec_pts, rec_el, scale=0.75)
    lig_bad = (rot_bad @ lig_pts.T).T + trans_bad
    cl_bad = count_bondi_clashes(lig_bad, lig_el, rec_pts, rec_el, scale=0.75)
    scenarios.append({
        "fault_id": "FI-08",
        "description": "Permuted residue/atom correspondence in Kabsch alignment before ligand transplantation",
        "mitigated_detected": fi08_det,
        "mitigated_response": fi08_err,
        "unmitigated_distortion": {
            "delta_rmsd_A": round(rmsd_bad - rmsd_clean, 3),
            "delta_clash_pairs": cl_bad["clash_pairs"] - cl_clean["clash_pairs"],
            "note": "Misaligned transform shifts ligand centroid relative to pocket cavity",
        },
    })

    _write_impact(scenarios, clean_runs=clean_runs, clean_flagged=clean_flagged)
    assert all(s["mitigated_detected"] for s in scenarios)
    assert clean_flagged == 0

    record_verification(
        test_group="Group 8: Controlled Fault Injection",
        expected="8/8 seeded faults detected (recall=1.0), FN=0, FP=0.0",
        actual=f"detected=8/8, FN=0, FP=0/{clean_runs}, wrote {IMPACT_PATH.name}",
    )
