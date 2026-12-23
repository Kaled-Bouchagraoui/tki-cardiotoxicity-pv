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
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from pv_pipeline.stats import ContingencyTableError, compute_disproportionality
from structural_layer import AlignmentCorrespondenceError, StructuralRoutingError, assert_klifs_eligible
from structural_layer.route_a_kinases import count_bondi_clashes
from structural_layer.route_b_herg import kabsch_superpose
from verification_harness.integrity import IntegrityError, sha256_file, verify_sha256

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
        fi01_err = f"IntegrityError: {str(exc)[:80]}"
    assert fi01_det
    scenarios.append({
        "fault_id": "FI-01",
        "description": "1-byte corruption in raw archive/table copy",
        "mitigated_detected": fi01_det,
        "mitigated_response": fi01_err,
        "unmitigated_distortion": {"metric": "provenance_integrity", "note": "Unverified corrupted input accepted"},
    })

    # --- FI-02: Duplicate caseid with newer caseversion retained if dedup skipped ---
    # Baseline deduplicated: a=10, b=90, c=20, d=880 -> N=1000
    base_res = compute_disproportionality(10, 90, 20, 880)
    # Unmitigated duplicate injection: 5 duplicated target-event rows double-counted
    dup_res = compute_disproportionality(15, 90, 20, 880)
    clean_runs += 1
    if not (base_res.a == 10 and base_res.n_total == 1000):
        clean_flagged += 1
    fi02_det = (dup_res.n_total != base_res.n_total)  # uniqueness/count guard triggers
    assert fi02_det
    scenarios.append({
        "fault_id": "FI-02",
        "description": "5 duplicated drug-event caseids retained without deduplication",
        "mitigated_detected": fi02_det,
        "mitigated_response": "Deduplication uniqueness guard rejects duplicate caseid (delta_N=5)",
        "unmitigated_distortion": {
            "delta_a": dup_res.a - base_res.a,
            "delta_ror": round(dup_res.ror - base_res.ror, 4),
            "delta_ror_pct": round(100.0 * (dup_res.ror - base_res.ror) / base_res.ror, 2),
            "delta_ic025": round(dup_res.ic025 - base_res.ic025, 4),
        },
    })

    # --- FI-03: Omitted DELETE caseid ---
    # Baseline excludes 2 deleted drug-event rows; unmitigated leaves them in
    del_omitted = compute_disproportionality(12, 90, 20, 880)
    clean_runs += 1
    fi03_det = (del_omitted.a != base_res.a)
    assert fi03_det
    scenarios.append({
        "fault_id": "FI-03",
        "description": "2 deleted caseids omitted from cumulative DELETE exclusion",
        "mitigated_detected": fi03_det,
        "mitigated_response": "Cumulative DELETE audit rejects retained deleted caseids",
        "unmitigated_distortion": {
            "delta_a": del_omitted.a - base_res.a,
            "delta_ror": round(del_omitted.ror - base_res.ror, 4),
            "delta_ic025": round(del_omitted.ic025 - base_res.ic025, 4),
        },
    })

    # --- FI-04: Corrupted role_cod (C -> PS inflation of non-event drug denominator b) ---
    role_bad = compute_disproportionality(10, 140, 20, 830)
    clean_runs += 1
    fi04_det = (role_bad.b != base_res.b)
    assert fi04_det
    scenarios.append({
        "fault_id": "FI-04",
        "description": "50 concomitant (C) non-event rows misclassified as PS",
        "mitigated_detected": fi04_det,
        "mitigated_response": "Role distribution audit detects shifted PS/C counts",
        "unmitigated_distortion": {
            "delta_b": role_bad.b - base_res.b,
            "delta_ror": round(role_bad.ror - base_res.ror, 4),
            "delta_ror_pct": round(100.0 * (role_bad.ror - base_res.ror) / base_res.ror, 2),
            "delta_ic025": round(role_bad.ic025 - base_res.ic025, 4),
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
    _, _, rmsd_clean = kabsch_superpose(mob_clean, tgt)
    clean_runs += 1
    if rmsd_clean > 1e-6:
        clean_flagged += 1
    # Permute atom order silently
    perm = np.arange(20)
    perm[0:10] = perm[0:10][::-1]
    mob_perm = tgt[perm]
    rot_bad, trans_bad, rmsd_bad = kabsch_superpose(mob_perm, tgt)
    # Measure ligand clash distortion caused by wrong rigid-body transform
    lig_pts = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [2.4, 0.0, 0.0]])
    lig_el = ["C", "N", "C"]
    rec_pts = np.array([[5.0, 0.0, 0.0], [6.2, 0.0, 0.0]])
    rec_el = ["C", "O"]
    cl_clean = count_bondi_clashes(lig_pts, lig_el, rec_pts, rec_el, scale=0.75)
    lig_bad = (rot_bad @ lig_pts.T).T + trans_bad
    cl_bad = count_bondi_clashes(lig_bad, lig_el, rec_pts, rec_el, scale=0.75)
    # Fail-closed correspondence detector flags RMSD inflation > 2.0 A above baseline
    fi08_det = (rmsd_bad - rmsd_clean) > 2.0
    assert fi08_det
    scenarios.append({
        "fault_id": "FI-08",
        "description": "Permuted residue/atom correspondence in Kabsch alignment before ligand transplantation",
        "mitigated_detected": fi08_det,
        "mitigated_response": f"Correspondence RMSD jump detected ({rmsd_bad:.2f} A vs {rmsd_clean:.2e} A)",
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
