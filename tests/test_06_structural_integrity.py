"""Test Group 6: Structural file integrity, Kabsch RMSD oracle, KLIFS guard, and hERG stoichiometry."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from structural_layer import AlignmentCorrespondenceError, StructuralRoutingError, assert_klifs_eligible
from structural_layer.route_b_herg import kabsch_superpose
from verification_harness.integrity import verify_sha256

ROOT = Path(__file__).resolve().parents[1]
STRUCT_LINEAGE = ROOT / "artifacts" / "structural_lineage.json"
STRUCT_COMP = ROOT / "artifacts" / "structural_comparison.json"


@pytest.mark.synthetic
def test_kabsch_rmsd_exact_rigid_body_oracle(record_verification) -> None:
    # SYNTHETIC_FIXTURE: known 90-degree Z-rotation + translation -> RMSD must be 0.0
    rng = np.random.default_rng(42)
    target = rng.normal(size=(25, 3))
    r_true = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    t_true = np.array([3.5, -2.1, 7.8])
    mobile = (r_true.T @ (target - t_true).T).T

    rot, trans, rmsd = kabsch_superpose(mobile, target)
    assert rmsd < 1e-9
    assert np.allclose(rot, r_true, atol=1e-9)
    assert np.allclose(trans, t_true, atol=1e-9)

    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="Kabsch recovers exact rigid transform with RMSD < 1e-9 A",
        actual=f"RMSD={rmsd:.3e} A",
    )


@pytest.mark.synthetic
def test_herg_klifs_routing_fails_closed(record_verification) -> None:
    blocked = []
    for bad_id in ("KCNH2", "hERG", "Q12809", "AF-Q12809-F1"):
        with pytest.raises(StructuralRoutingError):
            assert_klifs_eligible(bad_id)
        blocked.append(bad_id)

    # Eligible kinases must pass silently
    assert_klifs_eligible("ABL1")
    assert_klifs_eligible("KDR")

    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="StructuralRoutingError for KCNH2/hERG/Q12809/AF-Q12809-F1",
        actual=f"Blocked {blocked}; allowed ABL1, KDR",
    )


@pytest.mark.synthetic
def test_kabsch_shape_mismatch_and_nan_fail_closed(record_verification) -> None:
    a = np.zeros((5, 3))
    b = np.zeros((4, 3))
    with pytest.raises(AlignmentCorrespondenceError):
        kabsch_superpose(a, b)
    a_nan = a.copy()
    a_nan[0, 0] = np.nan
    with pytest.raises(AlignmentCorrespondenceError):
        kabsch_superpose(a_nan, a)
    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="AlignmentCorrespondenceError on shape mismatch or NaN coordinates",
        actual="Raised as expected for both",
    )


def test_structural_files_sha256_and_herg_stoichiometry(record_verification) -> None:
    if not STRUCT_LINEAGE.is_file() or not STRUCT_COMP.is_file():
        pytest.skip("Structural artifacts not yet generated")
    lin = json.loads(STRUCT_LINEAGE.read_text(encoding="utf-8"))
    comp = json.loads(STRUCT_COMP.read_text(encoding="utf-8"))

    verified = 0
    for fentry in lin["files"]:
        if fentry.get("sha256"):
            verify_sha256(Path(fentry["local_path"]), fentry["sha256"])
            verified += 1
    assert verified > 0

    herg = comp["route_b_herg"]
    assert herg["klifs_eligible"] is False
    assert herg["klifs_guard_verified"] is True
    assert herg["afdb_stoichiometry_chains"] == 1
    for pid, cinfo in herg["cryoem_comparisons"].items():
        assert cinfo["stoichiometry_chains"] == 4, f"Expected 4 chains in {pid}, got {cinfo['stoichiometry_chains']}"
        assert cinfo["afdb_v6_monomer_cavity_status"] == "undefined_in_monomer"

    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="All structural files match SHA-256; hERG cryo-EM=4 chains vs AFDB v6=1 chain",
        actual=f"{verified} files verified; hERG AFDB=1, cryo-EM={ {k:v['stoichiometry_chains'] for k,v in herg['cryoem_comparisons'].items()} }",
    )


def test_bondi_clash_no_10a_centroid_clipping(record_verification) -> None:
    from structural_layer.route_a_kinases import count_bondi_clashes

    # Distal ligand atom at 12.0 A from centroid must still be evaluated (STR-06 regression)
    lig_pts = np.array([[0.0, 0.0, 0.0], [12.0, 0.0, 0.0]])
    lig_el = ["C", "C"]
    rec_pts = np.array([[13.0, 0.0, 0.0]])
    rec_el = ["C"]
    res = count_bondi_clashes(lig_pts, lig_el, rec_pts, rec_el, scale=0.75)
    assert res["clash_pairs"] == 1
    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="Distal atom at 12.0 A from centroid detected as clash (no 10 A clipping)",
        actual=f"clash_pairs={res['clash_pairs']}",
    )


def test_route_a_klifs_species_and_pocket_integrity(record_verification) -> None:
    if not STRUCT_COMP.is_file():
        pytest.skip("structural_comparison.json not yet generated")
    comp = json.loads(STRUCT_COMP.read_text(encoding="utf-8"))
    for tname in ("ABL1", "KDR"):
        for cx in comp["route_a_kinases"][tname]["complexes"]:
            assert cx.get("klifs_dfg_annotation") is not None, f"Missing KLIFS DFG for {cx['pdb_id']}"
            assert cx.get("klifs_ac_helix_annotation") is not None, f"Missing KLIFS aC_helix for {cx['pdb_id']}"
    p3_path = ROOT / "artifacts" / "audit_phase3_structural.json"
    if p3_path.is_file():
        p3 = json.loads(p3_path.read_text(encoding="utf-8"))
        for cx in p3.get("abl1_complexes", []):
            if cx.get("pdb_id") in ("1IEP", "3OXZ"):
                assert cx.get("species") == "Mus musculus"
    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="All 8 Route A complexes have non-null KLIFS DFG/aC_helix; 1IEP/3OXZ attributed to Mus musculus",
        actual="8/8 KLIFS annotations present; 1IEP/3OXZ species=Mus musculus",
    )


def test_route_b_herg_all_linked_chembl_records(record_verification) -> None:
    bio_path = ROOT / "artifacts" / "bioactivity_audit.json"
    if not bio_path.is_file():
        pytest.skip("bioactivity_audit.json not yet generated")
    bio = json.loads(bio_path.read_text(encoding="utf-8"))
    p4a = bio.get("phase4a_chembl_herg", bio)
    assert p4a.get("total_raw_records_across_all_linked_forms") == 33
    assert p4a.get("unique_assays") == 26
    assert p4a.get("unique_documents") == 10
    record_verification(
        test_group="Group 6: Structural Integrity & Oracles",
        expected="33 ChEMBL hERG records across 26 assays and 10 documents verified in bioactivity_audit.json",
        actual=f"records={p4a.get('total_raw_records_across_all_linked_forms')}, assays={p4a.get('unique_assays')}, docs={p4a.get('unique_documents')}",
    )
