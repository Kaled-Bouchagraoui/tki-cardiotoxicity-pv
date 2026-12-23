"""Route B: Non-kinase hERG/KCNH2 oligomeric comparability analysis.

Strictly independent from KLIFS. Compares experimental cryo-EM homotetramers
(5VA1, 5VA2, 5VA3) against standard AlphaFold DB v6 monomeric prediction
(AF-Q12809-F1-model_v6.cif).
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

from structural_layer import AlignmentCorrespondenceError, StructuralRoutingError, assert_klifs_eligible

# Canonical hERG pore/selectivity-filter and S6 inner-cavity drug-binding residues
HERG_CANONICAL_RESIDUES: dict[int, str] = {
    623: "THR",  # Selectivity filter base (T623)
    624: "SER",  # Selectivity filter (S624)
    625: "VAL",  # Selectivity filter (V625)
    652: "TYR",  # S6 aromatic drug-binding site (Y652)
    656: "PHE",  # S6 aromatic drug-binding site (F656)
}

HERG_PORE_RANGE = (545, 670)


def kabsch_superpose(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Compute optimal rigid-body superposition (R, t, RMSD) mapping mobile -> target."""
    if mobile.shape != target.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise AlignmentCorrespondenceError(
            f"Kabsch input shape mismatch: mobile={mobile.shape}, target={target.shape}"
        )
    if mobile.shape[0] < 3:
        raise AlignmentCorrespondenceError(f"Need >= 3 atom pairs for Kabsch, got {mobile.shape[0]}")
    if not (np.isfinite(mobile).all() and np.isfinite(target).all()):
        raise AlignmentCorrespondenceError("Non-finite coordinates supplied to Kabsch superposition.")

    c_mob = mobile.mean(axis=0)
    c_tgt = target.mean(axis=0)
    m0 = mobile - c_mob
    t0 = target - c_tgt
    cov = m0.T @ t0
    u, _, vt = np.linalg.svd(cov)
    d = np.linalg.det(vt.T @ u.T)
    diag = np.diag([1.0, 1.0, -1.0 if d < 0 else 1.0])
    rot = vt.T @ diag @ u.T
    trans = c_tgt - rot @ c_mob
    aligned = (rot @ mobile.T).T + trans
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return rot, trans, rmsd


def _extract_protein_ca_by_seqnum(chain: gemmi.Chain) -> dict[int, tuple[str, np.ndarray, float]]:
    out: dict[int, tuple[str, np.ndarray, float]] = {}
    for res in chain:
        info = gemmi.find_tabulated_residue(res.name)
        if not info.is_amino_acid():
            continue
        ca = res.find_atom("CA", "\0")
        if ca is None:
            ca = res.find_atom("CA", "A")
        if ca is None:
            continue
        pos = np.array([ca.pos.x, ca.pos.y, ca.pos.z], dtype=float)
        out[int(res.seqid.num)] = (res.name, pos, float(ca.b_iso))
    return out


def _pore_chains(structure: gemmi.Structure) -> list[gemmi.Chain]:
    chains = []
    for ch in structure[0]:
        ca_map = _extract_protein_ca_by_seqnum(ch)
        if sum(1 for r in HERG_CANONICAL_RESIDUES if r in ca_map) >= 4:
            chains.append(ch)
    return chains


def _expand_biological_assembly_if_needed(structure: gemmi.Structure) -> tuple[gemmi.Structure, str]:
    """Expand biological assembly 1 (C4 symmetry) when cryo-EM mmCIF ASU stores 1 chain."""
    asu_chains = _pore_chains(structure)
    if len(asu_chains) >= 4:
        return structure, "asymmetric_unit_tetramer"
    if structure.assemblies:
        try:
            asm_st = gemmi.make_assembly(
                structure.assemblies[0],
                structure[0],
                gemmi.HowToNameCopiedChain.AddNumber,
            )
            # make_assembly returns a Model; wrap into Structure
            out_st = gemmi.Structure()
            out_st.name = structure.name
            out_st.add_model(asm_st)
            if len(_pore_chains(out_st)) >= 4:
                return out_st, f"expanded_assembly_{structure.assemblies[0].name}"
        except Exception:
            pass
    return structure, f"asu_only_{len(asu_chains)}_chain"


def _load_pae_matrix(pae_path: Path | None) -> np.ndarray | None:
    if pae_path is None or not pae_path.is_file():
        return None
    data = json.loads(pae_path.read_text(encoding="utf-8"))
    entry = data[0] if isinstance(data, list) else data
    if "predicted_aligned_error" in entry:
        return np.asarray(entry["predicted_aligned_error"], dtype=float)
    return None


def analyze_herg_route_b(
    afdb_cif: Path,
    afdb_pae_json: Path | None,
    cryoem_cifs: dict[str, Path],
    chembl_herg_summary: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compare tetrameric cryo-EM hERG structures vs. standard AFDB v6 monomer."""
    # Confirm hard KLIFS exclusion guard triggers as designed
    klifs_guard_verified = False
    try:
        assert_klifs_eligible("KCNH2")
    except StructuralRoutingError:
        klifs_guard_verified = True

    af_st = gemmi.read_structure(str(afdb_cif))
    af_chains = _pore_chains(af_st)
    if len(af_chains) != 1:
        raise AlignmentCorrespondenceError(
            f"Expected 1 pore chain in AFDB v6 hERG monomer, observed {len(af_chains)}"
        )
    af_ca = _extract_protein_ca_by_seqnum(af_chains[0])

    # Pore-domain pLDDT (stored in b_iso in AFDB CIF) & canonical residue pLDDT
    pore_plddt = [
        val[2] for seqnum, val in af_ca.items()
        if HERG_PORE_RANGE[0] <= seqnum <= HERG_PORE_RANGE[1]
    ]
    canon_plddt = {
        f"{HERG_CANONICAL_RESIDUES[r]}{r}": round(af_ca[r][2], 2)
        for r in HERG_CANONICAL_RESIDUES
        if r in af_ca
    }

    pae_mat = _load_pae_matrix(afdb_pae_json)
    pore_pae_mean = None
    if pae_mat is not None:
        idxs = [r - 1 for r in range(HERG_PORE_RANGE[0], HERG_PORE_RANGE[1] + 1) if r - 1 < pae_mat.shape[0]]
        if idxs:
            sub = pae_mat[np.ix_(idxs, idxs)]
            pore_pae_mean = round(float(np.mean(sub)), 2)

    cryoem_comparisons: dict[str, Any] = {}
    for pdb_id, cif_path in cryoem_cifs.items():
        st_raw = gemmi.read_structure(str(cif_path))
        st, assembly_source = _expand_biological_assembly_if_needed(st_raw)
        chains = _pore_chains(st)
        chain_maps = [_extract_protein_ca_by_seqnum(ch) for ch in chains]
        n_chains = len(chains)

        # Single-chain pore-domain alignment against AFDB v6 monomer
        ref_map = chain_maps[0] if chain_maps else {}
        shared_pore = sorted(
            r for r in ref_map
            if r in af_ca and HERG_PORE_RANGE[0] <= r <= HERG_PORE_RANGE[1]
        )
        shared_canon = sorted(r for r in HERG_CANONICAL_RESIDUES if r in ref_map and r in af_ca)

        pore_rmsd = None
        canon_rmsd = None
        if len(shared_pore) >= 20:
            m_pts = np.array([ref_map[r][1] for r in shared_pore])
            t_pts = np.array([af_ca[r][1] for r in shared_pore])
            _, _, pore_rmsd = kabsch_superpose(m_pts, t_pts)
        if len(shared_canon) >= 3:
            m_c = np.array([ref_map[r][1] for r in shared_canon])
            t_c = np.array([af_ca[r][1] for r in shared_canon])
            _, _, canon_rmsd = kabsch_superpose(m_c, t_c)

        # Inter-subunit opposing-chain cavity distances (Y652-Y652, F656-F656)
        cross_chain_dists: dict[str, Any] = {}
        for r_num, r_name in ((652, "Y652"), (656, "F656")):
            pts = [cm[r_num][1] for cm in chain_maps if r_num in cm]
            if len(pts) >= 2:
                pair_dists = [
                    float(np.linalg.norm(pts[i] - pts[j]))
                    for i in range(len(pts))
                    for j in range(i + 1, len(pts))
                ]
                cross_chain_dists[f"{r_name}_{r_name}_max_opposing_A"] = round(max(pair_dists), 2)
                cross_chain_dists[f"{r_name}_{r_name}_min_adjacent_A"] = round(min(pair_dists), 2)
                cross_chain_dists[f"{r_name}_{r_name}_all_pairs_A"] = [round(x, 2) for x in sorted(pair_dists)]
            else:
                cross_chain_dists[f"{r_name}_{r_name}_max_opposing_A"] = None

        cryoem_comparisons[pdb_id] = {
            "stoichiometry_chains": n_chains,
            "assembly_source": assembly_source,
            "chain_ids": [ch.name for ch in chains],
            "aligned_pore_residues": len(shared_pore),
            "single_chain_pore_ca_rmsd_A": round(pore_rmsd, 3) if pore_rmsd is not None else None,
            "canonical_5res_ca_rmsd_A": round(canon_rmsd, 3) if canon_rmsd is not None else None,
            "inter_subunit_cavity_distances": cross_chain_dists,
            "afdb_v6_monomer_cavity_status": "undefined_in_monomer",
        }

    return {
        "route": "Route B (non-kinase ion channel)",
        "target_hgnc": "KCNH2",
        "common_name": "hERG",
        "uniprot": "Q12809",
        "klifs_eligible": False,
        "klifs_guard_verified": klifs_guard_verified,
        "afdb_release": "v6",
        "afdb_entry": "AF-Q12809-F1",
        "afdb_file": afdb_cif.name,
        "afdb_model_type": "standard_monomer_only",
        "afdb_multimer_distinction": (
            "Standard AlphaFold DB v6 distributes monomeric chains only. Separately "
            "distributed multimer/oligomer predicted datasets are external to AFDB v6 "
            "and are not conflated with AF-Q12809-F1-model_v6.cif."
        ),
        "afdb_stoichiometry_chains": len(af_chains),
        "afdb_pore_plddt_summary": {
            "range": list(HERG_PORE_RANGE),
            "n_residues": len(pore_plddt),
            "median": round(float(np.median(pore_plddt)), 2) if pore_plddt else None,
            "iqr": round(float(np.percentile(pore_plddt, 75) - np.percentile(pore_plddt, 25)), 2) if pore_plddt else None,
            "min": round(float(np.min(pore_plddt)), 2) if pore_plddt else None,
            "pct_below_70": round(100.0 * sum(1 for x in pore_plddt if x < 70.0) / len(pore_plddt), 2) if pore_plddt else None,
            "note": "Local structural coordinate confidence only; NOT a binding or toxicity score.",
        },
        "afdb_canonical_residue_plddt": canon_plddt,
        "afdb_pore_mean_pae_A": pore_pae_mean,
        "cryoem_comparisons": cryoem_comparisons,
        "chembl_herg_biochemical_anchor": chembl_herg_summary or {},
    }
