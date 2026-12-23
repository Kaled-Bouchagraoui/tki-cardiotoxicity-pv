"""Route A: Kinase pocket comparison, DFG/aC-helix state, and rigid-body ligand transplantation.

Strictly restricted to KLIFS-eligible protein kinases (ABL1 P00519; VEGFR2/KDR P35968).
Rejects hERG/KCNH2 via assert_klifs_eligible().
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

from structural_layer import AlignmentCorrespondenceError, assert_klifs_eligible
from structural_layer.route_b_herg import kabsch_superpose

# Bondi van der Waals radii (Angstroms) for heavy atoms
BONDI_VDW_RADII: dict[str, float] = {
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
    "F": 1.47,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
    "SE": 1.90,
}

BACKBONE_ATOMS = {"N", "CA", "C", "O"}

# Common crystallographic buffers/ions/solvents to exclude when picking co-crystal inhibitor
EXCLUDED_LIGAND_NAMES = {
    "HOH", "WAT", "SO4", "PO4", "GOL", "EDO", "PEG", "DMS", "DMSO", "CL", "NA",
    "MG", "ZN", "CA", "K", "MN", "FE", "ACE", "ACT", "FMT", "CIT", "MPD", "MES",
    "TRS", "HEPES", "EPE", "BME", "DTT", "PEG", "PGE", "1PE", "P6G", "UNX", "NO3",
    "BR", "IOD", "NI", "CO", "CU",
}


def _vdw_radius(element_name: str) -> float:
    return BONDI_VDW_RADII.get(element_name.strip().upper(), 1.70)


def _select_best_kinase_chain(structure: gemmi.Structure, target_ligand_ccd: str | None = None) -> gemmi.Chain:
    """Select the protein chain closest to the target ligand (or longest chain)."""
    model = structure[0]
    protein_chains = []
    for ch in model:
        aa_count = sum(1 for r in ch if gemmi.find_tabulated_residue(r.name).is_amino_acid())
        if aa_count >= 150:
            protein_chains.append((ch, aa_count))
    if not protein_chains:
        raise AlignmentCorrespondenceError("No kinase-length protein chain (>=150 aa) found.")
    if target_ligand_ccd:
        target_upper = target_ligand_ccd.upper()
        for ch in model:
            for r in ch:
                if r.name.strip().upper() == target_upper:
                    lig_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r if not a.is_hydrogen()])
                    if len(lig_pts) == 0:
                        continue
                    lig_c = lig_pts.mean(axis=0)
                    best_ch = None
                    best_d = 1e9
                    for pch, _ in protein_chains:
                        cas = np.array([
                            [a.pos.x, a.pos.y, a.pos.z]
                            for res in pch if gemmi.find_tabulated_residue(res.name).is_amino_acid()
                            for a in [res.find_atom("CA", "\0") or res.find_atom("CA", "A")]
                            if a is not None
                        ])
                        if len(cas):
                            d = float(np.min(np.linalg.norm(cas - lig_c, axis=1)))
                            if d < best_d:
                                best_d = d
                                best_ch = pch
                    if best_ch is not None:
                        return best_ch
    return max(protein_chains, key=lambda x: x[1])[0]


def _extract_residues_by_seqid(chain: gemmi.Chain) -> dict[int, gemmi.Residue]:
    out: dict[int, gemmi.Residue] = {}
    for res in chain:
        if gemmi.find_tabulated_residue(res.name).is_amino_acid():
            out[int(res.seqid.num)] = res
    return out


def _get_atom_pos(res: gemmi.Residue, atom_name: str) -> tuple[np.ndarray | None, float | None]:
    target = atom_name.strip().upper()
    fallback = None
    for atom in res:
        if atom.name.strip().upper() == target:
            if atom.altloc in ("\0", " "):
                return np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float), float(atom.b_iso)
            if fallback is None and atom.altloc == "A":
                fallback = (np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float), float(atom.b_iso))
    return fallback if fallback is not None else (None, None)


def _extract_ligand_heavy_atoms(
    structure: gemmi.Structure,
    chain: gemmi.Chain,
    target_ligand_ccd: str | None = None,
) -> tuple[str, np.ndarray, list[str]]:
    """Extract co-crystallized inhibitor heavy atoms (altloc ''/' '/'A', no hydrogens)."""
    ca_pts = np.array([
        [a.pos.x, a.pos.y, a.pos.z]
        for res in chain if gemmi.find_tabulated_residue(res.name).is_amino_acid()
        for a in [res.find_atom("CA", "\0") or res.find_atom("CA", "A")]
        if a is not None
    ])

    candidates: list[tuple[int, float, str, np.ndarray, list[str]]] = []
    for ch in structure[0]:
        for res in ch:
            rname = res.name.strip().upper()
            if gemmi.find_tabulated_residue(rname).is_amino_acid():
                continue
            if rname in EXCLUDED_LIGAND_NAMES:
                continue
            if target_ligand_ccd and rname != target_ligand_ccd.upper():
                continue
            coords = []
            elems = []
            for atom in res:
                if atom.is_hydrogen():
                    continue
                if atom.altloc not in ("\0", " ", "A"):
                    continue
                coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
                elems.append(atom.element.name.strip().upper())
            if len(coords) < 10:
                continue
            pts = np.asarray(coords, dtype=float)
            centroid = pts.mean(axis=0)
            min_dist = float(np.min(np.linalg.norm(ca_pts - centroid, axis=1)))
            if min_dist <= 12.0:
                candidates.append((len(coords), -min_dist, rname, pts, elems))

    if not candidates:
        raise AlignmentCorrespondenceError(
            f"No co-crystallized ligand found (target_ccd={target_ligand_ccd})."
        )
    candidates.sort(reverse=True)
    _, _, rname, pts, elems = candidates[0]
    return rname, pts, elems


def _compute_receptor_heavy_atoms(
    chain: gemmi.Chain,
    backbone_only: bool = False,
) -> tuple[np.ndarray, list[str]]:
    coords = []
    elems = []
    for res in chain:
        if not gemmi.find_tabulated_residue(res.name).is_amino_acid():
            continue
        for atom in res:
            if atom.is_hydrogen():
                continue
            if atom.altloc not in ("\0", " ", "A"):
                continue
            if backbone_only and atom.name.strip().upper() not in BACKBONE_ATOMS:
                continue
            coords.append([atom.pos.x, atom.pos.y, atom.pos.z])
            elems.append(atom.element.name.strip().upper())
    return np.asarray(coords, dtype=float), elems


def count_bondi_clashes(
    ligand_pts: np.ndarray,
    ligand_elems: list[str],
    receptor_pts: np.ndarray,
    receptor_elems: list[str],
    scale: float = 0.75,
    cutoff_from_centroid_A: float | None = None,
) -> dict[str, Any]:
    """Count heavy-atom steric clashes: d_ij < scale * (r_vdW_i + r_vdW_j).

    Default cutoff_from_centroid_A=None evaluates exact all-receptor distances so
    extended ligands (>10.0 A radius from centroid, e.g., imatinib, ponatinib,
    nilotinib, bosutinib, dasatinib) are never clipped.
    """
    n_lig = len(ligand_pts)
    centroid = ligand_pts.mean(axis=0)
    lig_max_rad = float(np.max(np.linalg.norm(ligand_pts - centroid, axis=1))) if n_lig else 0.0
    if cutoff_from_centroid_A is not None:
        mask = np.linalg.norm(receptor_pts - centroid, axis=1) <= cutoff_from_centroid_A
        rec_sub = receptor_pts[mask]
        rec_el = [receptor_elems[i] for i in np.where(mask)[0]]
    else:
        rec_sub = receptor_pts
        rec_el = receptor_elems
    if len(rec_sub) == 0 or n_lig == 0:
        return {
            "clash_pairs": 0,
            "clashing_ligand_atoms": 0,
            "clash_pairs_per_heavy_atom": 0.0,
            "clashing_ligand_atoms_pct": 0.0,
            "sum_vdw_overlap_A": 0.0,
            "max_penetration_A": 0.0,
            "min_distance_A": None,
            "ligand_max_radius_from_centroid_A": round(lig_max_rad, 3),
        }

    # Pairwise Euclidean distance matrix (n_lig x n_rec_sub)
    diff = ligand_pts[:, None, :] - rec_sub[None, :, :]
    dists = np.sqrt(np.sum(diff ** 2, axis=2))
    r_lig = np.array([_vdw_radius(e) for e in ligand_elems])[:, None]
    r_rec = np.array([_vdw_radius(e) for e in rec_el])[None, :]
    vdw_sum = r_lig + r_rec
    thresh = scale * vdw_sum
    clash_mask = dists < thresh
    penetrations = np.maximum(0.0, vdw_sum - dists)
    n_pairs = int(np.sum(clash_mask))
    n_atoms = int(np.sum(np.any(clash_mask, axis=1)))

    return {
        "clash_pairs": n_pairs,
        "clashing_ligand_atoms": n_atoms,
        "clash_pairs_per_heavy_atom": round(n_pairs / n_lig, 4),
        "clashing_ligand_atoms_pct": round(100.0 * n_atoms / n_lig, 2),
        "sum_vdw_overlap_A": round(float(np.sum(penetrations[clash_mask])), 3) if n_pairs else 0.0,
        "max_penetration_A": round(float(np.max(penetrations[clash_mask])), 3) if n_pairs else 0.0,
        "min_distance_A": round(float(np.min(dists)), 3),
        "ligand_max_radius_from_centroid_A": round(lig_max_rad, 3),
    }


def _classify_dfg_from_coords(
    res_map: dict[int, gemmi.Residue],
    dfg_asp_num: int,
    dfg_phe_num: int,
    chelix_glu_num: int,
    cat_lys_num: int,
) -> dict[str, Any]:
    """Simple geometric DFG-in/DFG-out indicator using DFG-Phe vs. aC-helix Glu & Lys."""
    asp_ca, _ = _get_atom_pos(res_map[dfg_asp_num], "CA") if dfg_asp_num in res_map else (None, None)
    phe_ca, _ = _get_atom_pos(res_map[dfg_phe_num], "CA") if dfg_phe_num in res_map else (None, None)
    glu_ca, _ = _get_atom_pos(res_map[chelix_glu_num], "CA") if chelix_glu_num in res_map else (None, None)
    lys_ca, _ = _get_atom_pos(res_map[cat_lys_num], "CA") if cat_lys_num in res_map else (None, None)
    phe_cz, _ = _get_atom_pos(res_map[dfg_phe_num], "CZ") if dfg_phe_num in res_map else (None, None)
    glu_cb, _ = _get_atom_pos(res_map[chelix_glu_num], "CB") if chelix_glu_num in res_map else (None, None)

    d_phe_glu = float(np.linalg.norm(phe_cz - glu_cb)) if phe_cz is not None and glu_cb is not None else None
    d_lys_glu = float(np.linalg.norm(lys_ca - glu_ca)) if lys_ca is not None and glu_ca is not None else None
    d_asp_lys = float(np.linalg.norm(asp_ca - lys_ca)) if asp_ca is not None and lys_ca is not None else None

    state = "unknown"
    if d_phe_glu is not None:
        # Empirically calibrated against KLIFS DFG annotations on ABL1/KDR co-crystals:
        # DFG-in (2GQG: 8.63 A) packs Phe CZ closer to aC-helix Glu CB (< 10.5 A);
        # DFG-out (3CS9: 12.84 A, 4AGD: 13.51 A, 4AG8: 14.20 A) flips Phe out (>= 10.5 A).
        state = "DFG-in_like" if d_phe_glu < 10.5 else "DFG-out_like"

    return {
        "dfg_asp_num": dfg_asp_num,
        "dfg_phe_num": dfg_phe_num,
        "chelix_glu_num": chelix_glu_num,
        "cat_lys_num": cat_lys_num,
        "d_dfg_phe_cz_to_chelix_glu_cb_A": round(d_phe_glu, 2) if d_phe_glu is not None else None,
        "d_cat_lys_ca_to_chelix_glu_ca_A": round(d_lys_glu, 2) if d_lys_glu is not None else None,
        "d_dfg_asp_ca_to_cat_lys_ca_A": round(d_asp_lys, 2) if d_asp_lys is not None else None,
        "geometric_dfg_state": state,
    }


def _load_pae_matrix(pae_path: Path | None) -> np.ndarray | None:
    if pae_path is None or not pae_path.is_file():
        return None
    data = json.loads(pae_path.read_text(encoding="utf-8"))
    entry = data[0] if isinstance(data, list) else data
    if "predicted_aligned_error" in entry:
        return np.asarray(entry["predicted_aligned_error"], dtype=float)
    return None


def analyze_kinase_target(
    target_hgnc: str,
    uniprot: str,
    klifs_kinase_id: int,
    afdb_cif: Path,
    afdb_pae_json: Path | None,
    complexes: list[dict[str, Any]],
    pocket_seqnum_range: tuple[int, int],
    motif_nums: dict[str, int],
    klifs_dfg_lookup: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compare experimental PDB/KLIFS kinase co-crystals vs. AFDB v6 and run ligand transplantation."""
    assert_klifs_eligible(target_hgnc)
    assert_klifs_eligible(uniprot)

    af_st = gemmi.read_structure(str(afdb_cif))
    af_chain = _select_best_kinase_chain(af_st)
    af_res = _extract_residues_by_seqid(af_chain)
    af_rec_all_pts, af_rec_all_el = _compute_receptor_heavy_atoms(af_chain, backbone_only=False)
    af_rec_bb_pts, af_rec_bb_el = _compute_receptor_heavy_atoms(af_chain, backbone_only=True)

    p_lo, p_hi = pocket_seqnum_range
    af_pocket_plddt = []
    for rnum in range(p_lo, p_hi + 1):
        if rnum in af_res:
            _, b = _get_atom_pos(af_res[rnum], "CA")
            if b is not None:
                af_pocket_plddt.append(b)

    pae_mat = _load_pae_matrix(afdb_pae_json)
    pocket_pae_mean = None
    if pae_mat is not None:
        idxs = [r - 1 for r in range(p_lo, p_hi + 1) if r - 1 < pae_mat.shape[0]]
        if idxs:
            pocket_pae_mean = round(float(np.mean(pae_mat[np.ix_(idxs, idxs)])), 2)

    af_dfg = _classify_dfg_from_coords(
        af_res,
        dfg_asp_num=motif_nums["dfg_asp"],
        dfg_phe_num=motif_nums["dfg_phe"],
        chelix_glu_num=motif_nums["chelix_glu"],
        cat_lys_num=motif_nums["cat_lys"],
    )

    loaded_complexes: dict[str, dict[str, Any]] = {}
    for cx in complexes:
        pdb_id = cx["pdb_id"]
        st = gemmi.read_structure(str(cx["cif_path"]))
        ch = _select_best_kinase_chain(st, cx.get("ligand_ccd"))
        res_map = _extract_residues_by_seqid(ch)
        lig_name, lig_pts, lig_el = _extract_ligand_heavy_atoms(st, ch, cx.get("ligand_ccd"))
        rec_all_pts, rec_all_el = _compute_receptor_heavy_atoms(ch, backbone_only=False)
        rec_bb_pts, rec_bb_el = _compute_receptor_heavy_atoms(ch, backbone_only=True)
        loaded_complexes[pdb_id] = {
            **cx,
            "chain_id": ch.name,
            "res_map": res_map,
            "lig_name": lig_name,
            "lig_pts": lig_pts,
            "lig_el": lig_el,
            "rec_all_pts": rec_all_pts,
            "rec_all_el": rec_all_el,
            "rec_bb_pts": rec_bb_pts,
            "rec_bb_el": rec_bb_el,
        }

    pair_results: list[dict[str, Any]] = []
    for pdb_id, lc in loaded_complexes.items():
        # Exact UniProt/seqid residue correspondence within kinase domain range
        shared_ca = sorted(
            r for r in lc["res_map"]
            if r in af_res and p_lo <= r <= p_hi
            and _get_atom_pos(lc["res_map"][r], "CA")[0] is not None
            and _get_atom_pos(af_res[r], "CA")[0] is not None
        )
        if len(shared_ca) < 20:
            raise AlignmentCorrespondenceError(
                f"{target_hgnc}/{pdb_id}: only {len(shared_ca)} shared kinase-domain CA residues."
            )

        mob_ca = np.array([_get_atom_pos(lc["res_map"][r], "CA")[0] for r in shared_ca])
        tgt_ca = np.array([_get_atom_pos(af_res[r], "CA")[0] for r in shared_ca])
        rot, trans, ca_rmsd = kabsch_superpose(mob_ca, tgt_ca)

        # Backbone heavy-atom RMSD over same aligned residues under identical transform
        mob_bb = []
        tgt_bb = []
        for r in shared_ca:
            for aname in ("N", "CA", "C", "O"):
                mp, _ = _get_atom_pos(lc["res_map"][r], aname)
                tp, _ = _get_atom_pos(af_res[r], aname)
                if mp is not None and tp is not None:
                    mob_bb.append(mp)
                    tgt_bb.append(tp)
        mob_bb_arr = (rot @ np.asarray(mob_bb).T).T + trans
        bb_rmsd = float(np.sqrt(np.mean(np.sum((mob_bb_arr - np.asarray(tgt_bb)) ** 2, axis=1))))

        # Transplant ligand heavy atoms from experimental PDB into AFDB v6 pocket
        lig_trans = (rot @ lc["lig_pts"].T).T + trans

        # Bondi vdW clashes across sensitivity thresholds (0.70, 0.75 primary, 0.80)
        clash_afdb_all = {
            f"s_{s:.2f}": count_bondi_clashes(lig_trans, lc["lig_el"], af_rec_all_pts, af_rec_all_el, scale=s)
            for s in (0.70, 0.75, 0.80)
        }
        clash_afdb_bb = {
            f"s_{s:.2f}": count_bondi_clashes(lig_trans, lc["lig_el"], af_rec_bb_pts, af_rec_bb_el, scale=s)
            for s in (0.70, 0.75, 0.80)
        }
        # Self-check baseline in native experimental complex (should be ~0 clashes at 0.75)
        native_clash_075 = count_bondi_clashes(lc["lig_pts"], lc["lig_el"], lc["rec_all_pts"], lc["rec_all_el"], scale=0.75)

        # Experimental-to-experimental cross-PDB baseline
        cross_pdb_baselines: list[dict[str, Any]] = []
        for other_id, oc in loaded_complexes.items():
            if other_id == pdb_id:
                continue
            shared_o = sorted(
                r for r in lc["res_map"]
                if r in oc["res_map"] and p_lo <= r <= p_hi
                and _get_atom_pos(lc["res_map"][r], "CA")[0] is not None
                and _get_atom_pos(oc["res_map"][r], "CA")[0] is not None
            )
            if len(shared_o) < 20:
                continue
            mo = np.array([_get_atom_pos(lc["res_map"][r], "CA")[0] for r in shared_o])
            to = np.array([_get_atom_pos(oc["res_map"][r], "CA")[0] for r in shared_o])
            ro, tro, rmsd_o = kabsch_superpose(mo, to)
            lig_o = (ro @ lc["lig_pts"].T).T + tro
            cl_o = count_bondi_clashes(lig_o, lc["lig_el"], oc["rec_all_pts"], oc["rec_all_el"], scale=0.75)
            cross_pdb_baselines.append(
                {
                    "target_pdb": other_id,
                    "target_drug": oc["drug"],
                    "target_inhibitor_type": oc["inhibitor_type"],
                    "ca_rmsd_A": round(rmsd_o, 3),
                    "clash_075_pairs": cl_o["clash_pairs"],
                    "clash_075_ligand_atoms": cl_o["clashing_ligand_atoms"],
                }
            )

        pdb_dfg = _classify_dfg_from_coords(
            lc["res_map"],
            dfg_asp_num=motif_nums["dfg_asp"],
            dfg_phe_num=motif_nums["dfg_phe"],
            chelix_glu_num=motif_nums["chelix_glu"],
            cat_lys_num=motif_nums["cat_lys"],
        )
        klifs_meta = (klifs_dfg_lookup or {}).get(pdb_id.upper(), {})
        klifs_dfg_val = klifs_meta.get("DFG")
        geom_state = pdb_dfg["geometric_dfg_state"]
        geom_vs_klifs_mismatch = None
        if klifs_dfg_val is not None and geom_state != "unknown":
            if geom_state == "DFG-in_like" and klifs_dfg_val != "in":
                geom_vs_klifs_mismatch = True
            elif geom_state == "DFG-out_like" and klifs_dfg_val != "out":
                geom_vs_klifs_mismatch = True
            else:
                geom_vs_klifs_mismatch = False

        # Optional prespecified KLIFS 85-residue pocket alignment mode
        pocket_res_nums = klifs_meta.get("pocket_xray_positions")
        klifs_pocket_mode: dict[str, Any] | None = None
        if pocket_res_nums:
            shared_pkt = sorted(
                r for r in pocket_res_nums
                if r in lc["res_map"] and r in af_res
                and _get_atom_pos(lc["res_map"][r], "CA")[0] is not None
                and _get_atom_pos(af_res[r], "CA")[0] is not None
            )
            if len(shared_pkt) >= 20:
                p_mob = np.array([_get_atom_pos(lc["res_map"][r], "CA")[0] for r in shared_pkt])
                p_tgt = np.array([_get_atom_pos(af_res[r], "CA")[0] for r in shared_pkt])
                p_rot, p_trans, p_ca_rmsd = kabsch_superpose(p_mob, p_tgt)
                pmob_bb, ptgt_bb = [], []
                for r in shared_pkt:
                    for aname in ("N", "CA", "C", "O"):
                        mp, _ = _get_atom_pos(lc["res_map"][r], aname)
                        tp, _ = _get_atom_pos(af_res[r], aname)
                        if mp is not None and tp is not None:
                            pmob_bb.append(mp)
                            ptgt_bb.append(tp)
                pmob_bb_arr = (p_rot @ np.asarray(pmob_bb).T).T + p_trans
                p_bb_rmsd = float(np.sqrt(np.mean(np.sum((pmob_bb_arr - np.asarray(ptgt_bb)) ** 2, axis=1))))
                p_lig_trans = (p_rot @ lc["lig_pts"].T).T + p_trans
                p_clash_all = {
                    f"s_{s:.2f}": count_bondi_clashes(p_lig_trans, lc["lig_el"], af_rec_all_pts, af_rec_all_el, scale=s)
                    for s in (0.70, 0.75, 0.80)
                }
                p_clash_bb = {
                    f"s_{s:.2f}": count_bondi_clashes(p_lig_trans, lc["lig_el"], af_rec_bb_pts, af_rec_bb_el, scale=s)
                    for s in (0.70, 0.75, 0.80)
                }
                p_cross: list[dict[str, Any]] = []
                for other_id, oc in loaded_complexes.items():
                    if other_id == pdb_id:
                        continue
                    shared_po = sorted(
                        r for r in pocket_res_nums
                        if r in lc["res_map"] and r in oc["res_map"]
                        and _get_atom_pos(lc["res_map"][r], "CA")[0] is not None
                        and _get_atom_pos(oc["res_map"][r], "CA")[0] is not None
                    )
                    if len(shared_po) < 20:
                        continue
                    mo = np.array([_get_atom_pos(lc["res_map"][r], "CA")[0] for r in shared_po])
                    to = np.array([_get_atom_pos(oc["res_map"][r], "CA")[0] for r in shared_po])
                    ro, tro, rmsd_o = kabsch_superpose(mo, to)
                    lig_o = (ro @ lc["lig_pts"].T).T + tro
                    cl_o = count_bondi_clashes(lig_o, lc["lig_el"], oc["rec_all_pts"], oc["rec_all_el"], scale=0.75)
                    p_cross.append(
                        {
                            "target_pdb": other_id,
                            "target_drug": oc["drug"],
                            "target_inhibitor_type": oc["inhibitor_type"],
                            "ca_rmsd_A": round(rmsd_o, 3),
                            "clash_075_pairs": cl_o["clash_pairs"],
                            "clash_075_pairs_per_heavy_atom": cl_o["clash_pairs_per_heavy_atom"],
                            "clash_075_ligand_atoms": cl_o["clashing_ligand_atoms"],
                        }
                    )
                klifs_pocket_mode = {
                    "aligned_pocket_ca_residues": len(shared_pkt),
                    "afdb_vs_pdb_ca_rmsd_A": round(p_ca_rmsd, 3),
                    "afdb_vs_pdb_backbone_rmsd_A": round(p_bb_rmsd, 3),
                    "afdb_transplant_clash_all_heavy": p_clash_all,
                    "afdb_transplant_clash_backbone": p_clash_bb,
                    "cross_pdb_experimental_baselines": p_cross,
                }

        pair_results.append(
            {
                "drug": lc["drug"],
                "target": target_hgnc,
                "inhibitor_type": lc["inhibitor_type"],
                "pdb_id": pdb_id,
                "chain_id": lc["chain_id"],
                "ligand_ccd": lc["lig_name"],
                "ligand_heavy_atoms": int(len(lc["lig_pts"])),
                "aligned_domain_ca_residues": len(shared_ca),
                "afdb_vs_pdb_ca_rmsd_A": round(ca_rmsd, 3),
                "afdb_vs_pdb_backbone_rmsd_A": round(bb_rmsd, 3),
                "klifs_kinase_id": klifs_meta.get("kinase_ID"),
                "klifs_species": klifs_meta.get("species"),
                "klifs_structure_id": klifs_meta.get("structure_ID"),
                "klifs_resolution_A": klifs_meta.get("resolution"),
                "klifs_dfg_annotation": klifs_dfg_val,
                "klifs_ac_helix_annotation": klifs_meta.get("aC_helix"),
                "pdb_geometric_dfg": pdb_dfg,
                "geometric_heuristic_mismatch_vs_klifs": geom_vs_klifs_mismatch,
                "dfg_state_mismatch_vs_afdb": (
                    pdb_dfg["geometric_dfg_state"] != af_dfg["geometric_dfg_state"]
                    if pdb_dfg["geometric_dfg_state"] != "unknown" and af_dfg["geometric_dfg_state"] != "unknown"
                    else None
                ),
                "native_pdb_clash_075": native_clash_075,
                "afdb_transplant_clash_all_heavy": clash_afdb_all,
                "afdb_transplant_clash_backbone": clash_afdb_bb,
                "cross_pdb_experimental_baselines": cross_pdb_baselines,
                "klifs_85_pocket_mode": klifs_pocket_mode,
                "interpretation_guard": (
                    "Rigid-body steric clashes reflect static geometric mismatch (e.g., DFG-in vs. "
                    "DFG-out), NOT proof of biological binding incompatibility or absent clinical toxicity."
                ),
            }
        )

    return {
        "route": "Route A (KLIFS-eligible kinase)",
        "target_hgnc": target_hgnc,
        "uniprot": uniprot,
        "klifs_kinase_id": klifs_kinase_id,
        "klifs_eligible": True,
        "afdb_release": "v6",
        "afdb_file": afdb_cif.name,
        "domain_range_evaluated": list(pocket_seqnum_range),
        "afdb_domain_plddt": {
            "n_residues": len(af_pocket_plddt),
            "median": round(float(np.median(af_pocket_plddt)), 2) if af_pocket_plddt else None,
            "iqr": round(float(np.percentile(af_pocket_plddt, 75) - np.percentile(af_pocket_plddt, 25)), 2) if af_pocket_plddt else None,
            "min": round(float(np.min(af_pocket_plddt)), 2) if af_pocket_plddt else None,
            "pct_below_70": round(100.0 * sum(1 for x in af_pocket_plddt if x < 70.0) / len(af_pocket_plddt), 2) if af_pocket_plddt else None,
            "note": "Local coordinate confidence only; NOT a binding or toxicity score.",
        },
        "afdb_domain_mean_pae_A": pocket_pae_mean,
        "afdb_geometric_dfg": af_dfg,
        "complexes": pair_results,
    }
