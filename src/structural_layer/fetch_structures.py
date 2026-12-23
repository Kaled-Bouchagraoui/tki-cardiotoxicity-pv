"""Download and SHA-256 hash experimental PDB/cryo-EM and AlphaFold DB v6 files.

Executes Route A (ABL1, KDR/VEGFR2 kinases) and Route B (hERG/KCNH2 ion channel,
strictly excluded from KLIFS) and writes:
- artifacts/structural_lineage.json
- artifacts/structural_comparison.json
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import gemmi
import requests

from structural_layer import assert_klifs_eligible
from structural_layer.route_a_kinases import analyze_kinase_target
from structural_layer.route_b_herg import analyze_herg_route_b
from verification_harness.integrity import sha256_file

ROOT = Path(__file__).resolve().parents[2]
STRUCT_DIR = ROOT / "data" / "structures"
ARTIFACTS_DIR = ROOT / "artifacts"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "tki-cardiotoxicity-pv-m2/0.1 (academic research)"})

# Verified RCSB PDB co-crystal targets
ROUTE_A_COMPLEXES: dict[str, list[dict[str, str]]] = {
    "ABL1": [
        {"drug": "Imatinib", "pdb_id": "1IEP", "inhibitor_type": "Type II", "ligand_ccd": "STI"},
        {"drug": "Dasatinib", "pdb_id": "2GQG", "inhibitor_type": "Type I", "ligand_ccd": "1N1"},
        {"drug": "Nilotinib", "pdb_id": "3CS9", "inhibitor_type": "Type II", "ligand_ccd": "NIL"},
        {"drug": "Ponatinib", "pdb_id": "3OXZ", "inhibitor_type": "Type II", "ligand_ccd": "0LI"},
        {"drug": "Bosutinib", "pdb_id": "3UE4", "inhibitor_type": "Type I", "ligand_ccd": "DB8"},
        {"drug": "Axitinib", "pdb_id": "4WA9", "inhibitor_type": "Type I", "ligand_ccd": "AXI"},
    ],
    "KDR": [
        {"drug": "Sunitinib", "pdb_id": "4AGD", "inhibitor_type": "Type I", "ligand_ccd": "B49"},
        {"drug": "Axitinib", "pdb_id": "4AG8", "inhibitor_type": "Type I", "ligand_ccd": "AXI"},
    ],
}

ROUTE_B_CRYOEM = ["5VA1", "5VA2", "5VA3"]

AFDB_ENTRIES = {
    "ABL1": {
        "uniprot": "P00519",
        "cif_url": "https://alphafold.ebi.ac.uk/files/AF-P00519-F1-model_v6.cif",
        "pae_url": "https://alphafold.ebi.ac.uk/files/AF-P00519-F1-predicted_aligned_error_v6.json",
    },
    "KDR": {
        "uniprot": "P35968",
        "cif_url": "https://alphafold.ebi.ac.uk/files/AF-P35968-F1-model_v6.cif",
        "pae_url": "https://alphafold.ebi.ac.uk/files/AF-P35968-F1-predicted_aligned_error_v6.json",
    },
    "KCNH2": {
        "uniprot": "Q12809",
        "cif_url": "https://alphafold.ebi.ac.uk/files/AF-Q12809-F1-model_v6.cif",
        "pae_url": "https://alphafold.ebi.ac.uk/files/AF-Q12809-F1-predicted_aligned_error_v6.json",
    },
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def download_file(url: str, dest: Path, timeout: int = 90) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 1000:
        return {
            "url": url,
            "local_path": dest.relative_to(ROOT).as_posix() if dest.is_relative_to(ROOT) else dest.name,
            "reused": True,
            "size_bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "verified_utc": utc_now(),
        }
    last_err = None
    for attempt in range(3):
        try:
            r = SESSION.get(url, timeout=timeout)
            r.raise_for_status()
            dest.write_bytes(r.content)
            return {
                "url": url,
                "local_path": dest.relative_to(ROOT).as_posix() if dest.is_relative_to(ROOT) else dest.name,
                "reused": False,
                "status_code": r.status_code,
                "size_bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "downloaded_utc": utc_now(),
            }
        except Exception as exc:
            last_err = f"{type(exc).__name__}: {exc}"
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Failed downloading {url}: {last_err}")


def detect_kinase_motifs_from_afdb(cif_path: Path, domain_lo: int, domain_hi: int) -> dict[str, int]:
    """Locate conserved DFG, catalytic Lys (VAIK/VAVK), and aC-helix Glu directly from sequence."""
    st = gemmi.read_structure(str(cif_path))
    ch = st[0][0]
    seq_items = []
    for res in ch:
        info = gemmi.find_tabulated_residue(res.name)
        if info.is_amino_acid():
            num = int(res.seqid.num)
            if domain_lo <= num <= domain_hi:
                seq_items.append((num, info.one_letter_code))
    seq = "".join(c for _, c in seq_items)
    nums = [n for n, _ in seq_items]

    dfg_idx = seq.find("DFG")
    if dfg_idx < 0:
        raise ValueError(f"DFG motif not found in {cif_path.name} range {domain_lo}-{domain_hi}")
    dfg_asp = nums[dfg_idx]
    dfg_phe = nums[dfg_idx + 2]

    # Catalytic Lys in VAxK motif before DFG
    cat_lys = None
    for pat in ("VAVK", "VAIK", "VTVK"):
        ki = seq.find(pat, 0, dfg_idx)
        if ki >= 0:
            cat_lys = nums[ki + 3]
            break
    if cat_lys is None:
        cat_lys = nums[max(0, dfg_idx - 110)]

    # Conserved aC-helix Glu (~10-28 residues downstream of catalytic Lys)
    k_pos = nums.index(cat_lys) if cat_lys in nums else 0
    chelix_glu = None
    for idx in range(k_pos + 8, min(len(seq), k_pos + 32)):
        if seq[idx] == "E":
            chelix_glu = nums[idx]
            break
    if chelix_glu is None:
        chelix_glu = nums[min(len(nums) - 1, k_pos + 15)]

    return {
        "dfg_asp": dfg_asp,
        "dfg_phe": dfg_phe,
        "cat_lys": cat_lys,
        "chelix_glu": chelix_glu,
    }


def fetch_klifs_annotations(
    kinase_ids: list[int],
    pdb_ids: list[str],
    preferred_chains: dict[str, str] | None = None,
) -> dict[str, dict[str, Any]]:
    """Load KLIFS structures_list & 85-res pocket mappings from audit cache or live API.

    Queries multiple kinase_IDs when needed (e.g., Human ABL1=392 and Mouse Abl1=532
    for 1IEP/3OXZ) so every PDB carries its verified KLIFS DFG/aC_helix/species metadata
    and exact 85-residue pocket positions.
    """
    audit_cache = STRUCT_DIR / "klifs_audit_cache"
    wanted = {p.upper() for p in pdb_ids}
    pref = {k.upper(): v.upper() for k, v in (preferred_chains or {}).items()}
    rows_all: list[dict[str, Any]] = []

    for kid in kinase_ids:
        cached = audit_cache / f"structures_list_{kid}.json"
        if not cached.is_file():
            cached = STRUCT_DIR / f"klifs_meta_{kid}.json"
        if cached.is_file() and cached.stat().st_size > 100:
            raw_rows = json.loads(cached.read_text(encoding="utf-8"))
        else:
            try:
                r = SESSION.get(
                    "https://klifs.net/api/structures_list",
                    params={"kinase_ID": str(kid)},
                    timeout=30,
                )
                r.raise_for_status()
                raw_rows = r.json()
                local_c = STRUCT_DIR / f"klifs_meta_{kid}.json"
                local_c.parent.mkdir(parents=True, exist_ok=True)
                local_c.write_text(json.dumps(raw_rows), encoding="utf-8")
            except Exception as exc:
                print(f"[warn] KLIFS annotation lookup failed for kinase_ID={kid}: {exc}", flush=True)
                continue
        if isinstance(raw_rows, list):
            rows_all.extend(raw_rows)

    # Sort deterministically: prefer requested chain, alt A or empty, fewest missing residues
    lookup: dict[str, dict[str, Any]] = {}
    for pid in sorted(wanted):
        cands = [r for r in rows_all if (r.get("pdb") or "").upper() == pid]
        if not cands:
            continue
        pchain = pref.get(pid)
        cands.sort(key=lambda r: (
            0 if (pchain and (r.get("chain") or "").upper() == pchain) else 1,
            0 if (audit_cache / f"match_residues_{pid}_{r.get('structure_ID')}.json").is_file() else 1,
            0 if (r.get("alt") or "") in ("", "A") else 1,
            int(r.get("missing_residues") or 0),
            int(r.get("structure_ID") or 0),
        ))
        best = cands[0]
        sid = best.get("structure_ID")
        pocket_nums: list[int] | None = None
        mr_path = audit_cache / f"match_residues_{pid}_{sid}.json"
        if mr_path.is_file():
            mr = json.loads(mr_path.read_text(encoding="utf-8"))
            nums = [int(x["Xray_position"]) for x in mr if str(x.get("Xray_position", "")).lstrip("-").isdigit()]
            if len(nums) == 85:
                pocket_nums = nums
        lookup[pid] = {
            "kinase_ID": best.get("kinase_ID"),
            "species": best.get("species"),
            "structure_ID": sid,
            "DFG": best.get("DFG"),
            "aC_helix": best.get("aC_helix"),
            "resolution": best.get("resolution"),
            "chain": best.get("chain"),
            "alt": best.get("alt"),
            "pocket_xray_positions": pocket_nums,
        }
    return lookup


def main() -> None:
    lineage_files: list[dict[str, Any]] = []

    # 1. Download AFDB v6 CIF + PAE JSON for ABL1, KDR, KCNH2
    af_paths: dict[str, dict[str, Path]] = {}
    for target, spec in AFDB_ENTRIES.items():
        cif_dest = STRUCT_DIR / "afdb_v6" / Path(spec["cif_url"]).name
        pae_dest = STRUCT_DIR / "afdb_v6" / Path(spec["pae_url"]).name
        lineage_files.append(download_file(spec["cif_url"], cif_dest))
        print(f"[afdb] {target} CIF ok ({cif_dest.stat().st_size} bytes)", flush=True)
        try:
            lineage_files.append(download_file(spec["pae_url"], pae_dest))
            print(f"[afdb] {target} PAE ok ({pae_dest.stat().st_size} bytes)", flush=True)
        except Exception as exc:
            print(f"[warn] {target} PAE download skipped: {exc}", flush=True)
            pae_dest = None  # type: ignore[assignment]
        af_paths[target] = {"cif": cif_dest, "pae": pae_dest}

    # 2. Download Route A RCSB mmCIFs (kinases)
    for target, cx_list in ROUTE_A_COMPLEXES.items():
        assert_klifs_eligible(target)
        for cx in cx_list:
            pid = cx["pdb_id"]
            url = f"https://files.rcsb.org/download/{pid}.cif"
            dest = STRUCT_DIR / "rcsb_route_a" / f"{pid}.cif"
            lineage_files.append(download_file(url, dest))
            cx["cif_path"] = str(dest)
            print(f"[rcsb_a] {target}/{pid} ({cx['drug']}) ok ({dest.stat().st_size} bytes)", flush=True)

    # 3. Download Route B RCSB cryo-EM mmCIFs (hERG tetramers)
    cryoem_paths: dict[str, Path] = {}
    for pid in ROUTE_B_CRYOEM:
        url = f"https://files.rcsb.org/download/{pid}.cif"
        dest = STRUCT_DIR / "rcsb_route_b_herg" / f"{pid}.cif"
        lineage_files.append(download_file(url, dest))
        cryoem_paths[pid] = dest
        print(f"[rcsb_b] hERG/{pid} ok ({dest.stat().st_size} bytes)", flush=True)

    # Write structural lineage manifest
    ARTIFACTS_DIR.mkdir(parents=True, exist_ok=True)
    lineage = {
        "generated_utc": utc_now(),
        "afdb_release": "v6",
        "files": lineage_files,
    }
    (ARTIFACTS_DIR / "structural_lineage.json").write_text(json.dumps(lineage, indent=2), encoding="utf-8")

    # 4. Run Route A analyses (ABL1 kinase_ID=392, KDR kinase_ID=485)
    # Verified canonical UniProt numbering for conserved catalytic motifs (Asp-Phe-Gly)
    abl1_motifs = {"dfg_asp": 381, "dfg_phe": 382, "cat_lys": 271, "chelix_glu": 286}
    kdr_motifs = {"dfg_asp": 1046, "dfg_phe": 1047, "cat_lys": 868, "chelix_glu": 885}
    print(f"[motifs] ABL1={abl1_motifs} KDR={kdr_motifs}", flush=True)

    abl1_klifs = fetch_klifs_annotations(
        [392, 532],
        [c["pdb_id"] for c in ROUTE_A_COMPLEXES["ABL1"]],
        preferred_chains={"1IEP": "A", "2GQG": "A", "3CS9": "A", "3OXZ": "A", "3UE4": "A", "4WA9": "B"},
    )
    kdr_klifs = fetch_klifs_annotations(
        [485],
        [c["pdb_id"] for c in ROUTE_A_COMPLEXES["KDR"]],
        preferred_chains={"4AGD": "A", "4AG8": "A"},
    )

    abl1_res = analyze_kinase_target(
        target_hgnc="ABL1",
        uniprot="P00519",
        klifs_kinase_id=392,
        afdb_cif=af_paths["ABL1"]["cif"],
        afdb_pae_json=af_paths["ABL1"]["pae"],
        complexes=ROUTE_A_COMPLEXES["ABL1"],
        pocket_seqnum_range=(240, 500),
        motif_nums=abl1_motifs,
        klifs_dfg_lookup=abl1_klifs,
    )
    kdr_res = analyze_kinase_target(
        target_hgnc="KDR",
        uniprot="P35968",
        klifs_kinase_id=485,
        afdb_cif=af_paths["KDR"]["cif"],
        afdb_pae_json=af_paths["KDR"]["pae"],
        complexes=ROUTE_A_COMPLEXES["KDR"],
        pocket_seqnum_range=(830, 1170),
        motif_nums=kdr_motifs,
        klifs_dfg_lookup=kdr_klifs,
    )

    # 5. Load verified ChEMBL hERG biochemical anchor (all-linked audit preferred when present)
    herg_chembl: dict[str, Any] = {}
    audit_p45 = ARTIFACTS_DIR / "audit_phase4_5_bio_stats.json"
    if audit_p45.is_file():
        p45 = json.loads(audit_p45.read_text(encoding="utf-8"))
        for d, v in p45.get("phase4a_chembl_herg", {}).get("per_drug_summary", {}).items():
            s_all = v.get("all_linked_forms_summary", {})
            herg_chembl[d.upper()] = {
                "exact_ic50_nM_count": s_all.get("exact_ic50_nM_count", 0),
                "sample_median_nM": s_all.get("exact_ic50_nM_median"),
                "sample_values_nM": s_all.get("exact_ic50_nM_values", []),
                "total_records_all_types": s_all.get("total_records", 0),
                "by_standard_type": s_all.get("by_standard_type", {}),
                "linked_forms": list((v.get("linked_forms") or {}).keys()),
                "queried_parent_chembl_id": v.get("queried_chembl_id"),
                "note": "All-linked ChEMBL parent/salt forms audited via Phase 4A live API.",
            }
    else:
        added_pf = ARTIFACTS_DIR / "added_tkis_preflight.json"
        if added_pf.is_file():
            ap = json.loads(added_pf.read_text(encoding="utf-8"))
            for d, v in ap.get("added_drugs", {}).items():
                herg_chembl[d.upper()] = (v.get("chembl", {}).get("bioactivity_ic50") or {}).get("hERG", {})
            for d, v in ap.get("core_drugs_bioactivity", {}).items():
                herg_chembl[d.upper()] = (v.get("bioactivity_ic50") or {}).get("hERG", {})

    # 6. Run Route B hERG analysis (KLIFS excluded)
    herg_res = analyze_herg_route_b(
        afdb_cif=af_paths["KCNH2"]["cif"],
        afdb_pae_json=af_paths["KCNH2"]["pae"],
        cryoem_cifs=cryoem_paths,
        chembl_herg_summary=herg_chembl,
    )

    comparison = {
        "generated_utc": utc_now(),
        "afdb_release": "v6",
        "drug_target_eligibility_note": (
            "Asciminib (STAMP myristoyl-pocket allosteric inhibitor; PDB 8SSN/5MO4) is "
            "explicitly excluded from Route A KLIFS ATP-pocket ligand transplantation."
        ),
        "route_a_kinases": {
            "ABL1": abl1_res,
            "KDR": kdr_res,
        },
        "route_b_herg": herg_res,
    }
    out_path = ARTIFACTS_DIR / "structural_comparison.json"
    out_path.write_text(json.dumps(comparison, indent=2), encoding="utf-8")
    print(f"Wrote {out_path}", flush=True)


if __name__ == "__main__":
    main()
