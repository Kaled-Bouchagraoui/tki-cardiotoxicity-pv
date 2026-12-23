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
            "local_path": str(dest),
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
                "local_path": str(dest),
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


def fetch_klifs_annotations(kinase_id: int, pdb_ids: list[str]) -> dict[str, dict[str, Any]]:
    """Query KLIFS structures_list (with local disk cache) for DFG and aC-helix annotations."""
    cache_path = STRUCT_DIR / f"klifs_meta_{kinase_id}.json"
    raw_rows = None
    if cache_path.is_file() and cache_path.stat().st_size > 100:
        raw_rows = json.loads(cache_path.read_text(encoding="utf-8"))
    else:
        try:
            r = SESSION.get(
                "https://klifs.net/api/structures_list",
                params={"kinase_ID": str(kinase_id)},
                timeout=30,
            )
            r.raise_for_status()
            raw_rows = r.json()
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(raw_rows), encoding="utf-8")
        except Exception as exc:
            print(f"[warn] KLIFS annotation lookup failed for kinase_ID={kinase_id}: {exc}", flush=True)
            return {}
    wanted = {p.upper() for p in pdb_ids}
    lookup: dict[str, dict[str, Any]] = {}
    for row in raw_rows:
        pid = (row.get("pdb") or "").upper()
        if pid in wanted and pid not in lookup:
            lookup[pid] = {
                "structure_ID": row.get("structure_ID"),
                "DFG": row.get("DFG"),
                "aC_helix": row.get("aC_helix"),
                "resolution": row.get("resolution"),
                "chain": row.get("chain"),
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

    abl1_klifs = fetch_klifs_annotations(392, [c["pdb_id"] for c in ROUTE_A_COMPLEXES["ABL1"]])
    kdr_klifs = fetch_klifs_annotations(485, [c["pdb_id"] for c in ROUTE_A_COMPLEXES["KDR"]])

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

    # 5. Load verified ChEMBL hERG biochemical anchor if available
    herg_chembl: dict[str, Any] = {}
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
