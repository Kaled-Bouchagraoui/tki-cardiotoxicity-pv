"""Verify live identifiers, ChEMBL bioactivity, openFDA labels, and PDB/KLIFS co-crystals.

Checks the four added TKIs (bosutinib, asciminib, sunitinib, axitinib) plus checks
exact hERG/KCNH2 IC50 coverage across all eight cohort compounds.
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT_PATH = ROOT / "artifacts" / "added_tkis_preflight.json"

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "tki-cardiotoxicity-pv-m2/0.1 (academic research)"})

ADDED_DRUGS = ["bosutinib", "asciminib", "sunitinib", "axitinib"]
CORE_CHEMBL = {
    "imatinib": "CHEMBL941",
    "dasatinib": "CHEMBL1421",
    "nilotinib": "CHEMBL255863",
    "ponatinib": "CHEMBL1171837",
}
TARGETS = [("ABL1", "CHEMBL1862"), ("KDR", "CHEMBL279"), ("hERG", "CHEMBL240")]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def get_json(url: str, params: dict[str, Any] | None = None, timeout: int = 45) -> dict[str, Any]:
    last_err = None
    for attempt in range(3):
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return {"ok": True, "url": r.url, "status_code": 200, "data": r.json()}
            return {"ok": False, "url": r.url, "status_code": r.status_code, "error": r.text[:250]}
        except Exception as exc:
            last_err = f"{type(exc).__name__}: {exc}"
            time.sleep(2 * (attempt + 1))
    return {"ok": False, "url": url, "error": last_err}


def chembl_bioactivity_summary(chembl_id: str) -> dict[str, Any]:
    summary: dict[str, Any] = {}
    for tname, tcid in TARGETS:
        # Query IC50 (=, nM)
        resp = get_json(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json",
            params={
                "molecule_chembl_id": chembl_id,
                "target_chembl_id": tcid,
                "standard_type": "IC50",
                "standard_relation": "=",
                "standard_units": "nM",
                "limit": 20,
            },
        )
        if resp.get("ok"):
            acts = resp["data"].get("activities", [])
            vals = sorted(
                float(a["standard_value"])
                for a in acts
                if a.get("standard_value") is not None
            )
            median_val = None
            if vals:
                n = len(vals)
                median_val = vals[n // 2] if n % 2 == 1 else (vals[n // 2 - 1] + vals[n // 2]) / 2.0
            summary[tname] = {
                "target_chembl_id": tcid,
                "ic50_total_count": resp["data"].get("page_meta", {}).get("total_count", 0),
                "sample_n": len(vals),
                "sample_values_nM": vals[:10],
                "sample_median_nM": median_val,
                "sample_min_nM": min(vals) if vals else None,
                "sample_max_nM": max(vals) if vals else None,
            }
        else:
            summary[tname] = {"target_chembl_id": tcid, "error": resp.get("error")}
        time.sleep(0.15)
    return summary


def search_rcsb_drug_target(uniprot: str, drug_name: str) -> dict[str, Any]:
    url = "https://search.rcsb.org/rcsbsearch/v2/query"
    payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": uniprot,
                    },
                },
                {
                    "type": "terminal",
                    "service": "full_text",
                    "parameters": {"value": drug_name},
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 5}},
    }
    try:
        r = SESSION.post(url, json=payload, timeout=25)
        if r.status_code == 200:
            body = r.json()
            ids = [x["identifier"] for x in body.get("result_set", [])]
            return {"ok": True, "total_count": body.get("total_count", 0), "pdb_ids": ids}
        if r.status_code == 204:
            return {"ok": True, "total_count": 0, "pdb_ids": []}
        return {"ok": False, "status_code": r.status_code, "error": r.text[:200]}
    except Exception as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}


def query_klifs_cocrystals(kinase_id: int, drug_name: str) -> dict[str, Any]:
    # Lightweight note: KLIFS ligands_list is large/slow; use RCSB PDB exact co-crystal
    # search + KLIFS structures_list confirmation during fetch_structures.py.
    return {"ok": True, "kinase_ID": kinase_id, "method": "deferred_to_rcsb_and_klifs_pdb_lookup", "drug": drug_name}


def main() -> None:
    out: dict[str, Any] = {
        "generated_utc": utc_now(),
        "added_drugs": {},
        "core_drugs_bioactivity": {},
        "core_drugs_kdr_cocrystals": {},
        "core_drugs_abl1_klifs": {},
    }

    # 1. Verify 4 added TKIs
    for drug in ADDED_DRUGS:
        entry: dict[str, Any] = {"name": drug, "accessed_utc": utc_now()}

        # RxNorm
        rx = get_json("https://rxnav.nlm.nih.gov/REST/rxcui.json", params={"name": drug})
        rxcui = None
        if rx.get("ok"):
            ids = rx["data"].get("idGroup", {}).get("rxnormId", [])
            rxcui = ids[0] if ids else None
            entry["rxnorm"] = {"ok": bool(rxcui), "rxcui": rxcui, "url": rx["url"]}
        else:
            entry["rxnorm"] = {"ok": False, "error": rx.get("error")}

        # PubChem
        pc = get_json(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{drug}/property/MolecularFormula,MolecularWeight,InChIKey/JSON"
        )
        if pc.get("ok"):
            props = pc["data"]["PropertyTable"]["Properties"][0]
            entry["pubchem"] = {
                "ok": True,
                "url": pc["url"],
                "cid": props.get("CID"),
                "formula": props.get("MolecularFormula"),
                "molecular_weight": props.get("MolecularWeight"),
                "inchikey": props.get("InChIKey"),
            }
        else:
            entry["pubchem"] = {"ok": False, "error": pc.get("error")}

        # ChEMBL canonical parent lookup
        ch = get_json(
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
            params={"pref_name__iexact": drug.upper(), "limit": 5},
        )
        chembl_id = None
        if ch.get("ok") and ch["data"].get("molecules"):
            m = ch["data"]["molecules"][0]
            parent_id = (m.get("molecule_hierarchy") or {}).get("parent_chembl_id") or m.get("molecule_chembl_id")
            chembl_id = parent_id
            entry["chembl"] = {
                "ok": True,
                "url": ch["url"],
                "matched_chembl_id": m.get("molecule_chembl_id"),
                "parent_chembl_id": parent_id,
                "pref_name": m.get("pref_name"),
                "max_phase": m.get("max_phase"),
                "bioactivity_ic50": chembl_bioactivity_summary(parent_id),
            }
        else:
            entry["chembl"] = {"ok": False, "error": ch.get("error", "no match")}

        # openFDA label
        lbl = get_json(
            "https://api.fda.gov/drug/label.json",
            params={"search": f'openfda.generic_name:"{drug.upper()}"', "limit": 2},
        )
        if lbl.get("ok") and lbl["data"].get("results"):
            r0 = lbl["data"]["results"][0]
            of = r0.get("openfda", {})
            entry["openfda_label"] = {
                "ok": True,
                "url": lbl["url"],
                "effective_time": r0.get("effective_time"),
                "brand_names": of.get("brand_name", []),
                "substance_names": of.get("substance_name", []),
                "has_boxed_warning": bool(r0.get("boxed_warning")),
                "boxed_warning_excerpt": (r0.get("boxed_warning", [""])[0][:300] if r0.get("boxed_warning") else ""),
            }
        else:
            entry["openfda_label"] = {"ok": False, "error": lbl.get("error", "no match")}

        # RCSB co-crystal search for ABL1 (P00519) & KDR (P35968)
        entry["rcsb_abl1_cocrystals"] = search_rcsb_drug_target("P00519", drug)
        entry["rcsb_kdr_cocrystals"] = search_rcsb_drug_target("P35968", drug)
        entry["klifs_abl1_ligands"] = query_klifs_cocrystals(392, drug)
        entry["klifs_kdr_ligands"] = query_klifs_cocrystals(485, drug)

        out["added_drugs"][drug] = entry
        print(
            f"ADDED {drug}: rx={rxcui} cid={entry['pubchem'].get('cid')} chembl={chembl_id} "
            f"abl1_pdb={(entry['rcsb_abl1_cocrystals'].get('pdb_ids') or [])[:3]} "
            f"kdr_pdb={(entry['rcsb_kdr_cocrystals'].get('pdb_ids') or [])[:3]} "
            f"herg_n={entry['chembl'].get('bioactivity_ic50', {}).get('hERG', {}).get('ic50_total_count')}",
            flush=True,
        )

    # 2. Refresh exact ChEMBL IC50 summary for core 4 TKIs (ABL1, KDR, hERG) + KDR co-crystals
    for drug, cid in CORE_CHEMBL.items():
        out["core_drugs_bioactivity"][drug] = {
            "chembl_id": cid,
            "bioactivity_ic50": chembl_bioactivity_summary(cid),
        }
        out["core_drugs_kdr_cocrystals"][drug] = search_rcsb_drug_target("P35968", drug)
        out["core_drugs_abl1_klifs"][drug] = query_klifs_cocrystals(392, drug)
        h_info = out["core_drugs_bioactivity"][drug]["bioactivity_ic50"]["hERG"]
        print(
            f"CORE {drug}: chembl={cid} kdr_pdb={(out['core_drugs_kdr_cocrystals'][drug].get('pdb_ids') or [])[:3]} "
            f"herg_n={h_info.get('ic50_total_count')} herg_med={h_info.get('sample_median_nM')}",
            flush=True,
        )

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
