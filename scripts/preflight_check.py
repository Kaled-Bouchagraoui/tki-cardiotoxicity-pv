"""Live endpoint and bibliographic preflight verification script for Milestone 1.

Queries public APIs directly with no mock fallbacks and writes verified metadata
to artifacts/preflight_report.json.
"""

from __future__ import annotations

import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

ROOT = Path(__file__).resolve().parents[1]
OUT_PATH = ROOT / "artifacts" / "preflight_report.json"

SESSION = requests.Session()
SESSION.headers.update(
    {
        "User-Agent": "tki-cardiotoxicity-pv-milestone1/0.1 (academic research preflight)",
        "Accept": "application/json, text/html;q=0.9",
    }
)

DRUGS = ["imatinib", "dasatinib", "nilotinib", "ponatinib"]

ROUTE_A_KINASES = [
    {"hgnc": "ABL1", "uniprot": "P00519", "klifs_name": "ABL1"},
    {"hgnc": "KDR", "uniprot": "P35968", "klifs_name": "KDR"},
]

ROUTE_B_NON_KINASES = [
    {"hgnc": "KCNH2", "common_name": "hERG", "uniprot": "Q12809"},
]

LITERATURE_QUERIES = [
    {
        "key": "readus_pv_2024",
        "type": "pubmed",
        "query": 'READUS-PV[Title/Abstract] AND "Drug Safety"[Journal]',
    },
    {
        "key": "noren_2013",
        "type": "pubmed",
        "query": 'Noren[Author] AND "shrinkage observed-to-expected"[Title/Abstract]',
    },
    {
        "key": "evans_2001",
        "type": "pubmed",
        "query": 'Evans[Author] AND "proportional reporting ratios"[Title/Abstract] AND 2001[DP]',
    },
    {
        "key": "rothman_2004",
        "type": "pubmed",
        "query": 'Rothman[Author] AND "reporting odds ratio"[Title/Abstract] AND 2004[DP]',
    },
    {
        "key": "klifs_2021",
        "type": "pubmed",
        "query": 'Kanev[Author] AND KLIFS[Title] AND 2021[DP]',
    },
    {
        "key": "afdb_2024",
        "type": "pubmed",
        "query": 'Varadi[Author] AND "AlphaFold Protein Structure Database"[Title] AND 2024[DP]',
    },
    {
        "key": "herg_cryoem_2017",
        "type": "pubmed",
        "query": 'Wang[Author] AND MacKinnon[Author] AND "hERG"[Title] AND 2017[DP]',
    },
    {
        "key": "bate_1998",
        "type": "pubmed",
        "query": 'Bate[Author] AND "Bayesian neural network method for adverse drug reaction"[Title]',
    },
    {
        "key": "tki_cardiotoxicity_review",
        "type": "pubmed",
        "query": '"tyrosine kinase inhibitors"[Title] AND cardiotoxicity[Title] AND ("nilotinib"[Title/Abstract] OR "ponatinib"[Title/Abstract]) AND review[PT]',
    },
    {
        "key": "cioms_wg14_crossref",
        "type": "crossref",
        "query": "CIOMS Working Group XIV artificial intelligence pharmacovigilance",
    },
    {
        "key": "afdb_v6_news",
        "type": "pubmed",
        "query": '"AlphaFold"[Title] AND "v6"[Title/Abstract]',
    },
]

GOVERNANCE_URLS = [
    ("fda_faers_page", "https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html"),
    ("openfda_faers_docs", "https://open.fda.gov/apis/drug/event/"),
    ("fda_gmlp", "https://www.fda.gov/medical-devices/software-medical-device-samd/good-machine-learning-practice-medical-device-development-guiding-principles"),
    ("cioms_wg14", "https://cioms.ch/working-groups/working-group-xiv-artificial-intelligence-in-pharmacovigilance/"),
    ("readus_pv_site", "https://readus-statement.org/"),
    ("fda_data_integrity", "https://www.fda.gov/regulatory-information/search-fda-guidance-documents/data-integrity-and-compliance-drug-cgmp-questions-and-answers"),
    ("ich_e2d", "https://www.ich.org/page/efficacy-guidelines"),
]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def get_json(url: str, params: dict[str, Any] | None = None, timeout: int = 25) -> dict[str, Any]:
    try:
        r = SESSION.get(url, params=params, timeout=timeout)
        record: dict[str, Any] = {
            "url": r.url,
            "status_code": r.status_code,
            "accessed_utc": utc_now(),
        }
        if r.status_code == 200:
            record["ok"] = True
            record["data"] = r.json()
        else:
            record["ok"] = False
            record["error"] = r.text[:300]
        return record
    except Exception as exc:
        return {
            "url": url,
            "ok": False,
            "accessed_utc": utc_now(),
            "error": f"{type(exc).__name__}: {exc}",
        }


def check_faers() -> dict[str, Any]:
    page_url = "https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html"
    out: dict[str, Any] = {"page_url": page_url, "accessed_utc": utc_now()}
    try:
        r = SESSION.get(page_url, timeout=30)
        out["page_status_code"] = r.status_code
        r.raise_for_status()
        matches = re.findall(
            r"https://fis\.fda\.gov/content/Exports/faers_ascii_(\d{4})[qQ](\d)\.zip",
            r.text,
        )
        # Preserve actual URL casing found on page
        raw_urls = re.findall(
            r"https://fis\.fda\.gov/content/Exports/faers_ascii_\d{4}[qQ]\d\.zip",
            r.text,
        )
        by_quarter: dict[tuple[int, int], str] = {}
        for u in raw_urls:
            m = re.search(r"faers_ascii_(\d{4})[qQ](\d)\.zip", u)
            if m:
                key = (int(m.group(1)), int(m.group(2)))
                by_quarter[key] = u
        sorted_keys = sorted(by_quarter.keys(), reverse=True)
        out["total_quarters_listed"] = len(sorted_keys)
        out["latest_5_quarters"] = [
            {"quarter": f"{y}Q{q}", "url": by_quarter[(y, q)]} for y, q in sorted_keys[:5]
        ]
        if sorted_keys:
            ly, lq = sorted_keys[0]
            latest_url = by_quarter[(ly, lq)]
            hr = SESSION.head(latest_url, timeout=25, allow_redirects=True)
            out["latest_quarter_head"] = {
                "quarter": f"{ly}Q{lq}",
                "url": latest_url,
                "status_code": hr.status_code,
                "content_length": hr.headers.get("Content-Length"),
                "last_modified": hr.headers.get("Last-Modified"),
                "etag": hr.headers.get("ETag"),
                "content_type": hr.headers.get("Content-Type"),
            }
        out["ok"] = bool(sorted_keys)
    except Exception as exc:
        out["ok"] = False
        out["error"] = f"{type(exc).__name__}: {exc}"
    return out


def check_drugs() -> dict[str, Any]:
    results: dict[str, Any] = {}
    for drug in DRUGS:
        entry: dict[str, Any] = {"name": drug, "accessed_utc": utc_now()}

        # RxNorm
        rx = get_json(f"https://rxnav.nlm.nih.gov/REST/rxcui.json", params={"name": drug})
        rxcui = None
        if rx.get("ok"):
            ids = rx["data"].get("idGroup", {}).get("rxnormId", [])
            rxcui = ids[0] if ids else None
            entry["rxnorm"] = {"ok": bool(rxcui), "rxcui": rxcui, "url": rx["url"]}
        else:
            entry["rxnorm"] = {"ok": False, "error": rx.get("error"), "url": rx["url"]}

        if rxcui:
            rx_props = get_json(f"https://rxnav.nlm.nih.gov/REST/rxcui/{rxcui}/related.json", params={"tty": "BN+IN+PIN"})
            if rx_props.get("ok"):
                brands = []
                for grp in rx_props["data"].get("relatedGroup", {}).get("conceptGroup", []):
                    if grp.get("tty") == "BN":
                        for cp in grp.get("conceptProperties", []):
                            brands.append(cp.get("name"))
                entry["rxnorm"]["brand_names"] = sorted(set(brands))

        # PubChem
        pc = get_json(
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{drug}/property/MolecularFormula,MolecularWeight,CanonicalSMILES,InChIKey/JSON"
        )
        if pc.get("ok"):
            props = pc["data"].get("PropertyTable", {}).get("Properties", [{}])[0]
            entry["pubchem"] = {
                "ok": True,
                "url": pc["url"],
                "cid": props.get("CID"),
                "formula": props.get("MolecularFormula"),
                "molecular_weight": props.get("MolecularWeight"),
                "inchikey": props.get("InChIKey"),
            }
        else:
            entry["pubchem"] = {"ok": False, "url": pc["url"], "error": pc.get("error")}

        # ChEMBL molecule + bioactivity counts for ABL1 (P00519), KDR (P35968), hERG (Q12809)
        ch = get_json(
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
            params={"pref_name__iexact": drug.upper(), "limit": 1},
        )
        if ch.get("ok") and ch["data"].get("molecules"):
            mol = ch["data"]["molecules"][0]
            chembl_id = mol.get("molecule_chembl_id")
            entry["chembl"] = {
                "ok": True,
                "url": ch["url"],
                "chembl_id": chembl_id,
                "pref_name": mol.get("pref_name"),
                "max_phase": mol.get("max_phase"),
                "target_ic50_samples": {},
            }
            for tname, tchembl in [
                ("ABL1", "CHEMBL1862"),
                ("KDR", "CHEMBL279"),
                ("hERG", "CHEMBL240"),
            ]:
                act = get_json(
                    "https://www.ebi.ac.uk/chembl/api/data/activity.json",
                    params={
                        "molecule_chembl_id": chembl_id,
                        "target_chembl_id": tchembl,
                        "standard_type": "IC50",
                        "standard_relation": "=",
                        "standard_units": "nM",
                        "limit": 5,
                    },
                )
                if act.get("ok"):
                    acts = act["data"].get("activities", [])
                    vals = [
                        {
                            "value_nM": a.get("standard_value"),
                            "pchembl_value": a.get("pchembl_value"),
                            "assay_chembl_id": a.get("assay_chembl_id"),
                            "document_chembl_id": a.get("document_chembl_id"),
                        }
                        for a in acts
                    ]
                    entry["chembl"]["target_ic50_samples"][tname] = {
                        "total_count": act["data"].get("page_meta", {}).get("total_count"),
                        "target_chembl_id": tchembl,
                        "samples": vals,
                    }
        else:
            entry["chembl"] = {"ok": False, "url": ch["url"], "error": ch.get("error", "no match")}

        # openFDA drug label
        lbl = get_json(
            "https://api.fda.gov/drug/label.json",
            params={"search": f'openfda.generic_name:"{drug.upper()}"', "limit": 3},
        )
        if lbl.get("ok") and lbl["data"].get("results"):
            res0 = lbl["data"]["results"][0]
            openfda_meta = res0.get("openfda", {})
            entry["openfda_label"] = {
                "ok": True,
                "url": lbl["url"],
                "set_id": res0.get("set_id"),
                "effective_time": res0.get("effective_time"),
                "brand_names": openfda_meta.get("brand_name", []),
                "substance_names": openfda_meta.get("substance_name", []),
                "has_boxed_warning": bool(res0.get("boxed_warning")),
                "boxed_warning_excerpt": (res0.get("boxed_warning", [""])[0][:400] if res0.get("boxed_warning") else ""),
                "indications_excerpt": (res0.get("indications_and_usage", [""])[0][:400] if res0.get("indications_and_usage") else ""),
            }
        else:
            entry["openfda_label"] = {"ok": False, "url": lbl["url"], "error": lbl.get("error", "no match")}

        results[drug] = entry
        time.sleep(0.25)
    return results


def search_rcsb_by_uniprot(uniprot: str, rows: int = 10) -> dict[str, Any]:
    url = "https://search.rcsb.org/rcsbsearch/v2/query"
    payload = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": uniprot,
            },
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "sort": [{"sort_by": "rcsb_accession_info.deposit_date", "direction": "desc"}],
        },
    }
    try:
        r = SESSION.post(url, json=payload, timeout=25)
        if r.status_code != 200:
            return {"ok": False, "status_code": r.status_code, "error": r.text[:250]}
        body = r.json()
        total = body.get("total_count", 0)
        pdb_ids = [item["identifier"] for item in body.get("result_set", [])]
        return {"ok": True, "url": url, "total_count": total, "recent_pdb_ids": pdb_ids, "accessed_utc": utc_now()}
    except Exception as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}", "accessed_utc": utc_now()}


def fetch_rcsb_entry_summary(pdb_id: str) -> dict[str, Any]:
    r = get_json(f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}")
    if not r.get("ok"):
        return {"pdb_id": pdb_id, "ok": False, "error": r.get("error")}
    d = r["data"]
    exptl = d.get("exptl", [{}])
    method = exptl[0].get("method") if exptl else None
    res_list = d.get("rcsb_entry_info", {}).get("resolution_combined", [])
    return {
        "pdb_id": pdb_id,
        "ok": True,
        "url": r["url"],
        "title": d.get("struct", {}).get("title"),
        "method": method,
        "resolution_A": res_list[0] if res_list else None,
        "deposition_date": d.get("rcsb_accession_info", {}).get("deposit_date"),
        "polymer_entity_count": d.get("rcsb_entry_info", {}).get("polymer_entity_count"),
        "deposited_atom_count": d.get("rcsb_entry_info", {}).get("deposited_atom_count"),
    }


def check_structures() -> dict[str, Any]:
    out: dict[str, Any] = {"route_a_kinases": {}, "route_b_herg_non_kinase": {}}

    # Representative experimental kinase PDB structures to verify directly
    rep_kinase_pdbs = {
        "ABL1": ["1IEP", "2GQG", "3CS9", "3OXZ"],  # imatinib, dasatinib, nilotinib, ponatinib
        "KDR": ["3WZE", "4ASD", "3VHE"],
    }

    for k in ROUTE_A_KINASES:
        hgnc = k["hgnc"]
        uniprot = k["uniprot"]
        entry: dict[str, Any] = {"hgnc": hgnc, "uniprot": uniprot, "klifs_eligible": True}

        # KLIFS kinase_ID
        kid_resp = get_json(
            "https://klifs.net/api/kinase_ID",
            params={"kinase_name": k["klifs_name"], "species": "Human"},
        )
        if kid_resp.get("ok") and isinstance(kid_resp["data"], list) and kid_resp["data"]:
            km = kid_resp["data"][0]
            kid = km.get("kinase_ID")
            entry["klifs"] = {
                "ok": True,
                "url": kid_resp["url"],
                "kinase_ID": kid,
                "name": km.get("name"),
                "family": km.get("family"),
                "group": km.get("group"),
                "uniprot": km.get("uniprot"),
                "pocket_len": len(km.get("pocket", "") or ""),
            }
            slist = get_json("https://klifs.net/api/structures_list", params={"kinase_ID": str(kid)})
            if slist.get("ok") and isinstance(slist["data"], list):
                entry["klifs"]["structure_count"] = len(slist["data"])
                entry["klifs"]["sample_pdbs"] = sorted({s.get("pdb") for s in slist["data"] if s.get("pdb")})[:10]
        else:
            entry["klifs"] = {"ok": False, "error": kid_resp.get("error", "no match")}

        # RCSB search + representative entries
        entry["rcsb_search"] = search_rcsb_by_uniprot(uniprot, rows=5)
        entry["rcsb_representatives"] = [
            fetch_rcsb_entry_summary(pid) for pid in rep_kinase_pdbs.get(hgnc, [])
        ]

        # AlphaFold DB
        af = get_json(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}")
        if af.get("ok") and isinstance(af["data"], list) and af["data"]:
            a0 = af["data"][0]
            entry["alphafold_db"] = {
                "ok": True,
                "url": af["url"],
                "entry_id": a0.get("entryId"),
                "latest_version": a0.get("latestVersion"),
                "model_created_date": a0.get("modelCreatedDate"),
                "cif_url": a0.get("cifUrl"),
                "pdb_url": a0.get("pdbUrl"),
                "pae_doc_url": a0.get("paeDocUrl"),
                "global_metric_value_plddt": a0.get("globalMetricValue"),
                "sequence_length": a0.get("uniprotEnd"),
            }
        else:
            entry["alphafold_db"] = {"ok": False, "error": af.get("error", "no match")}

        out["route_a_kinases"][hgnc] = entry
        time.sleep(0.25)

    # Route B: hERG (non-kinase ion channel, explicitly excluded from KLIFS)
    for nk in ROUTE_B_NON_KINASES:
        hgnc = nk["hgnc"]
        uniprot = nk["uniprot"]
        entry = {
            "hgnc": hgnc,
            "common_name": nk["common_name"],
            "uniprot": uniprot,
            "klifs_eligible": False,
            "klifs_routing_note": "EXPLICITLY_EXCLUDED: KCNH2/hERG is a voltage-gated potassium ion channel, not a protein kinase.",
        }
        entry["rcsb_search"] = search_rcsb_by_uniprot(uniprot, rows=10)
        rep_herg = ["5VA1", "5VA2", "5VA3"]
        entry["rcsb_representatives"] = [fetch_rcsb_entry_summary(pid) for pid in rep_herg]

        af = get_json(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}")
        if af.get("ok") and isinstance(af["data"], list) and af["data"]:
            a0 = af["data"][0]
            entry["alphafold_db"] = {
                "ok": True,
                "url": af["url"],
                "entry_id": a0.get("entryId"),
                "latest_version": a0.get("latestVersion"),
                "model_created_date": a0.get("modelCreatedDate"),
                "cif_url": a0.get("cifUrl"),
                "global_metric_value_plddt": a0.get("globalMetricValue"),
                "sequence_length": a0.get("uniprotEnd"),
                "stoichiometry_note": "Monomeric predicted chain only; does not represent functional hERG homotetramer.",
            }
        else:
            entry["alphafold_db"] = {"ok": False, "error": af.get("error", "no match")}
        out["route_b_herg_non_kinase"][hgnc] = entry

    return out


def query_pubmed(term: str, retmax: int = 3) -> dict[str, Any]:
    s = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": term, "retmode": "json", "retmax": retmax},
    )
    if not s.get("ok"):
        return {"ok": False, "error": s.get("error"), "query": term}
    idlist = s["data"].get("esearchresult", {}).get("idlist", [])
    if not idlist:
        return {"ok": True, "query": term, "count": 0, "items": [], "accessed_utc": utc_now()}
    time.sleep(0.35)
    summ = get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
        params={"db": "pubmed", "id": ",".join(idlist), "retmode": "json"},
    )
    items = []
    if summ.get("ok"):
        res = summ["data"].get("result", {})
        for pmid in idlist:
            rec = res.get(pmid, {})
            doi = None
            for aid in rec.get("articleids", []):
                if aid.get("idtype") == "doi":
                    doi = aid.get("value")
            items.append(
                {
                    "pmid": pmid,
                    "doi": doi,
                    "title": rec.get("title"),
                    "journal": rec.get("fulljournalname") or rec.get("source"),
                    "pubdate": rec.get("pubdate"),
                    "volume": rec.get("volume"),
                    "issue": rec.get("issue"),
                    "pages": rec.get("pages"),
                    "authors": [a.get("name") for a in rec.get("authors", [])[:6]],
                    "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                }
            )
    return {"ok": True, "query": term, "count": len(items), "items": items, "accessed_utc": utc_now()}


def query_crossref(query: str, rows: int = 3) -> dict[str, Any]:
    r = get_json(
        "https://api.crossref.org/works",
        params={"query": query, "rows": rows},
    )
    if not r.get("ok"):
        return {"ok": False, "query": query, "error": r.get("error")}
    items = []
    for it in r["data"].get("message", {}).get("items", []):
        items.append(
            {
                "doi": it.get("DOI"),
                "title": (it.get("title") or [None])[0],
                "container_title": (it.get("container-title") or [None])[0],
                "published": it.get("issued", {}).get("date-parts"),
                "authors": [
                    f"{a.get('family', '')}, {a.get('given', '')}".strip(", ")
                    for a in it.get("author", [])[:5]
                ],
                "url": it.get("URL"),
            }
        )
    return {"ok": True, "query": query, "items": items, "accessed_utc": utc_now()}


def check_governance_urls() -> dict[str, Any]:
    out: dict[str, Any] = {}
    for key, url in GOVERNANCE_URLS:
        try:
            r = SESSION.head(url, timeout=20, allow_redirects=True)
            code = r.status_code
            if code in (403, 405):
                r = SESSION.get(url, timeout=20, allow_redirects=True, stream=True)
                code = r.status_code
                r.close()
            out[key] = {
                "url": url,
                "final_url": r.url,
                "status_code": code,
                "ok": 200 <= code < 400,
                "accessed_utc": utc_now(),
            }
        except Exception as exc:
            out[key] = {
                "url": url,
                "ok": False,
                "error": f"{type(exc).__name__}: {exc}",
                "accessed_utc": utc_now(),
            }
    return out


def main() -> None:
    report: dict[str, Any] = {
        "generated_utc": utc_now(),
        "faers": check_faers(),
        "drugs": check_drugs(),
        "structures": check_structures(),
        "literature": {},
        "governance_urls": check_governance_urls(),
    }
    for lq in LITERATURE_QUERIES:
        if lq["type"] == "pubmed":
            report["literature"][lq["key"]] = query_pubmed(lq["query"])
        else:
            report["literature"][lq["key"]] = query_crossref(lq["query"])
        time.sleep(0.35)

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")

    # Compact console summary
    faers_ok = report["faers"].get("ok")
    latest = report["faers"].get("latest_quarter_head", {})
    print(f"FAERS ok={faers_ok} latest={latest.get('quarter')} status={latest.get('status_code')} size={latest.get('content_length')}")
    for d, v in report["drugs"].items():
        print(
            f"DRUG {d}: rxnorm={v['rxnorm'].get('rxcui')} pubchem_cid={v['pubchem'].get('cid')} "
            f"chembl={v['chembl'].get('chembl_id')} openfda_ok={v['openfda_label'].get('ok')}"
        )
    for k, v in report["structures"]["route_a_kinases"].items():
        print(
            f"ROUTE_A {k}: klifs_id={v['klifs'].get('kinase_ID')} klifs_n={v['klifs'].get('structure_count')} "
            f"rcsb_n={v['rcsb_search'].get('total_count')} afdb_v={v['alphafold_db'].get('latest_version')}"
        )
    for k, v in report["structures"]["route_b_herg_non_kinase"].items():
        print(
            f"ROUTE_B {k}: klifs_eligible={v['klifs_eligible']} "
            f"rcsb_n={v['rcsb_search'].get('total_count')} afdb_v={v['alphafold_db'].get('latest_version')}"
        )
    for k, v in report["literature"].items():
        items = v.get("items", [])
        top = items[0] if items else {}
        print(f"LIT {k}: ok={v.get('ok')} n={len(items)} pmid={top.get('pmid')} doi={top.get('doi')}")
    for k, v in report["governance_urls"].items():
        print(f"GOV {k}: ok={v.get('ok')} status={v.get('status_code')}")
    print(f"Wrote {OUT_PATH}")


if __name__ == "__main__":
    main()
