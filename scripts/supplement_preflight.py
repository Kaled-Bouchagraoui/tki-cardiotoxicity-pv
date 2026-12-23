"""Supplement preflight_report.json with retried ChEMBL entries and exact PubMed refs."""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

REPORT_PATH = Path(__file__).resolve().parents[1] / "artifacts" / "preflight_report.json"

s = requests.Session()
s.headers.update({"User-Agent": "tki-cardiotoxicity-pv-milestone1/0.1 (academic research)"})


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def fetch_chembl(drug: str) -> dict:
    r = s.get(
        "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
        params={"pref_name__iexact": drug.upper(), "limit": 1},
        timeout=45,
    )
    r.raise_for_status()
    mols = r.json().get("molecules", [])
    if not mols:
        return {"ok": False, "url": r.url, "error": "no match"}
    m = mols[0]
    cid = m["molecule_chembl_id"]
    out = {
        "ok": True,
        "url": r.url,
        "accessed_utc": utc_now(),
        "chembl_id": cid,
        "pref_name": m.get("pref_name"),
        "max_phase": m.get("max_phase"),
        "target_ic50_samples": {},
    }
    for tname, tchembl in [("ABL1", "CHEMBL1862"), ("KDR", "CHEMBL279"), ("hERG", "CHEMBL240")]:
        a = s.get(
            "https://www.ebi.ac.uk/chembl/api/data/activity.json",
            params={
                "molecule_chembl_id": cid,
                "target_chembl_id": tchembl,
                "standard_type": "IC50",
                "standard_relation": "=",
                "standard_units": "nM",
                "limit": 5,
            },
            timeout=45,
        )
        if a.status_code == 200:
            body = a.json()
            out["target_ic50_samples"][tname] = {
                "total_count": body.get("page_meta", {}).get("total_count"),
                "target_chembl_id": tchembl,
                "samples": [
                    {
                        "value_nM": x.get("standard_value"),
                        "pchembl_value": x.get("pchembl_value"),
                        "assay_chembl_id": x.get("assay_chembl_id"),
                        "document_chembl_id": x.get("document_chembl_id"),
                    }
                    for x in body.get("activities", [])
                ],
            }
        else:
            out["target_ic50_samples"][tname] = {"error": f"HTTP {a.status_code}"}
        time.sleep(0.2)
    return out


def fetch_pubmed(term: str) -> dict:
    r = s.get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": term, "retmode": "json", "retmax": 5},
        timeout=30,
    )
    r.raise_for_status()
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    items = []
    if ids:
        time.sleep(0.35)
        sm = s.get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
            params={"db": "pubmed", "id": ",".join(ids), "retmode": "json"},
            timeout=30,
        )
        sm.raise_for_status()
        res = sm.json().get("result", {})
        for pid in ids:
            rec = res.get(pid, {})
            doi = next((x.get("value") for x in rec.get("articleids", []) if x.get("idtype") == "doi"), None)
            items.append(
                {
                    "pmid": pid,
                    "doi": doi,
                    "title": rec.get("title"),
                    "journal": rec.get("fulljournalname") or rec.get("source"),
                    "pubdate": rec.get("pubdate"),
                    "volume": rec.get("volume"),
                    "issue": rec.get("issue"),
                    "pages": rec.get("pages"),
                    "authors": [a.get("name") for a in rec.get("authors", [])[:6]],
                    "url": f"https://pubmed.ncbi.nlm.nih.gov/{pid}/",
                }
            )
    return {"ok": True, "query": term, "count": len(items), "items": items, "accessed_utc": utc_now()}


def main() -> None:
    report = json.loads(REPORT_PATH.read_text(encoding="utf-8"))
    for drug in ["dasatinib", "nilotinib"]:
        if not report["drugs"][drug]["chembl"].get("ok"):
            try:
                report["drugs"][drug]["chembl"] = fetch_chembl(drug)
                print(f"CHEMBL {drug}: {report['drugs'][drug]['chembl'].get('chembl_id')}")
            except Exception as exc:
                print(f"CHEMBL {drug} ERR: {exc}")

    for key, term in [
        ("readus_pv_statement_2024", 'Fusaroli[Author] AND "READUS-PV"[Title] AND 2024[DP]'),
        ("bate_1998", 'Bate[Author] AND 1998[DP] AND "Bayesian neural network"[Title]'),
        ("meddra_smq_note", 'Mozzicato[Author] AND MedDRA[Title]'),
    ]:
        try:
            report["literature"][key] = fetch_pubmed(term)
            for it in report["literature"][key]["items"]:
                print(f"PUBMED {key}: {it['pmid']} {it['doi']} {it['pubdate']} | {it['title']}")
        except Exception as exc:
            print(f"PUBMED {key} ERR: {exc}")

    # Also verify PubChem synonyms for all 4 drugs
    for drug in ["imatinib", "dasatinib", "nilotinib", "ponatinib"]:
        try:
            sr = s.get(
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{drug}/synonyms/JSON",
                timeout=25,
            )
            if sr.status_code == 200:
                syns = sr.json()["InformationList"]["Information"][0]["Synonym"][:12]
                report["drugs"][drug]["pubchem"]["synonyms_top12"] = syns
                print(f"SYN {drug}: {syns[:6]}")
        except Exception as exc:
            print(f"SYN {drug} ERR: {exc}")

    REPORT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("Updated", REPORT_PATH)


if __name__ == "__main__":
    main()
