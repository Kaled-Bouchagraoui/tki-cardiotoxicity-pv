"""Independent Phase 4 (Bioactivity & Source) and Phase 5 (Statistical & Verification) Audit.

Strict scope:
- Writes ONLY:
  - artifacts/source_claim_audit.json
  - artifacts/audit_phase4_5_bio_stats.json
- Does NOT modify src/, tests/, docs/source_register.csv, references.bib,
  PROTOCOL.md, or manuscript/.
- Does NOT import triage_eval or multi_quarter_pipeline.
- Never fabricates API results; unreachable or blocked endpoints are marked
  NOT VERIFIED with exact HTTP status / exception text.
"""

from __future__ import annotations

import csv
import itertools
import json
import math
import re
import statistics
import sys
import tempfile
import time
import urllib.parse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from difflib import SequenceMatcher
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy.stats import chi2, gamma, kendalltau, norm, rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

OUT_SOURCE_AUDIT = ROOT / "artifacts" / "source_claim_audit.json"
OUT_PHASE45 = ROOT / "artifacts" / "audit_phase4_5_bio_stats.json"

TARGET_TKIS: list[dict[str, Any]] = [
    {"drug": "imatinib", "chembl_id": "CHEMBL941", "m2_source_id": "S16"},
    {"drug": "dasatinib", "chembl_id": "CHEMBL1421", "m2_source_id": "S17", "known_alt_ids": ["CHEMBL5416410"]},
    {"drug": "nilotinib", "chembl_id": "CHEMBL255863", "m2_source_id": "S18"},
    {"drug": "ponatinib", "chembl_id": "CHEMBL1171837", "m2_source_id": "S19"},
    {"drug": "bosutinib", "chembl_id": "CHEMBL288441", "m2_source_id": "S45"},
    {"drug": "asciminib", "chembl_id": "CHEMBL4208229", "m2_source_id": "S46"},
    {"drug": "sunitinib", "chembl_id": "CHEMBL535", "m2_source_id": "S47"},
    {"drug": "axitinib", "chembl_id": "CHEMBL1289926", "m2_source_id": "S48"},
]

HEADERS = {
    "User-Agent": (
        "tki-cardiotoxicity-pv-independent-audit/1.0 "
        "(scientific reproducibility audit; mailto:audit@example.org)"
    ),
    "Accept": "application/json, text/html;q=0.9, */*;q=0.8",
}

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"
CROSSREF_BASE = "https://api.crossref.org/works/"
PUBMED_ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
RCSB_ENTRY_BASE = "https://data.rcsb.org/rest/v1/core/entry/"
KLIFS_BASE = "https://klifs.net/api/"


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def make_session() -> requests.Session:
    s = requests.Session()
    s.headers.update(HEADERS)
    return s


def http_request_with_retry(
    session: requests.Session,
    url: str,
    *,
    method: str = "GET",
    timeout: int = 25,
    retries: int = 3,
    stream: bool = False,
    params: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Polite HTTP request with exponential backoff; returns structured result dict."""
    last_err = None
    for attempt in range(1, retries + 1):
        t0 = time.monotonic()
        try:
            resp = session.request(
                method,
                url,
                timeout=timeout,
                allow_redirects=True,
                stream=stream,
                params=params,
            )
            elapsed_ms = round((time.monotonic() - t0) * 1000, 1)
            # Retry transient server errors / rate limits
            if resp.status_code in (429, 500, 502, 503, 504) and attempt < retries:
                ra = resp.headers.get("Retry-After")
                wait_s = float(ra) if (ra and ra.isdigit()) else (2.5 * attempt)
                time.sleep(min(wait_s, 15.0))
                last_err = f"HTTP {resp.status_code}"
                continue
            return {
                "ok": 200 <= resp.status_code < 400,
                "status_code": resp.status_code,
                "final_url": resp.url,
                "content_type": resp.headers.get("Content-Type", ""),
                "content_length": resp.headers.get("Content-Length"),
                "elapsed_ms": elapsed_ms,
                "response": resp,
                "error": None,
            }
        except requests.RequestException as exc:
            last_err = f"{type(exc).__name__}: {exc}"
            if attempt < retries:
                time.sleep(1.5 * attempt)
    return {
        "ok": False,
        "status_code": None,
        "final_url": url,
        "content_type": "",
        "content_length": None,
        "elapsed_ms": None,
        "response": None,
        "error": last_err,
    }


def norm_text(s: str | None) -> str:
    if not s:
        return ""
    s = re.sub(r"\{|\}", "", s)
    s = re.sub(r"\\[a-zA-Z]+'?|\`", "", s)
    s = re.sub(r"[^a-z0-9]+", " ", s.lower())
    return " ".join(s.split())


def title_similarity(a: str | None, b: str | None) -> float:
    na, nb = norm_text(a), norm_text(b)
    if not na or not nb:
        return 0.0
    return round(SequenceMatcher(None, na, nb).ratio(), 4)


def check_item(
    check_id: str,
    category: str,
    claim: str,
    status: str,
    evidence: dict[str, Any],
    notes: str = "",
) -> dict[str, Any]:
    assert status in ("PASS", "FAIL", "NOT VERIFIED")
    return {
        "check_id": check_id,
        "category": category,
        "claim": claim,
        "status": status,
        "notes": notes,
        "evidence": evidence,
    }


# ---------------------------------------------------------------------------
# PHASE 4A: Live ChEMBL hERG (CHEMBL240) full bioactivity audit
# ---------------------------------------------------------------------------

def chembl_get_json(session: requests.Session, url: str) -> tuple[dict[str, Any] | None, str | None]:
    res = http_request_with_retry(session, url, timeout=30, retries=3)
    if not res["ok"] or res["response"] is None:
        return None, f"status={res['status_code']} error={res['error']}"
    try:
        return res["response"].json(), None
    except ValueError as exc:
        return None, f"JSONDecodeError: {exc}"


def chembl_paginate(
    session: requests.Session,
    endpoint_url: str,
    list_key: str,
    max_pages: int = 20,
) -> tuple[list[dict[str, Any]], int | None, str | None]:
    items: list[dict[str, Any]] = []
    next_url: str | None = endpoint_url
    total_count: int | None = None
    pages = 0
    while next_url and pages < max_pages:
        pages += 1
        data, err = chembl_get_json(session, next_url)
        if err or data is None:
            return items, total_count, err or "Empty JSON"
        page_meta = data.get("page_meta", {})
        if total_count is None:
            total_count = page_meta.get("total_count")
        batch = data.get(list_key, [])
        items.extend(batch)
        nxt = page_meta.get("next")
        if nxt:
            next_url = nxt if nxt.startswith("http") else "https://www.ebi.ac.uk" + nxt
        else:
            next_url = None
        time.sleep(0.08)
    return items, total_count, None


def get_milestone2_herg_claims() -> dict[str, dict[str, Any]]:
    claims: dict[str, dict[str, Any]] = {}
    pf_path = ROOT / "artifacts" / "preflight_report.json"
    add_path = ROOT / "artifacts" / "added_tkis_preflight.json"
    if pf_path.is_file():
        pf = json.loads(pf_path.read_text(encoding="utf-8"))
        for drug, info in pf.get("drugs", {}).items():
            c = info.get("chembl", {})
            p = info.get("chembl_parent")
            if p:
                claims[drug.lower()] = {
                    "reported_id": p.get("chembl_id"),
                    "reported_herg_ic50_n": p.get("target_ic50_samples", {}).get("hERG", {}).get("total_count"),
                    "alt_id_seen_in_preflight": c.get("chembl_id"),
                    "alt_id_herg_ic50_n": c.get("target_ic50_samples", {}).get("hERG", {}).get("total_count"),
                    "alt_id_herg_values_nM": [
                        float(x["value_nM"])
                        for x in c.get("target_ic50_samples", {}).get("hERG", {}).get("samples", [])
                    ],
                    "source": "preflight_report.json",
                }
            else:
                claims[drug.lower()] = {
                    "reported_id": c.get("chembl_id"),
                    "reported_herg_ic50_n": c.get("target_ic50_samples", {}).get("hERG", {}).get("total_count"),
                    "source": "preflight_report.json",
                }
    if add_path.is_file():
        ad = json.loads(add_path.read_text(encoding="utf-8"))
        for drug, info in ad.get("added_drugs", {}).items():
            c = info.get("chembl", {})
            h = c.get("bioactivity_ic50", {}).get("hERG", {})
            claims[drug.lower()] = {
                "reported_id": c.get("matched_chembl_id"),
                "reported_herg_ic50_n": h.get("ic50_total_count"),
                "reported_herg_values_nM": h.get("sample_values_nM", []),
                "source": "added_tkis_preflight.json",
            }
    return claims


def run_chembl_herg_audit(session: requests.Session) -> dict[str, Any]:
    print("[Phase 4A] Querying live ChEMBL API for hERG (CHEMBL240) across all 8 TKIs...")
    m2_claims = get_milestone2_herg_claims()
    doc_cache: dict[str, dict[str, Any]] = {}
    assay_cache: dict[str, dict[str, Any]] = {}

    per_drug_summary: dict[str, Any] = {}
    all_raw_records: list[dict[str, Any]] = []
    assay_groups: dict[tuple[Any, ...], list[dict[str, Any]]] = defaultdict(list)
    checks: list[dict[str, Any]] = []
    errors: list[str] = []

    for entry in TARGET_TKIS:
        drug = entry["drug"]
        qid = entry["chembl_id"]
        known_alts = set(entry.get("known_alt_ids", []))
        print(f"  - {drug} ({qid})...")

        # 1. Inspect molecule hierarchy & same pref_name forms
        linked_forms: dict[str, str] = {qid: "queried_id"}
        hierarchy_info: dict[str, Any] = {}
        mol_data, mol_err = chembl_get_json(session, f"{CHEMBL_BASE}/molecule/{qid}.json")
        if mol_err or mol_data is None:
            errors.append(f"{drug}/{qid} molecule fetch failed: {mol_err}")
            checks.append(
                check_item(
                    f"P4A_CHEMBL_HERG_{drug.upper()}",
                    "phase4a_chembl_herg",
                    f"Retrieve all ChEMBL hERG (CHEMBL240) records for {drug} ({qid})",
                    "NOT VERIFIED",
                    {"queried_chembl_id": qid, "error": mol_err},
                )
            )
            continue

        hier = mol_data.get("molecule_hierarchy") or {}
        parent_id = hier.get("parent_chembl_id") or qid
        hierarchy_info = {
            "queried_pref_name": mol_data.get("pref_name"),
            "queried_molecule_chembl_id": qid,
            "parent_chembl_id": parent_id,
            "active_chembl_id": hier.get("active_chembl_id"),
            "max_phase": mol_data.get("max_phase"),
        }
        if parent_id and parent_id != qid:
            linked_forms[parent_id] = "parent_of_queried"

        # Children sharing parent
        children, _, child_err = chembl_paginate(
            session,
            f"{CHEMBL_BASE}/molecule.json?molecule_hierarchy__parent_chembl_id={parent_id}&limit=100",
            "molecules",
            max_pages=5,
        )
        if not child_err:
            for ch in children:
                cid = ch.get("molecule_chembl_id")
                if cid and cid not in linked_forms:
                    linked_forms[cid] = "salt_or_child_same_parent"

        # Same exact pref_name (catches unlinked duplicate/hydrate entries like CHEMBL5416410!)
        same_name, _, sn_err = chembl_paginate(
            session,
            f"{CHEMBL_BASE}/molecule.json?pref_name__iexact={urllib.parse.quote(drug.upper())}&limit=50",
            "molecules",
            max_pages=2,
        )
        if not sn_err:
            for sn in same_name:
                cid = sn.get("molecule_chembl_id")
                if cid and cid not in linked_forms:
                    sn_hier = sn.get("molecule_hierarchy") or {}
                    role = (
                        "same_pref_name_different_parent"
                        if (sn_hier.get("parent_chembl_id") and sn_hier.get("parent_chembl_id") != parent_id)
                        else "same_pref_name_form"
                    )
                    linked_forms[cid] = role

        for alt_id in known_alts:
            if alt_id not in linked_forms:
                linked_forms[alt_id] = "known_alt_from_preflight"

        # Inspect alt_id hierarchies specifically so we document exact linkage
        alt_details: dict[str, Any] = {}
        for lid, lrole in list(linked_forms.items()):
            if lid == qid:
                continue
            ld, lerr = chembl_get_json(session, f"{CHEMBL_BASE}/molecule/{lid}.json")
            if ld and not lerr:
                lh = ld.get("molecule_hierarchy") or {}
                alt_details[lid] = {
                    "role": lrole,
                    "pref_name": ld.get("pref_name"),
                    "parent_chembl_id": lh.get("parent_chembl_id"),
                    "max_phase": ld.get("max_phase"),
                    "standard_inchi_key": (ld.get("molecule_structures") or {}).get("standard_inchi_key"),
                    "molecule_type": ld.get("molecule_type"),
                }

        # 2. Fetch ALL CHEMBL240 activity records (NO standard_type or standard_relation filter!)
        seen_activity_ids: set[int] = set()
        drug_records: list[dict[str, Any]] = []
        fetch_failures: list[str] = []

        for lid, lrole in linked_forms.items():
            url = (
                f"{CHEMBL_BASE}/activity.json?"
                f"molecule_chembl_id={lid}&target_chembl_id=CHEMBL240&limit=1000"
            )
            acts, reported_total, aerr = chembl_paginate(session, url, "activities", max_pages=10)
            if aerr:
                fetch_failures.append(f"{lid}: {aerr}")
                continue
            for act in acts:
                aid = act.get("activity_id")
                if aid in seen_activity_ids:
                    continue
                seen_activity_ids.add(aid)
                rec = {
                    "drug": drug,
                    "queried_chembl_id": qid,
                    "record_chembl_id": act.get("molecule_chembl_id") or lid,
                    "form_role": lrole,
                    "activity_id": aid,
                    "assay_chembl_id": act.get("assay_chembl_id"),
                    "document_chembl_id": act.get("document_chembl_id"),
                    "target_chembl_id": act.get("target_chembl_id"),
                    "standard_type": act.get("standard_type"),
                    "standard_relation": act.get("standard_relation"),
                    "standard_value": act.get("standard_value"),
                    "standard_units": act.get("standard_units"),
                    "pchembl_value": act.get("pchembl_value"),
                    "data_validity_comment": act.get("data_validity_comment"),
                    "potential_duplicate": act.get("potential_duplicate"),
                    "activity_comment": act.get("activity_comment"),
                    "published_type": act.get("type"),
                    "published_relation": act.get("relation"),
                    "published_value": act.get("value"),
                    "published_units": act.get("units"),
                }
                drug_records.append(rec)
                all_raw_records.append(rec)

                # Cache doc and assay metadata lazily
                doc_id = rec["document_chembl_id"]
                if doc_id and doc_id not in doc_cache:
                    dd, derr = chembl_get_json(session, f"{CHEMBL_BASE}/document/{doc_id}.json")
                    if dd and not derr:
                        doc_cache[doc_id] = {
                            "document_chembl_id": doc_id,
                            "doi": dd.get("doi"),
                            "pubmed_id": dd.get("pubmed_id"),
                            "journal": dd.get("journal"),
                            "year": dd.get("year"),
                            "title": dd.get("title"),
                            "doc_type": dd.get("doc_type"),
                        }
                    else:
                        doc_cache[doc_id] = {"document_chembl_id": doc_id, "error": derr}
                    time.sleep(0.05)

                assay_id = rec["assay_chembl_id"]
                if assay_id and assay_id not in assay_cache:
                    ad, aerr2 = chembl_get_json(session, f"{CHEMBL_BASE}/assay/{assay_id}.json")
                    if ad and not aerr2:
                        assay_cache[assay_id] = {
                            "assay_chembl_id": assay_id,
                            "assay_type": ad.get("assay_type"),
                            "assay_organism": ad.get("assay_organism"),
                            "target_chembl_id": ad.get("target_chembl_id"),
                            "relationship_type": ad.get("relationship_type"),
                            "confidence_score": ad.get("confidence_score"),
                            "assay_category": ad.get("assay_category"),
                            "description": ad.get("description"),
                        }
                    else:
                        assay_cache[assay_id] = {"assay_chembl_id": assay_id, "error": aerr2}
                    time.sleep(0.05)

                gkey = (
                    drug,
                    qid,
                    rec["record_chembl_id"],
                    lrole,
                    rec["assay_chembl_id"],
                    rec["document_chembl_id"],
                    rec["standard_type"],
                    rec["standard_units"],
                    rec["standard_relation"],
                )
                assay_groups[gkey].append(rec)

        # Summarize queried_id vs all_linked_forms
        q_recs = [r for r in drug_records if r["record_chembl_id"] == qid]

        def summarize_recs(recs: list[dict[str, Any]]) -> dict[str, Any]:
            by_type = dict(sorted(Counter(str(r["standard_type"]) for r in recs).items()))
            by_type_rel = dict(
                sorted(
                    Counter(
                        f"{r['standard_type']}|{r['standard_relation']}|{r['standard_units']}"
                        for r in recs
                    ).items()
                )
            )
            exact_ic50 = []
            censored_ic50 = []
            for r in recs:
                if (
                    r["standard_type"] == "IC50"
                    and r["standard_units"] == "nM"
                    and r["standard_value"] is not None
                ):
                    try:
                        val = float(r["standard_value"])
                    except (TypeError, ValueError):
                        continue
                    if r["standard_relation"] == "=":
                        exact_ic50.append(val)
                    else:
                        censored_ic50.append(f"{r['standard_relation']}{val}")
            exact_ic50.sort()
            return {
                "total_records": len(recs),
                "by_standard_type": by_type,
                "by_type_relation_unit": by_type_rel,
                "exact_ic50_nM_count": len(exact_ic50),
                "exact_ic50_nM_values": exact_ic50,
                "exact_ic50_nM_median": round(statistics.median(exact_ic50), 3) if exact_ic50 else None,
                "censored_ic50_nM_count": len(censored_ic50),
                "censored_ic50_nM_values": censored_ic50,
            }

        q_sum = summarize_recs(q_recs)
        all_sum = summarize_recs(drug_records)
        by_form = {
            lid: summarize_recs([r for r in drug_records if r["record_chembl_id"] == lid])
            for lid in linked_forms
        }

        m2 = m2_claims.get(drug, {})
        m2_n = m2.get("reported_herg_ic50_n")
        discrepancies: list[str] = []
        if m2_n is not None and q_sum["exact_ic50_nM_count"] != m2_n:
            discrepancies.append(
                f"Queried ID {qid} exact-nM IC50 count changed: Milestone 2={m2_n}, live={q_sum['exact_ic50_nM_count']}"
            )
        if q_sum["total_records"] > q_sum["exact_ic50_nM_count"]:
            discrepancies.append(
                f"Milestone 2 exact-nM IC50 filter omitted {q_sum['total_records'] - q_sum['exact_ic50_nM_count']} "
                f"additional hERG records on {qid} (censored IC50={q_sum['censored_ic50_nM_count']}, "
                f"other types/units={q_sum['by_standard_type']})"
            )
        extra_linked_count = all_sum["total_records"] - q_sum["total_records"]
        if extra_linked_count > 0:
            extra_ids = {
                lid: by_form[lid]["total_records"]
                for lid in by_form
                if lid != qid and by_form[lid]["total_records"] > 0
            }
            discrepancies.append(
                f"Related ChEMBL form(s) contain {extra_linked_count} additional hERG records not under {qid}: {extra_ids} "
                f"(all-linked exact-nM IC50={all_sum['exact_ic50_nM_count']})"
            )

        per_drug_summary[drug] = {
            "queried_chembl_id": qid,
            "m2_source_id": entry["m2_source_id"],
            "m2_reported_exact_ic50_nM_count": m2_n,
            "molecule_hierarchy": hierarchy_info,
            "linked_forms": linked_forms,
            "linked_form_details": alt_details,
            "queried_id_summary": q_sum,
            "all_linked_forms_summary": all_sum,
            "summary_by_form": by_form,
            "fetch_failures": fetch_failures,
            "discrepancies_vs_m2": discrepancies,
        }

        if fetch_failures:
            status = "NOT VERIFIED"
        elif m2_n is not None and q_sum["exact_ic50_nM_count"] != m2_n:
            status = "FAIL"
        elif m2_n == 0 and all_sum["exact_ic50_nM_count"] > 0:
            # Flag critical reporting omission when M2 reported hERG IC50 n=0 using parent ID only
            status = "FAIL"
        else:
            status = "PASS"

        checks.append(
            check_item(
                f"P4A_CHEMBL_HERG_{drug.upper()}",
                "phase4a_chembl_herg",
                f"ChEMBL hERG (CHEMBL240) audit for {drug} ({qid}) vs Milestone 2 exact-nM IC50 count={m2_n}",
                status,
                {
                    "queried_chembl_id": qid,
                    "m2_exact_ic50_nM": m2_n,
                    "live_queried_exact_ic50_nM": q_sum["exact_ic50_nM_count"],
                    "live_queried_total_all_types": q_sum["total_records"],
                    "live_queried_censored_ic50": q_sum["censored_ic50_nM_count"],
                    "live_all_linked_exact_ic50_nM": all_sum["exact_ic50_nM_count"],
                    "live_all_linked_total_all_types": all_sum["total_records"],
                    "by_standard_type_all_linked": all_sum["by_standard_type"],
                    "fetch_failures": fetch_failures,
                },
                notes="; ".join(discrepancies) if discrepancies else "Matches Milestone 2 with no omitted hERG records.",
            )
        )

    # Build assay-level table
    assay_level_table: list[dict[str, Any]] = []
    for gkey, recs in sorted(assay_groups.items()):
        drug, qid, rid, role, assay_id, doc_id, std_type, std_units, std_rel = gkey
        doc = doc_cache.get(doc_id or "", {})
        assay = assay_cache.get(assay_id or "", {})
        numeric_vals: list[float] = []
        raw_vals: list[Any] = []
        pchembls: list[float] = []
        comments: list[str] = []
        for r in recs:
            sv = r["standard_value"]
            raw_vals.append(sv)
            if sv is not None:
                try:
                    numeric_vals.append(float(sv))
                except (TypeError, ValueError):
                    pass
            if r["pchembl_value"] is not None:
                try:
                    pchembls.append(float(r["pchembl_value"]))
                except (TypeError, ValueError):
                    pass
            if r["data_validity_comment"]:
                comments.append(str(r["data_validity_comment"]))
        numeric_vals.sort()
        assay_level_table.append(
            {
                "drug": drug,
                "queried_chembl_id": qid,
                "record_chembl_id": rid,
                "form_role": role,
                "document_chembl_id": doc_id,
                "doi": doc.get("doi"),
                "pubmed_id": doc.get("pubmed_id"),
                "journal": doc.get("journal"),
                "year": doc.get("year"),
                "doc_title": doc.get("title"),
                "assay_chembl_id": assay_id,
                "assay_type": assay.get("assay_type"),
                "assay_organism": assay.get("assay_organism"),
                "target_chembl_id": assay.get("target_chembl_id"),
                "relationship_type": assay.get("relationship_type"),
                "confidence_score": assay.get("confidence_score"),
                "assay_description": assay.get("description"),
                "standard_type": std_type,
                "standard_units": std_units,
                "standard_relation": std_rel,
                "measurement_count": len(recs),
                "values": numeric_vals if len(numeric_vals) == len([v for v in raw_vals if v is not None]) else raw_vals,
                "min_value": min(numeric_vals) if numeric_vals else None,
                "median_value": round(statistics.median(numeric_vals), 3) if numeric_vals else None,
                "max_value": max(numeric_vals) if numeric_vals else None,
                "pchembl_values": pchembls,
                "is_exact_ic50_nM": (std_type == "IC50" and std_units == "nM" and std_rel == "="),
                "activity_comments": sorted(set(str(r["activity_comment"]) for r in recs if r.get("activity_comment"))),
                "data_validity_comments": sorted(set(comments)),
                "activity_ids": [r["activity_id"] for r in recs],
            }
        )

    return {
        "api_base": CHEMBL_BASE,
        "target_chembl_id": "CHEMBL240",
        "target_name": "hERG / KCNH2",
        "accessed_utc": utc_now(),
        "total_raw_records_across_all_linked_forms": len(all_raw_records),
        "total_assay_level_groups": len(assay_level_table),
        "unique_documents": len(doc_cache),
        "unique_assays": len(assay_cache),
        "per_drug_summary": per_drug_summary,
        "assay_level_table": assay_level_table,
        "errors": errors,
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# PHASE 4B: references.bib & docs/source_register.csv verification
# ---------------------------------------------------------------------------

def parse_bibtex(path: Path) -> list[dict[str, Any]]:
    text = path.read_text(encoding="utf-8")
    entries: list[dict[str, Any]] = []
    pos = 0
    while True:
        m = re.search(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", text[pos:])
        if not m:
            break
        entry_type = m.group(1)
        key = m.group(2)
        start = pos + m.end()
        depth = 1
        i = start
        while i < len(text) and depth > 0:
            if text[i] == "{":
                depth += 1
            elif text[i] == "}":
                depth -= 1
            i += 1
        body = text[start : i - 1]
        pos = i

        fields: dict[str, str] = {}
        j = 0
        while j < len(body):
            fm = re.search(r"(\w+)\s*=\s*", body[j:])
            if not fm:
                break
            fname = fm.group(1).lower()
            k = j + fm.end()
            while k < len(body) and body[k].isspace():
                k += 1
            if k >= len(body):
                break
            if body[k] == "{":
                d = 1
                k += 1
                vstart = k
                while k < len(body) and d > 0:
                    if body[k] == "{":
                        d += 1
                    elif body[k] == "}":
                        d -= 1
                    k += 1
                val = body[vstart : k - 1]
            elif body[k] == '"':
                k += 1
                vstart = k
                while k < len(body) and body[k] != '"':
                    k += 1
                val = body[vstart:k]
                k += 1
            else:
                vstart = k
                while k < len(body) and body[k] not in ",\n":
                    k += 1
                val = body[vstart:k].strip()
            fields[fname] = " ".join(val.split())
            j = k
        entries.append({"entry_type": entry_type, "key": key, "fields": fields})
    return entries


def parse_source_register(path: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Parse docs/source_register.csv handling unquoted commas in URLs (e.g. S12-S15)."""
    rows: list[dict[str, Any]] = []
    csv_issues: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        raw_rows = list(csv.reader(fh))
    header = raw_rows[0]
    expected_len = len(header)
    for line_no, r in enumerate(raw_rows[1:], start=2):
        if len(r) == expected_len:
            rec = dict(zip(header, r))
            rec["_csv_line"] = line_no
            rec["_csv_malformed"] = False
            rows.append(rec)
        elif len(r) > expected_len and r[3].startswith("http"):
            # Rejoin extra comma-split fragments belonging to the URL column
            extra = len(r) - expected_len
            rejoined_url = ",".join(r[3 : 4 + extra])
            fixed = r[:3] + [rejoined_url] + r[4 + extra :]
            rec = dict(zip(header, fixed))
            rec["_csv_line"] = line_no
            rec["_csv_malformed"] = True
            rows.append(rec)
            csv_issues.append(
                {
                    "source_id": r[0],
                    "csv_line": line_no,
                    "raw_column_count": len(r),
                    "expected_column_count": expected_len,
                    "issue": "Unquoted commas inside URL field broke naive RFC-4180 CSV parsing; reconstructed URL for audit.",
                    "reconstructed_url": rejoined_url,
                }
            )
        else:
            csv_issues.append(
                {
                    "source_id": r[0] if r else f"line_{line_no}",
                    "csv_line": line_no,
                    "raw_column_count": len(r),
                    "expected_column_count": expected_len,
                    "issue": "Unexpected column count",
                }
            )
    return rows, csv_issues


def run_source_claim_audit(
    session: requests.Session,
    chembl_herg_audit: dict[str, Any],
) -> dict[str, Any]:
    print("[Phase 4B] Verifying references.bib and docs/source_register.csv...")
    crossref_cache: dict[str, dict[str, Any]] = {}
    pubmed_cache: dict[str, dict[str, Any]] = {}
    url_cache: dict[str, dict[str, Any]] = {}
    rcsb_cache: dict[str, dict[str, Any]] = {}

    def verify_doi(doi: str) -> dict[str, Any]:
        doi_clean = doi.strip().rstrip(".")
        if doi_clean in crossref_cache:
            return crossref_cache[doi_clean]
        url = CROSSREF_BASE + urllib.parse.quote(doi_clean, safe="")
        res = http_request_with_retry(session, url, timeout=25, retries=3)
        out: dict[str, Any] = {"doi": doi_clean, "status_code": res["status_code"], "error": res["error"]}
        if res["ok"] and res["response"] is not None:
            try:
                msg = res["response"].json().get("message", {})
                titles = msg.get("title") or []
                years_seen: dict[str, int] = {}
                for dkey in ("issued", "published-online", "published-print", "created"):
                    parts = (msg.get(dkey) or {}).get("date-parts") or []
                    if parts and parts[0]:
                        years_seen[dkey] = int(parts[0][0])
                year = years_seen.get("issued") or years_seen.get("published-online") or years_seen.get("published-print") or years_seen.get("created")
                journal = (msg.get("container-title") or [None])[0]
                out.update(
                    {
                        "ok": True,
                        "title": titles[0] if titles else None,
                        "subtitle": (msg.get("subtitle") or [None])[0],
                        "year": year,
                        "years_all_fields": years_seen,
                        "journal": journal,
                        "volume": msg.get("volume"),
                        "issue": msg.get("issue"),
                        "page": msg.get("page"),
                    }
                )
            except ValueError as exc:
                out.update({"ok": False, "error": f"JSONDecodeError: {exc}"})
        else:
            out["ok"] = False
        crossref_cache[doi_clean] = out
        time.sleep(0.35)
        return out

    def verify_pmid(pmid: str) -> dict[str, Any]:
        p_clean = pmid.strip()
        if p_clean in pubmed_cache:
            return pubmed_cache[p_clean]
        res = http_request_with_retry(
            session,
            PUBMED_ESUMMARY,
            timeout=25,
            retries=3,
            params={"db": "pubmed", "id": p_clean, "retmode": "json"},
        )
        out: dict[str, Any] = {"pmid": p_clean, "status_code": res["status_code"], "error": res["error"]}
        if res["ok"] and res["response"] is not None:
            try:
                rec = res["response"].json().get("result", {}).get(p_clean, {})
                if not rec or "error" in rec:
                    out.update({"ok": False, "error": rec.get("error", "PMID not found in esummary")})
                else:
                    doi_id = None
                    for aid in rec.get("articleids", []):
                        if aid.get("idtype") == "doi":
                            doi_id = aid.get("value")
                            break
                    out.update(
                        {
                            "ok": True,
                            "title": rec.get("title"),
                            "pubdate": rec.get("pubdate"),
                            "source": rec.get("source"),
                            "fulljournalname": rec.get("fulljournalname"),
                            "volume": rec.get("volume"),
                            "issue": rec.get("issue"),
                            "pages": rec.get("pages"),
                            "doi": doi_id,
                        }
                    )
            except ValueError as exc:
                out.update({"ok": False, "error": f"JSONDecodeError: {exc}"})
        else:
            out["ok"] = False
        pubmed_cache[p_clean] = out
        time.sleep(0.12)
        return out

    def verify_url(url: str, *, use_head: bool = False, read_json: bool = False) -> dict[str, Any]:
        ckey = f"{'HEAD' if use_head else 'GET'}|{read_json}|{url}"
        if ckey in url_cache:
            return url_cache[ckey]
        res = http_request_with_retry(
            session,
            url,
            method="HEAD" if use_head else "GET",
            timeout=25,
            retries=3,
            stream=not read_json,
        )
        # Fallback HEAD -> GET if 403/405
        if use_head and res["status_code"] in (403, 405):
            res = http_request_with_retry(session, url, method="GET", timeout=25, retries=2, stream=True)
        payload = None
        if read_json and res["ok"] and res["response"] is not None:
            try:
                payload = res["response"].json()
            except ValueError:
                payload = None
        if res["response"] is not None and not read_json:
            res["response"].close()
        out = {
            "url": url,
            "ok": res["ok"],
            "status_code": res["status_code"],
            "final_url": res["final_url"],
            "content_type": res["content_type"],
            "content_length": res["content_length"],
            "elapsed_ms": res["elapsed_ms"],
            "error": res["error"],
            "json": payload,
        }
        url_cache[ckey] = out
        time.sleep(0.08)
        return out

    def verify_rcsb(pdb_id: str) -> dict[str, Any]:
        pid = pdb_id.strip().upper()
        if pid in rcsb_cache:
            return rcsb_cache[pid]
        u = verify_url(f"{RCSB_ENTRY_BASE}{pid}", read_json=True)
        out: dict[str, Any] = {
            "pdb_id": pid,
            "ok": u["ok"] and u["json"] is not None,
            "status_code": u["status_code"],
            "error": u["error"],
        }
        if u["json"]:
            j = u["json"]
            exptl = j.get("exptl") or [{}]
            entry_info = j.get("rcsb_entry_info") or {}
            res_comb = entry_info.get("resolution_combined")
            out.update(
                {
                    "method": exptl[0].get("method"),
                    "resolution_A": res_comb[0] if isinstance(res_comb, list) and res_comb else None,
                    "title": (j.get("struct") or {}).get("title"),
                    "release_date": (j.get("rcsb_accession_info") or {}).get("initial_release_date"),
                }
            )
        rcsb_cache[pid] = out
        return out

    # --- 1. Audit references.bib ---
    bib_entries = parse_bibtex(ROOT / "references.bib")
    bib_results: list[dict[str, Any]] = []
    for ent in bib_entries:
        key = ent["key"]
        f = ent["fields"]
        doi = f.get("doi")
        pmid = f.get("pmid")
        raw_url = f.get("url")
        if not raw_url and "howpublished" in f:
            um = re.search(r"\\url\{([^}]+)\}", f["howpublished"])
            if um:
                raw_url = um.group(1)

        ev: dict[str, Any] = {"bib_type": ent["entry_type"], "bib_title": f.get("title"), "bib_year": f.get("year")}
        issues: list[str] = []
        verified_any = False
        unverified_parts = 0

        if doi:
            cr = verify_doi(doi)
            ev["crossref"] = cr
            if cr["ok"]:
                verified_any = True
                cr_title = cr.get("title") or ""
                if cr.get("subtitle"):
                    cr_title = f"{cr_title}: {cr['subtitle']}"
                sim = title_similarity(f.get("title"), cr_title)
                bib_norm = norm_text(f.get("title"))
                cr_norm = norm_text(cr_title)
                is_subtitle_prefix = bool(cr_norm) and bib_norm.startswith(cr_norm)
                ev["crossref_title_similarity"] = sim
                ev["crossref_is_title_prefix"] = is_subtitle_prefix
                if sim < 0.75 and not is_subtitle_prefix:
                    issues.append(f"Crossref title mismatch (sim={sim}): '{cr_title}'")
                years_all = set((cr.get("years_all_fields") or {}).values())
                if f.get("year") and years_all and int(f["year"]) not in years_all:
                    issues.append(f"Year mismatch: bib={f.get('year')} vs Crossref={cr.get('years_all_fields')}")
                elif f.get("year") and cr.get("year") and str(cr["year"]) != str(f["year"]) and int(f["year"]) in years_all:
                    ev["year_note"] = f"bib year {f['year']} matches alternate Crossref date field {cr.get('years_all_fields')}"
            else:
                if cr["status_code"] in (429, 503, None):
                    unverified_parts += 1
                    issues.append(f"Crossref transient/rate-limit: status={cr['status_code']} error={cr['error']}")
                else:
                    issues.append(f"DOI failed Crossref lookup: status={cr['status_code']} error={cr['error']}")

        if pmid:
            pm = verify_pmid(pmid)
            ev["pubmed"] = pm
            if pm["ok"]:
                verified_any = True
                sim = title_similarity(f.get("title"), pm.get("title"))
                ev["pubmed_title_similarity"] = sim
                if sim < 0.75:
                    issues.append(f"PubMed title mismatch (sim={sim}): '{pm.get('title')}'")
                if doi and pm.get("doi") and pm["doi"].lower() != doi.lower():
                    issues.append(f"DOI mismatch: bib={doi} vs PubMed={pm['doi']}")
                if f.get("year") and pm.get("pubdate") and not str(pm["pubdate"]).startswith(str(f["year"])):
                    issues.append(f"Year mismatch: bib={f.get('year')} vs PubMed={pm['pubdate']}")
            else:
                issues.append(f"PMID failed PubMed lookup: status={pm['status_code']} error={pm['error']}")
                if pm["status_code"] is None:
                    unverified_parts += 1

        if not doi and not pmid and raw_url:
            ur = verify_url(raw_url, use_head=False, read_json=False)
            ev["url_check"] = {k: v for k, v in ur.items() if k != "json"}
            if ur["ok"]:
                verified_any = True
            else:
                if ur["status_code"] in (403, 429) or ur["status_code"] is None:
                    unverified_parts += 1
                    issues.append(f"URL unreachable/gated: status={ur['status_code']} error={ur['error']}")
                else:
                    issues.append(f"URL returned HTTP {ur['status_code']}")

        if not issues and verified_any:
            status = "PASS"
        elif any(
            x in " ".join(issues)
            for x in ("title mismatch", "DOI mismatch", "Year mismatch", "returned HTTP 404", "returned HTTP 410")
        ):
            status = "FAIL"
        elif not verified_any or unverified_parts > 0:
            status = "NOT VERIFIED"
        else:
            status = "FAIL"

        bib_results.append(
            {
                "key": key,
                "doi": doi,
                "pmid": pmid,
                "url": raw_url,
                "status": status,
                "notes": "; ".join(issues) if issues else "Verified live against authoritative API/endpoint.",
                "evidence": ev,
            }
        )
        print(f"  bib {key}: {status}")

    # --- 2. Audit docs/source_register.csv ---
    sr_rows, csv_issues = parse_source_register(ROOT / "docs" / "source_register.csv")
    sr_results: list[dict[str, Any]] = []
    herg_by_drug = chembl_herg_audit["per_drug_summary"]

    for row in sr_rows:
        sid = row["source_id"]
        url = row["url"].strip()
        doi_or_pmid = row["doi_or_pmid"].strip()
        claim = row["supported_claim"].strip()
        ev: dict[str, Any] = {
            "category": row["category"],
            "name": row["name"],
            "url": url,
            "doi_or_pmid": doi_or_pmid,
            "csv_malformed": row["_csv_malformed"],
        }
        issues: list[str] = []
        hard_fail = False
        unverified = False

        if row["_csv_malformed"]:
            issues.append("CSV formatting issue: unquoted commas in URL field (reconstructed for check)")

        # Literature DOI / PMID entries
        doi_m = re.search(r"DOI:([^;\s]+)", doi_or_pmid)
        pmid_m = re.search(r"PMID:(\d+)", doi_or_pmid)
        if doi_m:
            cr = verify_doi(doi_m.group(1))
            ev["crossref"] = cr
            if not cr["ok"]:
                if cr["status_code"] in (429, 503, None):
                    unverified = True
                    issues.append(f"Crossref transient/rate-limit: status={cr['status_code']} error={cr['error']}")
                else:
                    hard_fail = True
                    issues.append(f"DOI check failed: status={cr['status_code']} error={cr['error']}")
        if pmid_m:
            pm = verify_pmid(pmid_m.group(1))
            ev["pubmed"] = pm
            if not pm["ok"]:
                if pm["status_code"] is None:
                    unverified = True
                else:
                    hard_fail = True
                issues.append(f"PMID check failed: status={pm['status_code']} error={pm['error']}")

        # Accessions & specialized API checks
        if sid in ("S01", "S03", "S41", "S42", "S43", "S44", "S50"):
            ur = verify_url(url, use_head=False)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if not ur["ok"]:
                if ur["status_code"] in (403, 429) or ur["status_code"] is None:
                    unverified = True
                else:
                    hard_fail = True
                issues.append(f"HTTP {ur['status_code']} error={ur['error']}")

        elif sid == "S02":
            ur = verify_url(url, use_head=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if not ur["ok"]:
                if ur["status_code"] in (403, 429) or ur["status_code"] is None:
                    unverified = True
                else:
                    hard_fail = True
                issues.append(f"HEAD failed: HTTP {ur['status_code']} error={ur['error']}")

        elif sid in ("S04", "S05", "S06", "S07"):
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if not ur["ok"] or not ur["json"]:
                unverified = ur["status_code"] in (403, 429, None)
                hard_fail = not unverified
                issues.append(f"openFDA label check failed: HTTP {ur['status_code']}")
            else:
                results = ur["json"].get("results", [])
                ev["label_count"] = len(results)
                ev["has_boxed_warning"] = [bool(r.get("boxed_warning")) for r in results]
                bw_text = " ".join(" ".join(r.get("boxed_warning", [])) for r in results).upper()
                if sid == "S06" and "QT" not in bw_text:
                    hard_fail = True
                    issues.append("Expected QT boxed warning not found in top 3 returned nilotinib labels")
                elif sid == "S07" and "ARTERIAL OCCLUSIVE" not in bw_text:
                    hard_fail = True
                    issues.append("Expected arterial occlusive boxed warning not found in top 3 returned ponatinib labels")

        elif sid in ("S08", "S09", "S10", "S11"):
            expected_rxcui = doi_or_pmid.split(":")[1]
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if ur["ok"] and ur["json"]:
                ids = (ur["json"].get("idGroup") or {}).get("rxnormId") or []
                ev["returned_rxcui"] = ids
                if expected_rxcui not in ids:
                    hard_fail = True
                    issues.append(f"RxCUI mismatch: expected {expected_rxcui}, got {ids}")
            else:
                unverified = True
                issues.append(f"RxNorm lookup failed: HTTP {ur['status_code']}")

        elif sid in ("S12", "S13", "S14", "S15"):
            expected_cid = int(doi_or_pmid.split(":")[1])
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if ur["ok"] and ur["json"]:
                props = (ur["json"].get("PropertyTable") or {}).get("Properties") or [{}]
                p0 = props[0]
                ev["pubchem_props"] = p0
                if p0.get("CID") != expected_cid:
                    hard_fail = True
                    issues.append(f"PubChem CID mismatch: expected {expected_cid}, got {p0.get('CID')}")
                ik_m = re.search(r"InChIKey\s+([A-Z-]+)", claim)
                if ik_m and p0.get("InChIKey") != ik_m.group(1):
                    hard_fail = True
                    issues.append(f"InChIKey mismatch: expected {ik_m.group(1)}, got {p0.get('InChIKey')}")
            else:
                unverified = True
                issues.append(f"PubChem lookup failed: HTTP {ur['status_code']} error={ur['error']}")

        elif sid in ("S16", "S17", "S18", "S19"):
            drug_map = {"S16": "imatinib", "S17": "dasatinib", "S18": "nilotinib", "S19": "ponatinib"}
            dname = drug_map[sid]
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            hs = herg_by_drug[dname]
            ev["chembl_herg_audit_ref"] = {
                "queried_chembl_id": hs["queried_chembl_id"],
                "m2_reported_herg_ic50_n": hs["m2_reported_exact_ic50_nM_count"],
                "live_queried_exact_ic50_nM": hs["queried_id_summary"]["exact_ic50_nM_count"],
                "live_queried_total_herg": hs["queried_id_summary"]["total_records"],
                "live_all_linked_exact_ic50_nM": hs["all_linked_forms_summary"]["exact_ic50_nM_count"],
                "live_all_linked_total_herg": hs["all_linked_forms_summary"]["total_records"],
            }
            if not ur["ok"]:
                unverified = True
                issues.append(f"ChEMBL molecule endpoint failed: HTTP {ur['status_code']}")
            # Check exact-nM IC50 omission on related forms / other types
            if hs["queried_id_summary"]["exact_ic50_nM_count"] != hs["m2_reported_exact_ic50_nM_count"]:
                hard_fail = True
                issues.extend(hs["discrepancies_vs_m2"])
            elif sid == "S17" and hs["all_linked_forms_summary"]["exact_ic50_nM_count"] > 0:
                hard_fail = True
                issues.extend(hs["discrepancies_vs_m2"])
            elif hs["discrepancies_vs_m2"]:
                issues.extend(hs["discrepancies_vs_m2"])

        elif sid in ("S20", "S21"):
            kname = "ABL1" if sid == "S20" else "KDR"
            expected_kid = 392 if sid == "S20" else 485
            expected_n = 165 if sid == "S20" else 63
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if ur["ok"] and ur["json"]:
                ev["klifs_kinase_id_resp"] = ur["json"]
                kid_live = ur["json"][0].get("kinase_ID") if isinstance(ur["json"], list) and ur["json"] else None
                if kid_live != expected_kid:
                    hard_fail = True
                    issues.append(f"KLIFS kinase_ID mismatch: expected {expected_kid}, got {kid_live}")
                sl = verify_url(f"{KLIFS_BASE}structures_list?kinase_ID={expected_kid}", read_json=True)
                if sl["ok"] and isinstance(sl["json"], list):
                    ev["live_structure_count"] = len(sl["json"])
                    if len(sl["json"]) != expected_n:
                        issues.append(
                            f"KLIFS {kname} live structure count={len(sl['json'])} vs register claim={expected_n}"
                        )
                else:
                    unverified = True
                    issues.append(f"KLIFS structures_list unavailable: HTTP {sl['status_code']} error={sl['error']}")
            else:
                unverified = True
                issues.append(f"KLIFS kinase_ID endpoint unreachable: HTTP {ur['status_code']} error={ur['error']}")

        elif sid in ("S22", "S23", "S26"):
            pdb_part = doi_or_pmid.replace("PDB:", "").split(";")
            rcsb_checks = [verify_rcsb(p) for p in pdb_part]
            ev["rcsb_entries"] = rcsb_checks
            for rc in rcsb_checks:
                if not rc["ok"]:
                    if rc["status_code"] is None:
                        unverified = True
                    else:
                        hard_fail = True
                    issues.append(f"RCSB PDB {rc['pdb_id']} failed: HTTP {rc['status_code']}")

        elif sid in ("S24", "S25", "S27"):
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if ur["ok"] and isinstance(ur["json"], list) and ur["json"]:
                e0 = ur["json"][0]
                ev["afdb_latest_version"] = e0.get("latestVersion")
                ev["afdb_entry_id"] = e0.get("entryId")
                ev["afdb_cif_url"] = e0.get("cifUrl")
                if e0.get("latestVersion") != 6:
                    issues.append(f"AFDB latestVersion={e0.get('latestVersion')} vs register claim v6")
            else:
                unverified = True
                issues.append(f"AFDB API failed: HTTP {ur['status_code']}")

        elif sid in ("S45", "S46", "S47", "S48"):
            drug_map = {"S45": "bosutinib", "S46": "asciminib", "S47": "sunitinib", "S48": "axitinib"}
            dname = drug_map[sid]
            parts = dict(p.split(":", 1) for p in doi_or_pmid.split(";") if ":" in p)
            rx_exp = parts.get("RxCUI")
            cid_exp = parts.get("CID")
            pdb_list = [p.split(":")[1] for p in doi_or_pmid.split(";") if p.startswith("PDB:")]
            if "PDB:" in doi_or_pmid:
                # e.g. PDB:8SSN;5MO4
                pm_after = doi_or_pmid.split("PDB:", 1)[1]
                pdb_list = [x for x in pm_after.split(";") if re.fullmatch(r"[0-9A-Za-z]{4}", x)]
            ur = verify_url(url, read_json=True)
            ev["http"] = {k: v for k, v in ur.items() if k != "json"}
            if not ur["ok"]:
                unverified = True
                issues.append(f"ChEMBL endpoint failed: HTTP {ur['status_code']}")
            if rx_exp:
                rx = verify_url(f"https://rxnav.nlm.nih.gov/REST/rxcui.json?name={dname}", read_json=True)
                ids = ((rx["json"] or {}).get("idGroup") or {}).get("rxnormId") or [] if rx["ok"] else []
                ev["rxnorm_returned"] = ids
                if not rx["ok"]:
                    unverified = True
                    issues.append(f"RxNorm failed: HTTP {rx['status_code']}")
                elif rx_exp not in ids:
                    hard_fail = True
                    issues.append(f"RxCUI mismatch: expected {rx_exp}, got {ids}")
            if cid_exp:
                pc = verify_url(
                    f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid_exp}/property/MolecularWeight,InChIKey/JSON",
                    read_json=True,
                )
                if pc["ok"] and pc["json"]:
                    ev["pubchem_props"] = pc["json"]["PropertyTable"]["Properties"][0]
                else:
                    unverified = True
                    issues.append(f"PubChem CID {cid_exp} check failed: HTTP {pc['status_code']}")
            if pdb_list:
                rc_list = [verify_rcsb(p) for p in pdb_list]
                ev["rcsb_entries"] = rc_list
                for rc in rc_list:
                    if not rc["ok"]:
                        hard_fail = rc["status_code"] is not None
                        unverified = rc["status_code"] is None
                        issues.append(f"RCSB PDB {rc['pdb_id']} failed: HTTP {rc['status_code']}")
            hs = herg_by_drug[dname]
            ev["chembl_herg_audit_ref"] = {
                "queried_chembl_id": hs["queried_chembl_id"],
                "m2_reported_herg_ic50_n": hs["m2_reported_exact_ic50_nM_count"],
                "live_queried_exact_ic50_nM": hs["queried_id_summary"]["exact_ic50_nM_count"],
                "live_queried_total_herg": hs["queried_id_summary"]["total_records"],
                "live_all_linked_exact_ic50_nM": hs["all_linked_forms_summary"]["exact_ic50_nM_count"],
                "live_all_linked_total_herg": hs["all_linked_forms_summary"]["total_records"],
            }
            if hs["queried_id_summary"]["exact_ic50_nM_count"] != hs["m2_reported_exact_ic50_nM_count"]:
                hard_fail = True
                issues.extend(hs["discrepancies_vs_m2"])
            elif hs["discrepancies_vs_m2"]:
                issues.extend(hs["discrepancies_vs_m2"])

        elif sid == "S49":
            pae_urls = [
                f"https://alphafold.ebi.ac.uk/files/{acc}-predicted_aligned_error_v6.json"
                for acc in ("AF-P00519-F1", "AF-P35968-F1", "AF-Q12809-F1")
            ]
            pae_res = []
            for pu in pae_urls:
                pr = verify_url(pu, use_head=True)
                pae_res.append({k: v for k, v in pr.items() if k != "json"})
                if not pr["ok"]:
                    unverified = pr["status_code"] in (403, 429, None)
                    hard_fail = not unverified
                    issues.append(f"PAE HEAD failed for {pu}: HTTP {pr['status_code']}")
            ev["pae_checks"] = pae_res

        if hard_fail:
            status = "FAIL"
        elif unverified:
            status = "NOT VERIFIED"
        else:
            status = "PASS"

        sr_results.append(
            {
                "source_id": sid,
                "category": row["category"],
                "name": row["name"],
                "supported_claim": claim,
                "status": status,
                "notes": "; ".join(issues) if issues else "Verified live.",
                "evidence": ev,
            }
        )
        print(f"  {sid}: {status}")

    bib_counts = dict(Counter(r["status"] for r in bib_results))
    sr_counts = dict(Counter(r["status"] for r in sr_results))
    checks = [
        check_item(
            "P4B_BIB_TOTAL",
            "phase4b_references_bib",
            f"All {len(bib_results)} entries in references.bib verified live",
            "FAIL" if bib_counts.get("FAIL", 0) else ("NOT VERIFIED" if bib_counts.get("NOT VERIFIED", 0) else "PASS"),
            bib_counts,
            notes="Individual entry details in artifacts/source_claim_audit.json",
        ),
        check_item(
            "P4B_SOURCE_REGISTER_TOTAL",
            "phase4b_source_register",
            f"All {len(sr_results)} entries in docs/source_register.csv verified live",
            "FAIL" if sr_counts.get("FAIL", 0) else ("NOT VERIFIED" if sr_counts.get("NOT VERIFIED", 0) else "PASS"),
            sr_counts,
            notes=f"{len(csv_issues)} CSV formatting issue(s) detected (unquoted commas in URL fields S12-S15). Details in artifacts/source_claim_audit.json",
        ),
    ]
    return {
        "generated_utc": utc_now(),
        "references_bib_summary": bib_counts,
        "references_bib_entries": bib_results,
        "source_register_summary": sr_counts,
        "source_register_csv_issues": csv_issues,
        "source_register_entries": sr_results,
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# PHASE 5A: Independent exact permutation Spearman rho & Kendall tau-b
# ---------------------------------------------------------------------------

def _independent_spearman(rx: np.ndarray, ry: np.ndarray) -> float:
    xc = rx - rx.mean()
    yc = ry - ry.mean()
    denom = float(np.sqrt(np.sum(xc ** 2) * np.sum(yc ** 2)))
    if denom == 0.0:
        return float("nan")
    return float(np.sum(xc * yc) / denom)


def _independent_kendall_tau_b(x: np.ndarray, y: np.ndarray) -> float:
    n = len(x)
    conc = disc = ties_x = ties_y = 0
    for i in range(n):
        for j in range(i + 1, n):
            dx = x[i] - x[j]
            dy = y[i] - y[j]
            if dx == 0 and dy == 0:
                continue
            elif dx == 0:
                ties_x += 1
            elif dy == 0:
                ties_y += 1
            elif dx * dy > 0:
                conc += 1
            else:
                disc += 1
    denom = math.sqrt((conc + disc + ties_x) * (conc + disc + ties_y))
    return (conc - disc) / denom if denom > 0 else float("nan")


def run_phase5a_permutation_audit() -> dict[str, Any]:
    print("[Phase 5A] Running independent exact permutation audit (pure numpy/scipy, no triage_eval)...")
    struct = json.loads((ROOT / "artifacts" / "structural_comparison.json").read_text(encoding="utf-8"))
    triage = json.loads((ROOT / "artifacts" / "triage_rank_shifts.json").read_text(encoding="utf-8"))
    checks: list[dict[str, Any]] = []
    details: dict[str, Any] = {}

    for target in ("ABL1", "KDR"):
        complexes = struct["route_a_kinases"][target]["complexes"]
        drugs = [c["drug"] for c in complexes]
        x_vals = [
            float(np.mean([b["clash_075_pairs"] for b in c["cross_pdb_experimental_baselines"]]))
            for c in complexes
        ]
        y_vals = [float(c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"]) for c in complexes]
        x_arr = np.asarray(x_vals, dtype=float)
        y_arr = np.asarray(y_vals, dtype=float)
        rx = rankdata(x_arr, method="average")
        ry = rankdata(y_arr, method="average")

        sp_obs = _independent_spearman(rx, ry)
        sp_scipy = float(spearmanr(x_arr, y_arr).statistic)
        kt_obs = _independent_kendall_tau_b(x_arr, y_arr)
        kt_scipy = float(kendalltau(x_arr, y_arr, variant="b").statistic)

        sp_ge = 0
        kt_ge = 0
        n_perm = 0
        for perm in itertools.permutations(range(len(x_arr))):
            n_perm += 1
            ry_p = ry[list(perm)]
            y_p = y_arr[list(perm)]
            if abs(_independent_spearman(rx, ry_p)) >= abs(sp_obs) - 1e-12:
                sp_ge += 1
            if abs(_independent_kendall_tau_b(x_arr, y_p)) >= abs(kt_obs) - 1e-12:
                kt_ge += 1

        sp_p = sp_ge / n_perm
        kt_p = kt_ge / n_perm
        delta_r = (ry - rx).tolist()

        rep = triage["route_a_concordance"][target]
        mismatches = []
        if rep["k"] != len(x_arr):
            mismatches.append(f"k: {rep['k']} vs {len(x_arr)}")
        if rep["n_permutations_evaluated"] != n_perm:
            mismatches.append(f"n_perm: {rep['n_permutations_evaluated']} vs {n_perm}")
        if [round(v, 4) for v in rep["ranks_x"]] != [round(float(v), 4) for v in rx]:
            mismatches.append(f"ranks_x: {rep['ranks_x']} vs {rx.tolist()}")
        if [round(v, 4) for v in rep["ranks_y"]] != [round(float(v), 4) for v in ry]:
            mismatches.append(f"ranks_y: {rep['ranks_y']} vs {ry.tolist()}")
        if abs(rep["spearman_rho"] - round(sp_obs, 4)) > 1e-6:
            mismatches.append(f"spearman_rho: {rep['spearman_rho']} vs {round(sp_obs, 4)}")
        if abs(rep["spearman_exact_perm_p_two_sided"] - round(sp_p, 5)) > 1e-6:
            mismatches.append(f"spearman_p: {rep['spearman_exact_perm_p_two_sided']} vs {round(sp_p, 5)}")
        if abs(rep["kendall_tau_b"] - round(kt_obs, 4)) > 1e-6:
            mismatches.append(f"kendall_tau_b: {rep['kendall_tau_b']} vs {round(kt_obs, 4)}")
        if abs(rep["kendall_exact_p_two_sided"] - round(kt_p, 5)) > 1e-6:
            mismatches.append(f"kendall_p: {rep['kendall_exact_p_two_sided']} vs {round(kt_p, 5)}")

        details[target] = {
            "drugs_order": drugs,
            "x_exp_cross_pdb_mean_clash_075": [round(v, 4) for v in x_vals],
            "y_afdb_clash_075": y_vals,
            "ranks_x": rx.tolist(),
            "ranks_y": ry.tolist(),
            "delta_r_y_minus_x": delta_r,
            "spearman_rho_manual": round(sp_obs, 6),
            "spearman_rho_scipy": round(sp_scipy, 6),
            "spearman_exact_perm_p_two_sided": round(sp_p, 6),
            "spearman_extreme_count": sp_ge,
            "kendall_tau_b_manual": round(kt_obs, 6),
            "kendall_tau_b_scipy": round(kt_scipy, 6),
            "kendall_exact_p_two_sided": round(kt_p, 6),
            "kendall_extreme_count": kt_ge,
            "n_permutations_evaluated": n_perm,
            "reported_triage_json": rep,
            "mismatches": mismatches,
            "descriptive_only_note": (
                "KDR has k=2 (2!=2 permutations); minimum possible two-sided exact p-value is 1.0. "
                "No inferential conclusion is permitted for KDR."
                if target == "KDR"
                else "Small-sample exact permutation test (k=6, 6!=720 permutations); structural concordance only, not PV-structural inference."
            ),
        }

        checks.append(
            check_item(
                f"P5A_EXACT_PERM_{target}",
                "phase5a_rank_concordance",
                f"Independent exact permutation reproduction for {target} (k={len(x_arr)}, n_perm={n_perm})",
                "FAIL" if mismatches else "PASS",
                {
                    "spearman_rho": round(sp_obs, 4),
                    "spearman_exact_p": round(sp_p, 5),
                    "kendall_tau_b": round(kt_obs, 4),
                    "kendall_exact_p": round(kt_p, 5),
                    "n_permutations": n_perm,
                    "mismatches": mismatches,
                },
                notes=(
                    "Matches triage_rank_shifts.json exactly; KDR (k=2) stays strictly descriptive (p=1.0)."
                    if target == "KDR" and not mismatches
                    else ("Matches triage_rank_shifts.json exactly." if not mismatches else "; ".join(mismatches))
                ),
            )
        )

    # Check Type I vs Type II stratification & no composite score
    abl1_c = struct["route_a_kinases"]["ABL1"]["complexes"]
    t1 = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"] for c in abl1_c if c["inhibitor_type"] == "Type I"]
    t2 = [c["afdb_transplant_clash_all_heavy"]["s_0.75"]["clash_pairs"] for c in abl1_c if c["inhibitor_type"] == "Type II"]
    t1_mean = float(np.mean(t1))
    t2_mean = float(np.mean(t2))
    strat_rep = triage["route_a_concordance"]["ABL1_type_stratification"]
    strat_ok = (
        strat_rep["type_I_n"] == len(t1)
        and strat_rep["type_II_n"] == len(t2)
        and strat_rep["type_I_mean_clash_075"] == round(t1_mean, 2)
        and strat_rep["type_II_mean_clash_075"] == round(t2_mean, 2)
    )
    details["ABL1_type_stratification"] = {
        "type_I_n": len(t1),
        "type_I_clashes_075": t1,
        "type_I_mean_clash_075": round(t1_mean, 4),
        "type_II_n": len(t2),
        "type_II_clashes_075": t2,
        "type_II_mean_clash_075": round(t2_mean, 4),
        "type_II_to_type_I_mean_ratio": round(t2_mean / t1_mean, 4) if t1_mean > 0 else None,
        "matches_reported": strat_ok,
    }
    checks.append(
        check_item(
            "P5A_NO_COMPOSITE_AND_STRAT",
            "phase5a_rank_concordance",
            "Verify composite_score_created==false and ABL1 Type I/II clash means match",
            "PASS" if (triage.get("composite_score_created") is False and strat_ok) else "FAIL",
            {
                "composite_score_created": triage.get("composite_score_created"),
                "type_I_mean": round(t1_mean, 2),
                "type_II_mean": round(t2_mean, 2),
                "ratio": round(t2_mean / t1_mean, 2),
            },
        )
    )

    return {"details": details, "checks": checks}


# ---------------------------------------------------------------------------
# PHASE 5B: Independent FI-01 through FI-08 reproduction + scope audit
# ---------------------------------------------------------------------------

def _indep_disprop(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    n = a + b + c + d
    e = ((a + b) * (a + c)) / n
    z = float(norm.ppf(0.975))
    zero_cell = min(a, b, c, d) == 0
    if not zero_cell:
        ror = (a * d) / (b * c)
        se_ror = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        ror_lo, ror_hi = math.exp(math.log(ror) - z * se_ror), math.exp(math.log(ror) + z * se_ror)
        r1, r0 = a / (a + b), c / (c + d)
        prr = r1 / r0
        se_prr = math.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))
        prr_lo, prr_hi = math.exp(math.log(prr) - z * se_prr), math.exp(math.log(prr) + z * se_prr)
        ror_ha = None
    else:
        ror = ror_lo = ror_hi = prr = prr_lo = prr_hi = None
        ah, bh, ch, dh = a + 0.5, b + 0.5, c + 0.5, d + 0.5
        ror_ha = (ah * dh) / (bh * ch)
    if (a + b) > 0 and (c + d) > 0 and (a + c) > 0 and (b + d) > 0:
        chi2_v = n * ((a * d - b * c) ** 2) / ((a + b) * (c + d) * (a + c) * (b + d))
        chi2_p = float(chi2.sf(chi2_v, df=1))
    else:
        chi2_v = chi2_p = None
    a_adj, e_adj = a + 0.5, e + 0.5
    ic = math.log2(a_adj / e_adj)
    ic025 = ic - 3.3 * (a_adj ** -0.5) - 2.0 * (a_adj ** -1.5)
    ic975 = ic + 2.4 * (a_adj ** -0.5) - 0.5 * (a_adj ** -1.5)
    ic025_gamma = math.log2(float(gamma.ppf(0.025, a=a_adj, scale=1.0 / e_adj)))
    return {
        "a": a, "b": b, "c": c, "d": d, "n_total": n, "expected": e,
        "zero_cell": zero_cell, "sparse_cell": min(a, b, c, d) < 5,
        "ror": ror, "ror_ci_low": ror_lo, "ror_ci_high": ror_hi, "ror_ha": ror_ha,
        "prr": prr, "prr_ci_low": prr_lo, "prr_ci_high": prr_hi,
        "chi2_pearson": chi2_v, "chi2_p_value": chi2_p,
        "ic": ic, "ic025": ic025, "ic975": ic975, "ic025_gamma_exact": ic025_gamma,
    }


def _indep_kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    mc = mobile.mean(axis=0)
    tc = target.mean(axis=0)
    H = (mobile - mc).T @ (target - tc)
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    t = tc - R @ mc
    aligned = (R @ mobile.T).T + t
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return R, t, rmsd


def run_phase5b_fault_injection_audit() -> dict[str, Any]:
    print("[Phase 5B] Independently reproducing FI-01 through FI-08...")
    from pv_pipeline.stats import ContingencyTableError, compute_disproportionality
    from structural_layer import StructuralRoutingError, assert_klifs_eligible
    from structural_layer.route_a_kinases import count_bondi_clashes
    from verification_harness.integrity import IntegrityError, sha256_file, verify_sha256

    reported = json.loads((ROOT / "artifacts" / "fault_injection_impact.json").read_text(encoding="utf-8"))
    rep_map = {s["fault_id"]: s for s in reported["scenarios"]}
    scenarios: list[dict[str, Any]] = []
    checks: list[dict[str, Any]] = []

    with tempfile.TemporaryDirectory() as tmpd:
        tp = Path(tmpd)
        # FI-01
        fc = tp / "fi01_clean.bin"
        fc.write_bytes(b"FAERS_SAMPLE_PAYLOAD_V1")
        sha_ok = sha256_file(fc)
        fb = tp / "fi01_tampered.bin"
        fb.write_bytes(b"FAERS_SAMPLE_PAYLOAD_V2")
        det01 = False
        try:
            verify_sha256(fb, sha_ok)
        except IntegrityError:
            det01 = True
        match01 = det01 and rep_map["FI-01"]["mitigated_detected"] is True
        scenarios.append({"fault_id": "FI-01", "reproduced_detected": det01, "guard_type": "direct_production_guard (verify_sha256)", "matches_reported": match01})

        # FI-02 (pure independent math)
        b0 = _indep_disprop(10, 90, 20, 880)
        f2 = _indep_disprop(15, 90, 20, 880)
        u02 = {
            "delta_a": f2["a"] - b0["a"],
            "delta_ror": round(f2["ror"] - b0["ror"], 4),
            "delta_ror_pct": round(100.0 * (f2["ror"] - b0["ror"]) / b0["ror"], 2),
            "delta_ic025": round(f2["ic025"] - b0["ic025"], 4),
        }
        match02 = (u02 == rep_map["FI-02"]["unmitigated_distortion"])
        scenarios.append({
            "fault_id": "FI-02",
            "reproduced_detected": (f2["n_total"] != b0["n_total"]),
            "guard_type": "synthetic_posthoc_count_check (does NOT invoke multi_quarter_pipeline SQL dedup)",
            "reproduced_unmitigated": u02,
            "reported_unmitigated": rep_map["FI-02"]["unmitigated_distortion"],
            "matches_reported": match02,
        })

        # FI-03
        f3 = _indep_disprop(12, 90, 20, 880)
        u03 = {
            "delta_a": f3["a"] - b0["a"],
            "delta_ror": round(f3["ror"] - b0["ror"], 4),
            "delta_ic025": round(f3["ic025"] - b0["ic025"], 4),
        }
        match03 = (u03 == rep_map["FI-03"]["unmitigated_distortion"])
        scenarios.append({
            "fault_id": "FI-03",
            "reproduced_detected": (f3["a"] != b0["a"]),
            "guard_type": "synthetic_posthoc_count_check (does NOT invoke multi_quarter_pipeline DELETE exclusion SQL)",
            "reproduced_unmitigated": u03,
            "reported_unmitigated": rep_map["FI-03"]["unmitigated_distortion"],
            "matches_reported": match03,
        })

        # FI-04
        f4 = _indep_disprop(10, 140, 20, 830)
        u04 = {
            "delta_b": f4["b"] - b0["b"],
            "delta_ror": round(f4["ror"] - b0["ror"], 4),
            "delta_ror_pct": round(100.0 * (f4["ror"] - b0["ror"]) / b0["ror"], 2),
            "delta_ic025": round(f4["ic025"] - b0["ic025"], 4),
        }
        match04 = (u04 == rep_map["FI-04"]["unmitigated_distortion"])
        scenarios.append({
            "fault_id": "FI-04",
            "reproduced_detected": (f4["b"] != b0["b"]),
            "guard_type": "synthetic_posthoc_count_check (does NOT test real-world role_cod misreporting)",
            "reproduced_unmitigated": u04,
            "reported_unmitigated": rep_map["FI-04"]["unmitigated_distortion"],
            "matches_reported": match04,
        })

        # FI-05
        det05 = False
        try:
            assert_klifs_eligible("KCNH2")
        except StructuralRoutingError:
            det05 = True
        match05 = det05 and rep_map["FI-05"]["mitigated_detected"] is True
        scenarios.append({"fault_id": "FI-05", "reproduced_detected": det05, "guard_type": "direct_production_guard (assert_klifs_eligible)", "matches_reported": match05})

        # FI-06
        z_ind = _indep_disprop(0, 70, 0, 421331)
        z_prod = compute_disproportionality(0, 70, 0, 421331)
        det06 = (z_prod.ror is None and z_prod.zero_cell is True and z_prod.ha_applied is True)
        u06 = {"artifactual_ha_ror": round(z_ind["ror_ha"], 2), "noren_ic025": round(z_ind["ic025"], 2)}
        match06 = (
            det06
            and u06["artifactual_ha_ror"] == rep_map["FI-06"]["unmitigated_distortion"]["artifactual_ha_ror"]
            and u06["noren_ic025"] == rep_map["FI-06"]["unmitigated_distortion"]["noren_ic025"]
        )
        scenarios.append({
            "fault_id": "FI-06",
            "reproduced_detected": det06,
            "guard_type": "direct_production_guard (compute_disproportionality zero-cell segregation)",
            "reproduced_unmitigated": u06,
            "reported_unmitigated": rep_map["FI-06"]["unmitigated_distortion"],
            "matches_reported": match06,
        })

        # FI-07
        det07 = False
        try:
            compute_disproportionality(-5, 90, 20, 880)
        except ContingencyTableError:
            det07 = True
        match07 = det07 and rep_map["FI-07"]["mitigated_detected"] is True
        scenarios.append({"fault_id": "FI-07", "reproduced_detected": det07, "guard_type": "direct_production_guard (compute_disproportionality input validation)", "matches_reported": match07})

        # FI-08 (independent Kabsch + clash delta)
        rng = np.random.default_rng(7)
        tgt = rng.normal(scale=5.0, size=(20, 3))
        _, _, rmsd_clean = _indep_kabsch(tgt.copy(), tgt)
        perm = np.arange(20)
        perm[0:10] = perm[0:10][::-1]
        rot_bad, trans_bad, rmsd_bad = _indep_kabsch(tgt[perm], tgt)
        lig_pts = np.array([[0.0, 0.0, 0.0], [1.2, 0.0, 0.0], [2.4, 0.0, 0.0]])
        lig_el = ["C", "N", "C"]
        rec_pts = np.array([[5.0, 0.0, 0.0], [6.2, 0.0, 0.0]])
        rec_el = ["C", "O"]
        cl_clean = count_bondi_clashes(lig_pts, lig_el, rec_pts, rec_el, scale=0.75)
        lig_bad = (rot_bad @ lig_pts.T).T + trans_bad
        cl_bad = count_bondi_clashes(lig_bad, lig_el, rec_pts, rec_el, scale=0.75)
        u08 = {
            "delta_rmsd_A": round(rmsd_bad - rmsd_clean, 3),
            "delta_clash_pairs": cl_bad["clash_pairs"] - cl_clean["clash_pairs"],
        }
        det08 = (rmsd_bad - rmsd_clean) > 2.0
        match08 = (
            det08
            and u08["delta_rmsd_A"] == rep_map["FI-08"]["unmitigated_distortion"]["delta_rmsd_A"]
            and u08["delta_clash_pairs"] == rep_map["FI-08"]["unmitigated_distortion"]["delta_clash_pairs"]
        )
        scenarios.append({
            "fault_id": "FI-08",
            "reproduced_detected": det08,
            "guard_type": "synthetic_threshold_check (RMSD jump > 2.0 A on toy 20-point cloud; does NOT invoke route_a_kinases mmCIF correspondence guard)",
            "reproduced_unmitigated": u08,
            "reported_unmitigated": rep_map["FI-08"]["unmitigated_distortion"],
            "matches_reported": match08,
        })

    for s in scenarios:
        checks.append(
            check_item(
                f"P5B_{s['fault_id']}",
                "phase5b_fault_injection",
                f"Reproduce {s['fault_id']} mitigated and unmitigated behavior",
                "PASS" if s["matches_reported"] else "FAIL",
                s,
                notes=s["guard_type"],
            )
        )

    scope_limitations = [
        "FI-01, FI-05, FI-06, and FI-07 invoke production unit guards directly (verify_sha256, assert_klifs_eligible, compute_disproportionality).",
        "FI-02, FI-03, and FI-04 in tests/test_08_fault_injection.py test synthetic contingency arithmetic and post-hoc count inequality against a known baseline; they do NOT execute end-to-end DuckDB SQL deduplication, cumulative DELETE exclusion, or role_cod parsing inside multi_quarter_pipeline.py.",
        "FI-08 uses a synthetic 20-point random Gaussian cloud and an RMSD jump threshold (>2.0 A), not the real mmCIF residue/atom correspondence path inside route_a_kinases.py.",
        "The synthetic fault benchmark does not establish GxP/21 CFR Part 11 CSV ingestion validation, end-to-end archival chain-of-custody, or resilience to subtle semantic errors.",
        "It does not detect MedDRA coding errors, unmapped drug-name typos/brand synonyms, narrative duplicate cases sharing different caseids, or real-world epidemiological confounding (channelling, Weber effect, stimulated reporting, indication bias).",
        "Reporting 8/8 (recall=1.0, FPR=0.0) applies strictly to the 8 predefined isolated synthetic test cases and must not be generalized as an overall pipeline error-detection probability.",
    ]

    return {
        "reproduced_count": sum(1 for s in scenarios if s["matches_reported"]),
        "total_scenarios": len(scenarios),
        "scenarios": scenarios,
        "benchmark_scope_limitations": scope_limitations,
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# PHASE 5C: Multiple-comparison (BH-FDR & Bonferroni) + Sparse-event audit
# ---------------------------------------------------------------------------

def benjamini_hochberg(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = sorted(range(m), key=lambda i: pvals[i])
    q_sorted = [0.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        i = order[rank_idx]
        rank = rank_idx + 1
        q = min(prev, pvals[i] * m / rank)
        q_sorted[rank_idx] = q
        prev = q
    out = [0.0] * m
    for rank_idx, i in enumerate(order):
        out[i] = out[i] if False else q_sorted[rank_idx]
    return out


def run_phase5c_multiple_comparisons_and_sparsity() -> dict[str, Any]:
    print("[Phase 5C] Auditing 480-row stats, BH-FDR / Bonferroni, and sparse-event limitations...")
    mq = json.loads((ROOT / "artifacts" / "multi_quarter_results.json").read_text(encoding="utf-8"))
    rows = mq["results"]

    # 1. Independently verify every row's statistics from (a, b, c, d)
    stat_mismatches: list[dict[str, Any]] = []
    for r in rows:
        ind = _indep_disprop(r["a"], r["b"], r["c"], r["d"])
        for field in ("n_total", "zero_cell", "sparse_cell"):
            if r[field] != ind[field]:
                stat_mismatches.append({"row": (r["analysis"], r["drug"], r["outcome_key"]), "field": field, "rep": r[field], "ind": ind[field]})
        for field in ("expected_count", "ror", "ror_ci_low", "ror_ci_high", "prr", "chi2_pearson", "chi2_p_value", "ic", "ic025", "ic975", "ic025_gamma_exact"):
            rv = r[field]
            iv = ind[field if field != "expected_count" else "expected"]
            if rv is None and iv is None:
                continue
            if (rv is None) != (iv is None):
                stat_mismatches.append({"row": (r["analysis"], r["drug"], r["outcome_key"]), "field": field, "rep": rv, "ind": iv})
            elif not math.isclose(rv, iv, rel_tol=1e-9, abs_tol=1e-11):
                stat_mismatches.append({"row": (r["analysis"], r["drug"], r["outcome_key"]), "field": field, "rep": rv, "ind": iv})

    # 2. Multiple-comparison families (descriptive only!)
    core_cardiac = ("primary_qt_tdp_broad", "secondary_heart_failure_broad", "secondary_arterial_occlusive_broad")
    all_cardiac = (
        "primary_qt_tdp_broad", "primary_qt_tdp_narrow",
        "secondary_heart_failure_broad", "secondary_heart_failure_narrow",
        "secondary_arterial_occlusive_broad", "secondary_arterial_occlusive_narrow",
    )

    def summarize_family(fam_name: str, fam_rows: list[dict[str, Any]], include_table: bool = False) -> dict[str, Any]:
        valid = [r for r in fam_rows if r["chi2_p_value"] is not None]
        pvals = [float(r["chi2_p_value"]) for r in valid]
        m = len(valid)
        bh_q = benjamini_hochberg(pvals)
        bonf_p = [min(1.0, p * m) for p in pvals]
        items = []
        raw_sig = bh_sig = bonf_sig = 0
        raw_sig_positive = bh_sig_positive = bonf_sig_positive = 0
        dropped_after_bh = []
        dropped_after_bonf = []
        for r, p, q, bp in zip(valid, pvals, bh_q, bonf_p):
            is_pos = (r["ror"] is not None and r["ror"] > 1.0) or (r["ic025"] > 0)
            if p < 0.05:
                raw_sig += 1
                if is_pos:
                    raw_sig_positive += 1
            if q < 0.05:
                bh_sig += 1
                if is_pos:
                    bh_sig_positive += 1
            elif p < 0.05:
                dropped_after_bh.append(f"{r['analysis']}|{r['drug']}|{r['outcome_key']} (p={p:.4g}, q={q:.4g}, ROR={r['ror']})")
            if bp < 0.05:
                bonf_sig += 1
                if is_pos:
                    bonf_sig_positive += 1
            elif p < 0.05:
                dropped_after_bonf.append(f"{r['analysis']}|{r['drug']}|{r['outcome_key']} (p={p:.4g}, bonf={bp:.4g}, ROR={r['ror']})")
            if include_table:
                items.append({
                    "drug": r["drug"],
                    "outcome_key": r["outcome_key"],
                    "a": r["a"],
                    "expected_count": round(r["expected_count"], 2),
                    "sparse_a_lt_5": r["a"] < 5,
                    "expected_lt_5": r["expected_count"] < 5,
                    "ror": round(r["ror"], 4) if r["ror"] is not None else None,
                    "ror_ci_low": round(r["ror_ci_low"], 4) if r["ror_ci_low"] is not None else None,
                    "ror_ci_high": round(r["ror_ci_high"], 4) if r["ror_ci_high"] is not None else None,
                    "ic025": round(r["ic025"], 4),
                    "chi2_pearson": round(r["chi2_pearson"], 4),
                    "p_unadjusted": p,
                    "bh_fdr_q": q,
                    "bonferroni_p": bp,
                    "sig_raw_005": p < 0.05,
                    "sig_bh_fdr_005": q < 0.05,
                    "sig_bonf_005": bp < 0.05,
                })
        out = {
            "family": fam_name,
            "total_rows": len(fam_rows),
            "valid_chi2_tests_m": m,
            "null_chi2_rows": len(fam_rows) - m,
            "raw_p_lt_005_count": raw_sig,
            "raw_p_lt_005_positive_dir": raw_sig_positive,
            "bh_fdr_q_lt_005_count": bh_sig,
            "bh_fdr_q_lt_005_positive_dir": bh_sig_positive,
            "bonferroni_p_lt_005_count": bonf_sig,
            "bonferroni_p_lt_005_positive_dir": bonf_sig_positive,
            "dropped_after_bh_fdr_005": dropped_after_bh,
            "dropped_after_bonferroni_005": dropped_after_bonf,
            "interpretive_note": "Descriptive multiplicity sensitivity only; Pearson chi-square p-values assume large expected counts (E>=5) and independent observations, both violated in sparse/spontaneous data.",
        }
        if include_table:
            items.sort(key=lambda x: (x["outcome_key"], x["drug"]))
            out["tests"] = items
        return out

    ps_full = [r for r in rows if r["analysis"] == "pooled_primary_ps_full_faers"]
    fam_24 = summarize_family(
        "primary_ps_full_faers_8tkis_x_3_broad_cardiac (m=24)",
        [r for r in ps_full if r["outcome_key"] in core_cardiac],
        include_table=True,
    )
    fam_48 = summarize_family(
        "primary_ps_full_faers_8tkis_x_6_all_cardiac (m=48)",
        [r for r in ps_full if r["outcome_key"] in all_cardiac],
    )
    fam_96 = summarize_family(
        "primary_ps_full_faers_8tkis_x_12_all_outcomes (m=96)",
        ps_full,
    )
    fam_480 = summarize_family(
        "full_7_strata_matrix_all_rows (m=480 max)",
        rows,
    )

    # 3. Sparse-event audit
    def sparsity_summary(subset: list[dict[str, Any]]) -> dict[str, Any]:
        zero_a = [r for r in subset if r["a"] == 0]
        sparse_a = [r for r in subset if 0 < r["a"] < 5]
        e_lt_5 = [r for r in subset if r["expected_count"] < 5]
        wide_ci = [
            r for r in subset
            if r["ror_ci_low"] and r["ror_ci_high"] and (r["ror_ci_high"] / r["ror_ci_low"]) > 10.0
        ]
        return {
            "total_rows": len(subset),
            "zero_cell_a_eq_0": len(zero_a),
            "sparse_nonzero_1_to_4": len(sparse_a),
            "total_a_lt_5": len(zero_a) + len(sparse_a),
            "pct_a_lt_5": round(100.0 * (len(zero_a) + len(sparse_a)) / len(subset), 2) if subset else 0.0,
            "expected_count_lt_5": len(e_lt_5),
            "wide_wald_ci_ratio_gt_10": len(wide_ci),
        }

    ps_core = [r for r in ps_full if r["outcome_key"] in core_cardiac]
    ps_core_sparse = [
        {
            "drug": r["drug"],
            "outcome_key": r["outcome_key"],
            "a": r["a"],
            "b": r["b"],
            "expected_count": round(r["expected_count"], 2),
            "ror": round(r["ror"], 4) if r["ror"] is not None else None,
            "ror_ci_low": round(r["ror_ci_low"], 4) if r["ror_ci_low"] is not None else None,
            "ror_ci_high": round(r["ror_ci_high"], 4) if r["ror_ci_high"] is not None else None,
            "ci_width_ratio": round(r["ror_ci_high"] / r["ror_ci_low"], 2) if (r["ror_ci_low"] and r["ror_ci_high"]) else None,
            "ic025": round(r["ic025"], 4),
            "zero_cell": r["zero_cell"],
            "expected_lt_5": r["expected_count"] < 5,
        }
        for r in ps_core
        if r["a"] < 5 or r["expected_count"] < 5 or (r["ror_ci_low"] and r["ror_ci_high"] and r["ror_ci_high"] / r["ror_ci_low"] > 10.0)
    ]

    # Negative control calibration check (primary PS full database)
    neg_ctrls = [r for r in ps_full if r["outcome_domain"] in ("negative_control", "negative_control_exploratory")]
    neg_ic_pos = [
        {"drug": r["drug"], "outcome_key": r["outcome_key"], "a": r["a"], "ror": round(r["ror"], 3) if r["ror"] else None, "ic025": round(r["ic025"], 3)}
        for r in neg_ctrls if r["ic025"] > 0
    ]

    # By-stratum sparsity
    strata_sparsity = {}
    for st in sorted(set(r["analysis"] for r in rows)):
        strata_sparsity[st] = sparsity_summary([r for r in rows if r["analysis"] == st])

    checks = [
        check_item(
            "P5C_RECOMPUTE_480_STATS",
            "phase5c_statistics",
            "Independently recompute ROR, PRR, Pearson chi2, p-value, IC, IC025, IC975, exact Gamma IC025 for all 480 rows",
            "PASS" if not stat_mismatches else "FAIL",
            {"rows_checked": len(rows), "mismatch_count": len(stat_mismatches), "mismatches_sample": stat_mismatches[:10]},
        ),
        check_item(
            "P5C_MULTIPLE_COMPARISONS",
            "phase5c_statistics",
            "Compute descriptive BH-FDR q-values and Bonferroni p-values across 24, 48, 96, and 480-row families",
            "PASS",
            {
                "core_24_raw_sig": fam_24["raw_p_lt_005_count"],
                "core_24_bh_sig": fam_24["bh_fdr_q_lt_005_count"],
                "core_24_bonf_sig": fam_24["bonferroni_p_lt_005_count"],
                "full_480_m": fam_480["valid_chi2_tests_m"],
                "full_480_raw_sig": fam_480["raw_p_lt_005_count"],
                "full_480_bh_sig": fam_480["bh_fdr_q_lt_005_count"],
                "full_480_bonf_sig": fam_480["bonferroni_p_lt_005_count"],
            },
            notes="Multiple-comparison correction does not remove spontaneous reporting bias; reported strictly as descriptive sensitivity.",
        ),
        check_item(
            "P5C_SPARSE_EVENT_AUDIT",
            "phase5c_statistics",
            "Quantify sparse-event cells (a=0, 1<=a<=4, E<5, wide CI ratio>10) across all 480 rows and 24 core cardiac tests",
            "PASS",
            {
                "full_480": sparsity_summary(rows),
                "primary_ps_full_96": sparsity_summary(ps_full),
                "primary_ps_core_24": sparsity_summary(ps_core),
                "negative_controls_ic025_gt_0": neg_ic_pos,
            },
        ),
    ]

    return {
        "stat_recomputation_mismatches": stat_mismatches,
        "multiple_comparisons": {
            "core_cardiac_24": fam_24,
            "all_cardiac_48": fam_48,
            "primary_ps_all_outcomes_96": fam_96,
            "full_matrix_all_strata": fam_480,
        },
        "sparsity": {
            "full_480": sparsity_summary(rows),
            "by_stratum": strata_sparsity,
            "primary_ps_core_24_summary": sparsity_summary(ps_core),
            "primary_ps_core_24_flagged_rows": ps_core_sparse,
            "negative_controls_total": len(neg_ctrls),
            "negative_controls_ic025_gt_0": neg_ic_pos,
        },
        "checks": checks,
    }


def main() -> None:
    session = make_session()
    chembl_audit = run_chembl_herg_audit(session)
    source_audit = run_source_claim_audit(session, chembl_audit)
    phase5a = run_phase5a_permutation_audit()
    phase5b = run_phase5b_fault_injection_audit()
    phase5c = run_phase5c_multiple_comparisons_and_sparsity()

    all_checks = (
        chembl_audit["checks"]
        + source_audit["checks"]
        + phase5a["checks"]
        + phase5b["checks"]
        + phase5c["checks"]
    )
    status_counts = dict(Counter(c["status"] for c in all_checks))

    OUT_SOURCE_AUDIT.write_text(json.dumps(source_audit, indent=2), encoding="utf-8")

    payload = {
        "generated_utc": utc_now(),
        "audit_scope": "Phase 4 (ChEMBL hERG Bioactivity & Source Audit) + Phase 5 (Statistical & Verification Audit)",
        "summary_counts": status_counts,
        "total_checks": len(all_checks),
        "checks": all_checks,
        "phase4a_chembl_herg": {k: v for k, v in chembl_audit.items() if k != "checks"},
        "phase4b_source_audit_summary": {
            "references_bib_summary": source_audit["references_bib_summary"],
            "source_register_summary": source_audit["source_register_summary"],
            "source_register_csv_issues": source_audit["source_register_csv_issues"],
            "artifact_path": "artifacts/source_claim_audit.json",
        },
        "phase5a_rank_concordance": phase5a["details"],
        "phase5b_fault_injection": {k: v for k, v in phase5b.items() if k != "checks"},
        "phase5c_multiple_comparisons_and_sparsity": {k: v for k, v in phase5c.items() if k != "checks"},
    }
    OUT_PHASE45.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("\n=== PHASE 4 & 5 AUDIT COMPLETE ===")
    print(f"Summary counts: {status_counts} (total={len(all_checks)})")
    print(f"Wrote {OUT_SOURCE_AUDIT}")
    print(f"Wrote {OUT_PHASE45}")


if __name__ == "__main__":
    main()
