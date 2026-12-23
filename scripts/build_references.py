"""Build the numbered-free, Author-Year reference list for manuscript/manuscript.md.

1. Parses references.bib (16 verified entries).
2. Fetches the complete author lists live from Crossref by DOI (cached with access date in
   docs/reference_authors.json); entries without DOI use the bib author field.
3. Rewrites the block between <!-- REFERENCES:START --> and <!-- REFERENCES:END --> in the manuscript.
4. Fails closed if an in-text citation has no reference entry, or a reference entry is never cited.
"""

from __future__ import annotations

import json
import re
import sys
import time
from datetime import date
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]
BIB = ROOT / "references.bib"
CACHE = ROOT / "docs" / "reference_authors.json"
MANUSCRIPT = ROOT / "manuscript" / "manuscript.md"
START, END = "<!-- REFERENCES:START -->", "<!-- REFERENCES:END -->"

# bib key -> in-text label as written in the manuscript
LABELS = {
    "Fusaroli2024READUS_Statement": "Fusaroli et al., 2024a",
    "Fusaroli2024READUS_EE": "Fusaroli et al., 2024b",
    "Noren2013Shrinkage": "Norén et al., 2013",
    "Bate1998BCPNN": "Bate et al., 1998",
    "Evans2001PRR": "Evans et al., 2001",
    "Rothman2004ROR": "Rothman et al., 2004",
    "Mozzicato2007SMQ": "Mozzicato, 2007",
    "Kanev2021KLIFS": "Kanev et al., 2021",
    "Varadi2024AFDB": "Varadi et al., 2024",
    "Bohus2026AFDBv6": "Bohuš et al., 2026",
    "Wang2017hERG": "Wang and MacKinnon, 2017",
    "Singh2020TKICardiotox": "Singh et al., 2020",
    "CIOMS2025WGXIV": "CIOMS, 2025",
    "FDA_FAERS_QDE": "FDA, 2026",
    "FDA_DataIntegrity_2018": "FDA, 2018",
    "FDA_GMLP": "FDA, 2021",
}

TEX = {
    "{\\'e}": "é", "{\\`a}": "à", "{\\v{s}}": "š", "\\url{": "", "{\\\"o}": "ö",
}


def untex(s: str) -> str:
    for k, v in TEX.items():
        s = s.replace(k, v)
    s = s.replace("--", "–")
    return s.replace("{", "").replace("}", "").strip()


def parse_bib(text: str) -> list[dict]:
    entries = []
    for m in re.finditer(r"@(\w+)\{([^,]+),(.*?)\n\}", text, re.S):
        fields = {}
        for fm in re.finditer(r"(\w+)\s*=\s*\{(.*?)\},?\s*\n", m.group(3) + "\n", re.S):
            fields[fm.group(1)] = fm.group(2)
        # nested-brace safe re-read for author/title fields
        entries.append({"type": m.group(1), "key": m.group(2).strip(), **fields})
    return entries


def fetch_crossref(doi: str) -> dict:
    last = None
    for attempt in range(4):
        try:
            r = requests.get(
                f"https://api.crossref.org/works/{doi}",
                headers={"User-Agent": "tki-cardiotoxicity-pv/2.1 (reference verification)"},
                timeout=40,
            )
            if r.status_code == 200:
                return r.json()["message"]
            last = f"HTTP {r.status_code}"
        except requests.RequestException as e:
            last = str(e)
        time.sleep(2 ** attempt)
    raise RuntimeError(f"Crossref lookup failed for {doi}: {last}")


def initials(given: str) -> str:
    parts = re.split(r"[\s\-]+", given.strip())
    return "".join(p[0].upper() for p in parts if p and p[0].isalpha())


def load_cache(entries: list[dict]) -> dict:
    cache = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.is_file() else {}
    changed = False
    for e in entries:
        doi = e.get("doi")
        if not doi or e["key"] in cache:
            continue
        msg = fetch_crossref(doi)
        authors = []
        for a in msg.get("author", []):
            if "family" in a:
                authors.append({"family": a["family"], "given": a.get("given", "")})
            elif "name" in a:
                authors.append({"name": a["name"]})
        cache[e["key"]] = {
            "doi": doi,
            "accessed": date.today().isoformat(),
            "source": f"https://api.crossref.org/works/{doi}",
            "crossref_title": (msg.get("title") or [""])[0],
            "crossref_container": (msg.get("container-title") or [""])[0],
            "crossref_volume": msg.get("volume"),
            "crossref_issue": msg.get("issue"),
            "crossref_page": msg.get("page"),
            "crossref_article_number": msg.get("article-number"),
            "authors": authors,
        }
        changed = True
    if changed:
        CACHE.write_text(json.dumps(cache, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return cache


def fmt_authors(e: dict, cache: dict) -> str:
    c = cache.get(e["key"])
    if c and c["authors"]:
        out = []
        for a in c["authors"]:
            out.append(a["name"] if "name" in a else f"{a['family']} {initials(a['given'])}".strip())
        return ", ".join(out)
    return untex(e.get("author", ""))


# Ordered Drug Safety numbered [1]-[16] citation order of first appearance in manuscript.md
ORDERED_KEYS = [
    "Singh2020TKICardiotox",
    "Varadi2024AFDB",
    "Bohus2026AFDBv6",
    "Kanev2021KLIFS",
    "Wang2017hERG",
    "Fusaroli2024READUS_Statement",
    "Fusaroli2024READUS_EE",
    "FDA_FAERS_QDE",
    "Mozzicato2007SMQ",
    "Rothman2004ROR",
    "Evans2001PRR",
    "Bate1998BCPNN",
    "Noren2013Shrinkage",
    "FDA_DataIntegrity_2018",
    "FDA_GMLP",
    "CIOMS2025WGXIV",
]


def fmt_entry(e: dict, cache: dict, idx: int) -> str:
    authors = fmt_authors(e, cache)
    year = e.get("year", "n.d.")
    if e["key"] == "Fusaroli2024READUS_Statement":
        year = "2024a"
    elif e["key"] == "Fusaroli2024READUS_EE":
        year = "2024b"
    title = untex(e.get("title", "")).rstrip(".")
    c = cache.get(e["key"], {})
    parts = [f"{idx}. {authors} ({year}) {title}."]
    if e["type"] == "article":
        vol, iss = e.get("volume"), e.get("number")
        pages = e.get("pages") or c.get("crossref_article_number") or c.get("crossref_page")
        loc = f" {vol}" if vol else ""
        if iss:
            loc += f"({iss})"
        if pages:
            loc += f":{untex(str(pages))}"
        parts.append(f"{untex(e['journal'])}{loc}.")
    elif e["type"] == "report":
        parts.append(f"{untex(e.get('institution', ''))}.")
    else:
        hp = re.sub(r"\\url\{(.*?)\}", r"\1", e.get("howpublished", ""))
        parts.append(f"{untex(hp)}." if hp else "")
        if e.get("note"):
            parts.append(f"{untex(e['note'])}.")
    if e.get("doi"):
        parts.append(f"https://doi.org/{e['doi']}")
    elif e.get("url"):
        parts.append(e["url"])
    return " ".join(p for p in parts if p)


def check_citations(body: str) -> None:
    found: set[int] = set()
    for m in re.finditer(r"\[(\d+(?:\s*,\s*\d+)*)\]", body):
        for part in m.group(1).split(","):
            found.add(int(part.strip()))
    expected = set(range(1, len(ORDERED_KEYS) + 1))
    unknown = sorted(found - expected)
    uncited = sorted(expected - found)
    if unknown or uncited:
        print("CITATION_MISMATCH unknown_in_text=", unknown, "uncited_references=", uncited)
        sys.exit(1)
    print(f"CITATIONS_OK {len(found)} distinct numbered in-text citations map 1-to-1 to {len(expected)} references")


def main() -> None:
    entries = parse_bib(BIB.read_text(encoding="utf-8"))
    assert len(entries) == 16, f"expected 16 bib entries, found {len(entries)}"
    by_key = {e["key"]: e for e in entries}
    assert set(by_key) == set(ORDERED_KEYS), "bib keys differ from ORDERED_KEYS"
    cache = load_cache(entries)
    formatted = [fmt_entry(by_key[k], cache, idx) for idx, k in enumerate(ORDERED_KEYS, start=1)]
    block = "\n\n".join(formatted)
    md = MANUSCRIPT.read_text(encoding="utf-8")
    if START not in md or END not in md:
        print("Reference markers missing in manuscript.md")
        sys.exit(1)
    head, rest = md.split(START, 1)
    _, tail = rest.split(END, 1)
    check_citations(head + tail)
    MANUSCRIPT.write_text(head + START + "\n\n" + block + "\n\n" + END + tail, encoding="utf-8")
    print(f"REFERENCES_WRITTEN {len(formatted)} entries")


if __name__ == "__main__":
    main()
