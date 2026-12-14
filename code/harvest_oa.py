"""
harvest_oa.py — query PubMed, Europe PMC, and OpenAlex with the protocol search,
fetch metadata + abstracts, deduplicate, write a unified records.csv.

Run: python code/harvest_oa.py
Outputs:
  data_raw/pubmed_records.csv
  data_raw/europepmc_records.csv
  data_raw/openalex_records.csv
  data_processed/records_unified.csv   (deduplicated by DOI + title/author/year)
"""
from __future__ import annotations
import csv, json, time, re, sys
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen, Request
from urllib.error import HTTPError, URLError

ROOT = Path(__file__).resolve().parent.parent
RAW  = ROOT / "data_raw";       RAW.mkdir(exist_ok=True)
PROC = ROOT / "data_processed"; PROC.mkdir(exist_ok=True)
LOGS = ROOT / "logs";            LOGS.mkdir(exist_ok=True)

UA = "OneHealthAMR-NMA/1.0 (research; contact: none)"

def http_json(url: str, retries: int = 3, sleep: float = 0.4):
    last = None
    for k in range(retries):
        try:
            req = Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except (HTTPError, URLError, TimeoutError) as e:
            last = e
            time.sleep(sleep * (2 ** k))
    raise last

# ---------- PubMed ----------
PUBMED_QUERY = (
    '("antimicrobial resistance" OR "antibiotic resistance") '
    'AND ("One Health" OR livestock OR wastewater OR farm OR poultry OR aquaculture OR community) '
    'AND (stewardship OR biosecurity OR "infection control" OR vaccination OR WASH OR sanitation '
    '     OR "manure management" OR probiotic OR intervention) '
    'AND (randomized OR "cluster randomized" OR "controlled before-after" OR "interrupted time series" '
    '     OR "quasi-experimental" OR "stepped wedge")'
)

def fetch_pubmed(query: str, retmax: int = 500):
    esearch = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
               f"?db=pubmed&term={quote(query)}&retmax={retmax}&retmode=json")
    js = http_json(esearch)
    pmids = js["esearchresult"]["idlist"]
    count = int(js["esearchresult"]["count"])
    print(f"[pubmed] hits={count}; fetching {len(pmids)} summaries+abstracts")
    rows = []
    # ESummary in chunks
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i+100]
        esum = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                f"?db=pubmed&id={','.join(chunk)}&retmode=json")
        sj = http_json(esum); time.sleep(0.34)
        # EFetch abstracts
        efetch = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                  f"?db=pubmed&id={','.join(chunk)}&rettype=abstract&retmode=text")
        try:
            req = Request(efetch, headers={"User-Agent": UA})
            with urlopen(req, timeout=60) as r:
                abstracts_blob = r.read().decode("utf-8", errors="replace")
        except Exception:
            abstracts_blob = ""
        # crude per-PMID abstract split
        ab_map = {}
        for chunk_txt in re.split(r"\n\n(?=\d+\. )", abstracts_blob):
            pmid_match = re.search(r"PMID:\s*(\d+)", chunk_txt)
            if pmid_match:
                ab_map[pmid_match.group(1)] = re.sub(r"\s+", " ", chunk_txt).strip()
        for pmid in chunk:
            d = sj.get("result", {}).get(pmid, {})
            if not d: continue
            doi = ""
            for aid in d.get("articleids", []):
                if aid.get("idtype") == "doi":
                    doi = aid.get("value", "")
            rows.append({
                "source": "pubmed",
                "id": pmid,
                "doi": doi.lower(),
                "title": d.get("title", ""),
                "authors": "; ".join(a.get("name","") for a in d.get("authors", [])),
                "journal": d.get("fulljournalname", "") or d.get("source",""),
                "year": (d.get("pubdate","") or "")[:4],
                "abstract": ab_map.get(pmid, ""),
                "is_oa": "",
                "oa_url": "",
            })
        time.sleep(0.34)
    return rows

# ---------- Europe PMC (OA only) ----------
def fetch_europepmc(query: str, max_pages: int = 5, page_size: int = 100):
    base = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    rows = []
    cursor = "*"
    for _ in range(max_pages):
        url = (f"{base}?query={quote(query + ' AND OPEN_ACCESS:Y')}"
               f"&format=json&pageSize={page_size}&cursorMark={quote(cursor)}")
        js = http_json(url); time.sleep(0.3)
        results = js.get("resultList", {}).get("result", [])
        if not results: break
        for r in results:
            rows.append({
                "source": "europepmc",
                "id": r.get("id",""),
                "doi": (r.get("doi","") or "").lower(),
                "title": r.get("title",""),
                "authors": r.get("authorString",""),
                "journal": r.get("journalTitle",""),
                "year": r.get("pubYear",""),
                "abstract": r.get("abstractText",""),
                "is_oa": r.get("isOpenAccess",""),
                "oa_url": ("https://europepmc.org/article/MED/" + r.get("id","")) if r.get("source")=="MED" else "",
            })
        cursor = js.get("nextCursorMark","")
        if not cursor: break
    print(f"[europepmc] fetched {len(rows)} OA records")
    return rows

# ---------- OpenAlex (OA only) ----------
def fetch_openalex(search: str, max_pages: int = 5, per_page: int = 200):
    base = "https://api.openalex.org/works"
    rows = []
    cursor = "*"
    for _ in range(max_pages):
        url = (f"{base}?search={quote(search)}"
               f"&filter=is_oa:true,type:article,from_publication_date:2010-01-01"
               f"&per-page={per_page}&cursor={quote(cursor)}")
        try:
            js = http_json(url)
        except Exception as e:
            print(f"[openalex] error: {e}"); break
        time.sleep(0.3)
        results = js.get("results", [])
        if not results: break
        for r in results:
            oa = r.get("open_access", {}) or {}
            host = r.get("primary_location",{}).get("source",{}) or {}
            rows.append({
                "source": "openalex",
                "id": r.get("id","").replace("https://openalex.org/",""),
                "doi": (r.get("doi","") or "").lower().replace("https://doi.org/",""),
                "title": r.get("title","") or "",
                "authors": "; ".join((a.get("author",{}) or {}).get("display_name","")
                                     for a in (r.get("authorships",[]) or [])),
                "journal": host.get("display_name","") or "",
                "year": str(r.get("publication_year","")),
                "abstract": _reconstruct_oa_abstract(r.get("abstract_inverted_index") or {}),
                "is_oa": "Y" if oa.get("is_oa") else "",
                "oa_url": oa.get("oa_url","") or "",
            })
        cursor = (js.get("meta",{}) or {}).get("next_cursor","")
        if not cursor: break
    print(f"[openalex] fetched {len(rows)} OA records")
    return rows

def _reconstruct_oa_abstract(inv: dict) -> str:
    if not inv: return ""
    pairs = []
    for word, positions in inv.items():
        for p in positions:
            pairs.append((p, word))
    pairs.sort()
    return " ".join(w for _, w in pairs)

def write_csv(rows, path: Path, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows: w.writerow({k: r.get(k,"") for k in fieldnames})
    print(f"  wrote {len(rows)} -> {path.relative_to(ROOT)}")

def main():
    fieldnames = ["source","id","doi","title","authors","journal","year","abstract","is_oa","oa_url"]
    pm = fetch_pubmed(PUBMED_QUERY, retmax=500)
    write_csv(pm, RAW / "pubmed_records.csv", fieldnames)

    ep = fetch_europepmc(
        '("antimicrobial resistance" OR "antibiotic resistance") '
        'AND ("One Health" OR livestock OR wastewater OR farm) '
        'AND (stewardship OR biosecurity OR "infection control" OR vaccination OR WASH OR sanitation) '
        'AND (randomized OR "interrupted time series" OR "cluster randomized" OR "controlled before-after")',
        max_pages=5
    )
    write_csv(ep, RAW / "europepmc_records.csv", fieldnames)

    oa = fetch_openalex(
        '"antimicrobial resistance" "one health" intervention',
        max_pages=5
    )
    write_csv(oa, RAW / "openalex_records.csv", fieldnames)

    # Unify + dedupe
    all_rows = pm + ep + oa
    by_doi: dict[str, dict] = {}
    no_doi: list[dict] = []
    for r in all_rows:
        d = (r.get("doi") or "").strip().lower()
        d = re.sub(r"^https?://doi.org/","", d)
        if d:
            # prefer record with longest abstract
            if d not in by_doi or len(r.get("abstract","")) > len(by_doi[d].get("abstract","")):
                by_doi[d] = r
        else:
            no_doi.append(r)
    # Title-based dedup for no_doi
    seen_titles = set()
    for r in no_doi:
        key = re.sub(r"\W+","", (r.get("title","") or "").lower())[:120]
        if key and key not in seen_titles:
            seen_titles.add(key)
            by_doi[f"NOTITLE::{key}"] = r
    unified = list(by_doi.values())
    write_csv(unified, PROC / "records_unified.csv",
              fieldnames + ["record_id"])  # record_id added below
    # add record_id
    final = []
    for i, r in enumerate(unified, 1):
        r["record_id"] = f"R{i:06d}"; final.append(r)
    write_csv(final, PROC / "records_unified.csv",
              ["record_id"] + fieldnames)
    with (LOGS / "harvest.log").open("w", encoding="utf-8") as f:
        f.write(f"pubmed={len(pm)}\neuropepmc={len(ep)}\nopenalex={len(oa)}\nunified={len(final)}\n")
    print(f"[harvest] unified deduplicated set: {len(final)} records")

if __name__ == "__main__":
    main()
