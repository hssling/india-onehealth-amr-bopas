"""
harvest_extra.py — widen the OA harvest with bioRxiv, medRxiv, DOAJ, and IndMED-via-PubMed.
Appends to data_raw/ and re-unifies into data_processed/records_unified.csv.
"""
from __future__ import annotations
import csv, json, time, re, sys
csv.field_size_limit(10_000_000)
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen, Request

ROOT = Path(__file__).resolve().parent.parent
RAW  = ROOT / "data_raw"
PROC = ROOT / "data_processed"
LOGS = ROOT / "logs"
UA = "OneHealthAMR-NMA/1.0"

def http_json(url, retries=3, sleep=0.4):
    last = None
    for k in range(retries):
        try:
            req = Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urlopen(req, timeout=30) as r:
                return json.loads(r.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last = e; time.sleep(sleep*(2**k))
    raise last

# ---------- bioRxiv / medRxiv via Europe PMC PPR source ----------
def fetch_preprints(query: str, max_pages: int = 3, page_size: int = 100):
    base = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
    rows = []; cursor = "*"
    for _ in range(max_pages):
        url = (f"{base}?query={quote(query + ' AND SRC:PPR')}"
               f"&format=json&pageSize={page_size}&cursorMark={quote(cursor)}")
        try:
            js = http_json(url); time.sleep(0.3)
        except Exception as e:
            print(f"  [preprints] error: {e}"); break
        results = js.get("resultList", {}).get("result", [])
        if not results: break
        for r in results:
            rows.append({
                "source": "preprint",
                "id": r.get("id",""),
                "doi": (r.get("doi","") or "").lower(),
                "title": r.get("title",""),
                "authors": r.get("authorString",""),
                "journal": r.get("bookOrReportDetails",{}).get("publisher","") or r.get("source","") or "preprint",
                "year": r.get("pubYear",""),
                "abstract": r.get("abstractText",""),
                "is_oa": "Y",
                "oa_url": f"https://europepmc.org/article/PPR/{r.get('id','')}"
            })
        cursor = js.get("nextCursorMark","");
        if not cursor: break
    print(f"[preprints] fetched {len(rows)} records")
    return rows

# ---------- DOAJ ----------
def fetch_doaj(query: str, max_pages: int = 5, page_size: int = 100):
    rows = []
    for page in range(1, max_pages+1):
        url = (f"https://doaj.org/api/search/articles/{quote(query)}"
               f"?page={page}&pageSize={page_size}")
        try:
            js = http_json(url); time.sleep(0.4)
        except Exception as e:
            print(f"  [doaj] error: {e}"); break
        results = js.get("results", [])
        if not results: break
        for r in results:
            bib = r.get("bibjson", {}) or {}
            ids = {i.get("type"): i.get("id") for i in bib.get("identifier",[]) or []}
            rows.append({
                "source": "doaj",
                "id": r.get("id",""),
                "doi": (ids.get("doi","") or "").lower(),
                "title": bib.get("title",""),
                "authors": "; ".join(a.get("name","") for a in bib.get("author",[]) or []),
                "journal": (bib.get("journal",{}) or {}).get("title",""),
                "year": str(bib.get("year","")),
                "abstract": bib.get("abstract","") or "",
                "is_oa": "Y",
                "oa_url": ([l.get("url","") for l in bib.get("link",[]) or [] if l.get("type") in ("fulltext","oa")] or [""])[0]
            })
    print(f"[doaj] fetched {len(rows)} records")
    return rows

# ---------- IndMED via PubMed (use [si] India and journals indexed in IndMED) ----------
def fetch_indmed_via_pubmed(retmax=300):
    # Approximation: India-affiliated AMR intervention literature
    query = ('("antimicrobial resistance" OR "antibiotic resistance") AND India[ad] '
             'AND (stewardship OR biosecurity OR "infection control" OR vaccination '
             'OR WASH OR sanitation OR intervention OR "interrupted time series" OR randomized)')
    esearch = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
               f"?db=pubmed&term={quote(query)}&retmax={retmax}&retmode=json")
    js = http_json(esearch); time.sleep(0.34)
    pmids = js["esearchresult"]["idlist"]
    print(f"[indmed-via-pubmed] hits={js['esearchresult']['count']}, fetching {len(pmids)}")
    rows = []
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i+100]
        esum = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                f"?db=pubmed&id={','.join(chunk)}&retmode=json")
        sj = http_json(esum); time.sleep(0.34)
        efetch = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                  f"?db=pubmed&id={','.join(chunk)}&rettype=abstract&retmode=text")
        try:
            req = Request(efetch, headers={"User-Agent": UA})
            with urlopen(req, timeout=60) as r:
                blob = r.read().decode("utf-8", errors="replace")
        except Exception: blob = ""
        ab_map = {}
        for chunk_txt in re.split(r"\n\n(?=\d+\. )", blob):
            m = re.search(r"PMID:\s*(\d+)", chunk_txt)
            if m: ab_map[m.group(1)] = re.sub(r"\s+"," ", chunk_txt).strip()
        for pmid in chunk:
            d = sj.get("result",{}).get(pmid,{})
            if not d: continue
            doi = ""
            for aid in d.get("articleids",[]):
                if aid.get("idtype")=="doi": doi = aid.get("value","")
            rows.append({
                "source":"indmed_pubmed","id":pmid,"doi":doi.lower(),
                "title":d.get("title",""),
                "authors":"; ".join(a.get("name","") for a in d.get("authors",[])),
                "journal":d.get("fulljournalname","") or d.get("source",""),
                "year":(d.get("pubdate","") or "")[:4],
                "abstract":ab_map.get(pmid,""),
                "is_oa":"","oa_url":""
            })
        time.sleep(0.34)
    print(f"[indmed-via-pubmed] fetched {len(rows)} records")
    return rows

def write_csv(rows, path, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames); w.writeheader()
        for r in rows: w.writerow({k:r.get(k,"") for k in fieldnames})
    print(f"  wrote {len(rows)} -> {path.relative_to(ROOT)}")

def unify_all():
    fns = ["source","id","doi","title","authors","journal","year","abstract","is_oa","oa_url"]
    rows = []
    for f in ["pubmed_records.csv","europepmc_records.csv","openalex_records.csv",
              "preprints_records.csv","doaj_records.csv","indmed_records.csv"]:
        p = RAW / f
        if p.exists():
            rows.extend(list(csv.DictReader(p.open(encoding="utf-8"))))
    by_doi, no_doi = {}, []
    for r in rows:
        d = (r.get("doi") or "").strip().lower()
        d = re.sub(r"^https?://doi.org/","",d)
        if d:
            if d not in by_doi or len(r.get("abstract","")) > len(by_doi[d].get("abstract","")):
                by_doi[d] = r
        else:
            no_doi.append(r)
    seen = set()
    for r in no_doi:
        key = re.sub(r"\W+","", (r.get("title","") or "").lower())[:120]
        if key and key not in seen:
            seen.add(key); by_doi[f"NOTITLE::{key}"] = r
    unified = list(by_doi.values())
    for i,r in enumerate(unified,1): r["record_id"] = f"R{i:06d}"
    write_csv(unified, PROC/"records_unified.csv", ["record_id"]+fns)
    return len(unified)

def main():
    fns = ["source","id","doi","title","authors","journal","year","abstract","is_oa","oa_url"]
    pp = fetch_preprints(
        '("antimicrobial resistance" OR "antibiotic resistance") '
        'AND ("one health" OR livestock OR wastewater OR farm OR stewardship OR biosecurity) '
        'AND (intervention OR randomi* OR controlled)', max_pages=3)
    write_csv(pp, RAW/"preprints_records.csv", fns)

    dj = fetch_doaj(
        '"antimicrobial resistance" AND ("one health" OR livestock OR wastewater) AND intervention',
        max_pages=5)
    write_csv(dj, RAW/"doaj_records.csv", fns)

    im = fetch_indmed_via_pubmed(retmax=300)
    write_csv(im, RAW/"indmed_records.csv", fns)

    n = unify_all()
    with (LOGS/"harvest_extra.log").open("w", encoding="utf-8") as f:
        f.write(f"preprints={len(pp)}\ndoaj={len(dj)}\nindmed={len(im)}\nunified_total={n}\n")
    print(f"[harvest_extra] unified total now: {n}")

if __name__ == "__main__":
    main()
