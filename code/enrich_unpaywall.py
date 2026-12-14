"""
enrich_unpaywall.py — for every TA-included record with a DOI, query Unpaywall
(api.unpaywall.org) and append best OA PDF/HTML URL + OA status.
Free, no key beyond an email.

Output: extraction/oa_urls_unpaywall.csv  (record_id, doi, is_oa, oa_status,
        best_oa_url, repository_oa_url, journal_oa_url, license)
"""
import csv, json, time, sys
csv.field_size_limit(10_000_000)
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen, Request

ROOT = Path(__file__).resolve().parent.parent
INCL = ROOT / "screening" / "ta_included.csv"
OUT  = ROOT / "extraction" / "oa_urls_unpaywall.csv"
EMAIL = "research@onehealth-amr.local"

def query(doi):
    url = f"https://api.unpaywall.org/v2/{quote(doi)}?email={EMAIL}"
    try:
        req = Request(url, headers={"User-Agent": "OneHealthAMR-NMA/1.0"})
        with urlopen(req, timeout=15) as r:
            return json.loads(r.read().decode("utf-8", errors="replace"))
    except Exception:
        return None

def best(loc):  # location dict
    if not loc: return ("", "")
    return (loc.get("url_for_pdf") or loc.get("url") or "", loc.get("license") or "")

def main():
    rows = list(csv.DictReader(INCL.open(encoding="utf-8")))
    out = []
    n_oa = 0; n_q = 0
    for i, r in enumerate(rows, 1):
        doi = (r.get("doi") or "").strip().lstrip("https://doi.org/").lower()
        if not doi or not doi.startswith("10."):
            out.append({"record_id":r["record_id"],"doi":"","is_oa":"","oa_status":"no_doi",
                        "best_oa_url":"","repository_oa_url":"","journal_oa_url":"","license":""})
            continue
        j = query(doi); n_q += 1
        time.sleep(0.12)  # ~8 req/s
        if not j:
            out.append({"record_id":r["record_id"],"doi":doi,"is_oa":"","oa_status":"query_failed",
                        "best_oa_url":"","repository_oa_url":"","journal_oa_url":"","license":""})
            continue
        is_oa = j.get("is_oa", False)
        if is_oa: n_oa += 1
        best_pdf, best_lic = best(j.get("best_oa_location"))
        repo_url, _ = best(j.get("first_oa_location") if (j.get("first_oa_location") or {}).get("host_type")=="repository"
                           else None)
        jrnl_url, _ = best(next((l for l in (j.get("oa_locations") or [])
                                 if l.get("host_type")=="publisher"), None))
        out.append({
            "record_id": r["record_id"], "doi": doi,
            "is_oa": "Y" if is_oa else "N",
            "oa_status": j.get("oa_status",""),
            "best_oa_url": best_pdf,
            "repository_oa_url": repo_url,
            "journal_oa_url": jrnl_url,
            "license": best_lic
        })
        if i % 25 == 0:
            print(f"  [unpaywall] {i}/{len(rows)} queried; OA so far: {n_oa}")
    fns = list(out[0].keys())
    with OUT.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(out)
    print(f"[unpaywall] {n_q} queries; {n_oa} OA full texts located; -> {OUT.relative_to(ROOT)}")

if __name__ == "__main__":
    main()
