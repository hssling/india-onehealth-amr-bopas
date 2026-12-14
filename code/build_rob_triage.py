"""
build_rob_triage.py — for each included record, assign the appropriate RoB tool
based on the AI-coded study design, and mark whether full-text access is available
(via Unpaywall) so the authors can prioritise RoB efforts.
"""
import csv
csv.field_size_limit(10_000_000)
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXT  = ROOT / "extraction" / "extracted_from_abstracts.csv"
UP   = ROOT / "extraction" / "oa_urls_unpaywall.csv"
OUT  = ROOT / "risk_of_bias" / "rob_triage.csv"
OUT.parent.mkdir(exist_ok=True)

unpaywall = {r["record_id"]: r for r in csv.DictReader(UP.open(encoding="utf-8"))}

TOOL = {
    "RCT": "RoB 2",
    "cRCT": "RoB 2 (cluster extension)",
    "sw-cRCT": "RoB 2 (cluster extension)",
    "qRCT": "ROBINS-I",
    "ITS": "EPOC ITS criteria",
    "CBA": "EPOC CBA criteria",
    "cohort": "ROBINS-I",
    "pre-post": "EPOC CBA criteria",
    "unclear": "Determine from full text"
}

fns = ["record_id","title","year","doi","study_design_AI","rob_tool_suggested",
       "fulltext_available","best_oa_url","oa_status",
       "rob_overall_A1","rob_domains_A1","rob_overall_A2","rob_domains_A2",
       "rob_consensus","rob_notes"]
out = []
for r in csv.DictReader(EXT.open(encoding="utf-8")):
    up = unpaywall.get(r["record_id"], {})
    out.append({
        "record_id": r["record_id"],
        "title": r["title"][:200],
        "year": r["year"], "doi": r["doi"],
        "study_design_AI": r["study_design_guess"],
        "rob_tool_suggested": TOOL.get(r["study_design_guess"], "Determine from full text"),
        "fulltext_available": "Y" if up.get("best_oa_url") else "N",
        "best_oa_url": up.get("best_oa_url",""),
        "oa_status": up.get("oa_status",""),
        "rob_overall_A1":"","rob_domains_A1":"","rob_overall_A2":"","rob_domains_A2":"",
        "rob_consensus":"","rob_notes":""
    })
with OUT.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(out)
have_ft = sum(1 for r in out if r["fulltext_available"] == "Y")
print(f"[rob_triage] {len(out)} records; {have_ft} with OA full text available for RoB")
print(f"  -> risk_of_bias/rob_triage.csv")
