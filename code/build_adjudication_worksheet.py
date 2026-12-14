"""
build_adjudication_worksheet.py — produce a per-record adjudication worksheet sorted
by ambiguity (borderline records first), with blank agree_A1 / agree_A2 columns and
override_reason columns. Authors fill in by hand.
"""
import csv
csv.field_size_limit(10_000_000)
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEC  = ROOT / "screening" / "ta_decisions.csv"
OUT  = ROOT / "screening" / "adjudication_worksheet.csv"

rows = list(csv.DictReader(DEC.open(encoding="utf-8")))

# "Ambiguity" heuristic: borderline = exactly 3 of 4 PICOS dictionaries hit (most likely flip on closer reading)
def ambiguity(r):
    hits = sum(1 for k in ("score_amr","score_interface","score_intervention","score_design")
               if int(r[k]) > 0)
    # 3 of 4 = most ambiguous; 0 or 4 = least
    return abs(hits - 2)  # smaller is more ambiguous

# Sort: included records first, ambiguous first within each group
rows.sort(key=lambda r: (r["ta_decision"] != "include", ambiguity(r),
                         -int(r.get("score_total", 0))))

fns = [
    "review_order","record_id","ta_decision_AI","ta_exclusion_reasons_AI",
    "score_amr","score_interface","score_intervention","score_design",
    "title","year","journal","doi","oa_url","abstract",
    "agree_A1","override_reason_A1","initials_A1","date_A1",
    "agree_A2","override_reason_A2","initials_A2","date_A2",
    "final_decision","arbitration_note"
]
out = []
for i, r in enumerate(rows, 1):
    out.append({
        "review_order": i,
        "record_id": r["record_id"],
        "ta_decision_AI": r["ta_decision"],
        "ta_exclusion_reasons_AI": r["ta_exclusion_reasons"],
        "score_amr": r["score_amr"], "score_interface": r["score_interface"],
        "score_intervention": r["score_intervention"], "score_design": r["score_design"],
        "title": r["title"], "year": r["year"], "journal": r["journal"], "doi": r["doi"],
        "oa_url": r.get("oa_url",""), "abstract": r["abstract"][:1000],
        "agree_A1":"", "override_reason_A1":"", "initials_A1":"", "date_A1":"",
        "agree_A2":"", "override_reason_A2":"", "initials_A2":"", "date_A2":"",
        "final_decision":"", "arbitration_note":""
    })

with OUT.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(out)

n_incl = sum(1 for r in rows if r["ta_decision"] == "include")
print(f"[adjudication] worksheet written: {len(rows)} rows total")
print(f"  - {n_incl} AI-included (priority for adjudication)")
print(f"  - {len(rows)-n_incl} AI-excluded (spot-check sample recommended)")
print(f"  -> screening/adjudication_worksheet.csv")
