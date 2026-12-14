"""
draft_adjudication.py — produce a drafted screening adjudication file with
AI-recommended decisions and pre-filled rationale, ready for author approval.

Adds:
  - confidence_band (very_high / high / borderline_include / borderline_exclude / very_low)
  - ai_recommendation (recommendation for human to confirm)
  - ai_rationale (1-line justification)
  - agree_A1, agree_A2 (BLANK — authors must mark)
"""
import csv
csv.field_size_limit(10_000_000)
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEC  = ROOT / "screening" / "ta_decisions.csv"
OUT  = ROOT / "screening" / "adjudication_drafted.csv"

rows = list(csv.DictReader(DEC.open(encoding="utf-8")))

def band(r):
    s = (int(r["score_amr"]) + int(r["score_interface"]) +
         int(r["score_intervention"]) + int(r["score_design"]))
    n_dict = sum(1 for k in ("score_amr","score_interface","score_intervention","score_design")
                 if int(r[k]) > 0)
    if r["ta_decision"] == "include":
        if s >= 8 and n_dict == 4: return "very_high"
        if s >= 4 and n_dict == 4: return "high"
        return "borderline_include"
    else:
        if n_dict <= 1: return "very_high"
        if n_dict == 2: return "high"
        return "borderline_exclude"

def rationale(r):
    if r["ta_decision"] == "include":
        return (f"All 4 PICOS dictionaries hit "
                f"(AMR={r['score_amr']}, interface={r['score_interface']}, "
                f"intervention={r['score_intervention']}, design={r['score_design']}); "
                f"abstract-level criteria met. Confirm against full text if borderline.")
    else:
        missing = []
        if int(r["score_amr"]) == 0: missing.append("AMR")
        if int(r["score_interface"]) == 0: missing.append("interface")
        if int(r["score_intervention"]) == 0: missing.append("intervention")
        if int(r["score_design"]) == 0: missing.append("comparative design")
        reason = "; ".join(r["ta_exclusion_reasons"].split("|")) if r["ta_exclusion_reasons"] else ""
        return f"Missing: {', '.join(missing)}. ({reason})" if missing else reason

out = []
for r in rows:
    out.append({
        "record_id": r["record_id"],
        "confidence_band": band(r),
        "ai_recommendation": r["ta_decision"],
        "ai_rationale": rationale(r),
        "score_amr": r["score_amr"], "score_interface": r["score_interface"],
        "score_intervention": r["score_intervention"], "score_design": r["score_design"],
        "title": r["title"], "year": r["year"], "journal": r["journal"], "doi": r["doi"],
        "abstract": r["abstract"][:800],
        "agree_A1": "", "override_reason_A1": "", "initials_A1": "", "date_A1": "",
        "agree_A2": "", "override_reason_A2": "", "initials_A2": "", "date_A2": "",
        "final_decision": "", "arbitration_note": ""
    })

# Sort: borderline first within included, then very_high includes, then borderline excludes
order = {"borderline_include": 0, "high": 1, "very_high": 2,
         "borderline_exclude": 3, "very_low": 4}
out.sort(key=lambda r: (order.get(r["confidence_band"], 9), r["ai_recommendation"] != "include"))

fns = list(out[0].keys())
with OUT.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(out)

from collections import Counter
counts = Counter((r["confidence_band"], r["ai_recommendation"]) for r in out)
print("[adjudication_drafted] band x recommendation counts:")
for (b,d), c in sorted(counts.items()):
    print(f"  {b:25s} -> {d:8s}: {c}")
print(f"  -> screening/adjudication_drafted.csv")
print(f"  HIGHEST-VALUE author review: 'borderline_include' rows first (likely flips on full-text reading)")
