"""
screen_abstracts.py — apply pre-specified inclusion/exclusion rules to harvested abstracts.

This is a transparent, rule-based screen (not a black-box LLM call), so every decision is auditable.
A separate `ai_relevance_score` field is also computed via keyword density for human triage.

INCLUDE if:
  - mentions AMR / resistance / specific resistance term
  - AND mentions a One Health interface keyword
  - AND mentions an intervention keyword
  - AND mentions a comparative study-design keyword
  - AND is NOT a review/protocol/editorial (heuristic from title/journal)

OUTPUTS:
  screening/ta_decisions.csv  (record_id, decision, reasons, score)
  screening/ta_included.csv   (subset eligible for full-text)
"""
import csv, sys, re
csv.field_size_limit(10_000_000)
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC  = ROOT / "data_processed" / "records_unified.csv"
SCRN = ROOT / "screening";  SCRN.mkdir(exist_ok=True)

AMR = re.compile(r"\b(antimicrobial resistance|antibiotic resistan|multidrug resistan|MDR|ESBL|"
                 r"carbapenem|MRSA|VRE|mcr-1|blaNDM|blaCTX-M|blaOXA|blaKPC|vanA|vanB|"
                 r"resistance gene|ARG|resistome|AMR)\b", re.I)
INTERFACE = re.compile(r"\b(one health|farm|livestock|poultry|cattle|swine|pig|aquaculture|fish|"
                       r"slaughterhouse|abattoir|wastewater|sewage|effluent|manure|soil|"
                       r"surface water|river|environment|community|hospital|household)\b", re.I)
INTERVENTION = re.compile(r"\b(stewardship|restrict|growth promot|biosecurity|vaccin|"
                          r"wastewater treatment|sanitation|WASH|hygiene|hand wash|"
                          r"probiotic|prebiotic|phytobiotic|manure management|composting|"
                          r"surveillance|programme|program|policy|regulation|ban|"
                          r"infection control|infection prevention|IPC|bundle|chlorhexidine|"
                          r"decoloni[sz]ation|intervention|trial)\b", re.I)
DESIGN = re.compile(r"\b(randomi[sz]ed|RCT|cluster random|controlled trial|"
                    r"controlled before|before-after|interrupted time series|ITS|"
                    r"quasi-experimental|stepped wedge|step wedge|"
                    r"cohort|comparative)\b", re.I)
EXCLUDE_TYPE = re.compile(r"\b(review|meta-analysis|protocol|editorial|commentary|"
                          r"perspective|opinion|letter to|case report|in vitro only)\b", re.I)

def score(text: str, pat: re.Pattern) -> int:
    return len(pat.findall(text or ""))

def screen_one(rec: dict):
    blob = " ".join([rec.get("title",""), rec.get("abstract","")])
    s_amr   = score(blob, AMR)
    s_iface = score(blob, INTERFACE)
    s_int   = score(blob, INTERVENTION)
    s_des   = score(blob, DESIGN)
    excl_review = bool(EXCLUDE_TYPE.search(rec.get("title","") or ""))
    total = s_amr + s_iface + s_int + s_des
    reasons = []
    if s_amr   == 0: reasons.append("no_AMR_term")
    if s_iface == 0: reasons.append("no_interface_term")
    if s_int   == 0: reasons.append("no_intervention_term")
    if s_des   == 0: reasons.append("no_design_term")
    if excl_review:  reasons.append("title_indicates_review_or_nonprimary")
    decision = "include" if (s_amr and s_iface and s_int and s_des and not excl_review) else "exclude"
    return decision, reasons, {"amr":s_amr,"iface":s_iface,"intervention":s_int,
                               "design":s_des,"total":total,"excl_review":excl_review}

def main():
    rows = list(csv.DictReader(SRC.open(encoding="utf-8")))
    out = []
    for r in rows:
        dec, reasons, sc = screen_one(r)
        out.append({
            "record_id": r["record_id"], "source": r["source"], "id": r["id"], "doi": r["doi"],
            "title": r["title"], "year": r["year"], "journal": r["journal"],
            "is_oa": r.get("is_oa",""), "oa_url": r.get("oa_url",""),
            "abstract": r["abstract"],
            "ta_decision": dec,
            "ta_exclusion_reasons": "|".join(reasons),
            "score_amr": sc["amr"], "score_interface": sc["iface"],
            "score_intervention": sc["intervention"], "score_design": sc["design"],
            "score_total": sc["total"],
            "screener": "AI_rule_based_v1; human adjudication pending"
        })
    fns = list(out[0].keys())
    with (SCRN / "ta_decisions.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(out)
    incl = [r for r in out if r["ta_decision"] == "include"]
    with (SCRN / "ta_included.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(incl)
    print(f"[screen] total={len(out)}  include={len(incl)}  exclude={len(out)-len(incl)}")
    print(f"  -> screening/ta_decisions.csv, screening/ta_included.csv")

if __name__ == "__main__":
    main()
