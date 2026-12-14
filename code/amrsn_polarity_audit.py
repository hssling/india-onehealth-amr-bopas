"""
amrsn_polarity_audit.py — detect and correct polarity-flipped (%susceptible vs %resistant)
reporting in the curated AMRSN long table.

Rule (pre-specified, based on ICMR-AMRSN reporting conventions and Indian AMR literature):
  - Reserve agents (colistin, tigecycline, vancomycin, linezolid, teicoplanin, fosfomycin) are
    overwhelmingly reported as %SUSCEPTIBLE in ICMR-AMRSN annual reports.
  - First-line agents (cephalosporins, carbapenems, fluoroquinolones, aminoglycosides,
    piperacillin-tazobactam) are reported as %RESISTANT.
  - A polarity flip is suspected when the agent is a reserve agent AND the value is in the
    expected susceptibility range (typically 60-100%) for that pathogen.

Correction:
  For reserve-agent rows where median %value > 50%, we relabel as %susceptible and
  compute %resistant = 100 - %value. The full audit trail is written to a CSV so the
  decision is auditable per row.

Outputs:
  reports/amrsn_polarity_audit.csv   per-row audit
  data_processed/amrsn_long_corrected.csv  corrected long table for downstream use
"""
import csv, sys
csv.field_size_limit(10_000_000)
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent.parent
SRC  = ROOT / "data_processed" / "amrsn_long.csv"
AUD  = ROOT / "reports" / "amrsn_polarity_audit.csv"
OUT  = ROOT / "data_processed" / "amrsn_long_corrected.csv"

RESERVE_CLASSES = {"Polymyxins", "Tigecycline", "Glycopeptides", "Linezolid"}

def main():
    rows = list(csv.DictReader(SRC.open(encoding="utf-8")))
    # Per (pathogen, drug_class) compute median to confirm polarity
    by_pc = {}
    for r in rows:
        by_pc.setdefault((r["pathogen_short"], r["drug_class"]), []).append(float(r["pct_resistant"]))
    polarity_decision = {}
    for k, vs in by_pc.items():
        m = median(vs)
        is_reserve = k[1] in RESERVE_CLASSES
        # Decision rule
        if is_reserve and m > 50:
            polarity_decision[k] = "FLIP_S_TO_R"   # column is actually %susceptible
        elif is_reserve and m < 30:
            polarity_decision[k] = "OK_RESISTANCE"  # genuinely low %resistance
        elif not is_reserve and m > 95:
            polarity_decision[k] = "SUSPECT_FIRSTLINE_HIGH"  # unusual; flag but do not flip
        else:
            polarity_decision[k] = "OK"
    # Write per-row audit and corrected long table
    audit_rows = []
    corrected_rows = []
    for r in rows:
        key = (r["pathogen_short"], r["drug_class"])
        decision = polarity_decision[key]
        orig = float(r["pct_resistant"])
        corrected = orig
        if decision == "FLIP_S_TO_R":
            corrected = 100.0 - orig
        audit_rows.append({
            "pathogen": r["pathogen_short"], "drug_class": r["drug_class"],
            "drug": r["drug"], "year": r["year"],
            "value_in_source_column": orig,
            "polarity_decision": decision,
            "corrected_pct_resistant": round(corrected, 2),
            "source_pdf": r["source_pdf"], "source_page": r["source_page"]
        })
        new = dict(r)
        new["pct_resistant"] = round(corrected, 2)
        new["polarity_decision"] = decision
        corrected_rows.append(new)
    with AUD.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(audit_rows[0].keys())); w.writeheader(); w.writerows(audit_rows)
    with OUT.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(corrected_rows[0].keys())); w.writeheader(); w.writerows(corrected_rows)
    # Summary
    from collections import Counter
    summary = Counter((k[0], k[1], v) for k,v in polarity_decision.items())
    print("Polarity decisions per (pathogen, drug-class):")
    for (p, c, d), n in sorted(summary.items()):
        print(f"  {p:15s} {c:25s} -> {d}")
    n_flipped = sum(1 for r in audit_rows if r["polarity_decision"] == "FLIP_S_TO_R")
    print(f"\n[polarity] {n_flipped}/{len(audit_rows)} rows polarity-corrected from S to R")

if __name__ == "__main__":
    main()
