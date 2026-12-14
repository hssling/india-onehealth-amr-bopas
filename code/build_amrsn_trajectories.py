"""
build_amrsn_trajectories.py — fuse ICMR-AMRSN annual CSVs (2017-2024) into a single
long table; compute per-pathogen national-aggregate trajectories for key drug classes;
fit OLS linear slope (pct/yr) with bootstrap 95% CI on residuals.

Output:
  data_processed/amrsn_long.csv        unified row-per-observation
  data_processed/amrsn_trajectories.csv per-pathogen-drug yearly mean + slope + CI
  reports/amrsn_slopes_summary.csv      one row per pathogen with priority drugs
"""
import csv, re, sys, math, random
csv.field_size_limit(10_000_000)
from pathlib import Path
from collections import defaultdict
from statistics import mean

ROOT = Path(__file__).resolve().parent.parent
RAW  = ROOT / "data_raw" / "amrsn"
PROC = ROOT / "data_processed"
REP  = ROOT / "reports"

# Six priority pathogens carried over from OHBL-11-26 + the broader OHB special-issue scope
PATHOGENS = {
    "Escherichia coli": "E. coli",
    "Klebsiella pneumoniae": "K. pneumoniae",
    "Acinetobacter baumannii": "A. baumannii",
    "Pseudomonas aeruginosa": "P. aeruginosa",
    "Staphylococcus aureus": "S. aureus",
    "Enterococcus faecium": "E. faecium",
}
# Drug classes whose trajectories are policy-relevant for One Health action
DRUG_CLASS = {
    r"^(meropenem|imipenem|ertapenem|doripenem)$": "Carbapenems",
    r"^(cefotaxime|ceftriaxone|ceftazidime|cefepime|cefuroxime|cefoxitin)$": "3GC/4GC cephalosporins",
    r"^(colistin|polymyxin\s*b)$": "Polymyxins",
    r"^(vancomycin|teicoplanin)$": "Glycopeptides",
    r"^(amikacin|gentamicin|tobramycin)$": "Aminoglycosides",
    r"^(ciprofloxacin|levofloxacin|moxifloxacin|ofloxacin|norfloxacin)$": "Fluoroquinolones",
    r"^(piperacillin[-/]?tazobactam|piperacillin)$": "Pip-tazo",
    r"^(tigecycline)$": "Tigecycline",
    r"^(linezolid)$": "Linezolid",
}

def classify_drug(drug):
    d = (drug or "").strip().lower()
    for pat, cls in DRUG_CLASS.items():
        if re.match(pat, d):
            return cls
    return None

def parse_year(s):
    if not s: return None
    m = re.match(r"^(\d{4})", str(s).strip())
    return int(m.group(1)) if m else None

def to_float(s):
    try:
        v = float(str(s).strip())
        if 0 <= v <= 100: return v
    except: pass
    return None

def main():
    long_rows = []
    for csv_path in sorted(RAW.glob("amr_*.csv")):
        for r in csv.DictReader(csv_path.open(encoding="utf-8")):
            org = r.get("organism","").strip()
            if org not in PATHOGENS: continue
            yr = parse_year(r.get("year"))
            if not yr or yr < 2017 or yr > 2024: continue
            cls = classify_drug(r.get("antimicrobial",""))
            if not cls: continue
            pct = to_float(r.get("pct_resistant"))
            if pct is None: continue
            long_rows.append({
                "year": yr, "pathogen": org, "pathogen_short": PATHOGENS[org],
                "drug": r.get("antimicrobial","").strip(), "drug_class": cls,
                "pct_resistant": pct, "specimen": r.get("specimen_type","") or "",
                "n_tested": r.get("n_tested","") or "",
                "source_pdf": r.get("source_pdf",""), "source_page": r.get("source_page",""),
                "notes": r.get("notes","")[:200]
            })
    PROC.mkdir(exist_ok=True)
    fns = list(long_rows[0].keys())
    with (PROC/"amrsn_long.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(long_rows)
    print(f"[amrsn] long table: {len(long_rows)} rows -> data_processed/amrsn_long.csv")

    # If polarity-corrected long table exists, OVERWRITE long_rows with corrected values
    corrected = PROC / "amrsn_long_corrected.csv"
    if corrected.exists():
        corr_rows = list(csv.DictReader(corrected.open(encoding="utf-8")))
        # rebuild long_rows from corrected file, preserving numeric type
        long_rows = []
        for r in corr_rows:
            try:
                pct = float(r["pct_resistant"])
            except: continue
            r2 = dict(r); r2["pct_resistant"] = pct
            r2["year"] = int(r["year"]) if str(r["year"]).isdigit() else parse_year(r["year"])
            long_rows.append(r2)
        print(f"[amrsn] using polarity-corrected long table ({len(long_rows)} rows)")

    # Per-pathogen-class yearly means
    grp = defaultdict(list)
    for r in long_rows:
        grp[(r["pathogen_short"], r["drug_class"], r["year"])].append(r["pct_resistant"])
    traj_rows = []
    for (p,c,y), vals in sorted(grp.items()):
        traj_rows.append({"pathogen":p, "drug_class":c, "year":y,
                          "n_obs":len(vals), "mean_pct_resistant":round(mean(vals),2),
                          "min_pct":round(min(vals),2), "max_pct":round(max(vals),2)})
    with (PROC/"amrsn_trajectories.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(traj_rows[0].keys())); w.writeheader(); w.writerows(traj_rows)
    print(f"[amrsn] trajectories: {len(traj_rows)} pathogen-class-year cells")

    # Slope fit per pathogen-class with bootstrap CI on yearly means
    def ols_slope(xs, ys):
        n = len(xs)
        if n < 3: return None
        mx, my = mean(xs), mean(ys)
        num = sum((x-mx)*(y-my) for x,y in zip(xs,ys))
        den = sum((x-mx)**2 for x in xs)
        return num/den if den else None

    def bootstrap_ci(xs, ys, B=2000, seed=42):
        rng = random.Random(seed); n = len(xs); slopes=[]
        for _ in range(B):
            idx = [rng.randrange(n) for _ in range(n)]
            s = ols_slope([xs[i] for i in idx],[ys[i] for i in idx])
            if s is not None: slopes.append(s)
        if not slopes: return (None,None)
        slopes.sort()
        return slopes[int(0.025*len(slopes))], slopes[int(0.975*len(slopes))]

    slope_rows=[]
    grp2 = defaultdict(list)
    for r in traj_rows:
        grp2[(r["pathogen"], r["drug_class"])].append((r["year"], r["mean_pct_resistant"], r["n_obs"]))
    for (p,c), pts in sorted(grp2.items()):
        pts.sort()
        if len(pts) < 4: continue   # need ≥4 years for a defensible slope
        xs=[p_[0] for p_ in pts]; ys=[p_[1] for p_ in pts]
        slope = ols_slope(xs, ys)
        lo, hi = bootstrap_ci(xs, ys)
        if slope is None: continue
        slope_rows.append({"pathogen":p, "drug_class":c, "n_years":len(pts),
                           "year_min":min(xs), "year_max":max(xs),
                           "mean_2017_2024":round(mean(ys),2),
                           "slope_pct_per_year":round(slope,2),
                           "ci95_lo":round(lo,2) if lo is not None else "",
                           "ci95_hi":round(hi,2) if hi is not None else "",
                           "trajectory_label": (
                               "rising"   if (lo is not None and lo > 0) else
                               "declining" if (hi is not None and hi < 0) else
                               "flat/uncertain")})
    REP.mkdir(exist_ok=True)
    with (REP/"amrsn_slopes_summary.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(slope_rows[0].keys())); w.writeheader(); w.writerows(slope_rows)
    print(f"[amrsn] slope summary: {len(slope_rows)} pathogen-class series with ≥4 yrs")
    for r in slope_rows:
        print(f"  {r['pathogen']:18s} {r['drug_class']:25s} "
              f"slope={r['slope_pct_per_year']:+.2f}%/yr CI[{r['ci95_lo']},{r['ci95_hi']}] -> {r['trajectory_label']}")

if __name__ == "__main__":
    main()
