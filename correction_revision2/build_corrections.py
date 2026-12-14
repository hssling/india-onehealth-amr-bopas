"""Corrections held for possible later use in ohbl_25_26 (One Health Bulletin). READ-ONLY on all
existing project files; writes only into this folder.

Finding (15 November 2026): from 2018-2019 the ICMR-AMRSN annual reports tabulate many pathogens as
"susceptible percentage" for every antimicrobial. The extraction behind the submitted paper stored those
values under pct_resistant, and the polarity audit corrected only reserve agents. This script re-derives
each row with its own source table's convention and recomputes the paper's slopes and BOPAS ranking with
the paper's exact methods, for comparison.

Inputs (read only):
  reports/amrsn_polarity_audit.csv            the 3 985 analysis rows with source value, page and PDF
  reports/amrsn_slopes_summary.csv            the submitted slopes
  reports/priority_score_long.csv             the submitted BOPAS cells (L, M, C)
  report text: D:/research-automation/TB multiomics/AMR_Hotspots_Prediction/outputs/icmr_reports_text/
Outputs (this folder):
  page_conventions.csv        every page used: S, R or ? with the table titles that decided it
  rows_by_table_convention.csv  each row: source value, page convention, value used in paper, re-derived value
  slopes_comparison.csv       32 series: submitted vs re-derived slope, CI and label
  bopas_comparison.csv        all scored cells: submitted vs re-derived score and rank
  narrative_benchmarks.csv    carbapenem resistance stated in the reports vs re-derived vs submitted
Known limits: 16 pages could not be classified (their rows keep the submitted value); some tables were
extracted with drug labels shifted by one row (e.g. 2021 report p.83), which this script cannot repair.
A final correction needs row-level verification against the PDFs.

Usage: python -I corrections_ohbl_25_26_2026-11/build_corrections.py
"""
import csv, math, random, re, sys
from collections import defaultdict
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
import os
TXT = Path(os.environ.get("AMRSN_REPORT_TEXT", "icmr_reports_text"))  # one .txt per ICMR-AMRSN report (pdftotext -layout); see README
TITLE = re.compile(r"^\s*Table\s*[0-9A-Z.]+\s*[:.]?(.*)$", re.I)


# --- the paper's slope method (code/build_amrsn_trajectories.py), reproduced exactly ---
def ols(xs, ys):
    if len(xs) < 3:
        return None
    mx, my = mean(xs), mean(ys)
    den = sum((x - mx) ** 2 for x in xs)
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den if den else None


def boot(xs, ys, B=2000, seed=42):
    rng = random.Random(seed); n = len(xs); s = []
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        v = ols([xs[i] for i in idx], [ys[i] for i in idx])
        if v is not None:
            s.append(v)
    s.sort()
    return s[int(0.025 * len(s))], s[int(0.975 * len(s))]


def fit(pts):
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    s = ols(xs, ys); lo, hi = boot(xs, ys)
    return s, lo, hi, ("rising" if lo > 0 else "declining" if hi < 0 else "flat/uncertain")


def page_conventions():
    out = {}
    for f in TXT.glob("*.txt"):
        page, buf = None, []
        for ln in f.read_text(encoding="utf-8", errors="ignore").splitlines() + ["--- PAGE 99999 ---"]:
            m = re.match(r"--- PAGE (\d+) ---", ln)
            if m:
                if page is not None:
                    t = " | ".join(buf)
                    s, r = bool(re.search(r"susceptib", t, re.I)), bool(re.search(r"resistan", t, re.I))
                    out[(f.stem, page)] = ("S" if s and not r else "R" if r and not s else "?", t)
                page, buf = int(m.group(1)), []
                continue
            tm = TITLE.match(ln)
            if tm:
                buf.append(tm.group(1).strip())
    return out


def write(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)


def main():
    conv = page_conventions()
    audit = list(csv.DictReader(open(PROJ / "reports" / "amrsn_polarity_audit.csv", encoding="utf-8")))
    used_pages, rows_out, series = {}, [], defaultdict(list)
    for r in audit:
        key = (Path(r["source_pdf"]).stem, int(r["source_page"]))
        c, t = conv.get(key, ("?", ""))
        used_pages[key] = (c, t)
        v, old = float(r["value_in_source_column"]), float(r["corrected_pct_resistant"])
        new = 100 - v if c == "S" else v if c == "R" else old
        rows_out.append({"pathogen": r["pathogen"], "drug_class": r["drug_class"], "drug": r["drug"],
                         "year": r["year"], "source_pdf": r["source_pdf"], "source_page": r["source_page"],
                         "page_convention": c, "source_value": v, "value_in_paper": old,
                         "value_by_table_convention": round(new, 2)})
        series[(r["pathogen"], r["drug_class"], int(r["year"]))].append(new)
    write("rows_by_table_convention.csv", rows_out)
    write("page_conventions.csv", [{"report": k[0], "page": k[1], "convention": v[0], "table_titles": v[1]}
                                   for k, v in sorted(used_pages.items())])
    by = defaultdict(list)
    for (p, c, y), v in sorted(series.items()):
        by[(p, c)].append((y, round(mean(v), 2)))
    sub = {(r["pathogen"], r["drug_class"]): r for r in
           csv.DictReader(open(PROJ / "reports" / "amrsn_slopes_summary.csv", encoding="utf-8"))}
    new_fit, comp = {}, []
    for k, r in sorted(sub.items()):
        s, lo, hi, lab = fit(by[k])
        new_fit[k] = (s, lo, hi)
        comp.append({"pathogen": k[0], "drug_class": k[1],
                     "submitted_slope": r["slope_pct_per_year"], "submitted_ci": f"{r['ci95_lo']} to {r['ci95_hi']}",
                     "submitted_label": r["trajectory_label"], "rederived_slope": round(s, 2),
                     "rederived_ci": f"{lo:.2f} to {hi:.2f}", "rederived_label": lab,
                     "label_changes": lab != r["trajectory_label"]})
    write("slopes_comparison.csv", comp)
    cells = list(csv.DictReader(open(PROJ / "reports" / "priority_score_long.csv", encoding="utf-8")))
    def score(c):
        s, lo, hi = new_fit.get((c["pathogen"], c["drug_class"]), (0.0, -1.0, 1.0))
        T = s / max(abs(hi - lo) / 2, 0.5)
        return float(c["evidence_lower_90"]) * max(T, 0) * float(c["mechanistic_coupling_M"]) * \
            math.sqrt(max(float(c["oa_coverage_C"]), 0.01))
    old_rank = {id(c): i for i, c in enumerate(sorted(cells, key=lambda c: -float(c["BOPAS"])), 1)}
    new_sorted = sorted(cells, key=lambda c: -score(c))
    write("bopas_comparison.csv", [{"rederived_rank": i, "submitted_rank": old_rank[id(c)], "node": c["node"],
                                    "intervention": c["intervention"], "pathogen": c["pathogen"],
                                    "drug_class": c["drug_class"], "submitted_BOPAS": c["BOPAS"],
                                    "rederived_BOPAS": round(score(c), 4)} for i, c in enumerate(new_sorted, 1)])
    bench = {2021: 87.5, 2022: 87.8, 2023: 88.0}          # stated in each report's A. baumannii chapter
    old_y = defaultdict(list)
    for r in rows_out:
        if r["pathogen"] == "A. baumannii" and r["drug_class"] == "Carbapenems":
            old_y[int(r["year"])].append(r["value_in_paper"])
    write("narrative_benchmarks.csv", [{"pathogen": "A. baumannii", "drug_class": "Carbapenems", "year": y,
                                        "stated_in_report_pct_resistant": b,
                                        "rederived_mean": round(mean(series[("A. baumannii", "Carbapenems", y)]), 1),
                                        "submitted_mean": round(mean(old_y[y]), 1)} for y, b in bench.items()])
    n_lab = sum(c["label_changes"] for c in comp)
    print(f"rows {len(rows_out)}; pages S/R/? = "
          f"{sum(v[0]=='S' for v in used_pages.values())}/{sum(v[0]=='R' for v in used_pages.values())}/"
          f"{sum(v[0]=='?' for v in used_pages.values())}; rows whose value changes "
          f"{sum(abs(r['value_in_paper'] - r['value_by_table_convention']) > 0.05 for r in rows_out)}; "
          f"labels changing {n_lab} of {len(comp)}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
