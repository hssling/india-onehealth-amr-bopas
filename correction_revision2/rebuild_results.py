"""Recompute the paper's trajectories and BOPAS from verified_rows.csv (output of verify_rows.py).

Primary: every row, each value read with its own table's convention (verified, realigned, or as
extracted when it could not be found on the page). Sensitivity: verified and realigned rows only.
Methods are the paper's own, reproduced exactly in build_corrections.py (yearly means, OLS, 2 000
bootstrap resamples with seed 42, CI-based labels; BOPAS = L x max(T, 0) x M x sqrt(C)).
READ-ONLY on existing files; writes into this folder:
  corrected_slopes.csv, corrected_bopas.csv, corrected_yearly_means.csv, results_summary.txt
"""
import csv, math, sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
sys.path.insert(0, str(HERE))
from build_corrections import fit                     # the paper's slope method

def yearly(rows):
    g = defaultdict(list)
    for r in rows:
        g[(r["pathogen"], r["drug_class"], int(r["year"]))].append(float(r["corrected_pct_resistant"]))
    by = defaultdict(list)
    for (p, c, y), v in sorted(g.items()):
        by[(p, c)].append((y, round(mean(v), 2), len(v)))
    return by


def main():
    all_rows = list(csv.DictReader(open(HERE / "verified_rows.csv", encoding="utf-8")))
    rows = [r for r in all_rows if r["status"] != "dropped_no_data"]     # drug not tested in that table
    variants = {"primary": rows, "verified_only": [r for r in rows if r["status"] in ("verified", "realigned")]}
    sub = {(r["pathogen"], r["drug_class"]): r for r in
           csv.DictReader(open(PROJ / "reports" / "amrsn_slopes_summary.csv", encoding="utf-8"))}
    fits, out, ym = {}, [], []
    for name, rs in variants.items():
        by = yearly(rs)
        fits[name] = {}
        for k in sorted(sub):
            pts = by.get(k, [])
            if len(pts) < 4:
                fits[name][k] = None
                continue
            s, lo, hi, lab = fit([(y, m) for y, m, _ in pts])
            fits[name][k] = (s, lo, hi, lab, len(pts))
            if name == "primary":
                ym += [{"pathogen": k[0], "drug_class": k[1], "year": y, "mean_pct_resistant": m, "n_rows": n}
                       for y, m, n in pts]
    for k, r in sorted(sub.items()):
        p, v = fits["primary"][k], fits["verified_only"][k]
        out.append({"pathogen": k[0], "drug_class": k[1],
                    "submitted_slope": r["slope_pct_per_year"], "submitted_ci_lo": r["ci95_lo"],
                    "submitted_ci_hi": r["ci95_hi"], "submitted_label": r["trajectory_label"],
                    "corrected_n_years": p[4] if p else "", "corrected_slope": round(p[0], 6) if p else "",
                    "corrected_ci_lo": round(p[1], 6) if p else "", "corrected_ci_hi": round(p[2], 6) if p else "",
                    "corrected_label": p[3] if p else "n/a",
                    "verified_only_slope": round(v[0], 2) if v else "", "verified_only_label": v[3] if v else "n/a",
                    "label_changes": (p[3] if p else "n/a") != r["trajectory_label"]})
    for name, fn in (("corrected_slopes.csv", out), ("corrected_yearly_means.csv", ym)):
        with (HERE / name).open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(fn[0].keys())); w.writeheader(); w.writerows(fn)
    cells = list(csv.DictReader(open(PROJ / "reports" / "priority_score_long.csv", encoding="utf-8")))
    def score(c, variant):
        f = fits[variant].get((c["pathogen"], c["drug_class"]))
        if not f:
            return 0.0, 0.0
        s, lo, hi = f[0], f[1], f[2]
        T = s / max(abs(hi - lo) / 2, 0.5)
        return float(c["evidence_lower_90"]) * max(T, 0) * float(c["mechanistic_coupling_M"]) * \
            math.sqrt(max(float(c["oa_coverage_C"]), 0.01)), max(T, 0)
    old_rank = {id(c): i for i, c in enumerate(sorted(cells, key=lambda c: -float(c["BOPAS"])), 1)}
    ranked = sorted(cells, key=lambda c: -score(c, "primary")[0])
    vrank = {id(c): i for i, c in enumerate(sorted(cells, key=lambda c: -score(c, "verified_only")[0]), 1)}
    bo = []
    for i, c in enumerate(ranked, 1):
        sc, T = score(c, "primary")
        f = fits["primary"].get((c["pathogen"], c["drug_class"]))
        bo.append({"corrected_rank": i, "submitted_rank": old_rank[id(c)], "verified_only_rank": vrank[id(c)],
                   "node": c["node"], "intervention": c["intervention"], "pathogen": c["pathogen"],
                   "drug_class": c["drug_class"], "n_studies_coded": c["n_studies_coded"],
                   "evidence_lower_90": c["evidence_lower_90"], "mechanistic_coupling_M": c["mechanistic_coupling_M"],
                   "oa_coverage_C": c["oa_coverage_C"],
                   "corrected_slope": round(f[0], 2) if f else "", "corrected_label": f[3] if f else "n/a",
                   "corrected_Tpos": round(T, 3), "corrected_BOPAS": round(sc, 6), "submitted_BOPAS": c["BOPAS"]})
    with (HERE / "corrected_bopas.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(bo[0].keys())); w.writeheader(); w.writerows(bo)
    lab_sub = Counter(r["submitted_label"] for r in out)
    lab_new = Counter(r["corrected_label"] for r in out)
    lab_ver = Counter(r["verified_only_label"] for r in out)
    lines = [f"rows: {dict(Counter(r['status'] for r in all_rows))}",
             f"labels submitted {dict(lab_sub)}", f"labels corrected {dict(lab_new)}",
             f"labels verified-only {dict(lab_ver)}", "", "label changes (submitted -> corrected | verified-only):"]
    lines += [f"  {r['pathogen']} {r['drug_class']}: {r['submitted_label']} {r['submitted_slope']} -> "
              f"{r['corrected_label']} {r['corrected_slope']} ({r['corrected_ci_lo']} to {r['corrected_ci_hi']}) | "
              f"{r['verified_only_label']} {r['verified_only_slope']}" for r in out if r["label_changes"]]
    lines += ["", "key series:"]
    for k in [("E. faecium", "Glycopeptides"), ("A. baumannii", "Polymyxins"), ("E. faecium", "Linezolid")]:
        r = next(x for x in out if (x["pathogen"], x["drug_class"]) == k)
        lines.append(f"  {k[0]} {k[1]}: submitted {r['submitted_slope']} ({r['submitted_ci_lo']} to {r['submitted_ci_hi']}) "
                     f"{r['submitted_label']} -> corrected {r['corrected_slope']} ({r['corrected_ci_lo']} to "
                     f"{r['corrected_ci_hi']}) {r['corrected_label']} | verified-only {r['verified_only_slope']} {r['verified_only_label']}")
    lines += ["", "top ten corrected (submitted rank, verified-only rank):"]
    lines += [f"  {b['corrected_rank']:>2}. node {b['node']:>2} {b['intervention']:<26} {b['pathogen']} {b['drug_class']:<16} "
              f"{b['corrected_BOPAS']:.3f} (was #{b['submitted_rank']}, verified-only #{b['verified_only_rank']})" for b in bo[:10]]
    (HERE / "results_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
