"""
build_priority_score.py — fuse two evidence streams into a per-(intervention-node, pathogen-class)
Bayesian One Health Priority-Action Score (BOPAS).

Inputs:
  extraction/extracted_from_abstracts.csv  intervention evidence (n=200 coded studies)
  reports/amrsn_slopes_summary.csv         pathogen-class trajectories with 95% CI

Score construction (transparent, pre-specified):
  Let i = intervention node (1..14)
  Let p = pathogen class signal from AMRSN (carbapenems, polymyxins, glycopeptides, etc.)
  Define:
    E_i  = posterior mean of P(favours intervention | abstract direction), with a
           Beta(1,1) Jeffreys-style prior:  E_i = (k+1) / (n+2),
           where k = #favours_intervention, n = total coded direction tallies for node i.
           Lower 90% credible bound L_i derived analytically from Beta(k+1, n-k+1).
    T_p  = signed slope normalised by its own CI half-width:
           T_p = slope / max(|hi - lo|/2, 0.5)
           positive when resistance is rising (action urgent), negative when declining.
    M_ip = mechanistic coupling weight in {0, 0.5, 1.0}:
           1.0  if node i is a known mechanistic match for pathogen p
                (e.g. IPC bundles -> A. baumannii carbapenems; livestock vaccination -> E. coli AGE)
           0.5  if plausibly coupled (e.g. wastewater -> any Gram-negative)
           0.0  otherwise
    C_i  = OA full-text coverage fraction for node i (interventions with Unpaywall best_oa_url)

  BOPAS_ip = L_i (lower 90% credible bound on benefit) x max(T_p, 0) x M_ip x sqrt(C_i)

The score is intentionally CONSERVATIVE:
  - uses the credible lower bound, not the point estimate, so noisy small-n nodes are penalised
  - sets the trajectory factor to zero for declining/flat signals (no urgency)
  - downweights by feasibility (OA coverage proxy)

Outputs:
  reports/priority_score_long.csv      one row per (node, pathogen-class)
  reports/priority_score_top.csv       top 15 ranked priorities
"""
import csv, math, sys
csv.field_size_limit(10_000_000)
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).resolve().parent.parent
REP  = ROOT / "reports"

NODE_LABELS = {
    "1":"Human AB stewardship","2":"Farm AB restriction","3":"Vet AM stewardship",
    "4":"Wastewater/sanitation","5":"Farm biosecurity","6":"Livestock vaccination",
    "7":"IPC bundles","8":"Integrated OH surveillance","9":"Community WASH",
    "10":"Manure management","11":"Non-AB alternatives","12":"Food-chain safety",
    "13":"Environmental decontamination","14":"Multifaceted OH"
}

# Mechanistic coupling: hand-coded by domain knowledge, one cell per (node, pathogen-class)
# pathogens: E_coli, K_pneumoniae, A_baumannii, P_aeruginosa, S_aureus, E_faecium
# classes: Carbapenems, 3GC/4GC cephalosporins, Polymyxins, Glycopeptides, Aminoglycosides,
#          Fluoroquinolones, Pip-tazo, Tigecycline, Linezolid
# Couplings encoded conservatively (0/0.5/1) from published One Health AMR causal pathways.

COUPLING = {
    # Human AB stewardship -> hospital pathogens & broad-spectrum classes (high coupling)
    "1": {
        ("E. coli","Carbapenems"):1.0, ("E. coli","3GC/4GC cephalosporins"):1.0,
        ("E. coli","Fluoroquinolones"):1.0, ("E. coli","Pip-tazo"):1.0,
        ("K. pneumoniae","Carbapenems"):1.0, ("K. pneumoniae","3GC/4GC cephalosporins"):1.0,
        ("K. pneumoniae","Polymyxins"):1.0, ("K. pneumoniae","Aminoglycosides"):1.0,
        ("A. baumannii","Carbapenems"):1.0, ("A. baumannii","Polymyxins"):1.0,
        ("A. baumannii","Aminoglycosides"):1.0, ("A. baumannii","Pip-tazo"):1.0,
        ("P. aeruginosa","Carbapenems"):1.0, ("P. aeruginosa","Aminoglycosides"):1.0,
        ("P. aeruginosa","Pip-tazo"):1.0, ("P. aeruginosa","Fluoroquinolones"):1.0,
        ("S. aureus","Glycopeptides"):1.0, ("S. aureus","Linezolid"):1.0,
        ("E. faecium","Glycopeptides"):1.0, ("E. faecium","Linezolid"):1.0,
        ("E. faecium","Aminoglycosides"):0.5,
    },
    # IPC bundles -> hospital MDROs (very high coupling)
    "7": {
        ("A. baumannii","Carbapenems"):1.0, ("A. baumannii","Polymyxins"):1.0,
        ("A. baumannii","Aminoglycosides"):1.0, ("A. baumannii","Pip-tazo"):1.0,
        ("K. pneumoniae","Carbapenems"):1.0, ("K. pneumoniae","3GC/4GC cephalosporins"):1.0,
        ("K. pneumoniae","Polymyxins"):1.0,
        ("P. aeruginosa","Carbapenems"):1.0, ("P. aeruginosa","Pip-tazo"):1.0,
        ("S. aureus","Glycopeptides"):1.0,
        ("E. faecium","Glycopeptides"):1.0, ("E. faecium","Linezolid"):1.0,
        ("E. coli","Carbapenems"):0.5, ("E. coli","3GC/4GC cephalosporins"):0.5,
    },
    # Wastewater treatment -> Gram-negative classes broadly (environmental reservoir)
    "4": {
        ("E. coli","Carbapenems"):1.0, ("E. coli","3GC/4GC cephalosporins"):1.0,
        ("E. coli","Polymyxins"):1.0, ("E. coli","Fluoroquinolones"):1.0,
        ("K. pneumoniae","Carbapenems"):1.0, ("K. pneumoniae","3GC/4GC cephalosporins"):1.0,
        ("K. pneumoniae","Polymyxins"):1.0,
        ("A. baumannii","Carbapenems"):0.5, ("A. baumannii","Polymyxins"):0.5,
        ("P. aeruginosa","Carbapenems"):0.5, ("P. aeruginosa","Pip-tazo"):0.5,
    },
    # Farm/livestock AB restriction -> food-animal-driven classes (very high coupling polymyxins, AGE)
    "2": {
        ("E. coli","Polymyxins"):1.0, ("E. coli","3GC/4GC cephalosporins"):1.0,
        ("E. coli","Aminoglycosides"):1.0, ("E. coli","Fluoroquinolones"):1.0,
        ("K. pneumoniae","Polymyxins"):1.0,
        ("S. aureus","Glycopeptides"):0.5,
        ("E. faecium","Glycopeptides"):1.0, ("E. faecium","Aminoglycosides"):1.0,
    },
    # Vet AM stewardship -> same as farm AB restriction but slightly broader
    "3": {
        ("E. coli","Polymyxins"):1.0, ("E. coli","3GC/4GC cephalosporins"):1.0,
        ("E. coli","Aminoglycosides"):1.0, ("E. coli","Fluoroquinolones"):1.0,
        ("K. pneumoniae","Polymyxins"):1.0,
        ("E. faecium","Glycopeptides"):1.0, ("E. faecium","Aminoglycosides"):1.0,
        ("S. aureus","Glycopeptides"):0.5,
    },
    # Farm biosecurity -> food-animal Gram-negatives + S. aureus
    "5": {
        ("E. coli","3GC/4GC cephalosporins"):1.0, ("E. coli","Polymyxins"):0.5,
        ("E. coli","Aminoglycosides"):0.5,
        ("S. aureus","Glycopeptides"):0.5,
        ("E. faecium","Glycopeptides"):0.5,
        ("K. pneumoniae","Polymyxins"):0.5,
    },
    # Livestock vaccination -> mainly E. coli, K. pneumoniae, S. aureus (reduces antibiotic demand)
    "6": {
        ("E. coli","3GC/4GC cephalosporins"):1.0, ("E. coli","Polymyxins"):1.0,
        ("E. coli","Fluoroquinolones"):1.0,
        ("K. pneumoniae","Polymyxins"):0.5,
        ("S. aureus","Glycopeptides"):0.5,
    },
    # Integrated OH surveillance -> detection benefit on all, but mechanistic impact diffuse
    "8": dict( ((p,c),0.5) for p in
               ["E. coli","K. pneumoniae","A. baumannii","P. aeruginosa","S. aureus","E. faecium"]
               for c in ["Carbapenems","3GC/4GC cephalosporins","Polymyxins","Glycopeptides",
                          "Aminoglycosides","Fluoroquinolones","Pip-tazo","Tigecycline","Linezolid"] ),
    # Community WASH -> community-acquired Gram-negatives
    "9": {
        ("E. coli","3GC/4GC cephalosporins"):1.0, ("E. coli","Fluoroquinolones"):1.0,
        ("E. coli","Polymyxins"):0.5,
        ("K. pneumoniae","3GC/4GC cephalosporins"):0.5,
    },
    # Manure mgmt -> environmental Gram-negatives
    "10": {
        ("E. coli","3GC/4GC cephalosporins"):1.0, ("E. coli","Polymyxins"):1.0,
        ("K. pneumoniae","Polymyxins"):0.5,
        ("E. faecium","Glycopeptides"):1.0,
    },
    # Non-AB alternatives -> food-animal pathogens (probiotics/phages reduce abx)
    "11": {
        ("E. coli","3GC/4GC cephalosporins"):1.0, ("E. coli","Polymyxins"):1.0,
        ("E. coli","Fluoroquinolones"):0.5,
        ("E. faecium","Glycopeptides"):0.5,
        ("S. aureus","Glycopeptides"):0.5,
    },
    # Food-chain safety -> primarily E. coli, Salmonella, S. aureus
    "12": {
        ("E. coli","3GC/4GC cephalosporins"):1.0, ("E. coli","Fluoroquinolones"):1.0,
        ("E. coli","Polymyxins"):0.5,
        ("S. aureus","Glycopeptides"):0.5,
        ("E. faecium","Glycopeptides"):0.5,
    },
    # Environmental decontamination -> hospital MDROs (surface route)
    "13": {
        ("A. baumannii","Carbapenems"):1.0, ("A. baumannii","Polymyxins"):0.5,
        ("K. pneumoniae","Carbapenems"):0.5,
        ("E. faecium","Glycopeptides"):1.0,
        ("S. aureus","Glycopeptides"):0.5,
    },
    # Multifaceted OH -> high coupling everywhere (by definition of multifaceted)
    "14": dict( ((p,c),1.0) for p in
               ["E. coli","K. pneumoniae","A. baumannii","P. aeruginosa","S. aureus","E. faecium"]
               for c in ["Carbapenems","3GC/4GC cephalosporins","Polymyxins","Glycopeptides",
                          "Aminoglycosides","Fluoroquinolones","Pip-tazo","Linezolid"] ),
}

def beta_lower_90(k, n):
    """Lower 5% quantile of Beta(k+1, n-k+1). Wilson-style normal approx (fast, adequate)."""
    if n == 0: return 0.0
    p = (k+1)/(n+2)
    se = math.sqrt(p*(1-p)/(n+2))
    z = 1.645
    return max(0.0, p - z*se)

def main():
    # ---- 1. Per-node evidence posteriors from coded studies
    ext = list(csv.DictReader(open(ROOT/"extraction/extracted_from_abstracts.csv", encoding="utf-8")))
    up_index = {r["record_id"]: r for r in csv.DictReader(
        open(ROOT/"extraction/oa_urls_unpaywall.csv", encoding="utf-8"))}
    by_node = defaultdict(lambda: {"k":0, "n":0, "with_oa":0, "total":0})
    for r in ext:
        nodes = [x for x in r["intervention_nodes"].split("|") if x]
        oa_avail = up_index.get(r["record_id"], {}).get("best_oa_url", "")
        for n in nodes:
            d = by_node[n]
            d["total"] += 1
            if oa_avail: d["with_oa"] += 1
            if r["effect_direction_abstract"] != "unclear":
                d["n"] += 1
                if r["effect_direction_abstract"] == "favours_intervention":
                    d["k"] += 1
    posteriors = {}
    for node, d in by_node.items():
        p_post = (d["k"] + 1) / (d["n"] + 2) if d["n"] else 0.0
        L = beta_lower_90(d["k"], d["n"])
        C = d["with_oa"] / d["total"] if d["total"] else 0.0
        posteriors[node] = {
            "k": d["k"], "n_directional": d["n"], "n_total": d["total"],
            "posterior_mean": round(p_post, 3),
            "lower_90_credible": round(L, 3),
            "oa_coverage": round(C, 3)
        }

    # ---- 2. Trajectory urgency T_p from AMRSN slopes
    slopes = list(csv.DictReader(open(ROOT/"reports/amrsn_slopes_summary.csv", encoding="utf-8")))
    trajectory = {}
    for s in slopes:
        if not s["ci95_lo"] or not s["ci95_hi"]: continue
        slope = float(s["slope_pct_per_year"])
        lo, hi = float(s["ci95_lo"]), float(s["ci95_hi"])
        half = max(abs(hi - lo)/2, 0.5)
        T = slope / half
        trajectory[(s["pathogen"], s["drug_class"])] = {
            "slope_pct_per_year": slope, "ci_lo": lo, "ci_hi": hi,
            "T_p": round(T, 3),
            "T_p_positive": round(max(T, 0), 3),
            "label": s["trajectory_label"]
        }

    # ---- 3. Compute BOPAS for every (node, pathogen-class)
    rows = []
    for node, post in posteriors.items():
        coup = COUPLING.get(node, {})
        for (pathogen, drug_class), trj in trajectory.items():
            M = coup.get((pathogen, drug_class), 0.0)
            if M == 0.0: continue
            T_pos = trj["T_p_positive"]
            L = post["lower_90_credible"]
            C = post["oa_coverage"]
            bopas = L * T_pos * M * math.sqrt(max(C, 0.01))
            rows.append({
                "node": node, "intervention": NODE_LABELS.get(node, node),
                "pathogen": pathogen, "drug_class": drug_class,
                "n_studies_coded": post["n_total"],
                "evidence_lower_90": L,
                "evidence_posterior_mean": post["posterior_mean"],
                "amrsn_slope_pct_yr": trj["slope_pct_per_year"],
                "amrsn_ci_lo": trj["ci_lo"], "amrsn_ci_hi": trj["ci_hi"],
                "trajectory_urgency_Tpos": T_pos,
                "trajectory_label": trj["label"],
                "mechanistic_coupling_M": M,
                "oa_coverage_C": C,
                "BOPAS": round(bopas, 4)
            })
    rows.sort(key=lambda r: -r["BOPAS"])
    fns = list(rows[0].keys())
    with (REP/"priority_score_long.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(rows)
    with (REP/"priority_score_top.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader()
        for r in rows[:15]: w.writerow(r)

    nonzero = [r for r in rows if r["BOPAS"] > 0]
    print(f"[BOPAS] {len(rows)} cells computed; {len(nonzero)} with non-zero priority")
    print("Top 10 priorities:")
    for r in rows[:10]:
        print(f"  {r['BOPAS']:.3f}  {r['intervention']:25s} -> {r['pathogen']:15s} {r['drug_class']:25s} "
              f"(L={r['evidence_lower_90']}, slope={r['amrsn_slope_pct_yr']:+.2f}%/yr)")

if __name__ == "__main__":
    main()
