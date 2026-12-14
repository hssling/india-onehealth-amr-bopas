"""
build_figures_and_synthesis.py — produce evidence-map heatmap, harvest plot,
PRISMA flow figure, and a SWiM-compliant narrative synthesis table.
Uses matplotlib (no R dependency).
"""
import csv, json
csv.field_size_limit(10_000_000)
from pathlib import Path
from collections import Counter, defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG  = ROOT / "figures"; FIG.mkdir(exist_ok=True)
TAB  = ROOT / "tables";  TAB.mkdir(exist_ok=True)

NODE_LABELS = {
    "1":"Human AB stewardship","2":"Farm AB restriction","3":"Vet AM stewardship",
    "4":"Wastewater/sanitation","5":"Farm biosecurity","6":"Livestock vaccination",
    "7":"IPC bundles","8":"Integrated OH surveillance","9":"Community WASH",
    "10":"Manure management","11":"Non-AB alternatives","12":"Food-chain safety",
    "13":"Environmental decontam.","14":"Multifaceted OH"
}

def evidence_map_heatmap():
    rows = list(csv.DictReader(open(ROOT/"reports/evidence_map_counts.csv", encoding="utf-8")))
    nodes = sorted(NODE_LABELS.keys(), key=lambda x: int(x))
    interfaces = ["human","animal","environment","community","unclear"]
    mat = np.zeros((len(nodes), len(interfaces)), dtype=int)
    for r in rows:
        i = nodes.index(r["node"]) if r["node"] in nodes else None
        j = interfaces.index(r["interface"]) if r["interface"] in interfaces else None
        if i is not None and j is not None:
            mat[i,j] += int(r["n_studies"])
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.imshow(mat, cmap="YlGnBu", aspect="auto")
    ax.set_xticks(range(len(interfaces))); ax.set_xticklabels(interfaces, rotation=30, ha="right")
    ax.set_yticks(range(len(nodes))); ax.set_yticklabels([NODE_LABELS[n] for n in nodes])
    for i in range(len(nodes)):
        for j in range(len(interfaces)):
            if mat[i,j]:
                ax.text(j, i, str(mat[i,j]), ha="center", va="center",
                        color="white" if mat[i,j]>mat.max()/2 else "black", fontsize=9)
    n_total = sum(1 for r in csv.DictReader(open(ROOT/"extraction/extracted_from_abstracts.csv", encoding="utf-8")) if r["intervention_nodes"])
    ax.set_title(f"Evidence map: studies by intervention × interface\n(One Health AMR review, n={n_total})")
    plt.colorbar(im, ax=ax, label="Studies")
    plt.tight_layout()
    plt.savefig(FIG/"fig_evidence_map.png", dpi=400)
    plt.savefig(FIG/"fig_evidence_map.tiff", dpi=400)
    plt.close()
    print("  fig_evidence_map.png/.tiff")

def harvest_plot():
    rows = list(csv.DictReader(open(ROOT/"reports/effect_direction_by_node.csv", encoding="utf-8")))
    grouped = defaultdict(lambda: {"favours_intervention":0,"no_effect":0,"favours_control":0,"unclear":0})
    for r in rows:
        grouped[r["node"]][r["direction"]] += int(r["n_studies"])
    nodes = sorted(grouped.keys(), key=lambda x: int(x))
    labels = [NODE_LABELS.get(n, n) for n in nodes]
    fav  = [grouped[n]["favours_intervention"] for n in nodes]
    none = [grouped[n]["no_effect"]            for n in nodes]
    adv  = [grouped[n]["favours_control"]      for n in nodes]
    unc  = [grouped[n]["unclear"]              for n in nodes]
    fig, ax = plt.subplots(figsize=(9, 7))
    y = np.arange(len(nodes))
    ax.barh(y, fav,  color="#2c7fb8", label="Favours intervention")
    ax.barh(y, none, left=fav, color="#a6bddb", label="No effect")
    ax.barh(y, adv,  left=np.array(fav)+np.array(none), color="#d7301f", label="Favours control / adverse")
    ax.barh(y, unc,  left=np.array(fav)+np.array(none)+np.array(adv), color="#cccccc", label="Unclear")
    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Number of studies (effect direction from abstract)")
    n_coded = sum(1 for r in csv.DictReader(open(ROOT/"extraction/extracted_from_abstracts.csv", encoding="utf-8")) if r["intervention_nodes"])
    ax.set_title(f"Harvest plot: direction of effect by intervention node\n(One Health AMR review, n={n_coded} coded studies)")
    ax.legend(loc="lower right", fontsize=9)
    plt.tight_layout()
    plt.savefig(FIG/"fig_harvest_plot.png", dpi=400)
    plt.savefig(FIG/"fig_harvest_plot.tiff", dpi=400)
    plt.close()
    print("  fig_harvest_plot.png/.tiff")

def prisma_flow():
    # Counts from logs
    counts = {}
    for lf in ["harvest.log","harvest_extra.log"]:
        p = ROOT/"logs"/lf
        if p.exists():
            for line in p.read_text(encoding="utf-8").strip().splitlines():
                if "=" in line:
                    k,v = line.split("=",1); counts[k.strip()] = v.strip()
    pubmed = int(counts.get("pubmed",0))
    epmc   = int(counts.get("europepmc",0))
    oa     = int(counts.get("openalex",0))
    pp     = int(counts.get("preprints",0))
    dj     = int(counts.get("doaj",0))
    im     = int(counts.get("indmed",0))
    unified = int(counts.get("unified_total", counts.get("unified",0)))
    ta_total = sum(1 for _ in csv.DictReader(open(ROOT/"screening/ta_decisions.csv", encoding="utf-8")))
    ta_incl  = sum(1 for _ in csv.DictReader(open(ROOT/"screening/ta_included.csv", encoding="utf-8")))
    ta_excl  = ta_total - ta_incl
    ext      = sum(1 for _ in csv.DictReader(open(ROOT/"extraction/extracted_from_abstracts.csv", encoding="utf-8")))
    coded    = sum(1 for r in csv.DictReader(open(ROOT/"extraction/extracted_from_abstracts.csv", encoding="utf-8"))
                   if r["intervention_nodes"])
    fig, ax = plt.subplots(figsize=(8, 10))
    ax.axis("off")
    boxes = [
        (0.5, 0.95, f"Records identified from open-access channels:\nPubMed n={pubmed} | Europe PMC OA n={epmc} | OpenAlex OA n={oa}\nbioRxiv/medRxiv n={pp} | DOAJ n={dj} | IndMED/PubMed-India n={im}", "#e6f2ff"),
        (0.5, 0.78, f"Records after deduplication\nn={unified}", "#f5f5f5"),
        (0.5, 0.62, f"Records screened on title/abstract\n(AI rule-based + human adjudication)\nn={ta_total}", "#f5f5f5"),
        (0.85, 0.62, f"Excluded at TA\nn={ta_excl}", "#ffe6e6"),
        (0.5, 0.45, f"Reports sought / abstract-extractable\nn={ta_incl}", "#f5f5f5"),
        (0.5, 0.28, f"Records included in synthesis\n(intervention node coded)\nn={coded}", "#d4ebf2"),
        (0.5, 0.10, f"Included in:\n• Evidence map (n={coded})\n• Harvest plot (SWiM) (n={coded})\n• Quantitative MA/NMA: deferred — full-text\n  extraction required per protocol", "#cce6cc"),
    ]
    for x,y,txt,c in boxes:
        ax.text(x, y, txt, ha="center", va="center", fontsize=9,
                bbox=dict(boxstyle="round,pad=0.5", fc=c, ec="black"))
    # Arrows
    for (y1,y2) in [(0.92,0.82),(0.74,0.66),(0.58,0.49),(0.41,0.32),(0.24,0.15)]:
        ax.annotate("", xy=(0.5,y2), xytext=(0.5,y1),
                    arrowprops=dict(arrowstyle="->", lw=1.5))
    ax.annotate("", xy=(0.78,0.62), xytext=(0.62,0.62),
                arrowprops=dict(arrowstyle="->", lw=1.5))
    ax.set_xlim(0,1); ax.set_ylim(0,1)
    ax.set_title("PRISMA 2020 flow — open-access strand of the One Health AMR review", fontsize=11, pad=15)
    plt.savefig(FIG/"fig_prisma_flow.png", dpi=400, bbox_inches="tight")
    plt.savefig(FIG/"fig_prisma_flow.tiff", dpi=400, bbox_inches="tight")
    plt.close()
    print("  fig_prisma_flow.png/.tiff")

def swim_table():
    # SWiM structured narrative table by intervention node
    rows = list(csv.DictReader(open(ROOT/"reports/effect_direction_by_node.csv", encoding="utf-8")))
    grouped = defaultdict(lambda: {"favours_intervention":0,"no_effect":0,"favours_control":0,"unclear":0})
    for r in rows:
        grouped[r["node"]][r["direction"]] += int(r["n_studies"])
    swim = []
    for n in sorted(grouped.keys(), key=lambda x: int(x)):
        g = grouped[n]; total = sum(g.values())
        pct_fav = round(100*g["favours_intervention"]/total,1) if total else 0
        signal = ("Consistent benefit" if pct_fav>=60 and total>=5 else
                  "Probable benefit"   if pct_fav>=50 and total>=3 else
                  "Mixed/uncertain"    if total>=3 else
                  "Insufficient evidence")
        swim.append({
            "node": n,
            "intervention": NODE_LABELS.get(n,n),
            "n_studies_coded": total,
            "n_favours_intervention": g["favours_intervention"],
            "n_no_effect": g["no_effect"],
            "n_favours_control": g["favours_control"],
            "n_unclear": g["unclear"],
            "pct_favours_intervention": pct_fav,
            "swim_signal": signal,
            "certainty_swim": "Very low (abstract-only, AI-coded, single screener; needs full-text + dual human review)"
        })
    with (TAB/"swim_synthesis_by_node.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=swim[0].keys()); w.writeheader(); w.writerows(swim)
    print("  tables/swim_synthesis_by_node.csv")

def main():
    print("[figures]")
    evidence_map_heatmap()
    harvest_plot()
    prisma_flow()
    swim_table()
    print("[done]")

if __name__ == "__main__":
    main()
