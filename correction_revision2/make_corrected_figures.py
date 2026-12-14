"""Corrected Figure 2 (slope forest) and Figure 3 (BOPAS heatmap) for ohbl_25_26.

The plotting code is copied from submission_assets_OHB_bopas/REVISION_R1/source/build_figures_R1.py
without change of style, so the corrected figures can replace the submitted ones one for one. Only the
inputs differ: corrected_slopes.csv and corrected_bopas.csv from this folder. The node and target order
of Figure 3 is taken from the submitted reports/priority_score_long.csv so cells sit where they were.
Writes into figures/ in this folder only.
"""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
OUT = HERE / "figures"
OUT.mkdir(exist_ok=True)
GENERA = ("E. coli", "K. pneumoniae", "A. baumannii", "P. aeruginosa", "S. aureus", "E. faecium")


def ital(label: str) -> str:
    for g in GENERA:
        if label.startswith(g):
            gi = g.replace(" ", r"\ ")
            return rf"$\it{{{gi}}}$" + label[len(g):]
    return label


def _save(fig, stem, dpi=600):
    fig.savefig(OUT / f"{stem}.png", dpi=dpi, bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.tiff", dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"wrote figures/{stem}.png + .tiff at {dpi} dpi")


def figure_2_slopes():
    rows = [r for r in csv.DictReader((HERE / "corrected_slopes.csv").open(encoding="utf-8"))
            if r["corrected_slope"] not in ("", None)]
    f = float
    rows.sort(key=lambda r: f(r["corrected_slope"]))
    labels = [ital(f"{r['pathogen']} × {r['drug_class']}") for r in rows]
    slopes = [f(r["corrected_slope"]) for r in rows]
    los = [f(r["corrected_ci_lo"]) for r in rows]
    his = [f(r["corrected_ci_hi"]) for r in rows]
    status = [r["corrected_label"] for r in rows]
    fig, ax = plt.subplots(figsize=(11.0, 11.0), constrained_layout=True)
    y = np.arange(len(rows))
    for yi, s_, lo, hi, s in zip(y, slopes, los, his, status):
        col = "#d62728" if s == "rising" else "#2ca02c" if s == "declining" else "#7f7f7f"
        ax.plot([lo, hi], [yi, yi], color=col, lw=2.0)
        ax.plot([s_], [yi], "o", color=col, ms=6)
    ax.axvline(0, color="black", lw=0.6, ls="--")
    ax.set_yticks(y, labels, fontsize=9)
    ax.set_xlabel("Slope (percentage points of resistance per year), with 95% bootstrap CI", fontsize=10)
    ax.set_title("Figure 2. ICMR-AMRSN pathogen × drug-class trajectory slopes,\n"
                 "polarity-corrected 2017–2024", fontsize=11, weight="bold", pad=10)
    raw_lo, raw_hi = min(los), max(his)
    span = raw_hi - raw_lo
    ax.set_xlim(raw_lo - 0.05 * span, raw_hi + 0.30 * span)
    for yi, s_, lo, hi in zip(y, slopes, los, his):
        ax.text(hi + 0.5, yi, f"  {s_:+.2f} ({lo:+.2f}, {hi:+.2f})", va="center", ha="left", fontsize=7.5)
    handles = [mpatches.Patch(color="#d62728", label="rising (CI excludes 0)"),
               mpatches.Patch(color="#2ca02c", label="declining (CI excludes 0)"),
               mpatches.Patch(color="#7f7f7f", label="flat or uncertain")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=3, fontsize=9, frameon=False)
    _save(fig, "Figure_2_Slope_Forest_corrected")


def figure_3_heatmap():
    order_rows = list(csv.DictReader((PROJ / "reports" / "priority_score_long.csv").open(encoding="utf-8")))
    nodes_order, targets_order = [], []
    for r in order_rows:
        n, t = r["intervention"], f"{r['pathogen']} × {r['drug_class']}"
        if n not in nodes_order:
            nodes_order.append(n)
        if t not in targets_order:
            targets_order.append(t)
    M = np.zeros((len(nodes_order), len(targets_order)))
    for r in csv.DictReader((HERE / "corrected_bopas.csv").open(encoding="utf-8")):
        n, t = r["intervention"], f"{r['pathogen']} × {r['drug_class']}"
        if n in nodes_order and t in targets_order:
            i, j = nodes_order.index(n), targets_order.index(t)
            M[i, j] = max(M[i, j], float(r["corrected_BOPAS"]))
    fig, ax = plt.subplots(figsize=(14.0, 8.5), constrained_layout=True)
    im = ax.imshow(M, cmap="Reds", aspect="auto", vmin=0, vmax=max(M.max(), 1e-6))
    ax.set_xticks(range(len(targets_order)), [ital(t) for t in targets_order],
                  rotation=60, ha="right", rotation_mode="anchor", fontsize=8)
    ax.set_yticks(range(len(nodes_order)), nodes_order, fontsize=9.5)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            if v >= 0.25:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if v > 0.65 else "black")
    cbar = fig.colorbar(im, ax=ax, fraction=0.020, pad=0.02)
    cbar.set_label("BOPAS", fontsize=10); cbar.ax.tick_params(labelsize=9)
    ax.set_title(f"Figure 3. BOPAS heatmap: {len(nodes_order)} intervention nodes × "
                 f"{len(targets_order)} pathogen × drug-class trajectory targets\n"
                 "(white cells: zero mechanistic coupling or non-positive trajectory slope)",
                 fontsize=11, weight="bold", pad=10)
    _save(fig, "Figure_3_BOPAS_Heatmap_corrected", dpi=400)


if __name__ == "__main__":
    figure_2_slopes()
    figure_3_heatmap()
