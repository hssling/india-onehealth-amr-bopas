"""
build_ohb_figures_v2.py
=======================

Render the three OHB-BOPAS manuscript figures for the v2 final submission.
- No reference to OHBL-11-26 or any sibling paper.
- 600 dpi PNG output for crisp Word embedding.
- Matching 600 dpi LZW TIFF for production.

Reads from reports/amrsn_slopes_summary.csv and reports/priority_score_long.csv
which are the canonical outputs of the existing pipeline scripts.
"""
from __future__ import annotations
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

ROOT = Path(__file__).resolve().parent.parent
REP  = ROOT / "reports"
FIG  = ROOT / "figures"; FIG.mkdir(exist_ok=True)


def _save(fig: plt.Figure, stem: str, dpi: int = 600) -> None:
    png = FIG / f"{stem}.png"; tif = FIG / f"{stem}.tiff"
    fig.savefig(png, dpi=dpi, bbox_inches="tight")
    fig.savefig(tif, dpi=dpi, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"wrote {png.name} + {tif.name} at {dpi} dpi")


# --------------------------------------------------------------- Figure 1
def figure_1_linkage() -> None:
    fig, ax = plt.subplots(figsize=(9, 6.5), constrained_layout=True)
    ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 10)

    def box(x, y, w, h, label, fc):
        ax.add_patch(mpatches.FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06",
                                             fc=fc, ec="black", lw=1.1))
        ax.text(x + w / 2, y + h / 2, label, ha="center", va="center", fontsize=9.5)

    box(0.3, 8.0, 4.4, 1.6,
        "Stream 1: ICMR-AMRSN national-aggregate\nannual reports, 2017-2024\n9 297 organism-year x antimicrobial rows", "#cce6f5")
    box(5.3, 8.0, 4.4, 1.6,
        "Stream 2: Open-access intervention literature\nPubMed + Europe PMC + OpenAlex\n+ bioRxiv/medRxiv + DOAJ + IndMED\n2 656 unique records", "#cce6cc")

    box(0.3, 5.4, 4.4, 1.8,
        "Pathogen x drug-class slope fits\nOLS + 2 000-replicate bootstrap 95% CI\n32 trajectory series\n4 statistically rising, 5 declining", "#a8d8ea")
    box(5.3, 5.4, 4.4, 1.8,
        "Direction-of-effect coding\n14 a-priori One Health nodes\n200 coded comparative studies\n265/293 OA full texts via Unpaywall", "#a8d8a8")

    box(1.8, 2.6, 6.4, 1.8,
        "Bayesian One Health Priority-Action Score\n  BOPAS = L  x  max(T, 0)  x  M  x  sqrt(C)\nper (intervention node x pathogen-drug-class) cell", "#fce58a")

    box(1.8, 0.3, 6.4, 1.6,
        "Ranked decision-support output for NAP-AMR planners and\nQuadripartite One Health integrated surveillance", "#f8b367")

    # arrows
    arrows = [(2.5, 8.0, 2.5, 7.2), (7.5, 8.0, 7.5, 7.2),
              (2.5, 5.4, 3.5, 4.4), (7.5, 5.4, 6.5, 4.4),
              (5.0, 2.6, 5.0, 1.9)]
    for x0, y0, x1, y1 in arrows:
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="->", lw=1.2, color="black"))

    ax.set_title("Figure 1. Data-linkage architecture of the BOPAS framework",
                 fontsize=11, weight="bold", pad=8)
    _save(fig, "fig_ohb_v2_1_linkage")


# --------------------------------------------------------------- Figure 2
def figure_2_slopes() -> None:
    """Slope forest plot of all 32 trajectory series.

    The CSV uses columns `slope_pct_per_year`, `ci95_lo`, `ci95_hi`,
    `trajectory_label` -- NOT `slope`, `ci_lo`, `ci_hi`, `status`. An earlier
    version of this function silently rendered an empty plot because the keys
    did not match.
    """
    path = REP / "amrsn_slopes_summary.csv"
    if not path.exists():
        print(f"SKIP figure 2: missing {path}"); return

    rows = list(csv.DictReader(path.open(encoding="utf-8")))

    def f(x):
        try: return float(x)
        except (TypeError, ValueError): return 0.0

    # keep all rows that have a numeric slope; sort ascending by slope so the
    # most-declining series sit at the bottom and most-rising at the top
    rows = [r for r in rows if r.get("slope_pct_per_year") not in (None, "")]
    rows.sort(key=lambda r: f(r["slope_pct_per_year"]))

    labels = [f"{r['pathogen']} × {r['drug_class']}" for r in rows]
    slopes = [f(r["slope_pct_per_year"]) for r in rows]
    los    = [f(r["ci95_lo"])             for r in rows]
    his    = [f(r["ci95_hi"])             for r in rows]
    status = [r.get("trajectory_label", "flat/uncertain") for r in rows]

    # Wider canvas so that point estimates (as text labels to the right of
    # each CI bar) and the right-hand colour-coded legend do not overlap
    # any of the 32 forest-plot rows.
    fig, ax = plt.subplots(figsize=(11.0, 11.0), constrained_layout=True)
    y = np.arange(len(rows))
    for yi, slope, lo, hi, s in zip(y, slopes, los, his, status):
        col = ("#d62728" if s == "rising"
               else "#2ca02c" if s == "declining"
               else "#7f7f7f")
        ax.plot([lo, hi], [yi, yi], color=col, lw=2.0)
        ax.plot([slope], [yi], "o", color=col, ms=6)
    ax.axvline(0, color="black", lw=0.6, ls="--")
    ax.set_yticks(y, labels, fontsize=9)
    ax.set_xlabel("Slope (percentage-point change in resistance per year), with 95% bootstrap CI",
                  fontsize=10)
    ax.set_title("Figure 2. ICMR-AMRSN pathogen × drug-class trajectory slopes,\npolarity-corrected 2017–2024",
                 fontsize=11, weight="bold", pad=10)

    # Set x-limits with extra padding on the right so the numeric labels are
    # not clipped, and below zero so the leftmost CI is not flush against
    # the y-axis.
    raw_lo = min(los); raw_hi = max(his)
    span = raw_hi - raw_lo
    xmin = raw_lo - 0.05 * span
    xmax = raw_hi + 0.30 * span   # room for the numeric labels
    ax.set_xlim(xmin, xmax)

    # Annotate each point with its slope (CI low to CI high), right of the bar
    for yi, slope, lo, hi in zip(y, slopes, los, his):
        ax.text(hi + 0.5, yi, f"  {slope:+.2f} ({lo:+.2f}, {hi:+.2f})",
                va="center", ha="left", fontsize=7.5, color="black")

    # Legend BELOW the axes so it never overlaps the data rows
    handles = [mpatches.Patch(color="#d62728", label="rising (CI excludes 0)"),
               mpatches.Patch(color="#2ca02c", label="declining (CI excludes 0)"),
               mpatches.Patch(color="#7f7f7f", label="flat or uncertain")]
    ax.legend(handles=handles, loc="upper center",
              bbox_to_anchor=(0.5, -0.06), ncol=3,
              fontsize=9, frameon=False)
    _save(fig, "fig_ohb_v2_2_slopes")


# --------------------------------------------------------------- Figure 3
def figure_3_heatmap() -> None:
    path = REP / "priority_score_long.csv"
    if not path.exists():
        print(f"SKIP figure 3: missing {path}"); return

    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    nodes_order = []
    for r in rows:
        n = r.get("intervention") or r.get("node_label")
        if n and n not in nodes_order:
            nodes_order.append(n)
    targets_order = []
    for r in rows:
        t = r.get("pathogen_class") or f"{r.get('pathogen','')} × {r.get('drug_class','')}"
        if t and t not in targets_order:
            targets_order.append(t)

    M = np.zeros((len(nodes_order), len(targets_order)))
    for r in rows:
        n = r.get("intervention") or r.get("node_label")
        t = r.get("pathogen_class") or f"{r.get('pathogen','')} × {r.get('drug_class','')}"
        try: v = float(r.get("BOPAS", 0) or r.get("bopas", 0))
        except: v = 0.0
        if n in nodes_order and t in targets_order:
            i = nodes_order.index(n); j = targets_order.index(t)
            M[i, j] = max(M[i, j], v)

    # Tall enough to give each intervention row real vertical space, and wide
    # enough that the 54 pathogen-class column labels at 60-degree rotation
    # do not collide.
    fig, ax = plt.subplots(figsize=(14.0, 8.5), constrained_layout=True)
    im = ax.imshow(M, cmap="Reds", aspect="auto", vmin=0, vmax=max(M.max(), 1e-6))
    ax.set_xticks(range(len(targets_order)), targets_order,
                  rotation=60, ha="right", rotation_mode="anchor", fontsize=8)
    ax.set_yticks(range(len(nodes_order)), nodes_order, fontsize=9.5)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            if v >= 0.25:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                        fontsize=7, color="white" if v > 0.65 else "black")
    cbar = fig.colorbar(im, ax=ax, fraction=0.020, pad=0.02)
    cbar.set_label("BOPAS", fontsize=10)
    cbar.ax.tick_params(labelsize=9)
    ax.set_title("Figure 3. BOPAS heatmap: 14 intervention nodes × 54 pathogen × drug-class targets\n"
                 "(blank cells: zero mechanistic coupling or non-rising trajectory)",
                 fontsize=11, weight="bold", pad=10)
    # 400 dpi (instead of 600) for the heatmap because the 14 x 8.5 in canvas
    # at 600 dpi overflows the available RGBA framebuffer on tight-disk hosts;
    # 400 dpi keeps the output at journal-production quality.
    _save(fig, "fig_ohb_v2_3_heatmap", dpi=400)


def main() -> None:
    figure_1_linkage()
    figure_2_slopes()
    figure_3_heatmap()


if __name__ == "__main__":
    main()
