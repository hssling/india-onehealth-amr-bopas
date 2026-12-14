"""Row-level verification of the ohbl_25_26 analysis rows against the ICMR-AMRSN report tables.

READ-ONLY on all existing files; writes verified_rows.csv and verification_summary.txt into this folder.

For every analysis row (reports/amrsn_polarity_audit.csv) the source page of the report text is parsed
into drug blocks. A block is one line of counts (a/b ...) followed by one line of percentages ((x) ...);
the drug name is the text leading those lines, or the name-only line between them (layout used when the
name is printed below its counts), or failing both the name-only line just above. Each row is then:

  verified    its value equals a percentage in its own drug's block on that page
  realigned   its value is found only in another drug's block (a row-shifted extraction); the value is
              replaced by the cell in the same column of its own drug's block
  unverified  its value is not found on the page in either form (kept, flagged)

and converted with the page's table convention (S: resistance = 100 - value; R: value as printed).
"""
import csv, re, sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJ = HERE.parent
import os
TXT = Path(os.environ.get("AMRSN_REPORT_TEXT", "icmr_reports_text"))  # one .txt per ICMR-AMRSN report (pdftotext -layout); see README
sys.path.insert(0, str(HERE))
from build_corrections import page_conventions          # same classification as build_corrections.py

RATIO = re.compile(r"\*?(\d+)\s*/\s*(\d+)")
PCT = re.compile(r"\(\s*(-|\d+(?:\.\d+)?)\s*\)")
_pages: dict = {}


def norm(s: str) -> str:
    return re.sub(r"[^a-z]", "", s.lower())


def page_text(stem: str, page: int) -> list[str]:
    if stem not in _pages:
        t = (TXT / f"{stem}.txt").read_text(encoding="utf-8", errors="ignore")
        parts = re.split(r"--- PAGE (\d+) ---", t)
        _pages[stem] = {int(parts[i]): parts[i + 1] for i in range(1, len(parts) - 1, 2)}
    return _pages[stem].get(page, "").splitlines()


def blocks(lines: list[str]) -> list[dict]:
    out, i, last_name = [], 0, ""
    kind = []
    for ln in lines:
        if len(RATIO.findall(ln)) >= 1 and not re.search(r"\bn\s*=", ln):
            kind.append("ratio")
        elif len(PCT.findall(ln)) >= 1:
            kind.append("pct")
        elif re.search(r"[A-Za-z]{3,}", ln) and not re.match(r"\s*(Table|AMA|n=)", ln):
            kind.append("name")
        else:
            kind.append("other")
    while i < len(lines):
        if kind[i] == "ratio":
            j = i + 1
            between = []
            while j < len(lines) and kind[j] == "name" and j - i <= 2:
                between.append(lines[j].strip()); j += 1
            if j < len(lines) and kind[j] == "pct":
                lead_r = lines[i][:RATIO.search(lines[i]).start()].strip()
                lead_p = lines[j][:PCT.search(lines[j]).start()].strip()
                name = " ".join(x for x in (lead_r, lead_p) if x) or " ".join(between) or last_name
                ratios = [(int(a), int(b)) for a, b in RATIO.findall(lines[i])]
                pcts = [None if p == "-" else float(p) for p in PCT.findall(lines[j])]
                out.append({"name": name, "norm": norm(name), "ratios": ratios, "pcts": pcts})
                last_name = ""
                i = j + 1
                continue
            ratios = [(int(a), int(b)) for a, b in RATIO.findall(lines[i])]
            if ratios and all(b == 0 for _, b in ratios):
                # a drug row of 0/0 with no percentage line: not tested in this table
                lead_r = lines[i][:RATIO.search(lines[i]).start()].strip() or " ".join(between) or last_name
                out.append({"name": lead_r, "norm": norm(lead_r), "ratios": ratios, "pcts": [None] * len(ratios)})
                last_name = ""
                i = j
                continue
        if kind[i] == "name":
            last_name = lines[i].strip()
        i += 1
    return out


def same_drug(row_drug: str, block_norm: str) -> bool:
    d = norm(row_drug)
    return bool(block_norm) and (d.startswith(block_norm) or block_norm.startswith(d)
                                 or d[:8] == block_norm[:8])


def main():
    conv = page_conventions()
    audit = list(csv.DictReader(open(PROJ / "reports" / "amrsn_polarity_audit.csv", encoding="utf-8")))
    out, status = [], Counter()
    for r in audit:
        stem, page = Path(r["source_pdf"]).stem, int(r["source_page"])
        c = conv.get((stem, page), ("?", ""))[0]
        v = float(r["value_in_source_column"])
        bl = blocks(page_text(stem, page))
        hit = lambda b: [k for k, p in enumerate(b["pcts"]) if p is not None and abs(p - v) <= 0.15] + \
                        [k for k, (a, n) in enumerate(b["ratios"]) if n and abs(100 * a / n - v) <= 0.15]
        own_idx = [i for i, b in enumerate(bl) if same_drug(r["drug"], b["norm"])]
        st, val, note = "unverified", v, ""
        if any(hit(bl[i]) for i in own_idx):
            st = "verified"
        elif own_idx:
            # a row-shifted extraction: the value sits in a drug block at most two rows away
            # from the row's own drug, and that block's name is a real drug name
            # a page can hold several tables, each with its own row for the drug: look beside each
            near = sorted(((abs(i - oo), i, oo) for oo in own_idx for i, b in enumerate(bl)
                           if i not in own_idx and abs(i - oo) <= 2 and hit(b)
                           and re.fullmatch(r"[A-Za-z][A-Za-z_ \-*/]{3,40}", b["name"])),
                          key=lambda t: t[0])
            if near:
                o = near[0][2]
                b_wrong = bl[near[0][1]]
                k = hit(b_wrong)[0]
                cand = bl[o]["pcts"][k] if k < len(bl[o]["pcts"]) else None
                if cand is not None:
                    st, val = "realigned", cand
                    note = f"value belonged to '{b_wrong['name']}'; own block column {k + 1}"
                elif all(p is None for p in bl[o]["pcts"]):
                    # the drug was not tested on this table (0/0, "-"): the extracted value is a
                    # neighbouring drug's and the row carries no data for its own drug
                    st = "dropped_no_data"
                    note = f"drug not tested in this table (0/0); value belonged to '{b_wrong['name']}'"
        new = 100 - val if c == "S" else val if c == "R" else float(r["corrected_pct_resistant"])
        status[st] += 1
        out.append({**{k: r[k] for k in ("pathogen", "drug_class", "drug", "year", "source_pdf", "source_page")},
                    "page_convention": c, "status": st, "source_value": v, "verified_value": val,
                    "value_in_paper": r["corrected_pct_resistant"], "corrected_pct_resistant": round(new, 2),
                    "note": note})
    with (HERE / "verified_rows.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    key = Counter((o["pathogen"], o["drug_class"], o["status"]) for o in out)
    lines = [f"rows {len(out)}: {dict(status)}"]
    for (p, dc) in sorted({(o['pathogen'], o['drug_class']) for o in out}):
        n = {s: key[(p, dc, s)] for s in ("verified", "realigned", "unverified", "dropped_no_data")}
        lines.append(f"  {p:<14} {dc:<26} {n}")
    (HERE / "verification_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
