"""
extract_abstracts.py — structured extraction from the 242 TA-included abstracts.
Codes: intervention node (1-14), interface, study design (best guess), outcome family,
direction of effect (favours intervention / no effect / favours control / unclear).
Outputs:
  extraction/extracted_from_abstracts.csv
  reports/evidence_map_counts.csv

NOTE: This is ABSTRACT-LEVEL extraction. For final IJMR submission, human authors must
verify each extraction against the full text. Records lacking full-text access are flagged.
"""
import csv, re
csv.field_size_limit(10_000_000)
from pathlib import Path
from collections import Counter

ROOT = Path(__file__).resolve().parent.parent
SRC  = ROOT / "screening" / "ta_included.csv"
OUT  = ROOT / "extraction"; OUT.mkdir(exist_ok=True)
REP  = ROOT / "reports";    REP.mkdir(exist_ok=True)

# Node assignment patterns (ordered: first match wins, multiple components captured)
NODES = [
    (1,  "Human antibiotic stewardship",       r"\b(antimicrobial stewardship|antibiotic stewardship|prescrib|audit and feedback|formulary restriction|persuasive|enabling|ASP\b)\b"),
    (2,  "Farm/livestock antibiotic restriction", r"\b(antibiotic restrict|antibiotic ban|ban on (antibiotic|antimicrobial)|withdraw(al)? of antibiotic|growth promot(er|ion) ban|removal of antibiotic|antibiotic-free|raised without antibiotic)\b"),
    (3,  "Veterinary antimicrobial stewardship", r"\b(veterinary stewardship|farm.{0,15}stewardship|prudent use|herd health plan|veterinarian prescrib)\b"),
    (4,  "Wastewater treatment / sanitation",   r"\b(wastewater|sewage|effluent|sanitation|sewer|treatment plant|WWTP|activated sludge|UV disinfection|chlorination|membrane bioreactor|constructed wetland)\b"),
    (5,  "Farm biosecurity",                    r"\b(biosecurity|disinfection|cleaning and disinfection|all-in all-out|footbath|visitor control|quarantine|rodent control|fly control)\b"),
    (6,  "Livestock vaccination",               r"\b(vaccin(e|ation|ated))\b"),
    (7,  "IPC bundles",                         r"\b(infection prevention and control|infection control|IPC|hand hygiene|contact precaution|chlorhexidine|decoloni[sz]ation|environmental cleaning|cohorting|bundle)\b"),
    (8,  "Integrated One Health surveillance",  r"\b(integrated surveillance|one health surveillance|tricycle|GLASS|sentinel surveillance)\b"),
    (9,  "Community hygiene / WASH",            r"\b(WASH|water sanitation hygiene|hand wash|handwashing|household water|safe water|latrine)\b"),
    (10, "Manure / waste management",           r"\b(manure|composting|anaerobic digest|slurry|biochar)\b"),
    (11, "Probiotics / non-antibiotic alternatives", r"\b(probiotic|prebiotic|synbiotic|phytobiotic|essential oil|bacteriophage|phage therapy|organic acid|antimicrobial peptide)\b"),
    (12, "Food-chain safety",                   r"\b(slaughterhouse|abattoir|carcass|food chain|food safety|HACCP|meat inspection)\b"),
    (13, "Environmental decontamination",       r"\b(environmental decontamination|surface decontamination|hydrogen peroxide vapor|UV-C|fogging|terminal cleaning)\b"),
    (14, "Multifaceted One Health",             r"\b(multi-?faceted|multi-?component|multi-?modal|integrated intervention|combined strategy)\b"),
]

INTERFACE_PATTERNS = [
    ("human",   r"\b(hospital|ICU|ward|clinic|patient|nursing home|long.?term care|primary care|outpatient|inpatient)\b"),
    ("animal",  r"\b(farm|livestock|poultry|chicken|broiler|layer|cattle|dairy|swine|pig|sheep|goat|aquaculture|fish|shrimp|companion animal|veterinary)\b"),
    ("environment", r"\b(wastewater|sewage|effluent|river|surface water|soil|manure|environmental sample)\b"),
    ("community", r"\b(community|household|village|rural|urban poor|slum)\b"),
]

DESIGN_PATTERNS = [
    ("cRCT",  r"\b(cluster random|cluster-random|cluster rct)\b"),
    ("RCT",   r"\b(randomi[sz]ed (controlled )?trial|RCT|double-blind)\b"),
    ("sw-cRCT", r"\b(stepped wedge|step-wedge)\b"),
    ("ITS",   r"\b(interrupted time series|ITS|segmented regression)\b"),
    ("CBA",   r"\b(controlled before.?after|CBA|before.?and.?after.{0,30}control)\b"),
    ("qRCT",  r"\b(quasi.?experimental|quasi-?randomi[sz]ed)\b"),
    ("cohort", r"\b(cohort|prospective|retrospective)\b"),
    ("pre-post", r"\b(pre.?post|before.?after|pre-?and.?post)\b"),
]

OUTCOME_PATTERNS = [
    ("amr_prevalence",      r"\b(prevalence of.{0,30}(resistance|resistant)|MRSA carriage|ESBL prevalence|carbapenem.{0,15}prevalence|colonization)\b"),
    ("arg_abundance",       r"\b(resistance gene|ARG|qPCR|metagenom|resistome|gene abundance|gene copies)\b"),
    ("resistant_infection", r"\b(resistant infection|bacteraemia|bloodstream infection.{0,30}resistant|CRE infection|MRSA infection)\b"),
    ("abx_consumption",     r"\b(antibiotic consumption|antimicrobial consumption|DDD|defined daily dose|days of therapy|DOT|prescription rate|mg/PCU)\b"),
    ("mdr_organism",        r"\b(multidrug.?resistant|MDR|XDR|pan.?resistant)\b"),
]

EFFECT_DIRECTION = [
    ("favours_intervention", r"\b(reduc(ed|tion)|decrease[d]?|lower(ed)?|decline[d]?|effective|successful|significant.{0,20}reduc)\b"),
    ("no_effect",            r"\b(no significant|no difference|did not.{0,15}(reduce|change|differ)|unchanged|ineffective)\b"),
    ("favours_control",      r"\b(increase[d]?|higher in.{0,20}intervention|adverse|worsen)\b"),
]

def assign_nodes(text):
    return [n for (n,_,p) in NODES if re.search(p, text, re.I)]

def assign_first(patterns, text, default="unclear"):
    for label, p in patterns:
        if re.search(p, text, re.I):
            return label
    return default

def assign_all(patterns, text):
    return [label for label,p in patterns if re.search(p, text, re.I)]

def main():
    rows = list(csv.DictReader(SRC.open(encoding="utf-8")))
    out = []
    for r in rows:
        blob = (r["title"] + ". " + r["abstract"]).strip()
        nodes = assign_nodes(blob)
        ifaces = assign_all(INTERFACE_PATTERNS, blob)
        design = assign_first(DESIGN_PATTERNS, blob, default="unclear")
        outcomes = assign_all(OUTCOME_PATTERNS, blob)
        direction = assign_first(EFFECT_DIRECTION, blob, default="unclear")
        out.append({
            "record_id": r["record_id"], "source": r["source"], "id": r["id"],
            "doi": r["doi"], "title": r["title"], "journal": r["journal"], "year": r["year"],
            "intervention_nodes": "|".join(map(str, nodes)) if nodes else "",
            "interface": "|".join(ifaces) if ifaces else "unclear",
            "study_design_guess": design,
            "outcome_families": "|".join(outcomes) if outcomes else "unclear",
            "effect_direction_abstract": direction,
            "is_oa": r.get("is_oa",""),
            "oa_url": r.get("oa_url",""),
            "fulltext_assessed": "FALSE",
            "extraction_method": "AI_abstract_only_v1",
            "human_verified": "FALSE"
        })
    fns = list(out[0].keys())
    with (OUT / "extracted_from_abstracts.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fns); w.writeheader(); w.writerows(out)

    # Evidence map
    em = Counter()
    for r in out:
        nodes = [n for n in r["intervention_nodes"].split("|") if n]
        ifaces = r["interface"].split("|")
        for n in nodes:
            for i in ifaces:
                em[(n,i)] += 1
    with (REP / "evidence_map_counts.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f); w.writerow(["node","interface","n_studies"])
        for (n,i),c in sorted(em.items()):
            w.writerow([n,i,c])

    # Direction-of-effect tally per node
    dx = Counter()
    for r in out:
        nodes = [n for n in r["intervention_nodes"].split("|") if n]
        for n in nodes:
            dx[(n, r["effect_direction_abstract"])] += 1
    with (REP / "effect_direction_by_node.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f); w.writerow(["node","direction","n_studies"])
        for (n,d),c in sorted(dx.items()):
            w.writerow([n,d,c])

    # Counts
    coded = sum(1 for r in out if r["intervention_nodes"])
    print(f"[extract] {len(out)} records processed; {coded} had at least one coded intervention node")
    print(f"  -> extraction/extracted_from_abstracts.csv")
    print(f"  -> reports/evidence_map_counts.csv")
    print(f"  -> reports/effect_direction_by_node.csv")

if __name__ == "__main__":
    main()
