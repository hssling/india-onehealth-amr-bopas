# BOPAS — One Health antimicrobial resistance priorities for India, 2017–2024

Code and data: a Bayesian One Health Priority-Action Score (BOPAS) linking open-access intervention evidence with ICMR-AMRSN surveillance trajectories, India, 2017-2024.

Version 1.0.0 · DOI: [10.5281/zenodo.25176810](https://doi.org/10.5281/zenodo.25176810) · Licence: CC BY 4.0

Code, data and outputs behind the One Health Bulletin manuscript ohbl_25_26, "A Bayesian framework linking
open-access intervention evidence with ICMR-AMRSN surveillance trajectories to inform One Health antimicrobial
resistance priorities in India, 2017–2024" (Siddalingaiah H S, Chandrakala D). The manuscript text is not part
of this deposit.

## What the study does

Two evidence streams are fused into one ranked list of priority candidates:

1. **Open-access intervention evidence.** Six open-access sources (PubMed E-utilities, Europe PMC, OpenAlex,
   bioRxiv/medRxiv via Europe PMC, DOAJ, and a PubMed India-affiliation proxy) were searched on 19 May 2026.
   2 656 unique records were screened; 293 met eligibility and 200 were coded to 14 a-priori intervention nodes.
2. **National surveillance trajectories.** The eight ICMR-AMRSN annual reports (2017–18 to 2024) were extracted
   (9 289 rows) and reduced to a 3 985-row analysis table; 32 pathogen × drug-class series were fitted with
   ordinary least-squares slopes and 2 000-resample bootstrap intervals.

The score multiplies a Bayesian lower credible bound on intervention favourability, the trajectory slope, a
pre-specified mechanistic-coupling weight and an open-access feasibility factor.

## Which outputs the paper reports

| Folder | Status |
|---|---|
| `correction_revision2/` | **Authoritative for the paper's numbers** (Revision 2 onwards). Each source table is read with its own reporting convention (`page_conventions.csv`); values from susceptibility tables are converted to non-susceptibility. Corrected yearly means, slopes (6 rising, 2 declining, 24 flat or uncertain) and BOPAS scores (top-ranked: *Enterococcus faecium* glycopeptides). Figures 2 and 3 as published. |
| `outputs/revision1/` | Superseded Revision 1 outputs, kept for transparency. They read every value as a resistance percentage after a reserve-agent polarity audit; Revision 2 found that many tables report susceptibility for all agents. |

`correction_revision2/slopes_comparison.csv` and `bopas_comparison.csv` set the two side by side.

## Layout

```
code/                     stream 1 (harvest, screening, coding, Unpaywall), stream 2 (trajectories),
                          Revision 1 scoring and figures
data/literature/          harvested bibliographic records (abstracts replaced by SHA-256; see below)
data/amrsn_extracted/     rows extracted from each ICMR-AMRSN annual report
data/amrsn_processed/     the analysis table (amrsn_long.csv) and Revision 1 trajectories
screening/                title/abstract decisions, the adjudication worksheet and drafted recommendations
extraction/               node, interface, design, outcome and direction coding; open-access status; risk-of-bias triage
outputs/revision1/        superseded Revision 1 outputs (see above)
correction_revision2/     reporting-convention correction, row verification code, corrected outputs and figures
logs/                     harvest log
```

## Reproducing

Python 3.11 with `numpy` and `matplotlib` (`pip install -r requirements.txt`); everything else is the standard
library. Scripts are run from the repository root in this order:

1. `code/harvest_oa.py`, `code/harvest_extra.py` (network access; the APIs return today's records, not the
   19 May 2026 snapshot, which is in `data/literature/`).
2. `code/screen_abstracts.py`, `code/build_adjudication_worksheet.py`, `code/draft_adjudication.py`,
   `code/extract_abstracts.py`, `code/enrich_unpaywall.py`, `code/build_rob_triage.py`.
3. `code/build_amrsn_trajectories.py`, `code/amrsn_polarity_audit.py`, `code/build_priority_score.py`,
   `code/build_figures_and_synthesis.py`, `code/build_ohb_figures_v2.py` (Revision 1 outputs).
4. `correction_revision2/build_corrections.py`, `verify_rows.py`, `rebuild_results.py`,
   `make_corrected_figures.py` (Revision 2 outputs).

The screening and coding scripts read the abstract text, which is not redistributed here; re-run step 1 to
obtain it, or match records by DOI or PMID. The scripts were written for the authors' folder layout and may
need input paths adjusted. Step 4 also needs the text of the ICMR-AMRSN reports: download the reports from the
ICMR portal, convert each to text with `pdftotext -layout`, and point the environment variable
`AMRSN_REPORT_TEXT` at that folder.

## Data sources and what is not included

- **ICMR-AMRSN annual reports, 2017 to 2024**, Indian Council of Medical Research:
  https://iamrsn.icmr.org.in/index.php/resources/amr-icmr-data. The extracted values are included; the report
  PDFs and their text are not redistributed.
- **Bibliographic metadata** from PubMed, Europe PMC, OpenAlex, DOAJ and preprint servers. Publisher abstracts
  are not redistributed: each `abstract` column is replaced by `abstract_sha256`, the SHA-256 of the abstract
  text, so a re-harvested abstract can be checked against the one that was screened.
- **The per-row verification trail** (each extracted row matched to its source table) is available from the
  authors on request; `correction_revision2/verify_rows.py` regenerates it from the reports.

## Use of artificial intelligence

A large language model (Anthropic Claude) was used under the authors' supervision to scaffold the harvest
pipeline, run rule-based screening, and implement the reporting-convention and row-verification code.
`screening/adjudication_drafted.csv` holds machine-drafted screening recommendations; the authors adjudicated
every included record and a 10% sample of exclusions, and verified the extracted surveillance rows against the
source reports.

## Citation

Siddalingaiah H S, Chandrakala D. Code and data: a Bayesian One Health Priority-Action Score (BOPAS) linking open-access intervention evidence with ICMR-AMRSN surveillance trajectories, India, 2017-2024. Version 1.0.0. Zenodo; 2026. doi: 10.5281/zenodo.25176810.

Related: Siddalingaiah HS. Resistance gene patterns and reserve-agent susceptibility in Indian clinical
isolates: a One Health analysis of ICMR-AMRSN surveillance data, 2017–2024. One Health Bull 2026; 6(4):
197-204. doi: 10.4103/ohbl.ohbl_11_26.
