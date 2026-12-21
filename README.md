# Reproducibility Package — *Beyond Lifetime Prediction: A Critical Review of Probabilistic Reliability and Safety Assessment for Lithium-Ion Batteries*

Companion reproducibility repository for **Ms. No. RINENG-D-26-24430** (*Results in Engineering*, Elsevier).

## Paper-to-Script & Data Map

| Manuscript Item | Script | Input Data |
|---|---|---|
| Table 3 / PRISMA Screening Flow | — | `data/prisma_flow.json`, `data/prisma_counts.json` |
| Figure 6 & Table A.3 (Parts A–B) | `scripts/reproduce_figure6.py` | `data/harris2017_lifetimes_24.csv`, `data/arc_cohorts_8.csv` |
| Figure 12 & Table A.3 (Part C, Eqs. 5–8, Partial Dependence) | `scripts/reproduce_figure12.py` | Analytic 60-/100-/120-point Gauss–Hermite quadrature |
| Figure 13, Table A.4 & Table A.5 (Audit, Co-reporting, Hypergeometric, 111-Paper Full-Text Check) | `scripts/reproduce_figure13.py` | `data/evidence_audit_688.csv`, `data/coreporting_intersections_688.csv`, `data/intercoder_agreement_n97.csv`, `data/fulltext_validation_111.csv`, `data/fulltext_validation_summary.csv` |
| Coding Handbook (`C1`–`C11`) | — | `codebook/CODEBOOK.md` |

## Quick Start

```bash
pip install -r requirements.txt
python scripts/run_all.py
pytest -q
```

## Methodology & Coding Transparency

- **Two-corpus provenance:** From 3,312 deduplicated unique records, title rules removed 540 net entries (545 excluded, 5 rescued), leaving 2,772 screened records (1,322 with abstracts), 84 initially unresolved items (18 later resolved on full text: 8 positioning reviews, 5 topical studies, 5 excluded; 66 excluded from narrative synthesis), and 377 potentially eligible candidates (160 core, 217 support). The content-analysis audit covers all 813 screened records with abstracts >50 characters excluding out-of-scope (`E1`–`E4`) and initial review-tagged (`T0`) entries (including 18 initially unresolved abstracts, 10 of which enter the 688 original studies). Removing 6 off-topic (`X=1`) and 119 reclassified review/perspective (`R=1`) records leaves **688 original studies** (365 in degradation modeling/prognostics; overlapping 174 of 377 eligible candidates and 64 of 130 cited corpus studies).
- **Coding & validation:** Primary and independent double coding (`n=97`, 11.9% of 813; `n=82` original studies) were AI-assisted under the frozen rubric (`codebook/CODEBOOK.md`), followed by non-blind author verification of all 688 abstract codes against titles and abstracts. To evaluate abstract-level under-reporting and false positives, all **111 accessible full-text PDFs** (16.1% of 688; 1,574 pages plus one supplement) were audited against `CODEBOOK.md` with page-anchored quotes recorded in `data/fulltext_validation_111.csv` across four distinct strata: Stratum A (`n=31` theme-stratified random), Stratum B (`n=34` rare-positive census), Stratum C (`n=4` keyword-flagged abstract negatives), and Stratum D (`D_corpus`, `n=42` additional archive PDFs completing all 65 cited overlapping works: 64 corpus studies plus one non-corpus cited reference, OpenAlex `W3116134571`).

## Third-Party Copyright Notice

No copyrighted publisher PDFs or verbatim full publisher abstracts are distributed in this repository. Only bibliographic identifiers (OpenAlex IDs, DOIs, publication years), binary indicator codes, short coding justifications, and brief page-anchored audit quotes are included. Source publications remain subject to their respective publishers' copyright terms.
