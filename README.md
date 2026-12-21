# Reproducibility Package — *Beyond Lifetime Prediction: A Critical Review of Probabilistic Reliability and Safety Assessment for Lithium-Ion Batteries*

Companion reproducibility repository for **Ms. No. RINENG-D-26-24430** (*Results in Engineering*, Elsevier).

## Paper-to-Script & Data Map

| Manuscript Item | Script | Input Data |
|---|---|---|
| Table 3 / PRISMA Screening Flow | — | `data/prisma_flow.json`, `data/prisma_counts.json` |
| Harris et al. censored survival & 6-fit qualification (279–311 cycles, 81.7% bound), Table A.1 (Demo. Power), Figure 6 & Table A.3 (Parts A–B) | `scripts/reproduce_figure6.py` | `data/harris2017_lifetimes_24.csv`, `data/arc_cohorts_8.csv` |
| Figure 12 & Table A.3 (Part C, Eqs. 5–8, Partial Dependence, First-Initiation Exit) | `scripts/reproduce_figure12.py` | Analytic 1D 60-/120-node (`<1e-7`) and 3D 60-/100-node (`<5e-8`) Gauss–Hermite quadrature |
| Figure 13, Table A.4 & Table A.5 (Audit, Co-reporting, Hypergeometric, 111-Paper Full-Text Check) | `scripts/reproduce_figure13.py` | `data/evidence_audit_688.csv`, `data/coreporting_intersections_688.csv`, `data/intercoder_agreement_n97.csv`, `data/fulltext_validation_111.csv`, `data/fulltext_validation_summary.csv`, `data/fulltext_confusion_by_stratum.csv` |
| Coding Handbook (`C1`–`C11`) | — | `codebook/CODEBOOK.md` |

## Quick Start

```bash
pip install -r requirements.txt
python scripts/run_all.py
pytest -q
```

## Methodology & Coding Transparency

- **Two-corpus provenance:** From 3,312 deduplicated unique records, title rules removed 540 net entries (545 excluded, 5 rescued), leaving 2,772 screened records (1,322 with abstracts), 84 initially unresolved items (18 later resolved on full text: 8 positioning reviews, 5 topical studies, 5 excluded; 66 excluded from narrative synthesis), and 377 potentially eligible candidates (160 core, 217 support). The content-analysis audit covers all 813 screened records with abstracts >50 characters excluding out-of-scope (`E1`–`E4`) and initial review-tagged (`T0`) entries (including 18 initially unresolved abstracts: 1 overlapping the 18 full-text-resolved items and 17 from the remaining 66, yielding 10 original studies in the 688-study set). Removing 6 off-topic (`X=1`) and 119 reclassified review/perspective (`R=1`) records leaves **688 original studies** (365 in degradation modeling/prognostics; overlapping 174 of 377 eligible candidates and 64 of 130 cited corpus studies).
- **Coding & validation:** Primary and independent double coding (`n=97`, 11.9% of 813; `n=82` original studies) were AI-assisted under the frozen rubric (`codebook/CODEBOOK.md`), followed by non-blind author verification of all 688 abstract codes against titles and abstracts. To evaluate abstract-level under-reporting and false positives, all **111 accessible full-text PDFs** (16.1% of 688; 1,574 pages plus one supplement) were audited against `CODEBOOK.md` with page-anchored quotes recorded in `data/fulltext_validation_111.csv` across four distinct strata: Stratum A (`n=31` theme-stratified random), Stratum B (`n=34` additional accessible rare-positive PDFs; covering 37/47 unique `C3`, `C4`, `C8`, or `C11` abstract-positive records across Strata A and B: `C3` 3/3, `C4` 13/17, `C8` 13/14, `C11` 11/16), Stratum C (`n=4` keyword-flagged abstract negatives), and Stratum D (`D_corpus`, `n=42` additional archive PDFs completing all 65 cited overlapping works: 64 corpus studies plus one non-corpus cited reference, OpenAlex `W3116134571`). Complete per-stratum `(TP, FP, FN, TN)` confusion counts are archived in `data/fulltext_confusion_by_stratum.csv`. A post-hoc full-text refinement (leaving frozen v1.0 abstract counts unchanged) separates the six verified `C3` records into direct calibration/coverage checks (`C3a`: `V137`, `V144`, `E028`; 0/9 hidden among accessible modeling `ab_C2=1, ab_C3=0` PDFs, exact one-sided 95% upper bound `p_U = 28.3%`) versus probabilistic scoring, distributional discrepancy, or uncertainty-ranking assessments without direct calibration checks (`C3b`: `V084`, `V069`, `E035`), as detailed in `codebook/CODEBOOK.md`.

## Release

Release tag **`v1.0-submission`** freezes the companion reproducibility package corresponding to the revised submission of Ms. No. RINENG-D-26-24430 (*Results in Engineering*, Elsevier).

## Third-Party Copyright Notice

No copyrighted publisher PDFs or verbatim full publisher abstracts are distributed in this repository. Only bibliographic identifiers (OpenAlex IDs, DOIs, publication years), binary indicator codes, short coding justifications, and brief page-anchored audit quotes are included. Source publications remain subject to their respective publishers' copyright terms.
