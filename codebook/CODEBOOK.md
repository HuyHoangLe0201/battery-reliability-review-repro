# Codebook: reporting indicators coded from titles and abstracts

Version 1.0, 2026-09-26. Used for the reporting-indicator figure (Section 4.4), the heat map (Section 8.1) and Supplementary S3.

## Population

The population is every record that meets all of these conditions:
- it passed title and abstract screening, with an abstract of more than 50 characters;
- it was not excluded as out of scope (codes E1 to E4);
- it was not tagged as an existing review (T0) by the theme screeners.

Records flagged below as not about lithium-ion batteries (X = 1) or as reviews (R = 1) are removed before counting.

## General rules

1. Code from the **title and abstract only**. Do not use outside knowledge of the paper or its authors.
2. Code **what the study does or reports**, not what it mentions as motivation, background or future work. "RUL prediction is important for maintenance" is not a decision model. "Batteries are used in energy storage systems" is not a system-level study.
3. **When in doubt, code 0.** Counts are therefore lower bounds on what the full texts contain.
4. For every code set to 1, give a short justification (at most 12 words, quoting or closely paraphrasing the abstract).

## Codes

| Code | Name | Code 1 when the title or abstract shows that the study... |
|---|---|---|
| X | off-topic | ...is not about lithium-ion batteries (e.g., other equipment, other chemistry only). All other codes are then 0. |
| R | review | ...is a review, survey, tutorial or perspective rather than an original study. |
| C1 | uncertainty | ...represents or quantifies uncertainty in its method (probabilistic, stochastic or Bayesian model; uncertainty quantification; intervals or distributions). A remark that conditions are uncertain, without any uncertainty treatment in the method, is 0. |
| C2 | probabilistic output | ...delivers a probabilistic output for the battery: a prediction, confidence or credible interval; a predictive distribution (e.g., of RUL, capacity or lifetime); a probability of failure; or a lifetime or failure-time distribution. |
| C3 | calibration | ...evaluates the quality of its predictive uncertainty: calibration, coverage (e.g., PICP, coverage probability), CRPS, negative log-likelihood, interval score, reliability diagram, or an explicit statement that the uncertainty is well calibrated. |
| C4 | reliability measure | ...estimates a population-level reliability measure for batteries: a reliability or survival function; a lifetime or failure-time distribution across units; a hazard or failure rate; a B-life (e.g., B10); MTTF; or a probability of failure over a stated period or mission. A conditional RUL distribution for a single unit alone is 0 here (it is C2). Motivational mentions such as "to reduce failure rates" are 0. |
| C5 | field data | ...uses data from batteries in real service: vehicles or fleets in operation, stationary storage or other installations in operation, telematics or cloud-platform data, warranty returns or field failure records. Laboratory tests, including tests that apply real-world drive cycles or field-derived load profiles, and public laboratory datasets (e.g., NASA, CALCE, Oxford, MIT-Stanford-Toyota) are 0. |
| C6 | system level | ...models, tests or analyses a module, pack or system of several connected cells (vehicle battery system, stationary storage system, pack topology, balancing, cell interactions). Mentioning packs or systems only as application context is 0. |
| C7 | decision | ...formulates, optimises or evaluates a decision using its outputs: maintenance, inspection or replacement policy; warranty; degradation-aware operation, dispatch, charging or sizing; second-life, repurposing, recycling or end-of-life decision; test planning; qualification, certification or acceptance. Motivational mentions are 0. |
| C8 | ageing and safety | ...links degradation or ageing to hard failure or safety: abuse or thermal-runaway behaviour of aged cells; effect of lithium plating or other degradation on safety; internal short circuits arising from degradation; joint modelling of degradation and catastrophic failure. |
| C9 | variation or dependence | ...measures or models variation, inconsistency or dependence among cells or units: cell-to-cell or unit-to-unit variation, random effects across units, correlated or dependent degradation or failure, fault or thermal propagation between cells. |
| C10 | failure definition | ...examines, questions or proposes a failure or end-of-life criterion (knee point, functional or application-based end of life, definition or onset criterion of thermal runaway, choice of failure threshold), rather than simply adopting a fixed threshold. |
| C11 | barrier performance | ...reports quantitative performance of a fault-detection, warning or protection function in a form usable as barrier reliability (false-alarm or missed-detection rate, detection probability, ROC or AUC, lead-time statistics over several cases), or explicitly models safety barriers in a risk or reliability model. |

## Mapping to the seven deficits (Section 8)

| Deficit | Indicator(s) |
|---|---|
| D1 failure definition | C10 |
| D2 soft-hard coupling | C8 |
| D3 population measures | C2, C4 |
| D4 calibration | C3 |
| D5 external validity | C5 |
| D6 dependence and barriers | C6, C9, C11 |
| D7 decisions | C7 |

Deficit labels follow the chain of the manuscript (renumbered on 27 September 2026: former D3, D4, D1 and D2
are now D1, D2, D3 and D4). The indicators and their codes are unchanged.

## Output format

One CSV per batch, UTF-8, with the header

`openalex_id,X,R,C1,C2,C3,C4,C5,C6,C7,C8,C9,C10,C11,notes`

- Codes are 0 or 1.
- `notes` is enclosed in double quotes and contains no double quotes inside. It holds the justifications for the codes set to 1, separated by semicolons, e.g. `"C2: 95% prediction interval of RUL; C5: 7,296 vehicles in operation"`. Leave it as `""` when every code is 0.

## Reliability check

A random sample of about 12% of the population is coded a second time by an independent coder who does not see the first codes. Agreement is reported per code as percentage agreement and Cohen's kappa.

## Full-text audit note: post-hoc C3a versus C3b refinement (Pass 122–123)

The frozen v1.0 abstract-coding rubric above (line 29) defines `C3` broadly to cover any explicit predictive-uncertainty evaluation (calibration, empirical coverage, proper predictive scores such as CRPS and negative log-likelihood, or an explicit abstract statement that the uncertainty is well calibrated; `V084` entered `ab_C3=1` under this explicit-claim clause). As a **post-hoc full-text classification refinement** applied to the 111 accessible PDFs without modifying the frozen v1.0 abstract counts, the six full-text-verified `C3` records are separated into two sub-classes:

- **C3a (direct calibration or empirical coverage assessment):** compares predicted probabilities or nominal interval levels against observed outcomes (empirical coverage/PICP, reliability/calibration curves, ECE, or PIT). In `data/fulltext_validation_111.csv`, 3 records qualify: `V137` (Stratum B, Ab=1: isotonic regression + PICP), `V144` (Stratum B, Ab=1: isotonic regression + ECE + calibration plot), and `E028` (Stratum D, Ab=0: PICP, PINMW, and CWC).
- **C3b (probabilistic scoring, distributional discrepancy, or uncertainty-ranking assessment without direct calibration checks):** evaluates predictive uncertainty using a composite scoring rule, distributional divergence, or error-ranking proxy alone. In `data/fulltext_validation_111.csv`, 3 records fall here: `V084` (Stratum A, Ab=1: confidence-based error sparsification), `V069` (Stratum C, Ab=0: CRPS and 95% interval widths), and `E035` (Stratum D, Ab=0: KL divergence between predicted and observed heat-output distributions).
