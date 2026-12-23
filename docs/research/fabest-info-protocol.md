# Value of the FABEST supporting information: registered protocol (P1, information ladder)

Status: registered 23 December 2026 (UTC), before any model of `examples/fabest_info.py` was
fitted. What was known at registration:

- the inventory of the workbook ([`fabest-info-inventory.md`](fabest-info-inventory.md)):
  coverage counts only, no fatigue strength of any series was compared with any feature;
- the per-test errors of the frozen v15b cohort for the two FABEST datasets of the library
  (`examples/data/accuracy_ceiling/ceiling_tests.csv`, class RMS values already published in
  `accuracy-ceiling-results.md`);
- the authors' own regressions of each curve (SumUP sheet) exist in the file; they were not
  inspected against the features.

Changes after the first run go under *Amendments*, with their reason. No table is re-cut.

## Question

The paper P1 asks whether the residual error of multiaxial criteria is set by physics,
calibration information or scatter. The FABEST workbook adds information that the criteria
never see: geometry, machining, roughness, residual stresses, hardness, lab and frequency.
Does adding this information, in a model that stays interpretable, lower the prediction error
of tests that the model has not seen? Which item, if any?

Bound (brief of P1): for any model, E[(Y − f(X))²] ≥ E[Var(Y | X)], and only new information Z
can lower it. This study measures whether the FABEST Z lowers it in practice.

## Error measure

Load error, as in the library: e_L = ln(σ_eq / σ_fit(N_exp)) for a failure with life N_exp.
The load error is preferred to the life error because it stays defined for flat curves and is
the unit of every P1 table. Run-outs are not scored.

## Part B (primary): predicting an unseen axial series

### Tests

- The 38 unnotched axial series of the workbook (FAB001–FAB114, Master Index load case
  "Axial", type "Unnotched …", stress control), all R values.
- Failures only ("finished"), N ≥ 10³ cycles.
- Left out: a failure whose comment contains "thread", "grip", "mistake" or "excluded"
  (case-insensitive): not a gauge-section failure, or flagged by the data owners.
- Notched, fretting, torsion and multiaxial series are not in Part B.

### Baseline physics (rung L0)

- Goodman amplitude with the batch tensile strength S_u = 1110.85 MPa:
  σ_ar = σ_a / (1 − σ_m/S_u) for σ_m > 0, σ_ar = σ_a otherwise (the library S1b rule).
- y = ln σ_ar = a + b ln N + u_s + ε, with u_s the series offset and ε the within-series
  scatter. The slope b is common to all series (fitted within series, with series dummies).
- L0 predicts an unseen series with the weighted mean intercept â. It uses only the stress
  tensor, S_u and the other series: the zero-information reference of this study.

### Grey box (rungs L1–L5)

Same model, with an additive shift of the series intercept, c_s = a + x_s'β + u_s.

- Fit, inside each training fold:
  1. OLS of y on ln N and series dummies: b, intercepts c_s, within variance σ_ε²;
  2. weighted ridge regression of c_s on the standardised features x_s, weights
     1/(σ_u² + σ_ε²/n_s), intercept free, prior β_k ~ N(0, τ²) with τ = 0.05 (a one-SD change
     of a feature moves the strength by about 5 %);
  3. σ_u² by the method of moments on the step-2 residuals, iterated to convergence.
- This is an empirical-Bayes hierarchical additive model. Its coefficients are posterior means
  with posterior SDs, in ln strength per unit of the feature.
- Prediction for the held-out series: ŷ = a + x_s'β + b ln N.

### Features and ladder order (fixed now)

Cheapest information first. Expected sign of the coefficient in brackets.

| Rung | Adds group | Features (per series unless stated) |
|---|---|---|
| L1 | G1 geometry, from the drawing | ln(d_min / 8 mm) [−, size]; hollow 0/1 [?]; dog-bone 0/1 [−, longer stressed length] |
| L2 | G2 process records | ground 0/1 [?]; polished 0/1 [+]; off-centre position in the bar 0/1 [?] |
| L3 | G3 measured roughness | ln of the series mean outer-surface Ra [−] |
| L4 | G4 measured residual stress | series mean axial surface stress (depth 0), in units of 100 MPa [−: compression helps] |
| L5 | G5 test conditions | ln of the test frequency (per test; series mean used for the intercept model) [+]; END = 5 % frequency drop 0/1 [−] |

- Finish categories come from the Master Index (the `csv` treatment codes conflict with it;
  inventory, caveat 1).
- Missing measurements: FAB060 takes the Ra and residual stress of FAB047 (same turning set-up
  37, same tube drawing v07, off-centre); FAB070 takes those of FAB045 (set-up 35). FAB016 (no
  Ra) and FAB010 (no residual stress) take the training-fold mean, that is no information.
  The FAB110–114 shared measurement is used for all five series.
- Hardness is not a feature: 7 of 38 series, two labs with different averaging
  (inventory). Batch-level items (tensile data, strain-life constants, bar hardness map,
  certificate) have no variation: their value cannot be learned here, and this is reported as a
  result.
- Lab identity is not a feature: five labs, confounded with END, frequency and finish. Its
  effect stays in u_s.

### Black box (bound only)

Gradient boosting (scikit-learn `GradientBoostingRegressor`, 300 trees, depth 2, learning rate
0.05, subsample 0.8, `random_state = 0`) on y with inputs ln N, σ_m/S_u and all features of
G1–G5 (missing values: training-fold median). It is not tuned. It bounds what a flexible
function of the same information reaches; it is not proposed as a model.

### Validation

- Primary: leave one series out (38 folds). Every feature scaling, imputation, σ_u², β and b
  is refitted without the held-out series.
- Secondary: leave one lab out (5 folds), the case of a new laboratory.
- Never random tests: a series shares its specimen batch, set-up and lab.

### Reference levels

- **Floor**: within-series scatter, each test predicted from the other tests of its own series
  (own intercept, common slope): the error left if the series itself were used for
  calibration.
- **L0**: no information beyond the stress and S_u.
- Between-series share explained by rung k: G_k = (MSE_0 − MSE_k)/(MSE_0 − MSE_floor).

### Statistics and decision rule

- Primary metric: RMS of e_L over all held-out failures. Secondary: series-balanced RMS (mean
  of the per-series MSE).
- Uncertainty: cluster bootstrap over series (2000 draws, seed 0), percentile 95 % intervals,
  for each RMS and for paired differences. The cross-validated predictions are held fixed, so
  the interval covers the choice of series, not the refit.
- **Rule.** A group "helps" if adding it lowers the RMS by more than 0.005 (0.5 % in load) and
  the 95 % interval of the paired difference lies below zero. The question "does the extra
  information help" is answered by the full ladder L5 against L0 with the same rule; the
  increments name the item.
- Ablation (interpretation only, no decision): each group alone added to L0; the full model
  minus each group.
- Small samples: 38 series, at most 11 coefficients. A gain that rests on a few series is
  reported with the series that carry it (largest per-series changes).

### Within-series information (secondary W)

- Series with per-specimen measurements linked to at least five failures: Ra for PSI
  FAB045–047, UNIOVI FAB090–093 and PBS FAB110–114; residual stress for UNIOVI FAB090–093.
- Residual r of each failure from its own-series intercept and the common slope.
- Model r = γ · (z_ij − z̄_s) with z = ln Ra or the axial residual stress (100 MPa) of the
  tested specimen, centred within its series. γ by OLS; interval by cluster bootstrap.
- Predictive check: leave one series out for γ; same decision rule on the RMS of r.

## Part A: the multiaxial and mean-stress tests of the library datasets

### Tests and baselines

- The frozen-cohort tests of `42CrMo4_FABEST` (PBS tubes, classes IP and OP) and
  `42CrMo4_FABEST_bar` (PBS bars, class Umean), Role "assessed", from
  `ceiling_tests.csv`. Specimen ids come from the per-method CSVs of the pipeline run
  (argument of the script; its hashes go into the manifest).
- Baselines, no refit, from the pipeline run:
  - VM: zero-constant von Mises control;
  - VM + Goodman with S_u: the S1b rule. It equals VM on the tubes (all means are zero);
  - LODO: the criterion chosen without hindsight (ceiling run);
  - PANEL_MED: per test, the median e_L of the fixed life panel (`fixed_panels`);
  - ORACLE: shown for reference only (hindsight).

### Extra information

- Tubes: production lot (06X, made January 2023, set-up 37; 07X, February 2023, set-up 35)
  and the test frequency (per test, 10–39 Hz). Proxy surface data of the lots are lot-level, so
  they add nothing beyond the lot indicator.
- Bars: per-specimen Ra (ln, centred on the bar mean); the residual stress is one shared
  measurement and the frequency is constant within each series and confounded with R: both
  cannot be learned.

### Rungs

- A1 (physical use of the lot): VM with a lot-matched axial design curve (FAB060 for 06X tests,
  FAB070 for 07X tests, library power-law fit) against VM with the pooled curve of the library.
  The pooled version must reproduce the ceiling VM column (check).
- A2 (grey box on the residual): e = β0 + β' z with z = (lot 07X, ln f/20 Hz) for the tubes and
  z = centred ln Ra for the bars, for each baseline; ridge with τ = 0.05 as in Part B;
  leave one series out (FAB064, 065, 074, 075; FAB111–114).
- Statistics: RMS with a test bootstrap stratified by series (2000 draws). Four series per
  dataset are too few for a cluster bootstrap; the intervals are conditional on the series.
- Same decision rule. Part A is exploratory: 39 multiaxial and 38 mean-stress tests.

## Outputs

`examples/data/fabest_info/`: `inventory_series.csv`, `partB_ladder.csv` (rungs, RMS, CI,
differences), `partB_ablation.csv`, `partB_coefficients.csv`, `partB_tests.csv`
(cross-validated e_L per test and rung), `partB_lolo.csv`, `partB_within.csv`, `partA.csv`,
`partA_tests.csv`, `fig_fabest_info.tex` (error against information added, pgfplots, P1
colours) and `manifest.json` (source and input hashes, protocol hash, commit, package
versions).

Reading: `docs/research/fabest-info-results.md` (written after the run).

## Choices that were ambiguous

| Choice | Options | Taken, and why |
|---|---|---|
| Target | load error; log-life error | load error: the P1 unit, defined for flat curves |
| What is predicted in Part B | a test of a seen series; an unseen series | unseen series: the question is what information replaces calibration tests |
| Slope | common; per series | common: 7–16 failures per series do not identify a slope reliably |
| Finish source | Master Index; `csv` treatment codes | Master Index (explicit summary column) |
| Ra across labs | raw; lab-corrected | raw: a correction would need the lab, which is not a feature |
| Ridge scale τ | tuned; fixed | fixed at 0.05: no tuning on the outcome |
| Weighting of tests | per test; per series | per test (primary), per series (secondary) |

## Dependencies

scikit-learn is used only for the black box. It is installed in the local uv environment, not
added to `pyproject.toml`; its version goes into the manifest. Without it the black-box rung is
skipped and the rest runs.

## Amendments

### A1 (post hoc, 23 December 2026, after the first run)

The first run (same code and settings as registered; scratch output, not re-cut) showed two
readings that the registered outputs cannot attribute:

1. the black box beats every grey-box rung by far, but it also receives σ_m/S_u, so it can learn
   its own mean-stress correction where the grey box keeps Goodman;
2. in Part A the residual model has a free intercept, so a gain can come from a bias learned on
   the other multiaxial (or mean-stress) series rather than from the lot, frequency or Ra.

Three diagnostics are added. They are labelled post hoc everywhere; the registered tables, the
decision rule and its verdicts are unchanged.

- **B-MS**: the same gradient boosting with inputs ln N and σ_m/S_u only (no FABEST feature),
  leave one series out. GBM − GBM_MS measures what the FABEST features add to a flexible model.
- **B-R−1**: the Part B ladder, ablation and black boxes on the 29 series at R = −1 only, where
  the Goodman rule plays no role. Same rules and outputs (`partB_ladder_Rm1.csv`).
- **A-β0**: in Part A, the intercept-only residual model (β0 learned on the other series, no z).
  The value of the extra information is then +Z against +β0; +β0 against the baseline is the
  value of the other series' bias, which is calibration information, not FABEST information.

### A2 (post hoc, 23 December 2026, after the A1 diagnostics)

A1 showed that the black box gains over GBM_MS on the R = −1 series, while no grey-box rung
passes the rule. To name the items the black box uses, one diagnostic is added:

- **B-GBM−G**: the black box without one feature group at a time (GBM−G1 … GBM−G5), leave one
  series out, on all series and on the R = −1 series. A group matters to the black box if its
  removal raises the RMS. Interpretation only; no decision rule is attached.
