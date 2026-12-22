# Accuracy ceiling: secondary and sensitivity analyses (post hoc, d163)

Status: registered 22 December 2026, before any result of
`examples/accuracy_ceiling_sensitivity.py` was computed. These analyses are **post hoc** with
respect to the [accuracy-ceiling protocol](accuracy-ceiling-protocol.md): they were defined after
its results were read, in answer to a critical review of the draft article. They do not change
the primary result; they test how much of it depends on the choices it made. Changes after the
first run are listed under *Amendments* with their reason.

All analyses use the v15b cohort, the full `--models all` pipeline run it was frozen from, the
error variables, loading classes, exclusions and bootstrap of the primary protocol (2000 draws,
seed 0, tests resampled within each material), unless stated otherwise.

## S1. Mean-stress-corrected control

The von Mises control ignores mean stresses, so part of the gain of the criteria on the classes
with means (Tmean, IPm, OPm, Umean) could be built into the comparison. S1 adds a control with a
mean-stress correction that uses only a static property, the ultimate tensile strength $S_u$
(Summary `Tensile_strength_MPa`), and no fitted constant beyond the axial design curve.

- **Primary form (S1a):** Goodman line on von Mises equivalents of the amplitude and of the mean,
  the textbook treatment of combined fluctuating loads (Budynas & Nisbett, *Shigley's Mechanical
  Engineering Design*, chapter on fatigue under combined loading modes [VERIFY edition and
  page]):
  $$\sigma_{eq,a} = \frac{\sqrt{\sigma_a^2 + 3\tau_a^2}}{1 - \sigma_{eq,m}/S_u}, \qquad
  \sigma_{eq,m} = \mathrm{sign}(\sigma_m)\sqrt{\sigma_m^2 + 3\tau_m^2}$$
  with the sign of the axial (here: hydrostatic) mean; a mean shear alone counts as tensile.
  For $\sigma_{eq,m} < 0$ no correction is applied (no benefit from compression, the usual
  conservative convention). A test with $\sigma_{eq,m} \ge S_u$ is reported and left out.
- **Variant (S1b):** the same Goodman line with the hydrostatic mean of Sines (1959),
  $\sigma_{eq,m} = \sigma_m$ (the first invariant of the mean stress, the axial mean in this
  cohort, since tests with a radial stress are excluded): a mean shear has no effect.
- Scored like the von Mises control: life, $e_L = \ln(\sigma_{eq,a}/\sigma_{fit}(N_{exp}))$;
  limits, $e = \ln(\sigma_{eq,a}/\sigma_{-1})$.
- Reported by class: RMS of each control, and the paired differences LODO - S1a, LODO - S1b and
  S1a - VM with 95 % intervals. The pre-registered reading rule of the primary protocol is
  applied to LODO - S1a: a class discriminates only if the interval excludes zero.
- The choice between S1a and S1b decides the result on mean-shear tests (59 of the 67 Tmean
  life tests carry a mean shear and no axial mean); both are reported, S1a is the primary
  because it is the form a designer applies without a multiaxial criterion.

## S2. Robustness of the selection without hindsight

The primary LODO picked WANG2018 for 8 of 11 life datasets and BP for all 7 limit datasets.

- **S2.1 Alternative selection rules**, each with the eligibility of the primary rule (method
  scored on the held-out material and on at least 75 % of the others), from
  `examples/data/v15b_cohort/cell_stats_all.csv`:
  - *median rank*: the method with the lowest median rank of its RMS among the methods scored on
    each other material;
  - *family*: the family (`Family` of `ranking_all.csv`: critical plane, invariant, integral)
    with the lowest mean z of its eligible methods on the other materials; the estimator is the
    per-test median error of the eligible methods of that family scored on the held-out test
    (an ensemble of the family, not one method);
  - *panel median*: no selection; the per-test median error of the fixed full-coverage panel of
    the primary protocol.
- **S2.2 Leakage check.** The repository records the source paper of a dataset in
  `Experimental_Data/PROVENANCE.md` (prose), and of a method in
  `src/multifat/models/references.py`; the two are not linked in machine-readable form. The only
  documented case where a method's paper supplied a cohort dataset is WANG2018 and
  `Al7075_T651_Wang` (Wang, Shang, Sun & Chen 2018). Two variants:
  - *selection leakage*: the cell (WANG2018, Al7075_T651_Wang) is removed from the evidence used
    to select a method for every other held-out dataset;
  - *scoring leakage*: when `Al7075_T651_Wang` is held out, WANG2018 is not a candidate;
  - both together.
  For the limit datasets: BP (Böhme & Papuga 2024) was developed on the FatLim database, from
  which the limit datasets of the cohort are taken; whether each dataset was in its development
  set is not recorded. Reported as a variant with BP removed from every limit selection.
- Reported per rule: the picks per material, RMS by class with intervals, and the paired
  difference to von Mises, read with the rule of the primary protocol.

## S3. Cohort threshold and error metric

- **S3.1 min_tests = 3.** The cohort frozen from the same pipeline run with
  `examples/freeze_v15_cohort.py --min-tests 3` (otherwise v15b settings), and the estimators of
  the primary protocol recomputed on it (panels, cells and LODO from that cohort). Its outputs
  stay in a scratch folder; only the by-class table is committed, with the list of materials
  that change.
- **S3.2 Error in life.** The same estimators and picks as the primary run, scored with the life
  error $e_N = \ln(N_{exp}/N_{pred})$: `Error_ln` of the pipeline outputs, or
  $\ln 10 \cdot$ `Error_log10_native` for native-life models when `Error_ln` is empty. For the
  controls $e_N = k_m e_L$, with $k_m = -1/b$ of the material's axial design curve (exact for a
  power law). Tests with a non-finite life error of an estimator (a curve too flat for a life,
  an infinite predicted life) are left out of that estimator's statistics and counted. The
  selection is not redone in life: S3.2 isolates the metric, not the selection.
- Reported: the by-class table in the form of the primary one, and whether each reading of the
  primary protocol (interval of LODO - VM including zero or not) is the same.

## S4. Oracle below the floor

- Count the life materials whose oracle RMS is below their leave-one-out floor, from the
  committed `ceiling_by_material.csv` (no new run).
- For each life material, a split-half check of the oracle: 500 random splits of its assessed
  tests (seed 0) into halves; the best method by RMS on one half (among the methods with an error
  on every test of the material) is scored on the other half. Reported: mean in-sample minimum,
  mean out-of-half RMS, and the floor. The gap between the two is the selection optimism of the
  oracle.
- The uncertainty of the floor: percentile bootstrap (2000 draws, seed 0) of the leave-one-out
  RMS of each material's axial design set.
- Reading: an oracle below the floor is not a contradiction, because the floor is the scatter of
  the axial design tests, a different set of tests from the assessed ones, and the oracle is
  selected on the tests it is scored on. It becomes informative only if the out-of-half RMS is
  also below the floor's interval.

## Outputs (one command)

`uv run python examples/accuracy_ceiling_sensitivity.py <pipeline_results_dir>
--cohort3-dir <dir>` writes `examples/data/accuracy_ceiling_sensitivity/`:
`s1_mean_stress_control.csv`, `s2_selection_by_class.csv`, `s2_selection_picks.csv`,
`s3_min_tests3_by_class.csv`, `s3_life_metric_by_class.csv`, `s4_oracle_floor.csv` and
`manifest.json`. `tests/test_accuracy_ceiling_sensitivity.py` checks the controls and the
selection rules on closed-form and synthetic cases, and the committed outputs against their
manifest.

## Amendments

Recorded on 22 December 2026, after the first run and before the committed run. None changes a
registered quantity, estimator, cohort or seed; each adds a column or states how a step was
implemented.

1. **Floor bootstrap (S4), clarification.** The bootstrap resamples the leave-one-out residuals
   of the axial design set (the design curve is not refitted on each draw). This was the
   implementation before the first run; it is stated here because the protocol did not say it.
2. **Reading columns.** Each paired difference carries `reading` (`lower`, `higher` or
   `includes 0`, the rule of the primary protocol). The S3 tables also carry the interval and
   reading of the primary run and `same_reading`. Reason: the first run showed that a reading
   can keep "0 excluded" while its sign reverses (S3.2, Tmean), so the sign must be compared.
3. **Selection margins (S2).** `s2_selection_picks.csv` adds, for the LODO rule and its leakage
   variants, the mean z of the pick, the runner-up and the margin in z. Reason: in the first
   run the selection-leakage variant changed the pick of Ti6Al4V_Berto, and the size of the
   margin is needed to read that change.
4. **Same tests in load (S3.2).** For TRESCA, LODO and ORACLE, the difference to von Mises in
   load is also given on the tests that keep a finite life error. Reason: the methods whose
   master curve is too flat for a life prediction (`Metric_mode` DP_DIFF, for example WANG2018 on
   42CrMo4_FABEST, 42CrMo4_Reis, 42CrMo4_Santus and Ti6Al4V_Berto) have no life
   error, so S3.2 changes both the metric and the tests scored; this column separates the two.
   The full-coverage panel in S3.2 keeps only the panel methods with a finite life error on
   every test of the class (counted in `n_panel_nonfinite_tests`).
5. **Torsion floor and optimism (S4).** `s4_oracle_floor.csv` adds the selection optimism (mean
   out-of-half minus mean in-half RMS), whether the out-of-half RMS is below the floor
   interval, the loading classes of the assessed tests and, as a descriptive reference, the
   leave-one-out RMS of the R = -1 torsion reference failures (fitted as $\tau_a = A N^b$,
   reported when at least 5 exist). Reason: the one oracle below the floor (42CrMo4_Santus)
   is scored on torsion tests only, so its natural scale is the torsion scatter.
6. **Spelling.** S2.2 writes the author's name as Böhme, the convention of hand-written
   documentation (`tests/test_notation.py`); no content changed.
