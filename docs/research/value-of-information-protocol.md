# Value of calibration information: pre-registered protocol (d163, goal 4, minimal)

Status: registered 22 December 2026, before any result of `examples/value_of_information.py` was
computed. Changes after the first run are listed under *Amendments* with their reason; tables
are not re-cut after the results are seen.

## Question

The accuracy ceiling (`accuracy-ceiling-results.md`) leaves a gap between the error of the
criteria and the scatter floor on every class. How much of the error does one more item of
calibration information remove, when the physics of the predictor is held fixed? Goal 4 of
`docs/audit-checkpoint.md` asks, as a minimum, for:

1. **L1 vs L2**: axial S-N only, against axial plus torsion S-N, on held-out tests;
2. **the Su-normalised cross-batch result**: what the ultimate tensile strength of the target
   batch buys when the S-N data come from another batch of the same steel.

Not in this protocol: L0 (Su and FKM factors only; excluded by d163); L3 (one mean-stress series)
and L4, which need a choice of mean-stress model (see *Not registered* below); L5 (surface,
residual stress, defects), which no dataset of the cohort supplies and enters only as a bound
(the floor of the ceiling protocol).

## Information levels, operationally

For one material with R = -1 axial and torsion reference tests (roles `reference_axial` and
`reference_torsion` of the v15b cohort manifest):

- **L1 (axial S-N only).** The axial design curve $\sigma_{fit}(N) = A N^b$ of the R = -1 axial
  reference tests (`eval.fitting.fit_power_law_with_survival_std`, the curve of the ceiling
  protocol). No torsion data: the torsion strength at the same life is the zero-constant
  substitute of the ceiling controls, $\tau_{fit}(N) = \sigma_{fit}(N)/\sqrt{3}$ (von Mises,
  primary) or $\sigma_{fit}(N)/2$ (Tresca, sensitivity).
- **L2 (+ torsion S-N).** The same axial curve, and $\tau_{fit}(N) = A_t N^{b_t}$ fitted by the
  same function on the R = -1 torsion reference tests of the material. A material enters only
  if this torsion fit is identifiable by the repository rule (at least 5 tests, 1 decade of
  life, slope distinct from zero; `eval.fitting`).

## Predictor (physics held fixed)

The quadratic interaction of the axial and shear amplitudes, means and phase ignored, as in the
controls of the ceiling protocol:

$$e_L = \ln \sqrt{\left(\frac{\sigma_a}{\sigma_{fit}(N_{exp})}\right)^2 +
\left(\frac{\tau_a}{\tau_{fit}(N_{exp})}\right)^2}$$

with $\sigma_a$, $\tau_a$ the harmonic amplitudes of the test and $N_{exp}$ its life. At L1 (von
Mises substitute) this is exactly the von Mises control of the ceiling protocol, so L1 is not a
new estimator; at L2 the only change is the measured torsion curve. The expression is the
Gough-Pollard ellipse with the two S-N curves at the life of the test. It is used here as a
probe of information, not proposed as a criterion: holding the physics fixed is what makes the
difference L2 - L1 a value of information and not a mixture of information and model change.

## Held-out tests

- The assessed observations of the v15b life cohort (`Role == assessed` of
  `examples/data/accuracy_ceiling/ceiling_tests.csv`): classes Umean, Tmean, IP, OP, IPm, OPm.
  The R = -1 axial and torsion reference tests are the calibration data of L1 and L2 and are
  never scored. Exclusions as in the ceiling protocol (polygonal paths, radial stress,
  run-outs).
- Materials: the life datasets of v15b whose torsion fit is identifiable. Materials without it
  are listed and left out (L2 would equal L1 there).
- Umean tests have no shear amplitude, so L2 = L1 on them by construction; they are reported as
  a structural zero, the target of L3.
- Tests whose life lies outside the tested life range of the torsion reference set are flagged
  (`torsion_extrapolated`) and kept.

## Metric and statistics

- Per class and pooled over the multiaxial classes with shear (Tmean, IP, OP, IPm, OPm): n,
  RMS of $e_L$ at L1 and L2, bias, and $\Delta\mathrm{RMS} = \mathrm{RMS}(L2) - \mathrm{RMS}(L1)$
  on the same tests.
- Paired percentile bootstrap, 2000 draws, seed 0, resampling tests within each material
  (stratified), as in the ceiling protocol: 95 % interval of $\Delta\mathrm{RMS}$, and its paired
  standard error (the standard deviation of the bootstrap differences).
- Per material: RMS at L1 and L2 on the multiaxial classes with shear, and the fitted torsion
  curve (n, b_t, ratio $\tau_{fit}/\sigma_{fit}$ at $10^5$ cycles).
- Secondary comparison, same tests and bootstrap: L2 against the criterion selected without
  hindsight (LODO) and the hindsight best (ORACLE) of the ceiling run, read from
  `ceiling_tests.csv`.

## Su-normalised cross-batch result (42CrMo4)

- Batches: the three 42CrMo4 batches of `examples/data/material_families.json` (Santus, Reis,
  FABEST), six ordered design -> target pairs.
- Three information states for a target batch B and a design batch A, scored on the v15b
  assessed observations of B:
  - **own**: B calibrated on its own reference tests (the v15b pipeline run, level L2);
  - **transfer**: B predicted from A (`multifat-pipeline --design-material A`: Summary,
    constants, design set and master curve of A), no data of B;
  - **transfer + Su**: the same prediction with the allowable load scaled by the ratio of the
    ultimate tensile strengths, $r = S_{u,B}/S_{u,A}$ (Summary `Tensile_strength_MPa`):
    $e_L' = e_L - \ln r$. This is what a designer who knows A's S-N data and only a tensile test
    of B would do; it holds for every method because $e_L$ is a load error.
- Methods: the fixed full-coverage life panel of the ceiling protocol (23 methods) and the von
  Mises control (axial curve of A for the transfer; of B for own).
- Reported per method and pooled over the panel (median over methods): RMS own, transfer,
  transfer + Su, and the paired differences transfer - own and (transfer + Su) - transfer, with
  the bootstrap of the tests within each target batch (2000 draws, seed 0) pooled over the six
  pairs. Primary statistic: the median over the panel of the paired difference
  (transfer + Su) - transfer, with the interval obtained by applying the same bootstrap draws to
  every method and taking the median in each draw.

## Outputs (one command)

`uv run python examples/value_of_information.py <pipeline_results_dir> [--transfer-dir <dir>]`
writes `examples/data/value_of_information/`:

- `voi_tests.csv`: per held-out test, material, class, $e_L$ at L1 (von Mises and Tresca
  substitutes) and L2, the flag `torsion_extrapolated`, and the LODO and ORACLE errors;
- `voi_by_class.csv`: class x comparison, with n, RMS, $\Delta$RMS, interval and paired SE;
- `voi_by_material.csv`: per material, the torsion fit and RMS at L1 and L2;
- `voi_cross_batch.csv` and `voi_cross_batch_summary.csv`: the Su-normalised result (written only
  when the transfer runs are given);
- `manifest.json`: protocol hash, cohort id, git commit, inputs and output hashes.

`tests/test_value_of_information.py` checks the predictor on closed-form cases (L1 equals the
von Mises control; L2 equals L1 when the torsion curve is $\sigma_{fit}/\sqrt{3}$; the Su shift) and
the committed outputs against their manifest.

## Interpretation fixed in advance

- A class where $\Delta\mathrm{RMS} < 0$ with an interval that excludes zero: the torsion S-N curve
  carries information for that class even with the physics held fixed.
- If, on a class, L2 is not worse than LODO (interval of L2 - LODO includes zero or is negative),
  the gain of the criteria over von Mises on that class is reproduced by information alone
  (the measured torsion curve); otherwise the criteria add something beyond that information
  (phase, mean stress, plane physics).
- A class with $\Delta\mathrm{RMS}$ near zero and L1 far above the floor: the missing information is
  not the torsion curve (on mean-stress classes, the mean-stress sensitivity, which is L3).
- Cross batch: if (transfer + Su) - transfer is negative with an interval that excludes zero, a
  tensile test of the target batch recovers part of the transfer penalty; the fraction recovered
  is $(\mathrm{RMS}_{tr} - \mathrm{RMS}_{tr+Su}) / (\mathrm{RMS}_{tr} - \mathrm{RMS}_{own})$, median
  over the panel. Three batches of one steel support no statement on other materials.

## Not registered here (needs a decision of the maintainer)

- **L1 vs L2 for the registered criteria themselves.** The criteria take torsion information in
  different ways: the torsion fatigue limit in the Summary (`Taum1`, the ratio kappa), the
  torsion Basquin constants (`tau_f`, `b0`), plane constants calibrated on the scatter of the
  axial and torsion tests together (`k_FS`, `k_FI`, `L_LI`, `a_MSWT`, `k_MGSE`, `k_PDS`), and a
  torsion design set (MWHS). Running them at L1 needs, for each route, an axial-only substitute
  (von Mises 1/sqrt(3), Tresca 1/2, a material-class factor such as FKM's, or each paper's own
  rule), and the plane constants are not identifiable from axial tests alone. Each choice moves
  the result, so it is left to the maintainer.
- **L3 (one mean-stress series).** With the physics held fixed, a mean-stress series needs a
  form for the mean-stress term (a Haigh line with a fitted slope M, Walker, Goodman with Su,
  SWT); the result depends on it.

## Amendments

1. (22 December 2026, after the L1/L2 tables were first computed, before the cross-batch run.)
   Two presentation tables for the article figure were added, `voi_figure_levels.csv` and
   `voi_figure_delta.csv`: the pooled RMS over the classes with shear, with a stratified
   bootstrap interval, for the probe at L1 and L2 and for LODO and ORACLE of the ceiling run
   (placed at L2: the criteria use the full calibration information of the pipeline); and per
   material the probe's L2 - L1 with the standard error of a bootstrap of its tests. They are
   derived from `voi_tests.csv` and add no new comparison; the per-material standard errors are
   descriptive. Reason: the figure of the article reads this schema.
