# Error budget of the accuracy ceiling: pre-registered protocol (d163, goal 3, addendum)

Status: registered 22 December 2026, before any result of `examples/error_budget.py` was
computed. The class RMS values of the ceiling run (`accuracy-ceiling-results.md`) were already
known; the budget re-expresses them and adds no new estimator. Changes after the first run are
listed under *Amendments* with their reason; tables are not re-cut after the results are seen.

## Question

Where does the error of the von Mises control go? The ceiling run gives, per loading class,
four reference levels of the same tests. This protocol splits the mean squared load error of the
control into nested shares, so that each share can be read as physics, information or scatter.

## Inputs (no new computation of errors)

- `examples/data/accuracy_ceiling/ceiling_tests.csv`: per-test load errors $e_L$ of VM, LODO and
  ORACLE, with material and class.
- `examples/data/accuracy_ceiling/ceiling_by_material.csv`: the leave-one-out floor
  `floor_loo` of each material.
- `examples/data/accuracy_ceiling/manifest.json`: the batch scale `floor.batch` (RMS of the
  42CrMo4 batch offsets common to all methods).

Tests: fatigue-life datasets, `Role == assessed`, classes Umean, Tmean, IP, OP, IPm, OPm, with
VM, LODO and ORACLE all finite on the same test. The torsion class T is a calibration residual
and is left out. Fatigue-limit datasets have no floor and are left out.

## Ladder of reference levels

For a set of tests $i = 1..n$ (a class, or all life classes pooled), in mean squared error:

| Level | Definition |
|---|---|
| $M_{VM}$ | $\overline{e_{L,VM}^2}$, control without multiaxial physics |
| $M_{LODO}$ | $\overline{e_{L,LODO}^2}$, method chosen without seeing the dataset |
| $M_{OR}$ | $\overline{e_{L,ORACLE}^2}$, per-material best method, chosen in hindsight |
| $M_{B}$ | $s_B^2$, square of the batch scale (one number for all tests) |
| $M_{F}$ | $\overline{f_m^2}$, mean over the tests of the squared LOO floor of their material |

The shares are increments between consecutive levels, divided by $M_{VM}$:

- **physics without hindsight** $P = (M_{VM} - M_{LODO})/M_{VM}$;
- **selection in hindsight** $H = (M_{LODO} - M_{OR})/M_{VM}$;
- **residual above the batch scale** $R = (M_{OR} - M_{B})/M_{VM}$;
- **batch band** $B = (M_{B} - M_{F})/M_{VM}$;
- **floor** $F = M_{F}/M_{VM}$.

By construction $P + H + R + B + F = 1$. Increments are also reported in absolute MSE.

## Negative increments

The levels are not forced to be ordered. A negative increment is reported with its sign and its
interval, never clipped and never moved to another share. The shares still sum to one. Fixed
meanings:

- $P < 0$: the method chosen without hindsight is worse than the control. The criteria add no
  usable physics on this class with the present calibration data. $H$ then exceeds the error
  that hindsight removes from the control.
- $R < 0$: the hindsight best lies below the batch scale. Hindsight selection fits part of the
  batch-specific error; $|R|$ measures this optimism, and $B + F$ is then larger than the error
  the oracle leaves.
- $B < 0$: the material floors exceed the batch scale (possible only for few materials).
- A material whose oracle RMS is below its own floor is listed in the per-material table, with
  the same rules.

## Interpretation fixed in advance

- $P$ is **physics-limited** gain: what the criteria deliver without hindsight.
- $H$ is **information-limited**: the panel of criteria contains it, but the calibration data
  (R = -1 axial and torsion tests) do not tell which criterion to use. The criteria cannot
  reach it without hindsight; only more information can.
- $R$ is **beyond the panel**: no criterion reaches it even with hindsight, and it is above the
  batch scale. It needs new physics or new material information; this protocol cannot separate
  the two.
- $B + F$ is **scatter-limited**: error of the order of batch-to-batch and within-batch scatter
  of the reference tests.
- The answer for a class names its largest share. If the 95 % interval of the largest share
  overlaps the interval of the second, both are named.

## Statistics

Percentile bootstrap, 2000 draws, seed 0, resampling tests within each material (stratified), as
in the ceiling protocol. For the pooled budget the strata are again the materials. All levels and
shares of one draw are computed on the same resampled tests, so their sum is one in every draw.
Within-material resampling keeps the test count per material, so $M_F$ and $M_B$ are fixed in
the bootstrap: the intervals do not include the uncertainty of the floor or of the batch scale.

## Outputs (one command)

`uv run python examples/error_budget.py` writes `examples/data/error_budget/`:

- `budget_by_class.csv`: per class and pooled, n, materials, levels, increments and shares with
  95 % intervals, and the label of the largest share;
- `budget_by_material.csv`: per material (life classes pooled), the same without intervals;
- `manifest.json`: input hashes, protocol hash, git commit, seed, draws.

`uv run python examples/error_budget.py --check` verifies the outputs against the manifest.
`tests/test_error_budget.py` checks the identity $P + H + R + B + F = 1$, the signed handling of
negative increments on synthetic data, and the committed outputs.

## Amendments

### A1. Cross-validated oracle (post hoc, registered 22 December 2026)

Status: registered after the primary run and before any result of this amendment was computed.
It is a **secondary, post hoc** analysis. The primary budget above is not changed.

**Reason.** The oracle is the method with the lowest RMS among 34 to 48 methods, chosen on the
same tests it is scored on. Part of H can therefore be scatter fitted by the choice. The primary
run shows it on 42CrMo4_Santus (oracle below its own floor). The claim that nothing is left
above the batch scale (R near zero) is exposed to this bias.

**Cross-validated oracle (ORACLE_cv).**

- Inputs: the per-test load errors of every method of the full pipeline run the cohort was
  frozen from (the run read by `examples/accuracy_ceiling.py`). The candidate pool of a material
  is the pool of the primary oracle: the methods of `cell_stats_all.csv` for that material,
  restricted to those with a finite error on every budget test of the material. The run is
  accepted only if, with all tests, the selection reproduces `ORACLE_method` of every material.
- Split: for each material, the budget tests are split into two halves at random, stratified by
  class. Within each class the tests are shuffled and dealt in turn to the two halves, starting
  from a random half.
- Selection: the method with the lowest mean squared error on one half (ties: first in
  alphabetical order) is scored on the other half; then the halves swap. Each test gets one
  out-of-fold error per split.
- 200 random splits, seed 0. For each test, $q_i$ is the mean over the splits of its squared
  out-of-fold error. $M_{OR,cv} = \overline{q_i}$ over the tests of a class, or pooled.

**Shares (fractions of $M_{VM}$).**

- $H_{cv} = (M_{LODO} - M_{OR,cv})/M_{VM}$: information that is specific to the dataset and
  transfers within it;
- $S = H - H_{cv} = (M_{OR,cv} - M_{OR})/M_{VM}$: selection noise of the primary oracle;
- $R_{cv} = (M_{OR,cv} - M_{B})/M_{VM}$.

The secondary ladder is $P + H_{cv} + R_{cv} + B + F = 1$. Negative values keep their sign, as
in the primary budget.

**Statistics.** Two kinds of spread are reported.

- Split spread: the 2.5 % and 97.5 % quantiles over the 200 splits of $M_{OR,cv}$, $H_{cv}$, $S$
  and $R_{cv}$, each split scored on all tests.
- Test sampling: the stratified bootstrap of the primary budget (2000 draws, seed 0, tests
  resampled within each material), applied jointly to $e_{VM}$, $e_{LODO}$, $e_{OR}$, $q_i$ and
  the floor, conditional on the splits.

**Interpretation fixed in advance.**

- Two-fold selection uses half the tests, so ORACLE_cv is pessimistic. $H_{cv}$ is a lower bound
  of the transferable information and $S$ an upper bound of the selection noise. The truth lies
  between the primary and the cross-validated budget.
- The conclusion "error above the scatter scale is information-limited" **survives** on a class
  if the bootstrap interval of $H_{cv}$ excludes zero and $H_{cv} \ge R_{cv}$.
- If the bootstrap interval of $R_{cv}$ excludes zero, a share above the batch scale that no
  criterion reaches out of sample is real on that class.

**Outputs.** `uv run python examples/error_budget_cv_oracle.py <pipeline_results_dir>` writes, in
`examples/data/error_budget/`:

- `cv_oracle_by_class.csv`;
- `cv_oracle_by_material.csv`, including the reproduction check of the oracle;
- `cv_oracle_tests.csv` ($q_i$ per test);
- `manifest_cv.json` (input hashes, including a combined hash of the per-method run files, the
  protocol hash, the commit, the seeds and the number of splits).

`--check` verifies them.

### A2. Mean-stress rung: von Mises with a Goodman correction (post hoc, registered 22 December 2026)

Status: registered after the primary run and A1, and before any result of this amendment was
computed. It is a **secondary, post hoc** analysis. The primary budget and A1 are not changed.

**Reason.** The sensitivity analysis S1 (`accuracy-ceiling-sensitivity-results.md`, branch
`feat/p1-sensitivity`) found that a von Mises control with a Goodman correction that uses only
$S_u$ and the axial mean (S1b) does as well as LODO on life IPm and OPm. The physics share P of
the primary budget therefore mixes a trivial mean-stress correction, which needs no multiaxial
criterion, with multiaxial physics. This was seen before A2 was written: on IPm and OPm the
class RMS of S1b and LODO are already known, so the expected outcome of $P'$ on those two
classes is not a test.

**Extra rung (S1b).** Exactly the S1b control of the sensitivity script
(`examples/accuracy_ceiling_sensitivity.py`, `goodman_amplitude(..., mean="hydrostatic")`,
replicated, not changed):

- amplitude $\sigma_{S1b} = \sqrt{\sigma_a^2 + 3\tau_a^2}\,/\,(1 - \sigma_m/S_u)$ for
  $0 < \sigma_m < S_u$; plain von Mises amplitude for $\sigma_m \le 0$ (no benefit from
  compression); undefined for $\sigma_m \ge S_u$;
- $\sigma_m$ is the axial mean, the first invariant of the mean stress of the axial-torsion tests
  (Sines); a mean shear gets no correction; $S_u$ is `Tensile_strength_MPa` of the workbook;
- error $e_{L,S1b} = \ln(\sigma_{S1b}/\sigma_{fit}(N_{exp}))$ with the axial design fit
  $\sigma_{fit} = A N^b$ of the ceiling run, as for VM.

Undefined tests: in the sensitivity run S1b is finite on every life budget test. If a test were
undefined it would be dropped from every level of the A2 budget of its class and counted in the
output. The run is accepted only if the class RMS of S1b on the budget tests reproduces
`s1_mean_stress_control.csv` (estimator `GM_H`, life) to its 6 printed digits.

**Ladder and shares (fractions of $M_{VM}$).** $M_{S1b} = \overline{e_{L,S1b}^2}$.

- **mean-stress correction** $M = (M_{VM} - M_{S1b})/M_{VM}$;
- **multiaxial physics beyond it** $P' = (M_{S1b} - M_{LODO})/M_{VM}$, so $M + P' = P$;
- $H$, $R$, $B$, $F$ as in the primary budget, and $H_{cv}$, $R_{cv}$ as in A1 (the $q_i$ of
  `cv_oracle_tests.csv`).

Two ladders: $M + P' + H + R + B + F = 1$ and $M + P' + H_{cv} + R_{cv} + B + F = 1$. Negative
shares keep their sign. $M < 0$: the correction makes the control worse. $P' < 0$: the method
chosen without hindsight is worse than the corrected control.

**Interpretation fixed in advance.**

- On a class, multiaxial physics adds to the mean-stress correction if the bootstrap interval of
  $P'$ excludes zero and $P' > 0$.
- If the interval of $P'$ includes zero while that of $M$ excludes zero and $M > 0$, the physics
  share P of the primary budget on that class is a mean-stress correction.
- Zero-mean classes (IP, OP) are a check: $M$ must be about zero there.

**Statistics.** The stratified bootstrap of the primary budget (2000 draws, seed 0, tests
resampled within each material, the classes and then the pool drawn in the primary order with one
generator), applied jointly to $e_{VM}$, $e_{S1b}$, $e_{LODO}$, $e_{OR}$, $q_i$ and the floor. With
no undefined test the draws are those of the primary run, so H, R, B and F keep their primary
intervals.

**Outputs.** `uv run python examples/error_budget_goodman.py` (reads the workbooks of the frozen
cohort; no pipeline run is needed) writes, in `examples/data/error_budget/`:

- `budget_goodman_by_class.csv`: per class and pooled, levels, shares with 95 % intervals;
- `budget_goodman_by_material.csv`: per material, the same without intervals;
- `budget_goodman_tests.csv`: $e_{L,S1b}$ per test;
- `manifest_goodman.json`: input hashes, protocol hash, commit, seed, draws, the reproduction
  check of S1b.

`--check` verifies them.
