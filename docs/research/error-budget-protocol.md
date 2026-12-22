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

None.
