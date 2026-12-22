# Accuracy ceiling of multiaxial HCF criteria: pre-registered protocol (d163, goal 3)

Status: registered 22 December 2026, before any result of `examples/accuracy_ceiling.py` was
computed. Changes after the first run are listed under *Amendments* with their reason; tables
are not re-cut after the results are seen.

## Question

Given the same data, the criteria of the repository reach similar accuracy. Is the residual error
a limit of the physics in the criteria, of the information in the data, or of experimental
scatter? The benchmark bounds the answer from three sides:

- **floor**: the error left by the scatter of the reference tests themselves;
- **controls**: what a criterion with no multiaxial physics achieves on the same tests;
- **stratification**: on which loading classes the criteria differ, and where all of them fail.

## Data

- Cohort: `examples/data/v15b_cohort/cohort_manifest.json` (min_tests = 5, d163), its pinned
  shared assessed observation ids, and the full `--models all` pipeline run it was frozen from.
- Primary set: the 11 ranked fatigue-life datasets. Secondary set: the 8 ranked fatigue-limit
  datasets (no floor, see below).
- Excluded from every estimator: polygonal-path tests (Kim 2004 Table 4 does not reproduce,
  d162; they enter a later study), run-outs (bounds only), tests with a radial stress component.

## Error metric

Load-equivalent error $e_L = \ln(1/s^*)$ (`multifat.eval.load_error`); for limit states
$e = \ln(1 + FI_{load})$. Reported per estimator and class: n, RMS, bias, the 95 % quantile of the
non-conservative error $\max(0, -e_L)$, and the life factor $\exp(k \cdot \mathrm{RMS})$ with $k =
-1/b$ of the material's axial design curve (median over materials), so that a load error is
also read in life.

## Loading classes

From the workbook harmonics of each test: `U` (axial, R = -1; design set, scored only as the
floor), `Umean` (axial with mean stress), `T` (torsion, R = -1), `Tmean`, `IP` and `OP`
(in-phase / out-of-phase axial-torsion, zero means), `IPm` and `OPm` (with means). `T` is
reported as a **calibration residual**, not as a prediction: the torsion tests also fix the
constants of the scatter calibration (`cli/calibrate.py`) and `Taum1`.

## Estimators

1. **Controls (no multiaxial physics, zero fitted constants beyond the axial design curve):**
   von Mises $\sigma_{eq,a} = \sqrt{\sigma_a^2 + 3\tau_a^2}$ and Tresca $\sqrt{\sigma_a^2 +
   4\tau_a^2}$ of the harmonic amplitudes, phase and means ignored, scored against the axial
   design curve: $e_L = \ln(\sigma_{eq,a} / \sigma_{fit}(N_{exp}))$, with $\sigma_{fit}$ the
   power law of `eval.fitting.fit_power_law_with_survival_std` on the R = -1 axial design set.
   For limit states, $e = \ln(\sigma_{eq,a} / \sigma_{-1})$. These are controls, not registered
   methods.
2. **Fixed panel:** every method with full coverage in v15b (life: the 23 methods with K = 11 in
   `ranking_life.csv`; limit: the 21 with K = 8 in `ranking_limit.csv`). Reported as the
   minimum, median and maximum of the panel RMS per class.
3. **Leave-one-dataset-out (LODO) selection:** for each material, the method with the lowest
   mean relative error $z = \ln(\mathrm{RMS}/\mathrm{median\ RMS})$ over the other materials of
   the same kind, among methods scored on the held-out material and on at least 75 % of the
   others; it is scored on the held-out material. This is the method a user would pick without
   seeing the data.
4. **Oracle best:** the per-material best method in v15b, an optimistic upper bound (selection
   among about 40 methods on the same tests).

## Floor

- **Primary:** leave-one-out residual of the R = -1 axial design fit, per material: each design
  test is predicted by the power law fitted on the others, and its residual is read in load,
  $\ln(\sigma_a / \sigma_{fit,-i}(N))$. RMS per material, median over materials.
- **Bands:** the in-sample residual of the same fit (optimistic), and the 42CrMo4 batch scale
  of `examples/data/batch_comparison/42CrMo4/` (offsets between batches common to all methods),
  as the order of inter-laboratory scatter.
- Fatigue-limit datasets record no staircase scatter; they get no floor, only the controls.

## Statistics

Percentile bootstrap, 2000 draws, seed 0, resampling tests within each material (stratified),
for every RMS and for paired differences between an estimator and von Mises on the same tests.
A difference counts only if its 95 % interval excludes zero.

## Outputs (one command)

`uv run python examples/accuracy_ceiling.py <pipeline_results_dir>` writes
`examples/data/accuracy_ceiling/`:

- `ceiling_by_class.csv`: class x estimator, with n, RMS, CI, bias, non-conservative q95;
- `ceiling_by_material.csv`: material x estimator, with the floor columns;
- `manifest.json`: cohort id, git commit, implementation revision, input hashes;
- `docs/images/accuracy_ceiling.png`: RMS by class for the controls, the panel band, LODO and
  oracle, with the floor band.

`tests/test_accuracy_ceiling.py` checks the controls and the leave-one-out floor on synthetic
data, and the committed outputs against their manifest.

## Interpretation fixed in advance

- If LODO is not better than von Mises on a class (interval includes zero), that class cannot
  discriminate between criteria with the present data.
- If LODO is within the floor band on a class, the class is at the scatter limit: more
  criteria cannot help, only more or better information.
- The gap between LODO and the floor, where it exists, is the room that second-order
  information (batch, surface, residual stress, defects, mean-stress sensitivity) could fill;
  goal 4 measures what one extra item of information buys.

## Amendments

None.
