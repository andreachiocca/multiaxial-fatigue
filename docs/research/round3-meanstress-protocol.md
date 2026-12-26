# Round 3: direct test of the mean-stress hypothesis (I3) and an IIW out-of-phase rule

Status: **post hoc**. Written on 26 December 2026, after the simulated review round 2 of the
accuracy-ceiling article (P1) and before any number of `examples/round3_meanstress.py` was
computed. It is committed before the script. Changes after the first run go under
*Amendments* with their reason; tables are not re-cut after the results are seen.

## Why (review round 2)

- R1-M5: the claim "on classes with means, the missing item is the mean-stress sensitivity of
  the material" (value-of-information reading 3, revision B1) is indirect. Some datasets hold
  axial mean-stress tests and combined tests with means, so the claim can be tested directly.
- R1-M2: the Gough-Pollard rule is the multiaxial rule of the IIW recommendations, which add a
  comparison value CV for non-proportional loading. A designer's question is whether this
  code-type rule closes the out-of-phase gap to the criteria.

Names follow the round-3 naming table of the article: von Mises control (VM control), GP rule,
Goodman (VM mean), Goodman (axial mean), GP + mean, IIW OP, LODO, panel median, oracle.
Information levels: I1 axial S-N curve; I2 + torsion S-N curve; I3 + one axial mean-stress
series.

## Part 1. GP rule with a fitted mean-stress sensitivity (I3)

### Datasets and tests (fixed before computing)

From the v15b cohort (`examples/data/accuracy_ceiling/ceiling_tests.csv`, `Role == assessed`,
harmonic tests only, exclusions as in the ceiling protocol):

- **Calibration tests (I3)**: the axial mean-stress tests of the dataset, i.e. tests with an
  axial amplitude, no shear amplitude, an axial mean $\sigma_m \neq 0$ and no mean shear. If a
  fatigue-limit dataset has none, the R = 0 axial fatigue limit of its Summary (`Sig0`, stored
  as the maximum stress) is the single calibration point ($\sigma_a = \sigma_m = $ `Sig0`/2).
- **Target tests (scored)**: every other assessed test with a mean stress, i.e. classes Tmean,
  IPm, OPm, and Umean tests whose mean includes a mean shear (axial amplitude with static
  torsion). They are never used for any calibration.
- **Eligibility**: a dataset enters if it has at least one calibration point, at least one
  target test, and the mean-stress sensitivity is identifiable: at least one calibration point
  with $|\sigma_m|/\sigma_a \ge 0.25$. Datasets that fail are listed with the reason.
- Life datasets also need an identifiable torsion S-N curve (rule of the value-of-information
  protocol); limit datasets need `Sigm1` and `Taum1` in the Summary.
- Expected from the workbooks (checked before writing this protocol): life Al7075_T6,
  Al7075_T651_Wang (Al2024_T3_Gates fails identifiability: its three axial tests with a mean
  have $|\sigma_m|/\sigma_a < 0.04$); limit 30NCD16, 34Cr4 (calibrated on `Sig0`: its only
  Umean test is axial plus static torsion, a target), 34Cr4_FKM105, 34CrNiMo6_Pallares, S65A.
  Life and limit are reported apart (primary) and pooled (secondary).

### Predictor

Reference strengths: life datasets, the axial curve $\sigma_{fit}(N)$ and the torsion curve
$\tau_{fit}(N)$ of the R = -1 reference tests at the life of the test (as the GP rule of the
value-of-information run, level L2 there); limit datasets, $\sigma_{-1}$ = `Sigm1` and
$\tau_{-1}$ = `Taum1`.

- **GP rule (I2)**: $\rho = \sqrt{(\sigma_a/\sigma_{fit})^2 + (\tau_a/\tau_{fit})^2}$,
  $e = \ln \rho$ (means and phase ignored).
- **GP + mean (I3, primary)**: Walker's equivalent amplitude applied to the GP amplitude in
  axial units, $\sigma_{eq,a} = \rho\,\sigma_{fit}$, with the axial (normal) mean:
  $$e = \ln\rho + (1-\gamma)\,\ln\!\left(1 + \frac{\sigma_m}{\sigma_{eq,a}}\right).$$
  For an axial test this is exactly Walker, $\sigma_{ar} = \sigma_{max}^{1-\gamma}\sigma_a^{\gamma}$.
  $e$ is undefined when $\sigma_{eq,a} + \sigma_m \le 0$ (counted, not scored).
- **Calibration of $\gamma$**: on the calibration points only, least squares of $e$ (closed
  form, $1-\gamma = -\sum x y / \sum x^2$ with $x = \ln(1 + \sigma_m/\sigma_a)$,
  $y = \ln(\sigma_a/\sigma_{fit})$). No bound on $\gamma$; values outside [0, 1] are reported.

Why Walker as the primary form: it has one parameter that is fitted on tests of the material
(the I3 information), it holds for tensile and compressive means without a separate rule, it
contains SWT ($\gamma = 0.5$) and Goodman-like behaviour as special cases, and Dowling,
Calhoun and Arcari (2009, doi:10.1111/j.1460-2695.2008.01322.x) found it the most accurate
one-parameter mean-stress form on stress-life data of steels and aluminium alloys. Why the axial
mean: a mean shear stress does not lower the torsional fatigue limit of ductile metals while a
normal mean does (Davoli et al. 2003, doi:10.1016/s0142-1123(02)00174-3), which is the basis of
Sines-type and Goodman (axial mean) corrections.

Sensitivities (reported, not read for the hypothesis):

- S1, mean measure: the signed von Mises mean of Goodman (VM mean) in place of $\sigma_m$.
- S2, form: a linear Haigh line with a fitted slope $M$ (the mean-stress sensitivity of design
  guidelines), $e = \ln((\sigma_{eq,a} + M\sigma_m)/\sigma_{ref})$, $M$ by least squares on the
  same calibration points.
- S3, static properties instead of tests: GP + Goodman (axial mean) with $S_u$,
  $e = \ln\rho - \ln(1 - \sigma_m/S_u)$ for $\sigma_m > 0$ (no correction otherwise). The
  difference GP + mean minus S3 is the value of the mean-stress series over $S_u$.

### Comparators (same target tests)

VM control; Goodman (VM mean) and Goodman (axial mean) as in the sensitivity run (S1a, S1b);
GP rule; LODO and oracle of the ceiling run; panel median (per test, median over the
full-coverage panel of the pipeline run used by the ceiling protocol).

### Statistics

- RMS of $e$ per estimator; paired differences $\Delta = \mathrm{RMS}(\text{GP + mean}) -
  \mathrm{RMS}(\text{comparator})$ on the tests where both are defined.
- Two 95 % intervals, 2000 draws, seed 0: **test level** (resample tests within each dataset,
  as all earlier protocols) and **dataset level** (resample datasets with replacement, all their
  tests). With 2-5 datasets the dataset-level interval is coarse; its number of distinct draws is
  reported.
- Per dataset: $\gamma$, the calibration points, RMS of every estimator, and wins as
  "w of m datasets".
- Sets: life, limit, pooled; per class (Tmean, IPm, OPm, Umean with mean shear) descriptive.

### Reading rules (fixed in advance)

The mean-stress hypothesis is: *on combined tests with means, the error left by the GP rule is
mainly the missing mean-stress sensitivity of the material*.

- **Supported** on a set if (a) GP + mean minus GP rule < 0 with the test-level interval
  excluding zero, and (b) GP + mean minus LODO has a test-level interval that includes zero or
  lies below zero (the simple rule with I3 is not worse than the criterion selected without
  hindsight).
- **Partly supported** if (a) holds and (b) fails (the sensitivity removes error, the criteria
  still add something).
- **Not supported** if (a) fails.
- **Robust to dataset sampling** if the dataset-level interval of (a) also excludes zero.
- Closeness to the oracle (GP + mean minus oracle) is reported, not read.

## Part 2. IIW out-of-phase rule (IIW OP)

### Rule and source

IIW recommendations, constant amplitude, combined normal and shear stress:
$(\Delta\sigma_{S}/\Delta\sigma_{R})^2 + (\Delta\tau_{S}/\Delta\tau_{R})^2 \le CV$, with
CV = 1.0 for proportional and CV = 0.5 for non-proportional loading; footnote: CV = 1.0 for
semi-ductile aluminium alloys. Source text checked: IIW document IIW-1823-07 (2008), Table
{4.3}-1 and footnote; the same rule and values are in Hobbacher (2016), *Recommendations for
Fatigue Design of Welded Joints and Components*, 2nd ed., Springer, doi:10.1007/978-3-319-23757-2,
ISBN 978-3-319-23756-5, as tabulated by Ng, Sonsino and Susmel (2024),
doi:10.1111/ffe.14319; background Sonsino (2009), doi:10.1016/j.ijfatigue.2008.06.001.

**Transfer (labelled as such).** The rule is defined for welded joints. It is transferred to
plain specimens by using the GP rule of Part 1 with the material's axial and torsion S-N curves
(life) or fatigue limits (limit) as $\Delta\sigma_R$, $\Delta\tau_R$, and dividing the
interaction by CV: $e_{IIW} = \ln\rho - \tfrac12 \ln CV$. Non-proportional: phase between the
axial and shear harmonics not 0 or 180 degrees (tolerance of the ceiling classes). CV by
material: steels 0.5; aluminium alloys 1.0 (footnote). On aluminium IIW OP therefore equals the
GP rule. Sensitivity T1: CV = 0.5 on all materials (rule without the aluminium footnote).

### Tests, comparators, statistics

All assessed OP and OPm tests of the cohort (life and limit) where the GP rule is defined.
Comparators: VM control, GP rule, Goodman (VM mean), Goodman (axial mean), LODO, panel median,
oracle; on OPm also GP + mean and GP + mean + IIW CV where Part 1 gives $\gamma$. Same RMS,
paired differences (IIW OP minus comparator) and two-level intervals as Part 1, per class (OP,
OPm), life and limit apart.

Reading (fixed in advance): IIW OP *closes the OP gap* on a set if IIW OP minus GP rule < 0 and
IIW OP minus oracle includes zero (test-level intervals); *makes it worse* if IIW OP minus GP
rule > 0 with the interval excluding zero; otherwise *no resolved change*.

## Outputs (one command)

`uv run python examples/round3_meanstress.py <pipeline_results_dir>` writes
`examples/data/round3_meanstress/`:

- `ms_datasets.csv`: eligibility, calibration points, $\gamma$, $M$, reasons;
- `ms_tests.csv`: per target test, all estimators;
- `ms_summary.csv`: per set, RMS with intervals and paired differences with test- and
  dataset-level intervals, and the reading;
- `ms_by_dataset.csv`: per dataset RMS and wins;
- `iiw_tests.csv`, `iiw_summary.csv`: Part 2;
- `manifest.json`: protocol hash, inputs, git commit, output hashes, acceptance checks
  (GP rule reproduces `voi_tests.csv` L2; VM reproduces `ceiling_tests.csv`).

`--check` verifies the outputs against the manifest.
`tests/test_round3_meanstress.py` checks the predictor on closed-form cases.

## Limits stated in advance

Two life datasets, both Al 7075, and five fatigue-limit datasets (four steels of one family
and one spring steel); at the limit some datasets have 1-4 target tests. A positive result
supports the hypothesis on these materials only. The panel criteria that read `Sig0` already
hold the I3 information on 34Cr4 and 34Cr4_FKM105.

## Amendments

None yet.
