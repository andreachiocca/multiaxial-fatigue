# Round-3 design analyses for the accuracy-ceiling article: post hoc protocol (P1)

Status: registered 26 December 2026, after the simulated review round 2 of the draft article
(P1, "What limits the accuracy of multiaxial fatigue criteria?") and **before any result of
`examples/round3_design.py` was computed**. Every analysis here is **post hoc**: it was defined
after the primary results ([accuracy ceiling](accuracy-ceiling-results.md),
[error budget](error-budget-results.md), [sensitivity](accuracy-ceiling-sensitivity-results.md),
[value of information](value-of-information-results.md), [revision B](revision-b-results.md))
and the review were read. No registered estimator, cohort, seed or primary table is changed.
Changes after the first run go under *Amendments* with their reason.

## What was known before this registration

- All outputs listed above (branch `feat/p1-round2`, commit `2cf6072`), in particular the class
  RMS of the von Mises (VM) control, of the Gough–Pollard (GP) rule (`L2` of `voi_tests.csv`), of
  both Goodman controls (S1a, S1b), of LODO, of the panel median and of the oracle, and the
  budget shares of revision B.
- Counts inspected to write this protocol (no error statistic was computed): the life coverage
  of each method in `cell_stats_all.csv` (the three life-dependent criteria score 3, 5 and 6 of
  the 11 life datasets; none passes the 75 % coverage rule of LODO), and the coverage of the GP
  rule (all 339 budget tests except the 38 Umean tests of 42CrMo4_FABEST_bar, which has no
  torsion tests and no shear on its assessed tests).

## Reasons (simulated review round 2)

| Item | Review point | What is missing |
|---|---|---|
| D1 | R1 M6, synthesis 7 | The GP rule reads the axial and torsion S–N curves at the life of each test; most criteria take fixed constants. Part of the gap may be a calibration-format effect. |
| D2 | R1 M7, synthesis 8 | With 3–6 datasets per class, the paper cannot say which differences it could have detected. |
| D3 | R1 M7, synthesis 8 | Designers read life factors and safety factors, not RMS of a log load error. |
| D4 | R3 Fig. 6, synthesis 14, `notes/round3/naming.md` | The budget does not use the categories of the title (scatter, calibration data, multiaxial formulation, selection). |

## Common rules

- Tests: the 339 assessed life tests of the primary budget (`examples/error_budget.py:
  load_inputs`, with $q_i$ of amendment A1). Classes Umean, Tmean, IP, OP, IPm, OPm. Fatigue-limit
  datasets are out of scope here (no S–N exponent for D3, no reference scatter for D4, and no GP
  rule in the committed outputs).
- Pooled sets, after the classes, in this order: `all_life` (six classes), `no_Umean` (Tmean,
  IP, OP, IPm, OPm), `zero_mean` (IP, OP), `mean_stress` (Tmean, IPm, OPm).
- Estimators (per-test load error $e_L$, $e_L > 0$ conservative):
  - `VM`: von Mises control (ceiling run);
  - `GP`: Gough–Pollard rule, `L2` of `voi_tests.csv`. On the 38 tests without an `L2` value the
    shear amplitude is zero and the rule reduces to the axial S–N curve, so `GP = VM` there
    (checked: the shear amplitude of every such test is zero, else the run stops);
  - `GM_VM`, `GM_AX`: Goodman controls S1a (von Mises mean) and S1b (axial mean), as in
    revision B (`goodman_errors`);
  - `LODO`, `ORACLE`: ceiling run; `PANEL_MEDIAN`: per-test median of the full-coverage life
    panel (revision B, `rule_errors`).
- Simple rule of a class: GP on IP and OP; Goodman on Umean, Tmean, IPm and OPm, in both forms,
  each reported (`simple = GP + GM_VM` and `simple = GP + GM_AX`).
- Two kinds of 95 % interval, both percentile bootstrap with 2000 draws, each output table with
  its own generator `default_rng(0)`, sets drawn in the order above:
  - *test level*: tests resampled within each dataset (as in all earlier budgets);
  - *dataset level*: datasets resampled with replacement within each class (all tests of a drawn
    dataset kept; in a pooled set each class is resampled separately). This is the rule of the
    filled markers (`naming.md`).
  A difference is "resolved" only if its dataset-level interval excludes zero (both bounds of the
  same sign). With 3 datasets a class has at most 10 distinct dataset resamples; such intervals
  are coarse and are reported as they are.

## D1. Calibration type of the criteria

**Classification** (one type per criterion, from the method guides, the module docstrings, and
the `input_classes` and `fitted_constants` columns of `ranking_all.csv`; "ratio" is the
torsion-to-axial strength ratio that the criterion uses at the life of a test):

| Type | Rule | Criteria |
|---|---|---|
| `LD` life-dependent | constants read on the axial and torsion S–N (or strain–life) curves at the life of each test; ratio varies with life | LIUMAHADEVAN, MDC, MMCCM |
| `FL` fixed, fatigue limits | constants from the axial and torsional fatigue limits (`Sigm1`, `Taum1`, possibly `Su`); one fixed ratio; life from one master curve | BP, CAIM, CARSPA, COIN, CROSSLAND, DANGVAN, GAM, GOLOS, KAKUNO, KHALIJ, MATAKE, MCD, MMMH, MMP, MOREL, MWCM, NINIC, OTT, PAPADOPOULOS, PBP, PI, RFB, SIH, SINES, VHN, WANG2018, WANG2022, ZHANGYAO |
| `FC` fixed, fitted constant | one constant fitted on the R = −1 tension and torsion failures (scatter minimisation); fixed ratio | FIN, FS, LI, MGSE_ZHU, MSWT, PDS_FS |
| `FF` fixed by the formulation | elastic constants and/or static strength only; no torsion fatigue data enter the constants; ratio fixed by the formula | EK, GSA, GSE, KUJAWSKI2021, LIU2021, LIU2025, MATSUBARA, MGSE_YU, MKBM, MWHS, PDS_SWT, SWT, SWTD, VSE |

Notes: MWCM is life-dependent in its source but runs in its endurance form here (`FL`); MOREL
has a native life law fitted on the axial curve but fixed limits (`FL`); MWHS, WANG2018 and
WANG2022 use the torsion curve as master curve, with fixed constants. Primary comparison:
`LD` against `FIXED` = `FL` + `FC` + `FF`. Secondary: the three fixed sub-types.

**Estimators within a type T**, with the primary rules restricted to the criteria of T:
- `LODO_T`: per dataset, the criterion of T with the lowest mean z on the other life datasets,
  among those with ≥ 75 % coverage that score the held-out dataset. If no criterion of T passes
  the coverage rule, the rule is dropped for that dataset (criteria of T that score it and at
  least one other dataset); each such case is recorded (`coverage_rule_dropped`). Expected for
  `LD` only.
- `ORACLE_T`: per dataset, the criterion of T with the lowest cell RMS.
- `PANEL_MEDIAN_T`: per-test median over the criteria of T in the full-coverage life panel; for a
  type with no criterion in that panel (`LD`), over the criteria of T that score the test.
- Acceptance: with T = all criteria, `LODO_T` and `ORACLE_T` reproduce `LODO_method` and
  `ORACLE_method` of the ceiling run on every life dataset.

**Same tests.** For each type and set, all estimators (VM, GP, GM_AX, LODO_T, PANEL_MEDIAN_T,
ORACLE_T) are scored on the tests where `LODO_T`, `PANEL_MEDIAN_T` and `ORACLE_T` are all finite.
Reported: n, datasets, RMS of each, and the paired differences RMS(X) − RMS(GP) for X = LODO_T,
PANEL_MEDIAN_T, ORACLE_T, and RMS(LODO_T) − RMS(simple, axial-mean Goodman on mean classes), with
both intervals.

**Reading.** "the calibration format explains the gap" if, on a zero-mean set, the `LD`
difference LODO_T − GP is resolved and ≤ 0 while the `FIXED` one is resolved and > 0. "No
evidence that the format matters" if `LD` and `FIXED` give the same sign and both are resolved,
or both unresolved. Otherwise "inconclusive". The `LD` comparison covers only the datasets that
its three criteria score; this is stated with the result.

## D2. Minimum detectable effect at dataset level

- Unit: a dataset of a set. Per dataset j, $d_j = \mathrm{RMS}_j(X) - \mathrm{RMS}_j(VM)$ on its
  tests of the set, for X = LODO (primary, requested) and $d_j = \mathrm{RMS}_j(LODO) -
  \mathrm{RMS}_j(\text{simple}, GM\_AX)$ (secondary).
- $m$ datasets, mean $\bar d$, standard deviation $s_d$. Minimum detectable effect (MDE): the
  true mean difference that a two-sided one-sample t-test at 5 % detects with 80 % power, solved
  exactly with the noncentral t distribution, df = m − 1. Requires m ≥ 3 (else not reported).
- Reported also: MDE as % of the class RMS of VM; $\bar d$; t-test p-value; and the same on the
  relative scale $r_j = \mathrm{RMS}_j(X)/\mathrm{RMS}_j(VM) - 1$ (secondary).
- Reading: "detectable" if $|\bar d| \ge$ MDE. A gain smaller than MDE could not have been shown
  with these datasets, whatever its sign.

## D3. Design numbers per estimator

- Estimators: VM, GP, GM_VM, GM_AX, LODO, PANEL_MEDIAN, ORACLE.
- Life equivalent of a load error: $e_N = k_j e_L$, with $k_j = -1/b_j$ the inverse slope of the
  axial design fit of dataset j (`ceiling_by_material.csv`). The regression of $\ln\sigma_a$ on
  $\ln N$ flattens the curves, so $e_N$ is an approximation, as in the article.
- Metrics per set: share of tests with $|e_N| \le \ln 2$ (life factor 2) and $\le \ln 3$
  (factor 3); load safety factor $SF_{95} = \exp(Q_{0.95}[\max(0, -e_L)])$ that covers 95 % of
  the tests on the non-conservative side; its life equivalent
  $SF_{N,95} = \exp(Q_{0.95}[\max(0, -e_N)])$. Quantile: numpy linear (as `noncons_q95`).
- GM_VM undefined tests ($\sigma_{eq,m} \ge S_u$: Goodman gives no allowable amplitude, i.e. a
  conservative prediction of failure) are kept: outside both life factors, zero non-conservative
  error. Their number is reported.
- Intervals: both kinds. Small sets (IPm, 10 tests) give coarse 95 % quantiles; reported as they
  are.

## D4. Error budget of round 3 (`naming.md`)

Shares of the mean squared error $M_{VM}$ of the VM control, per set, summing to 1:
- $\phi_{cal} = (M_{VM} - M_{simple})/M_{VM}$, calibration data used by the simple rule;
- $\phi_{form} = (M_{simple} - M_{LODO})/M_{VM}$, multiaxial formulation beyond it;
- $\phi_{sel} = (M_{LODO} - M_{OR})/M_{VM}$, selection gap;
- $\phi_{res} = (M_{OR} - M_{ref})/M_{VM}$, residual above the reference scatter;
- $\phi_{ref} = M_{ref}/M_{VM}$, reference scatter ($M_{ref}$ = mean of each test's squared
  leave-one-out axial floor, the $F$ of earlier budgets).
- The simple rule per test is that of its class; two variants, `GM_VM` and `GM_AX`. In the
  `GM_VM` variant, tests where it is undefined are dropped from every level (as in revision B,
  B1) and counted.
- Secondary columns: $\phi_{sel,cv}$ and $\phi_{res,cv}$ with the split-half oracle ($q_i$),
  and the batch reference line $M_{batch}/M_{VM}$ ($s_{batch} = 0.078$, fixed), drawn as a line,
  not a share.
- Intervals: both kinds; $M_{batch}$ fixed; $M_{ref}$ resampled with its tests.
- Negative shares keep their sign: $\phi_{form} < 0$ means LODO is worse than the simple rule;
  $\phi_{cal} < 0$ means the simple rule is worse than the control. The other shares then exceed
  their "natural" size so that the sum stays 1.
- Acceptance: RMS of VM, GP (IP, OP), GM_VM and GM_AX (classes), LODO and oracle reproduce the
  committed values (`voi_by_class.csv`, `b1_goodman_s1a_by_class.csv`, `budget_by_class.csv`)
  to 6 printed digits.
- Figure table: `budget_round3_by_class.csv`, one row per set and Goodman form, with display
  labels and both intervals.

## Outputs

`examples/data/round3_design/`: `d1_calibration_types.csv` (classification),
`d1_type_picks.csv`, `d1_type_comparison.csv`, `d2_mde.csv`, `d3_design_numbers.csv`,
`budget_round3_by_class.csv`, `manifest.json` (protocol hash, inputs, pipeline-run hash,
commit, acceptance). Reproduce with `uv run python examples/round3_design.py
<pipeline_results_dir>`; check with `--check`.

## Amendments

None yet.
