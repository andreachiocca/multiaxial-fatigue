# Round-3 design analyses: results (P1, post hoc)

These results follow [`round3-design-protocol.md`](round3-design-protocol.md), registered on
26 December 2026 (commit `3a48ff4`) before the first run. All analyses are **post hoc**. They
answer points of the simulated review round 2; no primary output changes.

- Outputs: `examples/data/round3_design/` (`manifest.json` pins the protocol, the inputs, the
  pipeline run and the commit; all 46 acceptance checks pass).
- Reproduce with `uv run python examples/round3_design.py <pipeline_results_dir>`; check with
  `uv run python examples/round3_design.py --check`.
- Tests: the 339 assessed fatigue-life tests of the budget (11 datasets). $e_L$ is the load
  error (natural log), $e_L > 0$ is conservative. RMS is the root mean square of $e_L$.
- Names follow `notes/round3/naming.md` of the article: VM control, GP rule (Gough–Pollard),
  Goodman (VM mean) and Goodman (axial mean), LODO, panel median, oracle, reference scatter.
- Intervals are 95 % bootstrap intervals, given as [test level | dataset level]. Test level
  resamples tests within each dataset. Dataset level resamples datasets within each class; it is
  the rule for "resolved". With 3 datasets in a class (IPm, OPm) only 10 distinct dataset draws
  exist, so dataset-level intervals there are coarse or, for shares, unstable.

## D1. Does the calibration format explain why the GP rule beats the criteria?

The GP rule reads the axial and the torsion S–N curves at the life of each test. Most criteria
use fixed constants. We split the 51 criteria by how their constants are calibrated
(`d1_calibration_types.csv`):

| Type | What fixes the torsion/axial ratio | Criteria |
|---|---|---|
| LD, life-dependent | both S–N (or strain–life) curves, read at the life of the test | 3 (LIUMAHADEVAN, MDC, MMCCM) |
| FL, fatigue limits | the two fatigue limits, one fixed ratio | 28 |
| FC, fitted constant | one constant fitted on the R = −1 tension and torsion failures | 6 |
| FF, formulation only | elastic constants or static strength; no torsion fatigue data | 14 |

LD criteria score only 8 of the 11 life datasets, and none has 75 % coverage, so their LODO
drops the coverage rule (declared in the protocol). With the 3 LD criteria, the LD oracle equals
the LD LODO on every dataset.

**Zero-mean loading (IP + OP), RMS of $e_L$ and LODO − GP:**

| Type | tests (datasets) | VM | GP | LODO of the type | LODO − GP | panel median − GP | oracle − GP |
|---|---|---|---|---|---|---|---|
| LD | 124 (4) | 0.130 | 0.082 | 0.097 | +0.016 [+0.007, +0.025 \| −0.012, +0.036] | +0.032 [ \| +0.002, +0.054] | = LODO |
| FIXED | 150 (6) | 0.128 | 0.084 | 0.124 | +0.041 [+0.033, +0.049 \| +0.028, +0.054] | +0.020 [ \| −0.000, +0.036] | −0.007 [−0.018, +0.002 \| −0.029, +0.009] |
| FC | 150 (6) | 0.128 | 0.084 | 0.096 | +0.013 [+0.007, +0.019 \| +0.006, +0.023] | +0.013 [ \| +0.006, +0.023] | +0.010 [ \| −0.004, +0.026] |
| FL | 150 (6) | 0.128 | 0.084 | 0.124 | +0.041 [+0.032, +0.048 \| +0.029, +0.054] | +0.023 [ \| −0.004, +0.041] | +0.001 [ \| −0.025, +0.018] |
| FF | 150 (6) | 0.128 | 0.084 | 0.171 | +0.087 [+0.070, +0.104 \| +0.047, +0.124] | +0.026 [ \| +0.001, +0.049] | +0.014 [ \| −0.002, +0.030] |

FIXED = FL + FC + FF; its LODO and oracle are those of the article. On the 124 LD tests the primary LODO (fixed constants) has RMS 0.124.

Reading.

1. **No calibration type beats the GP rule on zero-mean loading without hindsight.** Every LODO
   is worse than the GP rule; the difference is resolved for FIXED, FL, FC and FF.
2. **The calibration format explains part of the gap, not all of it.** On the same 124 tests,
   life-dependent criteria cut the LODO error from 0.124 to 0.097, about half the way to the
   GP rule (0.082). The remaining gap (+0.016) is resolved at test level but not at dataset
   level (4 datasets). Criteria with a constant fitted on tension and torsion failures (FC,
   in practice MSWT) also come close (+0.013, resolved).
3. By the registered rule the reading is **"inconclusive"**: the LD gap is not resolved at
   dataset level, the FIXED gap is. In plain words: life-dependent calibration helps, but with 4
   datasets we cannot show that it closes the gap.
4. **Criteria without torsion fatigue data (FF) do worst** (LODO 0.171 on zero mean, worse than
   the VM control). The torsion information, in whatever form, is what matters at zero mean.
5. Only the oracle of the fixed types (best criterion in hindsight) matches the GP rule
   (−0.007, unresolved). This repeats the main finding: the physics exists in some criteria,
   but it cannot be found without hindsight.
6. With mean stress, the GP rule ignores means and every type beats it. Against the simple rule
   with Goodman (axial mean), FIXED LODO is close (−0.070 on Tm, IPm, OPm, [−0.095, −0.044 \|
   −0.128, +0.016], not resolved); LD LODO is worse (+0.086, resolved): the life-dependent criteria
   do not handle mean stresses well on these data (MDC does not accept a mean normal stress).

## D2. Which gains could the datasets have detected?

Per dataset, $d_j$ = RMS(LODO) − RMS(VM) on its tests of the class. MDE is the smallest true mean
of $d_j$ that a two-sided t-test at 5 % finds with 80 % power, given the observed spread of
$d_j$ and the number of datasets $m$ (`d2_mde.csv`).

| Set | m | mean $d_j$ | SD $d_j$ | MDE | MDE / RMS(VM) | p |
|---|---|---|---|---|---|---|
| IP | 6 | +0.009 | 0.051 | 0.073 | 66 % | 0.69 |
| OP | 5 | −0.023 | 0.034 | 0.056 | 37 % | 0.20 |
| Um | 5 | −0.091 | 0.233 | 0.391 | 137 % | 0.43 |
| Tm | 5 | −0.028 | 0.101 | 0.169 | 67 % | 0.57 |
| IPm | 3 | −0.130 | 0.173 | 0.564 | 184 % | 0.32 |
| OPm | 3 | −0.151 | 0.157 | 0.512 | 205 % | 0.24 |
| All life | 11 | −0.024 | 0.125 | 0.118 | 54 % | 0.54 |
| Zero mean | 6 | −0.004 | 0.036 | 0.052 | 40 % | 0.81 |
| Mean stress | 6 | −0.067 | 0.112 | 0.161 | 63 % | 0.21 |

Reading.

1. **At dataset level, no LODO − VM difference is detectable.** The datasets could only have
   shown a gain larger than 37–205 % of the control error, depending on the class (54 % pooled).
   The test-level intervals of the article are much narrower because they treat tests, not
   datasets, as independent.
2. So "the criteria do not beat the control" must be read as "no gain above about half the
   control error is supported"; smaller gains cannot be excluded.
3. The one comparison that reaches significance at dataset level is the opposite one: on IP,
   LODO is worse than the GP rule in all 6 datasets (mean +0.049, p = 0.009, MDE 0.042).
4. Means of $d_j$ weight datasets equally and can differ from the pooled differences of the
   article (for example Um: −0.091 against +0.007 pooled).

## D3. Design numbers

Life error $e_N = k_j e_L$, with $k_j$ the inverse slope of the axial curve of each dataset
(median 9.7). Because the regression flattens the curves, $e_N$ and the life factors are
approximate. $SF_{95}$ is the safety factor on load that covers 95 % of the tests on the
non-conservative side (`d3_design_numbers.csv`). Test-level intervals.

| Set | Estimator | within factor 2 | within factor 3 | $SF_{95}$ load | $SF_{95}$ life |
|---|---|---|---|---|---|
| Zero mean (150) | VM | 45 % [37, 51] | 67 % [60, 73] | 1.06 [1.04, 1.12] | 1.7 |
| | GP | 64 % [57, 71] | 85 % [79, 89] | 1.12 [1.10, 1.16] | 3.0 |
| | LODO | 42 % [35, 49] | 65 % [58, 71] | 1.22 [1.19, 1.25] | 6.3 |
| | panel median | 50 % [43, 57] | 70 % [63, 76] | 1.16 [1.13, 1.20] | 4.2 |
| | oracle | 70 % [63, 77] | 88 % [83, 93] | 1.11 [1.10, 1.16] | 3.1 |
| Mean stress (116) | VM | 26 % [20, 32] | 35 % [28, 42] | 1.66 [1.44, 1.83] | 100 |
| | Goodman (axial mean) | 39 % [32, 47] | 54 % [47, 62] | 1.66 [1.26, 1.80] | 100 |
| | Goodman (VM mean) | 22 % [16, 27] | 23 % [18, 28] | 1.00 [1.00, 1.02] | 1.0 |
| | LODO | 33 % [25, 41] | 65 % [57, 72] | 1.30 [1.14, 1.36] | 11 |
| | panel median | 34 % [27, 41] | 42 % [35, 50] | 1.66 [1.34, 1.83] | 100 |
| | oracle | 58 % [49, 66] | 82 % [75, 89] | 1.14 [1.13, 1.16] | 3.4 |
| All life (339) | VM | 33 % [28, 37] | 47 % [42, 51] | 1.49 [1.44, 1.57] | 56 |
| | GP | 40 % [35, 44] | 54 % [50, 58] | 1.54 [1.50, 1.58] | 67 |
| | Goodman (axial mean) | 39 % [34, 44] | 58 % [53, 62] | 1.22 [1.15, 1.28] | 6.6 |
| | LODO | 37 % [32, 41] | 60 % [55, 64] | 1.36 [1.31, 1.49] | 19 |
| | panel median | 41 % [37, 46] | 58 % [53, 63] | 1.30 [1.24, 1.37] | 11 |
| | oracle | 65 % [60, 70] | 83 % [79, 87] | 1.14 [1.12, 1.14] | 3.3 |

Reading.

1. **At zero mean, the GP rule puts 85 % of the tests within a life factor of 3**, against
   65 % for LODO and 67 % for the VM control, close to the oracle (88 %).
2. **Accuracy and safety are not the same.** The VM control needs the smallest safety factor at
   zero mean (1.06) because it is biased to the safe side: it uses a torsion strength of 0.58 of
   the axial one, below the measured ratio. The GP rule removes this bias, so it is more
   accurate but needs 1.12. LODO needs 1.22.
3. **With mean stress, no hindsight-free estimator is both accurate and safe.** Goodman (VM
   mean) is safe ($SF_{95}$ = 1.00) only because it is very conservative: 8 Tm tests get no
   allowable amplitude, and only 23 % of tests are within a factor of 3. Goodman (axial mean)
   and the panel median need 1.66, like the control. LODO needs 1.30.
4. The oracle needs 1.09–1.15 in every class. This is the target that a criterion chosen without
   hindsight does not reach.
5. The life equivalents are large (factors of 10–100 with mean stress) because a small load
   error becomes a large life error on flat S–N curves. They are given for completeness; the
   load factors are the reliable numbers.

Goodman (VM mean) and the VM control are identical on zero-mean tests; Goodman (VM mean) is in
the table for mean-stress sets only. Full tables, per class and with dataset-level intervals,
are in the CSV.

## D4. Error budget of round 3

Shares of the mean squared error of the VM control. The simple rule is the GP rule on IP and OP
and Goodman on the mean classes. They add up to 100 %. Figure table:
`budget_round3_by_class.csv`. Goodman (axial mean) form; test-level interval, then dataset
level.

| Set | n | reference scatter $\phi_{ref}$ | residual $\phi_{res}$ | selection $\phi_{sel}$ | formulation $\phi_{form}$ | calibration data $\phi_{cal}$ | batch line |
|---|---|---|---|---|---|---|---|
| IP | 93 | 26 [22, 32 \| 6, 55] | 16 [4, 27 \| 9, 35] | 80 [48, 119 \| 34, 208] | −78 [−106, −56 \| −166, −45] | 56 [39, 69 \| −13, 80] | 49 |
| OP | 57 | 9 [7, 11 \| 2, 22] | 20 [11, 29 \| 6, 51] | 39 [16, 67 \| 12, 56] | −27 [−49, −10 \| −46, −13] | 59 [53, 65 \| 31, 68] | 26 |
| Um | 73 | 3 [2, 4 \| 2, 4] | 8 [3, 12 \| 2, 18] | 94 [65, 133 \| −4, 249] | −17 [−62, 31 \| −200, 76] | 12 [−32, 43 \| −63, 85] | 7 |
| Tm | 67 | 4 [3, 6 \| 1, 32] | 8 [5, 15 \| −6, 33] | 28 [18, 39 \| 14, 144] | 64 [53, 72 \| −39, 75] | −4 [−10, 0 \| −45, 0] | 9 |
| IPm | 10 | 3 | 4 | 3 | 1 [−3, 5 \| unstable] | 89 [84, 95 \| 0, 98] | 6 |
| OPm | 39 | 3 | 7 | 4 | −1 [−5, 3 \| −75, 22] | 87 [81, 91 \| −4, 95] | 10 |
| All life | 339 | 5 [5, 6 \| 3, 9] | 9 [7, 12 \| 6, 14] | 52 [40, 66 \| 16, 112] | 3 [−18, 22 \| −73, 44] | 30 [15, 44 \| −8, 71] | 13 |
| All life without Um | 266 | 7 [6, 8 \| 3, 14] | 10 [7, 14 \| 7, 16] | 27 [20, 34 \| 16, 53] | 15 [3, 25 \| −29, 43] | 41 [33, 50 \| 18, 73] | 16 |
| Zero mean (IP+OP) | 150 | 17 [14, 20 \| 6, 33] | 18 [11, 26 \| 9, 35] | 58 [39, 83 \| 32, 98] | −51 [−69, −37 \| −81, −33] | 58 [49, 65 \| 30, 71] | 37 |
| Mean stress (Tm, IPm, OPm) | 116 | 3 [3, 4 \| 1, 10] | 7 [5, 11 \| 3, 12] | 17 [11, 23 \| 7, 52] | 36 [25, 46 \| −9, 61] | 36 [27, 46 \| 8, 78] | 9 |

With the split-half oracle in place of the oracle, the residual becomes 14 % pooled (selection
47 %), 26 % on zero mean and 10 % with mean stress (`phi_res_cv`, `phi_sel_cv`).

**How to read negative shares.** Each share is a difference between two neighbouring levels.
A share is negative when the lower level is in fact worse than the upper one:
- $\phi_{form} < 0$ (IP −78 %, OP −27 %): LODO is worse than the GP rule. The selection share is
  then larger than the real distance between the simple rule and the oracle. Read the two
  together: $\phi_{sel} + \phi_{form}$ = (simple rule − oracle) = +2 % on IP and +12 % on OP.
  So on zero-mean loading the simple rule is already almost as good as the best criterion in
  hindsight; what LODO loses is a failure to select.
- $\phi_{cal} < 0$ (Tm −4 %, axial-mean form): Goodman with the axial mean does nothing on pure
  torsion with mean shear (no axial mean) and is slightly worse than the control.
- When some shares are negative, others are above their "natural" size so that the sum stays
  100 %; a bar can then extend beyond 100 % on one side.

**Goodman (VM mean) form.** Identical on IP, OP, Um and IPm. On Tm the VM mean counts a mean
shear as a tensile mean; Goodman (VM mean) is undefined on 8 Tm tests (dropped) and on the
other 59 its RMS is 1.02. Its calibration share is then −3735 %, and every pooled set with Tm
inherits this failure (all life: $\phi_{cal}$ = −411 %). On OPm it gives $\phi_{cal}$ = 53 % and
$\phi_{form}$ = 33 % (against 87 % and −1 % with the axial mean). This form is reported in the
CSV but is not usable for a figure that contains Tm.

Reading (axial-mean form).

1. **Zero mean: calibration data dominate.** The torsion S–N curve, used through the GP rule,
   removes 58 % of the control error. The criteria add nothing beyond it (−51 %): their
   formulation, chosen without hindsight, loses ground. About one third of the control error
   (17 % reference scatter + 18 % residual) is left even in hindsight.
2. **Mean stress with shear: calibration and formulation share the gain.** Goodman removes
   36 % (mostly IPm and OPm, 87–89 %); the criteria add 36 % (mostly Tm, 64 %, where a mean
   shear acts and Goodman with the axial mean does nothing).
3. **Axial mean stress (Um): selection dominates.** Neither Goodman nor LODO helps reliably;
   94 % of the control error is reachable only in hindsight.
4. **Pooled over all life tests:** calibration data 30 %, formulation 3 %, selection 52 %,
   residual 9 %, reference scatter 5 %. Without Um: 41 %, 15 %, 27 %, 10 %, 7 %.
5. Dataset-level intervals are much wider and often include zero; the shares are descriptive of
   these 11 datasets. On IPm (3 datasets, one with a single IPm test) the dataset-level share
   intervals are not usable.

## Limits

- All analyses are post hoc and use the same 339 tests as the earlier budgets.
- Life-dependent criteria are only three, and score 8 of 11 datasets; D1 cannot separate the
  effect of the calibration format from the effect of these three formulations.
- MDE assumes datasets are independent and their differences roughly normal; 3–6 datasets per
  class give wide MDE.
- Life factors use one Basquin exponent per dataset; flat curves (k up to about 20) inflate them.
- Fatigue-limit datasets are not included.
