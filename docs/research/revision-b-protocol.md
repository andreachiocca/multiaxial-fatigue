# Revision analyses B for the accuracy-ceiling article: post hoc protocol (d163)

Status: registered 22 December 2026, after a critical review of the draft article (P1, "What
limits the accuracy of multiaxial fatigue criteria?") and **before any result of
`examples/revision_b.py` was computed**. Every analysis here is **post hoc**: it was defined after
the primary results ([accuracy ceiling](accuracy-ceiling-results.md),
[error budget](error-budget-results.md) with amendments A1 and A2,
[sensitivity](accuracy-ceiling-sensitivity-results.md),
[common mode](accuracy-ceiling-common-mode-results.md),
[value of information](value-of-information-results.md)) and the review were read. No registered
estimator, cohort, seed or primary table is changed. Changes after the first run go under
*Amendments* with their reason.

## What was known before this registration

- All primary and secondary outputs listed above, committed on branch `feat/p1-rev-b`.
- The class RMS of the S1a and S1b controls (`s1_mean_stress_control.csv`), of the panel median,
  median-rank and family rules (`s2_selection_by_class.csv`) and of the L2 probe
  (`voi_by_class.csv`).
- Numbers computed by the reviewer from the committed CSV files: pooled over the five multiaxial
  classes, P = 56 %, H = 27 %, H_cv = 24 %; with the panel median in place of LODO, pooled
  P = 46 % and H = 39 %; family rule, P = 40 %; pooled F = 5 % and B = 8 %; oracle residual above
  the floor 9 % (14 % cross-validated); von Mises "explains R^2 = 0.50" against 0.41 for the
  common mode; cross-batch pair-level penalties (Reis -> FABEST +0.089, S_u scaling -0.009;
  Reis -> Santus, S_u scaling +0.22).

The new analyses therefore re-express known quantities in budget form and check the reviewer's
numbers; they are not tests of predictions made in advance.

## Reasons (review of 22 December 2026, major issues)

| Item | Review issue | What is missing |
|---|---|---|
| B1 | 5 | The sensitivity protocol declared S1a primary; the A2 budget used only S1b. |
| B2 | 2, 3 | Pooled shares depend on Umean and on the LODO rule; the batch scale is not a scatter floor and comes from one steel. |
| B3 | 1 | P on zero-mean classes may be the use of the torsion S-N curve, not multiaxial physics. |
| B4 | 10 | The common mode may be the shared design curve, which the von Mises control also carries. |
| B5 | 9 | The cross-batch recovery is pooled over six pairs that disagree. |
| B6 | 11 | Dataset inclusion is not documented. |

## Common rules

- Budget tests: the 339 assessed life tests of the primary budget
  (`examples/error_budget.py: load_inputs`), with $q_i$ of A1 attached. Classes Umean, Tmean, IP,
  OP, IPm, OPm.
- Pooled sets, in this order after the classes: `all_life` (all six classes), `no_Umean` (Tmean,
  IP, OP, IPm, OPm), `zero_mean` (IP, OP), `mean_multiaxial` (Tmean, IPm, OPm).
- Shares are fractions of $M_{VM}$ of the same tests; negative shares keep their sign.
- Intervals: percentile bootstrap, 2000 draws, tests resampled within each material. Each output
  table uses its own generator `default_rng(0)`, drawing the sets in the order above. All levels
  of one draw are computed on the same resampled tests. $M_F$ and $M_B$ are fixed in the
  bootstrap (as in the primary budget).
- An interval "excludes zero" only if both bounds have the same sign.

## B1. Goodman rung in its primary form S1a, next to S1b

- Rungs: S1a ($\sigma_{eq,m}$ = von Mises mean signed by the axial mean) and S1b (hydrostatic
  mean), both by `goodman_amplitude` of `examples/accuracy_ceiling_sensitivity.py`, scored as in A2
  ($e = \ln(\sigma_{eq,a}/\sigma_{fit}(N_{exp}))$ with the axial design fit of the ceiling run).
- **Undefined tests.** S1a is undefined when $\sigma_{eq,m} \ge S_u$. As in the sensitivity
  script (where an undefined test is left out of S1a and of every paired difference with S1a),
  such a test is **dropped from every level** of the S1a budget of its class and of every pooled
  set, and counted (`n_undefined`). The S1b budget is given twice: on the same tests as S1a
  (paired) and on all tests (equal to A2).
- Ladder for a rung G: $M_G = (M_{VM} - M_G)/M_{VM}$ (mean-stress correction),
  $P'_G = (M_G - M_{LODO})/M_{VM}$ (criteria beyond it), H, R, B, F; and the A1 ladder with
  $H_{cv}$, $R_{cv}$.
- Acceptance: the class RMS of S1a on its defined tests reproduces `GM_VM` of
  `s1_mean_stress_control.csv` (life) to 6 printed digits, with the same `n`; S1b on all tests
  reproduces `GM_H`.
- Reading (rule of A2): "multiaxial physics beyond the correction" if the interval of $P'_G$
  excludes zero and $P'_G > 0$; "physics share is a mean-stress correction" if the interval of
  $P'_G$ includes zero and that of $M_G$ excludes zero with $M_G > 0$; otherwise "neither".
  If S1a and S1b give different readings on a class, both are reported, S1a first (declared
  primary in the sensitivity protocol).

## B2. Robustness of the budget

**(i) Class mix.** The primary, A1 and A2 (S1b and S1a) shares on the pooled sets above, in
particular `no_Umean`.

**(ii) Selection rule.** The budget with a hindsight-free rule X in place of LODO:
$P_X = (M_{VM} - M_X)/M_{VM}$, $H_X = (M_X - M_{OR})/M_{VM}$,
$H_{cv,X} = (M_X - M_{OR,cv})/M_{VM}$; R, $R_{cv}$, B, F unchanged. Rules: `PANEL_MEDIAN`
(per-test median of the fixed full-coverage life panel; no selection, the rule named by the
review), `MEDIAN_RANK` and `FAMILY` (S2.1), and `LODO` for reference. Per-test errors are
recomputed from the full pipeline run the cohort was frozen from, with the functions of the
sensitivity script (`material_data`, `median_rank_selection`, `family_selection`, `_value`).
Acceptance: the class RMS of every rule reproduces `s2_selection_by_class.csv` to 6 printed
digits. The range of $P_X$ and $H_X$ over the four rules is reported per set.

**(iii) Floor and batch band apart.** The batch scale is not a scatter of the assessed tests, so
the residual is also measured above the floor:
$R_F = (M_{OR} - M_F)/M_{VM} = R + B$ and $R_{F,cv} = (M_{OR,cv} - M_F)/M_{VM}$.
Floor ladder: $P + H + R_F + F = 1$ (and with A1, $P + H_{cv} + R_{F,cv} + F = 1$). F is the
scatter floor; B is reported separately as an external reference. Per class and on every pooled
set, with intervals.

**(iv) Batch scale.** The primary $s_B = 0.078$ is the RMS of the 22 rows of
`batch_comparison/42CrMo4/own_offsets.csv` (one steel; overlapping pair and triple rows; paths A,
T, AT-IP, AT-NP). Reported alternatives, each as $s_B$ and as the B and R shares of the budget:

- 42CrMo4, multiaxial paths only (AT-IP and AT-NP rows; only Reis and FABEST);
- 42CrMo4, three-batch rows only (paths A and T, no overlapping rows);
- **per material family (Al 7075)**: the only other family with at least two life batches that
  share assessed loading classes (Al7075_T6 with Al7075_T651_Karolczuk on IP, and with
  Al7075_T651_Wang on IPm, OPm, Tmean, Umean). Per shared class, the additive model of
  `batch_comparison.py` on the cell means (method x batch) of the full-coverage life panel,
  restricted to methods with a finite error on every test of the class in both batches; with two
  batches the offsets are $\pm$ half the difference of the method-averaged class biases.
  $s_{B,Al7075}$ = RMS of the offsets. Ti-6Al-4V has no second batch with assessed tests
  (Ti6Al4V_Meneghetti has none), so no estimate; the other materials have no sibling batch.
- Variant budget: $M_B$ = mean over the tests of $s_B^2$ of their family (42CrMo4 datasets:
  42CrMo4 value; Al 7075 datasets: Al 7075 value; others: the 42CrMo4 value, stated).

## B3. Relabel check on zero-mean classes: torsion data vs multiaxial physics

On IP, OP and `zero_mean`, the ladder VM -> L2 -> LODO -> ORACLE -> F, with L2 the quadratic probe
of the value-of-information run (axial and torsion S-N curves only, no multiaxial criterion,
per-test errors in `voi_tests.csv`):

- $T = (M_{VM} - M_{L2})/M_{VM}$: gain from using the torsion S-N data through a fixed rule;
- $C = (M_{L2} - M_{LODO})/M_{VM}$: gain of the criterion chosen without hindsight beyond the probe
  ($T + C = P$);
- $H$, $R_F$, $F$ as above; also $G_{L2} = (M_{L2} - M_{OR})/M_{VM}$ (probe to hindsight best)
  and the same with the panel median in place of LODO.
- Acceptance: the class RMS of L2 on the budget tests reproduces `voi_by_class.csv` (IP, OP) to 6
  printed digits; every budget test of IP and OP has an L2 error.
- Reading: on a class, "the gain of the criteria is reproduced by the torsion data" if the
  interval of C does not exclude zero on the positive side (lower bound $\le 0$), and "criteria
  add beyond the torsion data" if the lower bound of C is $> 0$. The probe "reaches the hindsight
  best" if the interval of $G_{L2}$ includes zero.
- Mean-stress classes are left out: the probe ignores means, so its error there is not a
  measure of the information in X.

## B4. Common mode against the von Mises control

From `common_mode_tests.csv` (top half, 12 methods, 339 tests; best method MSWT): $y$ = error of
MSWT, $v$ = von Mises control, $c$ = common mode of the other 11 methods.

- $R^2(y \mid v)$, $R^2(y \mid c)$, $R^2(y \mid v, c)$ (least squares with intercept), and the
  partial $R^2$ of $c$ given $v$, $(R^2_{vc} - R^2_v)/(1 - R^2_v)$, and of $v$ given $c$.
- Pooled and within material (each variable centred per material), with bootstrap intervals; by
  class, pooled, descriptive.
- Reproduction: $R^2(y \mid c)$ pooled = `r2_best_pooled` (0.406559) and $R^2(v \mid
  \bar e_{all})$ = `r2_vm_pooled` (0.50178), the latter to state what the committed 0.50 measures.
- Reading: the common mode is "beyond the shared design curve" on a set if the interval of the
  partial $R^2$ of $c$ given $v$ excludes zero; both $R^2(y \mid v)$ and $R^2(y \mid c)$ are
  reported whatever the outcome.

## B5. Cross-batch transfer by pair

From `voi_cross_batch.csv` (23 panel methods and VM; 6 design -> target pairs of the three 42CrMo4
batches):

- per pair: unique target tests and predictions; $S_u$ of both batches; the axial strength
  $S_A(10^5)$ of both batches (`batch_comparison/42CrMo4/reference_series.csv`, path A, series
  `all`) and the ln ratios; per method RMS own, transfer and transfer + $S_u$; the panel median
  of each (as in `cross_batch_summary`), the penalty, the $S_u$ change and the fraction recovered
  (ratio of the panel medians); VM the same; the RMS of the per-test median of the panel;
  bootstrap of the target tests of the pair (2000 draws, seed 0) for the penalty and the $S_u$
  change of the panel median;
- pooled: unique tests vs predictions; the reported pooled numbers reproduced
  (`voi_cross_batch_summary.csv`, PANEL_MEDIAN); the pooled ratio of medians with each pair left
  out, and pooled by design batch.
- Reading: a pair "drives" the pooled recovery if leaving it out moves the pooled ratio of medians
  by more than 0.10.

## B6. Dataset inclusion audit

A flow table, workbook by workbook: `Experimental_Data/*.xlsx` -> ranking set
(`examples/homepage_data.py: RANKING_MATERIALS`) -> frozen cohort v15b (`cohort_manifest.json`,
`cohort_coverage.csv`) -> scored in the ceiling run (`ceiling_tests.csv`, `ceiling_log.csv`), with
the counts and the documented reason at each step (decision log, `PROVENANCE.md`, run reports of
the pipeline run). Checks:

- AISI316L: cohort status in the manifest against the coverage table, and why no method scores it;
- the 5-test rule applied after the class exclusions of the ceiling run (34Cr4_FKM105,
  25CrMo4);
- datasets in the LODO evidence (`cell_stats_all.csv`) but not scored; the LODO picks of the limit
  datasets recomputed without the unscored datasets in the evidence, and the class RMS if a pick
  changes;
- torsion: datasets with torsion reference failures vs datasets with torsion calibration
  residuals in the ceiling run (Al6082_T6_Susmel, decision d156).

## Outputs (one command)

`uv run python examples/revision_b.py <pipeline_results_dir>` writes `examples/data/revision_b/`:
`b1_goodman_s1a_by_class.csv`, `b2_pooled_sets.csv`, `b2_rules_by_set.csv`,
`b2_floor_by_set.csv`, `b2_batch_scale.csv`, `b2_batch_variant_by_set.csv`,
`b3_torsion_probe_by_set.csv`, `b4_common_mode_vs_vm.csv`, `b5_cross_batch_pairs.csv`,
`b5_cross_batch_pooled.csv`, `b6_dataset_flow.csv`, `b6_lodo_without_unscored.csv` and
`manifest.json` (protocol hash, inputs, commit, seed, draws, acceptance checks). `--check`
verifies them. `tests/test_revision_b.py` checks the ladders on synthetic data and the committed
outputs against their manifest.

## Amendments

1. **B5 acceptance tolerance (22 December 2026, after the first run).** The code first required
   the pooled cross-batch numbers to agree with `voi_cross_batch_summary.csv` to 6 printed digits.
   Two of them lie on a rounding boundary of the 6th digit: the penalty is 0.08212146 here and
   0.0821214 as printed, the median of ratios 0.9478565 and 0.947857 (differences below 1e-8,
   from the order of summation). The check now uses a relative tolerance of 1e-5. No estimator,
   set, seed or other output changes.
