# Revision analyses B: results (post hoc, d163)

These analyses follow [`revision-b-protocol.md`](revision-b-protocol.md), registered after the
review of 22 December 2026 and committed (`d1a284b`, 20:46 UTC) before the first run. Amendment 1,
which only relaxes a rounding check of B5, was written after the first run and committed with the
script (`342f76b`, 20:52 UTC) before the committed run. All
are **post hoc**. They re-express known outputs and check the reviewer's numbers; they change
no primary table.

- Outputs: `examples/data/revision_b/` (`manifest.json` pins protocol, inputs, the pipeline run
  and the commit; all acceptance checks pass).
- Reproduce with `uv run python examples/revision_b.py <pipeline_results_dir>`; check with
  `uv run python examples/revision_b.py --check`.
- Shares are % of the von Mises control MSE of the same tests, with 95 % stratified bootstrap
  intervals (2000 draws). Life datasets only.

## B1. Goodman control in its primary form S1a

S1a uses the von Mises mean stress, S1b the axial (hydrostatic) mean. S1a is undefined on 8
Ti6Al4V_Berto Tmean tests ($\sqrt{3}\,\tau_m \ge S_u$). As in the sensitivity script, these tests
are dropped from every level of the S1a budget (Tmean: 59 of 67 tests). The class RMS of both
controls reproduce `s1_mean_stress_control.csv`.

M = share removed by the Goodman control; P' = share the criteria (LODO) add beyond it.

| Class | n | M, S1a | P', S1a | M, S1b | P', S1b | reading S1a / S1b |
|---|---|---|---|---|---|---|
| Umean | 73 | +12 [-28, +45] | -17 [-64, +33] | +12 | -17 | neither / neither |
| Tmean | 59 | -3735 | +3769 | -11 [-26, 0] | +45 [+22, +61] | physics / physics |
| IP | 93 | 0 | -22 [-62, +8] | 0 | -22 | neither / neither |
| OP | 57 | 0 | +32 [+8, +51] | 0 | +32 | physics / physics |
| IPm | 10 | +87 [+77, +94] | +4 [-5, +15] | +89 | +1 | mean stress / mean stress |
| OPm | 39 | **+53 [+36, +65]** | **+33 [+22, +49]** | +87 | -1 [-5, +3] | **physics** / mean stress |

Reading.

1. **The A2 reading on OPm depends on the Goodman form.** With the primary S1a, the criteria
   still add 33 % beyond the correction on OPm. Only S1b (axial mean) makes the OPm gain a pure
   mean-stress correction. On IPm both forms agree: the gain is a mean-stress correction.
2. **S1a fails on mean shear.** On Tmean its RMS is 1.02, so its shares (M = -3735 %) are not
   usable; pooled sets that contain Tmean are dominated by this failure.
3. Side effect of the 8 dropped tests: on the remaining 59 Tmean tests P = +34 [-1, +56], against
   +60 [+45, +70] on all 67. The Tmean gain rests on the Berto tests with the largest mean shear.

## B2. Robustness of the budget

**(i) Class mix.** Pooled over the five multiaxial classes (no Umean), P = 56 [47, 63],
H = 27 [21, 35], H_cv = 24 [18, 31] (reviewer's values confirmed). With all six classes,
P = 33 and H = 52. Umean alone carries most of the pooled H.

**(ii) Selection rule.** P and H with each hindsight-free rule in place of LODO (R, B, F unchanged):

| Set | P: LODO | P: panel median | P: median rank | P: family | H range |
|---|---|---|---|---|---|
| all life | +33 [19, 47] | +46 [38, 54] | +31 [17, 43] | +40 [31, 49] | 39-55 |
| no Umean | +56 [47, 63] | +32 [25, 41] | +53 [45, 59] | +27 [17, 38] | 27-56 |
| zero mean (IP+OP) | +7 [-15, 25] | +35 [21, 46] | +34 [18, 47] | +46 [34, 56] | 19-58 |
| mean multiaxial | +72 [65, 77] | +32 [23, 43] | +59 [50, 65] | +21 [9, 34] | 17-69 |
| IP | -22 [-64, 8] | +21 [13, 28] | +23 [-3, 43] | +35 [17, 50] | 23-80 |
| Umean | -5 [-45, 25] | +69 [60, 79] | -7 [-44, 23] | +63 [53, 73] | 20-96 |
| Tmean | +60 [45, 70] | +8 [-4, 22] | +49 [33, 60] | -15 [-33, 3] | 28-103 |

The ordering "hindsight > physics" holds for LODO and median rank pooled over all life classes,
and reverses for the panel median (P 46 > H 39). Single picks (LODO, median rank) win on the
mean-stress multiaxial classes; ensembles (panel median, family) win on IP and Umean. **A pooled
"one third physics, one half hindsight" is not robust; a range is.**

**(iii) Floor and batch band apart.** Residual of the oracle above the scatter floor F:

| Set | F | B | R_F (oracle) | R_F,cv (cross-validated oracle) |
|---|---|---|---|---|
| all life | 5 [4, 6] | 8 | 9 [7, 12] | 14 [11, 18] |
| no Umean | 7 | 9 | 10 [7, 14] | 14 [11, 18] |
| zero mean | 17 | 20 | 18 [11, 26] | 26 [18, 34] |
| mean multiaxial | 3 | 6 | 7 [5, 11] | 10 [7, 14] |
| IP | 26 | 23 | 16 [4, 28] | 22 [11, 32] |
| OP | 9 | 18 | 20 [11, 28] | 29 [18, 42] |
| Umean | 3 | 4 | 8 [3, 12] | 15 [7, 22] |
| Tmean | 4 | 6 | 8 [5, 15] | 12 [8, 20] |
| IPm | 3 | 4 | 4 [1, 6] | 3 [1, 5] |
| OPm | 3 | 7 | 7 [4, 11] | 9 [6, 13] |

Pooled, the scatter floor is 5 % of the control error, not "one eighth"; the oracle leaves
9-14 % above it, all intervals above zero. On zero-mean classes about one fifth to one quarter
of the control error is left above the floor even in hindsight.

**(iv) Batch scale.** The primary $s_B = 0.078$ is one steel (42CrMo4), 22 overlapping rows.

| Estimate | rows | $s_B$ |
|---|---|---|
| 42CrMo4, primary (paths A, T, AT-IP, AT-NP) | 22 | 0.078 |
| 42CrMo4, multiaxial paths only (Reis vs FABEST) | 4 | 0.079 |
| 42CrMo4, three-batch rows only (A, T) | 6 | 0.085 |
| Al 7075, two-way offsets (T6 vs T651 batches, 5 shared classes) | 10 | 0.041 |
| Ti-6Al-4V | 0 | no estimate (Meneghetti has no assessed test) |

With the Al 7075 value for the three Al 7075 datasets, pooled B falls from 8 % to 4 % and R
rises from 2 % to 6 % [3, 8]; R_F does not change. The batch scale is material dependent, so
B is an external reference, not a scatter share.

## B3. Zero-mean classes: torsion data or multiaxial physics?

Ladder VM -> L2 probe (axial and torsion S-N curves, a fixed quadratic rule, no multiaxial
criterion) -> LODO -> oracle. T = gain of the probe; C = gain of LODO beyond the probe (T + C = P).

| Set | RMS VM / L2 / LODO / panel median / oracle | T | C | probe - oracle |
|---|---|---|---|---|
| IP | 0.112 / 0.074 / 0.123 / 0.099 / 0.073 | +56 [39, 68] | -78 [-105, -56] | +2 [-12, +18] |
| OP | 0.152 / 0.097 / 0.125 / 0.111 / 0.082 | +59 [53, 65] | -27 [-49, -12] | +12 [+2, +22] |
| IP + OP | 0.128 / 0.084 / 0.124 / 0.104 / 0.076 | +58 [49, 64] | -51 [-68, -36] | +7 [-2, +17] |

**On zero-mean loading, the gain of the criteria is reproduced, and exceeded, by the torsion
S-N curve already in the calibration data, used through a simple rule.** The probe also beats
the panel median (C_panel = -35 on IP, -13 [-35, +5] on OP). It reaches the oracle on IP, not on
OP. So on IP and OP the selection gap H is a failure to use X well, not missing information.

## B4. Common mode against the von Mises control

Best method MSWT, top-half panel (12 methods), 339 tests.

| Statistic | pooled | within material |
|---|---|---|
| R^2 of MSWT on the von Mises control | **0.60 [0.52, 0.66]** | 0.55 [0.46, 0.64] |
| R^2 of MSWT on the common mode (other 11) | 0.41 [0.31, 0.51] | 0.33 [0.21, 0.44] |
| partial R^2 of the common mode, given VM | **0.06 [0.02, 0.12]** | 0.03 [0.00, 0.07] |
| partial R^2 of VM, given the common mode | 0.36 [0.27, 0.44] | 0.35 [0.27, 0.44] |

The committed "0.50" (`r2_vm_pooled`) is the R^2 of VM on the panel mean (MSWT included), not on
MSWT; on MSWT itself VM explains 0.60. Pooled, the shared error is mostly the error the
zero-constant control already makes (the shared design curve); beyond it the common mode adds
6 %. By class (descriptive) the extra part is larger on OP (0.72), OPm (0.68) and IP (0.49), and
small on Umean, IPm (0.02) and Tmean (0.17). **The common mode, as computed, is not evidence of a
physics limit shared by the criteria.**

## B5. Cross-batch transfer by pair (42CrMo4)

124 predictions are 62 unique tests, each predicted from two design batches. Panel median over
23 criteria; penalty = transfer - own; S_u change = (transfer + S_u) - transfer.

| Design -> target | n | ln S_u ratio | ln S_A(1e5) ratio | penalty [CI] | S_u change [CI] | recovered |
|---|---|---|---|---|---|---|
| FABEST -> Reis | 14 | -0.01 | -0.19 | -0.081 [-0.116, -0.056] | -0.003 | - |
| FABEST -> Santus | 9 | -0.24 | -0.30 | +0.026 [-0.003, +0.058] | -0.056 | 215 % |
| Reis -> FABEST | 39 | +0.01 | +0.19 | +0.089 [+0.070, +0.105] | -0.009 | 10 % |
| Reis -> Santus | 9 | -0.23 | -0.10 | -0.033 [-0.034, -0.012] | **+0.222** | - |
| Santus -> FABEST | 39 | +0.24 | +0.30 | +0.196 [+0.178, +0.210] | -0.200 | 102 % |
| Santus -> Reis | 14 | +0.23 | +0.10 | +0.094 [+0.087, +0.105] | -0.196 | 208 % |
| all pairs | 124 (62 tests) | | | +0.082 | -0.069 | 84 % |

- The penalty is positive with an interval above zero on 3 of 6 pairs, negative on 2.
- S_u scaling helps when the tensile strengths differ (pairs with Santus), except Reis -> Santus,
  where it makes the error worse by +0.22. Between Reis and FABEST the tensile strengths are
  equal, the axial strengths are not (0.19 in ln), and S_u recovers 10 %.
- Leaving out Santus -> FABEST drops the pooled recovery from 84 % to 34 %; leaving out Santus ->
  Reis to 70 %. Design Santus alone: 124 %; design Reis: -42 %; design FABEST: -262 %. **The
  pooled 84 % is driven by the two pairs designed on Santus.**
- The per-test median of the panel, used as one criterion, has a pooled penalty of +0.105 and an
  S_u change of -0.080 (the review's +0.048 is not reproduced with this definition).

## B6. Dataset inclusion

27 workbooks -> 23 in the ranking set -> 19 ranked in the cohort -> 18 scored (11 life, 7 limit).

| Workbook(s) | Step lost | Reason |
|---|---|---|
| En3B, GJS600 | ranking set | only notched observations in the revised files |
| GGG60 | ranking set | under review: axial amplitudes about twice the Summary limit (#24, d110) |
| AISI316L_Braun | ranking set | split from 8_AISI316L (d160); no R = -1 limits, no S_u, no E/nu |
| AISI316L | cohort (coverage) | manifest lists it as included, but no method scores it: the axial R = -1 master curve is not identifiable (slope -0.0006, SE 0.011); coverage: 0 methods scored |
| Ti6Al4V_Meneghetti, CX18, Ti6Al4V_Delahay | cohort | 0, 3 and 2 shared tests (< 5) |
| 25CrMo4 | scoring | all 11 limit states carry a radial (hoop) stress, class "other"; 0 scored, yet in the LODO evidence |
| 34Cr4_FKM105 | scoring | 11 of 15 limit states carry a radial stress; 4 scored, below the 5-test rule |
| Al6082_T6_Susmel (torsion) | T class | its 8 torsion tests are design rows of every method (d156, Taum1 fitted on them), so 9 datasets give torsion residuals (102 tests) while 10 have torsion failures |

Keeping unscored datasets out of the LODO evidence: without 25CrMo4 no limit pick changes.
Without 25CrMo4 and 34Cr4_FKM105, two picks change (34CrNiMo6_Pallares BP -> GAM, 982FA BP -> CAIM)
and the limit Tmean LODO RMS rises from 0.042 to 0.087 (8 tests); OP 0.063 -> 0.064; other
classes unchanged.

## Do the article's readings hold?

- **"Calibration information, not physics, limits accuracy" (pooled).** Not as stated. On
  zero-mean classes the gain is reproduced by torsion data already in X (B3), so the shortfall
  is in using X, not in X. On IPm the gain is a mean-stress correction; on OPm that holds only
  for S1b (B1). On Umean single picks fail (P = -5 %), but the panel median removes 69 %, so
  part of H there is also a selection failure. What no criterion reaches, even in hindsight, is
  the residual above the floor (9-14 % pooled; physics and information cannot be separated
  there) and the batch-to-batch shift (B5).
- **"One third physics, one half hindsight".** Not robust (B2 ii): P 31-46 %, H 39-55 % pooled,
  and the order reverses with the panel median.
- **"Scatter about one eighth".** No. The floor is 5 %; the oracle leaves 9-14 % above it (B2 iii).
- **Common mode as evidence of a shared limit.** No; it is mostly the von Mises error (B4).
- **"A tensile test recovered most of the batch penalty".** Only for the pairs designed on
  Santus; state it per pair (B5).

## Limits

- All analyses are post hoc and conditional on the datasets; intervals resample tests within
  datasets only.
- The Al 7075 batch scale mixes T6 and T651 tempers and rests on 5 shared classes, some with
  4-6 tests per batch.
- B4 class values carry no interval; IPm has 10 tests.
