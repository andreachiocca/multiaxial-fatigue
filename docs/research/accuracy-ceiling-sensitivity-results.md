# Accuracy ceiling: sensitivity analyses, results (post hoc, d163)

These analyses are post hoc. They follow
[`accuracy-ceiling-sensitivity-protocol.md`](accuracy-ceiling-sensitivity-protocol.md), with the
amendments listed there. They test how much of the
[primary result](accuracy-ceiling-results.md) depends on its choices. They do not replace it.

- Outputs: `examples/data/accuracy_ceiling_sensitivity/`. `manifest.json` pins the protocol, the
  cohort, the primary outputs and the commit of the script.
- Reproduce with `uv run python examples/accuracy_ceiling_sensitivity.py <pipeline_results_dir>
  --cohort3-dir <dir>`. Check with
  `uv run python examples/accuracy_ceiling_sensitivity.py --check`.
- Errors are RMS of $e_L$ (life datasets) or of $\ln(1 + FI_{load})$ (limit datasets), as in the
  primary run. Intervals are 95 % stratified bootstrap intervals (2000 draws, seed 0). A
  difference counts only if its interval excludes zero.

## S1. von Mises control with a mean-stress correction

Two Goodman controls use only the tensile strength $S_u$ and the axial design curve.
S1a takes the von Mises mean stress; S1b takes the hydrostatic mean of Sines (axial mean only).

**Life datasets.**

| Class | n | VM | S1a | S1b | LODO | LODO - S1a [95 % CI] | LODO - S1b [95 % CI] |
|---|---|---|---|---|---|---|---|
| Umean | 73 | 0.286 | 0.269 | 0.269 | 0.293 | +0.025 [-0.044, +0.097] | +0.025 [-0.045, +0.096] |
| Tmean | 67 | 0.254 | 1.016 (59) | 0.259 | 0.160 | -0.883 [-1.098, -0.695] | -0.099 [-0.133, -0.064] |
| IPm | 10 | 0.307 | 0.112 | 0.102 | 0.095 | -0.017 [-0.061, +0.028] | -0.007 [-0.024, +0.014] |
| OPm | 39 | 0.250 | 0.171 | 0.091 | 0.093 | -0.078 [-0.098, -0.060] | +0.002 [-0.011, +0.016] |

**Limit datasets.**

| Class | n | VM | S1a | S1b | LODO | LODO - S1a [95 % CI] | LODO - S1b [95 % CI] |
|---|---|---|---|---|---|---|---|
| Umean | 15 | 0.418 | 0.249 | 0.236 | 0.189 | -0.059 [-0.100, -0.013] | -0.046 [-0.092, +0.002] |
| Tmean | 9 | 0.107 | 0.629 | 0.304 | 0.039 | -0.589 [-0.744, -0.418] | -0.265 [-0.351, -0.161] |
| IPm | 12 | 0.110 | 0.382 | 0.247 | 0.057 | -0.325 [-0.424, -0.231] | -0.190 [-0.242, -0.133] |
| OPm | 16 | 0.146 | 0.401 | 0.265 | 0.104 | -0.297 [-0.383, -0.183] | -0.161 [-0.210, -0.113] |

On zero-mean classes the corrections change nothing (differences below 0.001).

Reading.

1. In finite life, a Goodman line with the Sines mean (S1b) explains most of the LODO gain on
   combined means. On IPm and OPm, LODO is not better than S1b. The criteria still gain on
   Tmean.
2. S1a fails on mean shear. It treats a mean shear as a tensile mean. On 8 Ti6Al4V_Berto tests
   $\sqrt{3}\,\tau_m \ge S_u$, so S1a is undefined there. This agrees with the known small effect
   of a torsional mean below yield.
3. At the fatigue limit, Goodman with $S_u$ over-corrects. Both controls are worse than plain
   von Mises on IPm, OPm and Tmean, and LODO beats both. Only on Umean do they help (0.418 to
   0.236-0.249).
4. Note: 14 of the 39 life OPm tests (Al6082_T6_Susmel) carry means of at most 5 MPa. The OPm
   result rests mainly on Al7075_T6 and Al7075_T651_Wang.

## S2. Robustness of the selection without hindsight

**Picks.** The median-rank rule keeps BP for every limit dataset. It differs from LODO on 4 of
11 life datasets: MSWT or PI instead of WANG2018 on 3, MSWT instead of PI on 42CrMo4_Reis. The
family rule picks the integral family for every dataset; its estimator is the median of the
eligible members (BP, PDS_SWT, PI, and RFB on limits). The LODO
margins in mean $z$ are small for some datasets: 0.003 (42CrMo4_FABEST_bar, MSWT over PI) and
0.010 (Ti6Al4V_Berto, WANG2018 over PI).

**Leakage.**

- Scoring leakage: with WANG2018 barred from its own dataset, LODO picks MSWT for
  Al7075_T651_Wang. IPm moves from 0.095 to 0.098 and OPm from 0.093 to 0.099. No reading changes.
- Selection leakage: without the (WANG2018, Al7075_T651_Wang) cell as evidence, the pick for
  Ti6Al4V_Berto changes from WANG2018 to PI. Tmean rises from 0.160 to 0.285, and LODO - VM
  becomes +0.031 [+0.015, +0.045]. LODO is then worse than von Mises on Tmean.
- Without BP, every limit dataset picks CAIM. Only limit IPm moves, across the boundary
  (-0.052 [-0.103, -0.001], against -0.052 [-0.101, 0.000] in the primary run).

**Life datasets, difference to von Mises by rule** (RMS difference [95 % CI]):

| Class | LODO | median rank | family | panel median | LODO, no selection leakage |
|---|---|---|---|---|---|
| IP | +0.012 [-0.004, +0.028] | -0.014 [-0.029, +0.001] | -0.022 [-0.033, -0.009] | -0.012 [-0.017, -0.007] | +0.012 [-0.005, +0.028] |
| OP | -0.027 [-0.048, -0.006] | -0.038 [-0.059, -0.019] | -0.051 [-0.068, -0.034] | -0.041 [-0.064, -0.019] | -0.027 [-0.049, -0.006] |
| Umean | +0.007 [-0.041, +0.050] | +0.010 [-0.035, +0.056] | -0.113 [-0.137, -0.087] | -0.128 [-0.155, -0.099] | +0.007 [-0.038, +0.052] |
| Tmean | -0.094 [-0.130, -0.056] | -0.073 [-0.105, -0.038] | +0.019 [-0.002, +0.037] | -0.010 [-0.029, +0.005] | +0.031 [+0.015, +0.045] |
| IPm | -0.212 [-0.222, -0.201] | -0.151 [-0.161, -0.142] | -0.145 [-0.154, -0.137] | -0.149 [-0.151, -0.147] | -0.210 [-0.219, -0.200] |
| OPm | -0.156 [-0.177, -0.132] | -0.113 [-0.127, -0.099] | -0.102 [-0.114, -0.090] | -0.089 [-0.098, -0.079] | -0.151 [-0.165, -0.135] |

Reading.

1. OP, IPm and OPm beat von Mises under every rule.
2. Tmean depends on one pick. Its gain comes from WANG2018 on Ti6Al4V_Berto (31 of 67 tests),
   chosen by a margin of 0.010 in $z$, and the margin rests partly on the dataset WANG2018 was
   proposed with.
3. Umean and IP depend on the rule. A median over several methods beats von Mises there (Umean
   0.158-0.173 against 0.286); a single selected method does not. The median ensembles are
   worse than LODO on IPm and OPm.
4. On limit datasets every rule gives the primary readings, except two borderline cases. IPm
   excludes zero under the family, panel-median and no-BP rules. Tmean includes zero under the
   panel median (-0.046 [-0.083, +0.001]).

## S3. Cohort threshold and error metric

**S3.1, min_tests = 3.** The only added dataset is CX18 (limit, 3 tests, LODO pick BP). Life
classes are identical. Limit IP becomes -0.019 [-0.029, -0.010] (n = 11) and OP -0.005
[-0.024, +0.014] (n = 18). All 13 LODO readings are the same as in the primary run.

**S3.2, error in life.** The picks are those of the primary run. Methods whose master curve is
too flat for a life prediction (`DP_DIFF`) have no life error. Among them is WANG2018 on
42CrMo4_FABEST and Ti6Al4V_Berto, so LODO loses tests.

| Class | LODO - VM in life [95 % CI] (n) | same tests, in load | primary, in load (n) |
|---|---|---|---|
| IP | +0.286 [+0.113, +0.470] (75) | +0.017 [-0.002, +0.036] | +0.012 [-0.005, +0.028] (93) |
| OP | -0.015 [-0.282, +0.230] (36) | -0.025 [-0.051, -0.001] | -0.027 [-0.049, -0.007] (57) |
| Umean | +0.454 [-0.214, +1.132] (73) | +0.007 [-0.039, +0.051] | +0.007 [-0.039, +0.052] (73) |
| Tmean | +0.670 [+0.232, +1.085] (36) | +0.017 [-0.021, +0.054] | -0.094 [-0.130, -0.056] (67) |
| IPm | -2.043 [-2.190, -1.930] (10) | -0.212 [-0.222, -0.201] | -0.212 [-0.222, -0.201] (10) |
| OPm | -1.670 [-1.861, -1.444] (39) | -0.156 [-0.176, -0.134] | -0.156 [-0.176, -0.133] (39) |

Reading.

1. IPm, OPm and Umean keep their readings in life. The oracle keeps all its readings.
2. IP and OP change because of the metric: on the same tests the load readings are those of the
   primary run. A life error multiplies the load error by the slope of each method's own master
   curve, so it also measures that slope.
3. Tmean changes mainly because of the tests: without Ti6Al4V_Berto, LODO does not beat von Mises
   even in load (+0.017 [-0.021, +0.054]).

## S4. Oracle below the floor

- One of 11 life datasets has an oracle below its leave-one-out floor: 42CrMo4_Santus. Its oracle
  (EK) reaches 0.022; the floor is 0.070 [0.052, 0.087]. The split-half oracle scores 0.025 out
  of sample, also below the interval.
- Why. The 9 assessed tests are all Tmean, from Benedetti et al. (2022). The torsion reference
  scatter of the dataset is 0.020, close to the oracle. The axial design set combines 17 tests of
  Santus et al. (2018) and 10 of Benedetti et al. (2022) (`Experimental_Data/6_42CrMo4_Santus.xlsx`),
  so its floor includes a difference between two sources.
- Selection optimism of the oracle (out-of-half minus in-half RMS) is 0.001-0.042, median 0.011.
  The out-of-half RMS is above the floor interval for 8 datasets and inside it for 2
  (Al7075_T6, Al7075_T651_Karolczuk).
- The torsion reference scatter exceeds the axial floor in 7 of the 10 datasets with at least 5
  torsion failures. Its median is 0.056, against 0.043 for the axial floor.

## Do the primary conclusions hold?

- **S1.** Partly. The criteria beat a zero-constant control on Tmean in finite life and on every
  mean class at the fatigue limit. On IPm and OPm in finite life, a Goodman-Sines control
  with $S_u$ does as well as LODO.
- **S2.** Partly. OP, IPm and OPm are robust. The Tmean gain hangs on one pick and on the source
  dataset of WANG2018. Which classes "cannot discriminate" depends on the rule (IP, Umean).
- **S3.** Yes for the threshold. For the metric, the readings of IPm, OPm and Umean hold;
  IP, OP and Tmean do not hold in life.
- **S4.** Yes. The single oracle below the floor is explained by a mixed axial design set. No
  life class reaches the floor without hindsight under any rule or control.

## Limits

- All analyses are post hoc and secondary. They were defined after the primary results were read.
- Classes with means rest on 3-5 datasets; life IPm on 10 tests.
- The torsion scatter in S4 is descriptive and was added after the first run (amendment 5).
- The 8 tests where S1a is undefined are left out of S1a only.
