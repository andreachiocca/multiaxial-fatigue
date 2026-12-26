# Round 3: mean-stress hypothesis (I3) and IIW out-of-phase rule: results (post hoc)

One run, 26 December 2026, of the protocol
[`round3-meanstress-protocol.md`](round3-meanstress-protocol.md) (committed `d28ba07` before the
script `fac507c` and the run). No amendment.

- Outputs: `examples/data/round3_meanstress/` (`manifest.json` pins protocol, inputs, commit and
  the two acceptance checks: the von Mises control reproduces the ceiling run and the GP rule
  reproduces level L2 of the value-of-information run, both to 1e-5).
- Reproduce: `uv run python examples/round3_meanstress.py <pipeline_results_dir>`; check with
  `--check`.
- Error: load error $e$ (log of predicted over allowed load); RMS of $e$. Intervals are 95 %,
  2000 draws: **test level** (tests resampled within each dataset) and **dataset level**
  (datasets resampled). With 2 datasets the dataset-level interval has only 3 distinct draws and
  says little.

## Part 1. Does a fitted mean-stress sensitivity close the gap on tests with means?

**Set-up in one sentence.** The GP rule (axial and torsion S-N curves, or fatigue limits) gets
one more constant, the Walker exponent $\gamma$, fitted only on the axial mean-stress tests of
the same dataset; it then predicts the combined tests with means, which it never saw.

**Datasets.** 7 enter, 86 target tests:

| Dataset | Kind | Calibration | $\gamma$ | Targets |
|---|---|---|---|---|
| Al7075_T6 | life | 11 axial tests, R about 0.1 | 0.50 | 22 (Tmean 11, IPm 5, OPm 6) |
| Al7075_T651_Wang | life | 8 axial tests, R about 0.06 | 0.58 | 31 (Tmean 8, IPm 4, OPm 19) |
| 30NCD16 | limit | 4 axial limits with a mean | 0.65 | 19 |
| 34Cr4 | limit | Summary R = 0 limit (`Sig0`) | 0.64 | 8 |
| 34Cr4_FKM105 | limit | 3 axial limits | 0.60 | 1 |
| S65A | limit | 4 axial limits | 0.45 | 1 |
| 34CrNiMo6_Pallares | limit | 3 axial limits | 0.68 | 4 |

Left out by the pre-set rules: Al2024_T3_Gates (its axial tests have
$|\sigma_m|/\sigma_a < 0.04$, so $\gamma$ cannot be identified), and every dataset without an
axial mean-stress test (Santus, Berto, Susmel, 34Cr4_Zenner1983). The fitted $\gamma$ (0.45 to
0.68) lies in the usual range for steels and aluminium alloys.

**Main result** (RMS; difference = GP + mean minus comparator, test-level interval, then
dataset-level interval):

| Set (n, datasets) | GP + mean | GP rule | VM control | Goodman (axial mean) | LODO | oracle |
|---|---|---|---|---|---|---|
| life (53, 2) | **0.131** | 0.302 | 0.257 | 0.102 | 0.090 | 0.087 |
| limit (33, 5) | **0.082** | 0.157 | 0.132 | 0.285 | 0.079 | 0.052 |
| pooled (86, 7) | **0.115** | 0.256 | 0.218 | 0.194 | 0.086 | 0.076 |

| Difference | life | limit | pooled |
|---|---|---|---|
| minus GP rule | -0.170 [-0.199, -0.141]; [-0.175, -0.164] | -0.075 [-0.102, -0.050]; [-0.151, -0.001] | -0.141 [-0.162, -0.118]; [-0.171, -0.058] |
| minus LODO | +0.041 [+0.023, +0.061]; [+0.041, +0.042] | +0.002 [-0.015, +0.021]; [-0.074, +0.073] | +0.029 [+0.015, +0.043]; [-0.014, +0.046] |
| minus oracle | +0.044 [+0.025, +0.064] | +0.029 [+0.014, +0.046] | +0.039 [+0.024, +0.055] |
| minus VM control | -0.126 [-0.152, -0.098] | -0.050 [-0.082, -0.018] | -0.103 [-0.122, -0.080] |
| minus panel median | -0.030 [-0.049, -0.011] | -0.002 [-0.018, +0.014] | -0.022 [-0.036, -0.007] |
| minus Goodman (axial mean) | +0.029 [+0.018, +0.041] | -0.203 [-0.251, -0.156] | -0.079 [-0.105, -0.053] |
| minus GP + Goodman with $S_u$ (S3) | -0.019 [-0.032, -0.005] | -0.167 [-0.209, -0.126] | -0.079 [-0.101, -0.060] |

**Reading by the pre-set rules.**

1. **Fatigue limit: supported.** One axial mean-stress series halves the error of the GP rule
   (0.157 to 0.082) and the simple rule then equals the criterion selected without hindsight
   (LODO 0.079; difference +0.002 [-0.015, +0.021]) and the panel median. The gain over the GP
   rule holds with datasets resampled.
2. **Finite life (two Al 7075 datasets): partly supported.** The fitted sensitivity removes 56 %
   of the RMS of the GP rule (0.302 to 0.131), but LODO stays better (0.090). The rest of the
   gap sits on torsion with a mean shear only (Tmean of both datasets: GP + mean 0.150 vs LODO
   0.100): the primary form, by design, corrects only for a normal mean. In these two Al 7075
   batches a mean shear does shorten the torsion life. On IPm and OPm the remaining gap to LODO
   is 0.03-0.04.
3. **Pooled: partly supported** (+0.029 [+0.015, +0.043] to LODO), robust to dataset sampling
   for the gain over the GP rule.
4. **A fitted sensitivity beats one from $S_u$.** With the same GP rule, Goodman with $S_u$ in
   place of the fitted $\gamma$ is worse in all sets (pooled -0.079 [-0.101, -0.060]); at the
   limit the difference is large (0.249 vs 0.082). The mean-stress series carries information
   that the tensile strength does not.

**Sensitivities (not read for the hypothesis).**

- A linear Haigh line with a fitted slope $M$ gives almost the same result (pooled 0.120 vs
  0.115): the form of the sensitivity matters little, the fitted value matters.
- The von Mises mean in place of the axial mean (S1) is worse overall (pooled 0.149) because it
  over-corrects torsion with mean shear (life Tmean 0.277), but it is better on the life IPm and
  OPm tests (0.062, 0.067), where the mean shear is large. This is descriptive and post hoc.
- Goodman (axial mean) on the von Mises amplitude does well in finite life (0.102) and badly at
  the limit (0.285): its success in life comes partly from the low von Mises torsion strength,
  which happens to offset the mean-shear damage (as in value-of-information reading 3).

**Per dataset.** GP + mean beats the GP rule on 5 of 7 datasets (ties on the two with only
mean-shear targets, 34Cr4_FKM105 and Pallares), LODO on 1 of 7 (S65A, one test), the panel
median on 3 of 7.

## Part 2. IIW out-of-phase rule

The rule (IIW, CV = 0.5 for non-proportional loading of steels, 1.0 for aluminium) is moved
from welded joints to plain specimens: it multiplies the GP equivalent load by $1/\sqrt{CV}$,
i.e. adds 0.347 to $e$ on steel out-of-phase tests. On aluminium it equals the GP rule.

| Set (n, datasets) | IIW OP | GP rule | VM control | LODO | panel median | oracle | IIW OP minus GP rule |
|---|---|---|---|---|---|---|---|
| life OP, steel (27, 2) | 0.419 | 0.103 | 0.181 | 0.137 | 0.100 | 0.062 | +0.317 [+0.304, +0.329] |
| life OP, all (57, 5) | 0.296 | 0.097 | 0.152 | 0.125 | 0.111 | 0.082 | +0.199 [+0.188, +0.210] |
| limit OP, steel (16, 4) | 0.348 | 0.041 | 0.063 | 0.063 | 0.054 | 0.037 | +0.307 [+0.291, +0.323] |
| limit OPm, steel (16, 4) | 0.239 | 0.165 | 0.146 | 0.104 | 0.103 | 0.056 | +0.074 [+0.023, +0.120] |
| life OPm, aluminium (39, 3) | 0.285 | 0.285 | 0.250 | 0.093 | 0.161 | 0.078 | 0 (same rule) |

**Reading: the IIW correction makes OP predictions worse on plain steel specimens.** The GP
rule is already nearly unbiased on steel OP tests (mean $e$ +0.065 in life, -0.001 at the
limit); the CV of 0.5 adds a conservative shift of a factor 1.41 on load (mean $e$ +0.41 and
+0.35). On the steel OP sets the dataset-level intervals of IIW OP minus GP rule also exclude zero
([+0.316, +0.344] life, [+0.209, +0.333] limit). With
the fitted mean-stress sensitivity added, CV = 0.5 again raises the error at the limit (OPm:
0.067 to 0.380). The CV of 0.5 is a conservative value for welded steel joints; the plain
steel specimens of this cohort under out-of-phase loading do not show that penalty.
The useful code-type rule for these specimens is the GP rule itself (CV = 1).

## Answer to the question of the review

- **Mean-stress hypothesis.** Supported at the fatigue limit (five steel datasets), partly
  supported in finite life (two Al 7075 datasets): one axial mean-stress series, used through a
  one-constant rule, removes most of the error left by the GP rule on combined tests with means,
  and at the limit brings it to the level of the criteria selected without hindsight. The part
  that remains in finite life is the effect of a mean shear, which a normal-mean correction does
  not hold. Neither form reaches the oracle.
- **IIW out-of-phase rule.** It does not close the OP gap; for steel it makes the error about
  four to eight times larger. Code practice with CV = 1 (the GP rule) is the better baseline.

## Limits

- Post hoc; one run, no re-cuts. Two life datasets, both Al 7075, so the life result is about
  one alloy family. At the limit, two datasets give one test each.
- The panel criteria that read `Sig0` hold the same I3 information on 34Cr4 and 34Cr4_FKM105;
  on 34Cr4_FKM105 the single target test is the `Tau0` point of the Summary, which explains LODO
  = 0 there.
- The IIW rule is transferred from welded joints and is scored outside its domain; the result
  says how the welded-joint CV behaves on plain specimens, not whether it is right for welds.
