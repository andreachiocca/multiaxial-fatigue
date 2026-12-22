# Accuracy ceiling of multiaxial HCF criteria: results (goal 3, d163)

These results come from the pre-registered protocol
[`accuracy-ceiling-protocol.md`](accuracy-ceiling-protocol.md): one run on 22 December 2026, read
by the rules fixed there, with no re-cuts.
- Outputs: `examples/data/accuracy_ceiling/` (`manifest.json` pins the protocol, cohort and
  commit).
- Figure: `docs/images/accuracy_ceiling.png`.
- Reproduce with `uv run python examples/accuracy_ceiling.py <pipeline_results_dir>`; check with
  `uv run python examples/accuracy_ceiling.py --check`.

## Reference levels

- **Scatter floor (life).** The leave-one-out residual of the R = -1 axial design fit has a
  median $\mathrm{RMS}\,e_L$ of **0.043** over the 11 materials. The in-sample residual is 0.028.
- **Batch scale.** The RMS of the 42CrMo4 batch offsets common to all methods is **0.078**.
- **Life equivalent.** The median S-N flatness is $k = 9.7$, so an RMS of 0.10 in load is about a
  factor of 2.6 in life.

## Fatigue-life datasets: RMS of $e_L$ by loading class

| Class | n (materials) | von Mises | panel median | LODO | LODO - VM [95 % CI] | oracle |
|---|---|---|---|---|---|---|
| IP | 93 (6) | 0.112 | 0.105 | 0.123 | +0.012 [-0.005, 0.028] | 0.073 |
| OP | 57 (5) | 0.152 | 0.146 | 0.125 | -0.027 [-0.049, -0.007] | 0.082 |
| Umean | 73 (5) | 0.286 | 0.202 | 0.293 | +0.007 [-0.039, 0.052] | 0.094 |
| Tmean | 67 (5) | 0.254 | 0.292 | 0.160 | -0.094 [-0.130, -0.056] | 0.089 |
| IPm | 10 (3) | 0.307 | 0.198 | 0.095 | -0.212 [-0.222, -0.201] | 0.079 |
| OPm | 39 (3) | 0.250 | 0.181 | 0.093 | -0.156 [-0.176, -0.133] | 0.078 |
| T (calibration residual) | 102 (9) | 0.282 | 0.223 | (5 tests) | | (52 tests) |

## Fatigue-limit datasets: RMS of $\ln(1 + FI_{load})$

| Class | n (materials) | von Mises | LODO | LODO - VM [95 % CI] | oracle |
|---|---|---|---|---|---|
| IP | 10 (4) | 0.053 | 0.033 | -0.021 [-0.034, -0.011] | 0.034 |
| OP | 16 (4) | 0.063 | 0.063 | +0.001 [-0.020, 0.022] | 0.037 |
| Umean | 15 (5) | 0.418 | 0.189 | -0.228 [-0.270, -0.181] | 0.057 |
| Tmean | 9 (3) | 0.107 | 0.039 | -0.068 [-0.107, -0.027] | 0.043 |
| IPm | 12 (3) | 0.110 | 0.057 | -0.052 [-0.101, 0.000] | 0.040 |
| OPm | 16 (4) | 0.146 | 0.104 | -0.042 [-0.061, -0.023] | 0.056 |

## Reading by the pre-registered rules

1. **Some classes cannot discriminate between criteria with the present data.** These are
   in-phase zero-mean life tests, axial life tests with a mean stress, and out-of-phase limit
   states. On each of them, the method chosen without seeing the dataset (LODO) is not better
   than von Mises: the interval of the difference includes zero.
2. **The criteria earn their keep where mean stress acts together with shear.**
   - With a mean shear or with combined means, LODO cuts the von Mises error by a factor of 1.6
     to 3.2 (Tmean, IPm, OPm).
   - On out-of-phase life tests it gains 0.027, which is modest but significant.
3. **Axial mean stress in finite life is an information gap, not a physics gap.** The best method
   in hindsight reaches 0.094 on Umean, but the method chosen without hindsight stays at the von
   Mises level.
   - The constants are calibrated on R = -1 tests only, so a criterion's mean-stress
     sensitivity is not identified by the data it is calibrated on.
   - Example: on FABEST_bar, MSWT reproduces the von Mises errors exactly.
   - Kim's compressive means expose the selected method (WANG2018 bias -0.50).
   - Goal 4 (one mean-stress series, level L3) measures what this information buys.
4. **No class reaches the scatter floor without hindsight.**
   - LODO sits at 0.093-0.29 on life classes. That is 2-7 times the leave-one-out floor (0.043)
     and above the batch scale (0.078).
   - The oracle reaches about the batch scale (0.073-0.094). So the best achievable with the
     present physics, once the method is fixed, is roughly the size of batch-to-batch
     differences.
   - The remaining 0.05-0.2 is where second-order information (batch, surface, residual stress,
     defects, mean-stress sensitivity) could act. Selecting among more criteria cannot reach it.
5. **Fatigue limits are close to the scatter scale.** The best criteria are at 0.03-0.06 on
   zero-mean and shear-mean states, but no staircase scatter is recorded, so no floor is claimed.

## Limits of this result

- The classes with means and phase rest on 3-5 materials each; IPm on 10 tests.
- The oracle is optimistic by construction: it selects among about 40 methods on the same tests.
- The torsion class is a calibration residual. Methods designed on torsion, such as WANG2018 and
  PI, do not score these tests, so LODO and the oracle cover them only partly.
- Polygonal-path tests are excluded (d162), as are pressure tests with a radial stress
  (22 limit states of 25CrMo4 and 34Cr4_FKM105) and the 8 Susmel design-basis tests (d156).
- The floor is the axial reference scatter only. It does not include the scatter of the
  multiaxial tests themselves, which no dataset replicates enough to measure.
