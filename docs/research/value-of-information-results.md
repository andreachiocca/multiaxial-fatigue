# Value of calibration information: results (d163, goal 4, minimal)

One run of the pre-registered protocol
[`value-of-information-protocol.md`](value-of-information-protocol.md) on 22 December 2026, read
by the rules fixed there (amendment 1 adds figure tables only).
- Outputs: `examples/data/value_of_information/` (`manifest.json` pins protocol, cohort, commit).
- Reproduce with `uv run python examples/value_of_information.py <pipeline_results_dir>
  --transfer-dir <dir>`; check with `--check`. The transfer runs are
  `multifat-pipeline --material <B> --material <C> --design-material <A> --models <panel>`
  for the three 42CrMo4 batches (12 min on 4 cores).

## L1 (axial S-N) vs L2 (+ torsion S-N), physics held fixed

Probe: quadratic interaction of the axial and shear amplitudes, means ignored. L1 uses
$\tau_{fit} = \sigma_{fit}/\sqrt{3}$ (equal to the von Mises control of the ceiling run, to
5e-7); L2 uses the measured torsion S-N curve. 9 life datasets with an identifiable torsion curve
(42CrMo4_FABEST_bar has no torsion tests; Kim has no assessed shear test). RMS of $e_L$,
$\Delta$ = RMS(L2) - RMS(L1), stratified paired bootstrap, 2000 draws.

| Class | n (materials) | L1 | L2 | L2 - L1 [95 % CI] | LODO | L2 - LODO [95 % CI] | oracle |
|---|---|---|---|---|---|---|---|
| IP | 93 (6) | 0.112 | 0.074 | -0.037 [-0.050, -0.022] | 0.123 | -0.049 [-0.057, -0.041] | 0.073 |
| OP | 57 (5) | 0.152 | 0.097 | -0.055 [-0.065, -0.045] | 0.125 | -0.029 [-0.044, -0.013] | 0.082 |
| Tmean | 67 (5) | 0.254 | 0.330 | +0.076 [0.041, 0.109] | 0.160 | +0.169 [0.120, 0.211] | 0.089 |
| IPm | 10 (3) | 0.307 | 0.371 | +0.064 [0.056, 0.073] | 0.095 | +0.276 [0.268, 0.284] | 0.079 |
| OPm | 39 (3) | 0.250 | 0.285 | +0.036 [0.032, 0.039] | 0.093 | +0.192 [0.171, 0.211] | 0.078 |
| Umean | 35 (4) | 0.329 | 0.329 | 0 (no shear) | 0.342 | -0.013 [-0.091, 0.075] | 0.094 |
| shear classes pooled | 266 (9) | 0.196 | 0.220 | +0.024 [0.011, 0.038] | 0.130 | +0.091 [0.070, 0.111] | 0.080 |

Paired SE of L2 - L1: 0.007 (IP), 0.005 (OP), 0.018 (Tmean), 0.004 (IPm), 0.002 (OPm).

## Su-normalised cross-batch transfer (42CrMo4)

Three batches (Santus Su 875 MPa, Reis 1100, FABEST 1111), six design -> target pairs, 124
paired test predictions. Panel: the 23 full-coverage life methods. Median over the panel, with
the bootstrap of the target tests:

| Quantity | Panel median [95 % CI] | von Mises control |
|---|---|---|
| RMS own batch / transfer / transfer + Su | 0.170 / 0.218 / 0.157 | 0.165 / 0.303 / 0.207 |
| Transfer penalty, transfer - own | +0.082 [0.062, 0.102] | +0.138 [0.129, 0.147] |
| Su scaling, (transfer + Su) - transfer | -0.069 [-0.075, -0.062] | -0.096 [-0.100, -0.093] |
| Share of the penalty recovered | median of ratios 0.95; ratio of medians 0.84 | 0.70 |

## Reading by the pre-registered rules

1. **The torsion curve carries information on zero-mean combined tests.** L2 lowers the error
   on IP (-0.037) and OP (-0.055); both intervals exclude zero.
2. **There, information alone matches the criteria.** With the measured torsion curve, a
   quadratic rule with no fitted multiaxial constant beats the criterion chosen without
   hindsight on IP (0.074 vs 0.123) and OP (0.097 vs 0.125), and equals the hindsight best on IP
   (0.074 vs 0.073). On these classes, the gain of the criteria over von Mises is reproduced by
   the torsion S-N curve, not by extra physics.
3. **On mean-stress classes, the torsion curve does not help; it makes the probe worse.** L2 is
   worse than L1 on Tmean, IPm and OPm. The probe ignores means; the von Mises substitute
   (torsion strength 0.58 of the axial one) is lower than the measured ratio on 8 of 9
   materials (0.54-0.82 at 1e5 cycles, median 0.66), so at L1 it overestimates the shear damage
   and offsets part of the missing mean-stress damage by chance. The missing information is the mean-stress
   sensitivity (L3), which the torsion curve does not supply. Here the criteria (LODO) add
   something beyond the probe's information: their mean-stress terms.
4. **A tensile test of the target batch recovers most of the cross-batch penalty.** Predicting a
   42CrMo4 batch from another batch costs +0.082 in RMS (panel median). Scaling the allowable
   load by the ratio of ultimate strengths removes -0.069 of it (84-95 % depending on the
   summary). Three batches of one steel support no statement on other materials.

## Limits

- The probe is a tool to hold the physics fixed, not a proposed criterion.
- The criterion-level L1 (each criterion recalibrated without torsion data) and L3 (one
  mean-stress series) are not run: each needs a choice that the protocol leaves to the maintainer
  (options in the protocol, *Not registered here*).
- The cross-batch intervals resample tests within the three batches; they do not include the
  uncertainty of sampling batches, which three batches cannot estimate.
- Mean-stress classes rest on 3-5 materials; IPm on 10 tests.
