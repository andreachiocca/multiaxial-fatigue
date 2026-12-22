# Error budget of the accuracy ceiling: results (d163, goal 3 addendum)

These results follow the pre-registered protocol
[`error-budget-protocol.md`](error-budget-protocol.md). One run, no re-cuts.
- Inputs: the committed per-test errors of the ceiling run (`examples/data/accuracy_ceiling/`).
- Outputs: `examples/data/error_budget/` (`manifest.json` pins inputs, protocol and commit).
- Reproduce with `uv run python examples/error_budget.py`; check with
  `uv run python examples/error_budget.py --check`.

## What the budget measures

The mean squared load error of the von Mises control is split along a ladder of nested levels:
control, LODO, oracle, batch scale, leave-one-out floor. Each step is a share of the control
error. The five shares sum to 100 %.

- **P**, physics without hindsight: what the criteria remove when the method is chosen on
  other datasets.
- **H**, selection in hindsight: what a better choice would remove, but only with the test
  data in hand. It is information-limited.
- **R**, residual above the batch scale: what no criterion removes, even in hindsight.
- **B + F**, scatter: batch band and leave-one-out floor.

A negative share keeps its sign. It means two levels are out of order.

## Budget by class (fatigue life), % of the control MSE [95 % CI]

| Class | n (mat.) | RMS VM | P | H | R | B | F | B + F | largest |
|---|---|---|---|---|---|---|---|---|---|
| Umean | 73 (5) | 0.286 | -5 [-45, +25] | +94 [+65, +133] | +3 [-2, +8] | +4 [+3, +6] | +3 [+2, +4] | 7 | H |
| Tmean | 67 (5) | 0.254 | +60 [+45, +70] | +28 [+18, +40] | +3 [0, +7] | +6 [+4, +9] | +4 [+3, +6] | 9 | P |
| IP | 93 (6) | 0.112 | -22 [-64, +8] | +80 [+48, +121] | -6 [-22, +8] | +23 [+19, +27] | +26 [+22, +31] | 49 | H |
| OP | 57 (5) | 0.152 | +32 [+9, +51] | +39 [+16, +65] | +2 [-9, +12] | +18 [+15, +22] | +9 [+7, +11] | 26 | H, P |
| IPm | 10 (3) | 0.307 | +90 [+88, +94] | +3 [+1, +5] | 0 [-3, +3] | +4 [+3, +4] | +3 [+2, +3] | 6 | P |
| OPm | 39 (3) | 0.250 | +86 [+81, +90] | +4 [+1, +7] | 0 [-3, +4] | +7 [+6, +8] | +3 [+2, +3] | 10 | P |
| all life | 339 (11) | 0.218 | +33 [+19, +47] | +52 [+40, +66] | +2 [-1, +4] | +8 [+6, +9] | +5 [+4, +6] | 13 | H, P |

The RMS of VM, LODO and oracle equal those of `accuracy-ceiling-results.md` on the same tests.

## Reading by the pre-registered rules

1. **Nothing is left above the batch scale once the method is chosen in hindsight.** R lies
   between -6 % and +3 % on every class, and every interval includes zero. With the present
   panel, the error above scatter is not a lack of physics in all criteria. It is a lack of
   knowing which criterion to use.
2. **Axial mean stress (Umean) is information-limited.** The criteria gain nothing without
   hindsight (P = -5 %). Almost all the control error (94 %) is reachable only in hindsight.
   The calibration tests (R = -1) do not identify the mean-stress sensitivity.
3. **Mean stress with shear (Tmean, IPm, OPm) is physics-limited, and the physics works.** The
   criteria remove 60-90 % of the control error without hindsight. What is left is small and
   mostly at the scatter scale.
4. **In-phase loading (IP) is information- and scatter-limited.** The method chosen without
   hindsight is worse than von Mises (P = -22 %, signed, not clipped). Half the control error
   (49 %) is already at the scatter scale. The hindsight best goes slightly below the batch
   scale (R = -6 %).
5. **Out-of-phase loading (OP) is split.** Physics without hindsight (32 %) and hindsight
   selection (39 %) are of the same size; scatter takes 26 %.
6. **Pooled over all life classes**, the control error splits into about one half information
   (52 %), one third physics (33 %), one eighth scatter (13 %), and nothing beyond the panel.

## Per material (`budget_by_material.csv`)

- The oracle falls below the material's own floor only on 42CrMo4_Santus (9 Tmean tests, oracle
  RMS 0.022, floor 0.070). R is -26 % there. This is hindsight fitting scatter.
- R is also negative on 42CrMo4_FABEST and Al7075_T651_Karolczuk: the oracle goes below the
  batch scale.
- On Cr5_WorkRoll_Kim (Umean, compressive means) P is -304 %: the method chosen without
  hindsight is far worse than von Mises. This drives the wide interval of P on Umean.

## Limits

- H is an upper bound of the information-limited share, and R a lower bound of the share beyond
  the panel. The oracle selects among about 40 methods on the same tests, so it fits part of the
  scatter (Santus).
- The floor and the batch scale are fixed in the bootstrap. Their own uncertainty is not in the
  intervals. The batch scale comes from one steel (42CrMo4).
- The floor is the axial reference scatter. The scatter of the multiaxial tests is not measured.
- Classes with means rest on 3-5 materials; IPm on 10 tests. T is a calibration residual and is
  left out, as are the fatigue-limit datasets (no floor).
