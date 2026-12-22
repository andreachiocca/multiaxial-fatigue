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
   knowing which criterion to use. The oracle is optimistic; amendment A1 below tests this
   reading out of sample.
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
  RMS 0.022, floor 0.070). R is -26 % there. Corrected after A1: this is not hindsight
  fitting. The cross-validated oracle stays at 0.026, so the axial floor of this material is not
  a lower bound for its Tmean tests.
- R is also negative on 42CrMo4_FABEST and Al7075_T651_Karolczuk: the oracle goes below the
  batch scale.
- On Cr5_WorkRoll_Kim (Umean, compressive means) P is -304 %: the method chosen without
  hindsight is far worse than von Mises. This drives the wide interval of P on Umean.

## Limits

- H is an upper bound of the information-limited share, and R a lower bound of the share beyond
  the panel. The oracle selects among 34 to 48 methods on the same tests, so it fits part of
  the scatter. Amendment A1 measures how much.
- The floor and the batch scale are fixed in the bootstrap. Their own uncertainty is not in the
  intervals. The batch scale comes from one steel (42CrMo4).
- The floor is the axial reference scatter. The scatter of the multiaxial tests is not measured.
- Classes with means rest on 3-5 materials; IPm on 10 tests. T is a calibration residual and is
  left out, as are the fatigue-limit datasets (no floor).

## Amendment A1: cross-validated oracle (secondary, post hoc)

Registered in the protocol (section *Amendments*, A1) before it was computed. The primary budget
above is unchanged.
- Outputs: `cv_oracle_by_class.csv`, `cv_oracle_by_material.csv`, `cv_oracle_tests.csv` and
  `manifest_cv.json` in `examples/data/error_budget/`.
- Reproduce with `uv run python examples/error_budget_cv_oracle.py <pipeline_results_dir>`;
  check with `--check`.
- The run reproduces the primary oracle of all 11 materials.

The oracle is now chosen on one half of a material's tests and scored on the other half
(two-fold, stratified by class, 200 splits). H splits into transferable information
$H_{cv}$ and selection noise $S$. R becomes $R_{cv}$.

| Class | RMS oracle | RMS oracle cv | H | H_cv [boot CI] | S [boot CI] | R | R_cv [boot CI] | H_cv [split] | R_cv [split] | survives |
|---|---|---|---|---|---|---|---|---|---|---|
| Umean | 0.094 | 0.122 | +94 | +87 [+56, +129] | +7 [+2, +13] | +3 | +11 [+2, +19] | [+84, +94] | [+3, +14] | yes |
| Tmean | 0.089 | 0.101 | +28 | +24 [+15, +35] | +4 [+2, +6] | +3 | +6 [+3, +12] | [+16, +28] | [+3, +15] | yes |
| IP | 0.073 | 0.077 | +80 | +74 [+45, +113] | +5 [+1, +11] | -6 | -1 [-15, +11] | [+68, +79] | [-6, +5] | yes |
| OP | 0.082 | 0.093 | +39 | +30 [+8, +53] | +9 [+3, +19] | +2 | +11 [-1, +24] | [+8, +39] | [+2, +34] | yes |
| IPm | 0.079 | 0.075 | +3 | +4 [+1, +5] | -1 [-1, 0] | 0 | 0 [-4, +2] | [+3, +6] | [-3, 0] | yes |
| OPm | 0.078 | 0.085 | +4 | +2 [-1, +5] | +2 [+1, +3] | 0 | +2 [-1, +6] | [-9, +5] | [0, +13] | no |
| all life | 0.083 | 0.096 | +52 | +47 [+34, +61] | +5 [+3, +8] | +2 | +7 [+3, +11] | [+42, +51] | [+2, +12] | yes |

Shares are in % of the control MSE. "survives" applies the registered rule: the bootstrap
interval of $H_{cv}$ excludes zero and $H_{cv} \ge R_{cv}$.

### Reading

1. **Selection noise is small.** It takes 5 % of the control error pooled, and 4-9 % on the
   classes where H is large. Most of H (47 of 52 % pooled) is information that transfers within
   a dataset.
2. **The conclusion "error above scatter is information-limited" survives.** It holds on five
   classes and pooled. It fails only on OPm, where H was already small (4 %) and physics
   dominates (86 %).
3. **"Nothing is left above the batch scale" does not fully survive.** Out of sample, a small
   share remains above the batch scale: 7 % pooled [3, 11], 11 % on Umean and 6 % on Tmean
   (intervals exclude zero). No criterion of the panel reaches it, even when the method is
   chosen on the same dataset. It is about one seventh of the information share.
4. **Two-fold selection is pessimistic.** It chooses on half the tests. So $R_{cv}$ is an upper
   bound and R a lower bound of the share beyond the panel: 2-7 % pooled.
5. **The choice is stable on most materials.** The full-data oracle is picked in 60-100 % of the
   splits on 8 of 11 materials. It is unstable on 42CrMo4_FABEST (picked in 24 % of the halves,
   11 distinct picks), Al6082_T6_Susmel (10 distinct picks) and Al7075_T651_Karolczuk (MWHS and
   PDS_FS about equal).
6. **Santus is not a selection artefact.** EK is picked in 61 % of the halves, and the
   out-of-fold RMS is 0.026, still below the material floor of 0.070.

## Amendment A2: mean-stress rung (secondary, post hoc)

Registered in the protocol (section *Amendments*, A2) before it was computed, but after the
sensitivity analysis S1 had shown that S1b matches LODO on life IPm and OPm. The primary budget
and A1 are unchanged.
- Outputs: `budget_goodman_by_class.csv`, `budget_goodman_by_material.csv`,
  `budget_goodman_tests.csv` and `manifest_goodman.json` in `examples/data/error_budget/`.
- Reproduce with `uv run python examples/error_budget_goodman.py`; check with `--check`.
- S1b is the sensitivity control, unchanged: von Mises amplitude over $(1 - \sigma_m/S_u)$, with
  $\sigma_m$ the axial mean and $S_u$ the tensile strength. Its class RMS reproduces
  `s1_mean_stress_control.csv` on all six classes. S1b is defined on all 339 tests, so no test
  is dropped and the bootstrap draws are those of the primary budget.

The physics share P now splits in two: **M**, what a Goodman correction with static properties
alone removes, and **P'**, what the multiaxial criteria add beyond it ($M + P' = P$).

| Class | RMS VM / S1b / LODO | P | M | P' | H | H_cv | R_cv | B + F | reading |
|---|---|---|---|---|---|---|---|---|---|
| Umean | 0.286 / 0.269 / 0.293 | -5 [-45, +25] | +12 [-28, +45] | -17 [-64, +33] | +94 | +87 | +11 | 7 | neither |
| Tmean | 0.254 / 0.259 / 0.160 | +60 [+45, +70] | -4 [-10, 0] | +64 [+52, +72] | +28 | +24 | +6 | 9 | physics |
| IP | 0.112 / 0.112 / 0.123 | -22 [-64, +8] | 0 [0, 0] | -22 [-64, +8] | +80 | +74 | -1 | 49 | neither |
| OP | 0.152 / 0.152 / 0.125 | +32 [+9, +51] | 0 [0, 0] | +32 [+9, +51] | +39 | +30 | +11 | 26 | physics |
| IPm | 0.307 / 0.102 / 0.095 | +90 [+88, +94] | +89 [+85, +94] | +1 [-3, +5] | +3 | +4 | 0 | 6 | mean stress |
| OPm | 0.250 / 0.091 / 0.093 | +86 [+81, +90] | +87 [+82, +91] | -1 [-5, +4] | +4 | +2 | +2 | 10 | mean stress |
| all life | 0.218 / 0.193 / 0.178 | +33 [+19, +47] | +22 [+6, +35] | +12 [-9, +31] | +52 | +47 | +7 | 13 | mean stress |

Shares are in % of the control MSE, with 95 % bootstrap intervals; H, H_cv, R_cv, B and F are
those of the primary budget and A1. "physics": the interval of P' excludes zero. "mean stress":
the interval of P' includes zero and that of M excludes it.

### Reading

1. **On combined loading with means (IPm, OPm) the physics share is a mean-stress correction.**
   A Goodman line with $S_u$ and the axial mean removes 87-89 % of the control error. The
   multiaxial criteria add nothing beyond it (P' = +1 % and -1 %, intervals include zero).
2. **Multiaxial physics is real on Tmean and OP.** There the correction does nothing or slightly
   harms (M = -4 % to 0), and the criteria remove 64 % and 32 % of the control error. The Tmean
   gain rests on one pick (WANG2018 on Ti6Al4V_Berto, sensitivity S2).
3. **On Umean and IP neither helps without hindsight.** Goodman with $S_u$ helps on
   Cr5_WorkRoll_Kim but over-corrects on 42CrMo4_FABEST_bar (M = -91 % there), so M on Umean has
   a wide interval.
4. **Pooled, two thirds of P is mean-stress correction.** Of the 33 % physics share, 22 % [6, 35]
   is the Goodman correction and 12 % [-9, 31] is multiaxial physics beyond it, an interval that
   includes zero. The pooled split of the control error becomes: information about one half
   (H_cv 47 %), mean-stress correction one fifth, multiaxial physics about one tenth, scatter one
   eighth, and 2-7 % beyond the panel.
5. Zero-mean classes pass the check: M is zero on IP and OP.

Limit. A2 was registered after S1 was read, so on IPm and OPm it restates a known result as
shares. The new information is the pooled split and the Tmean and OP readings.
