# Value of the FABEST supporting information: results (P1, information ladder)

These results follow [`fabest-info-protocol.md`](fabest-info-protocol.md) (registered before
any model was fitted; amendments A1 and A2 are post hoc and labelled). Inventory of the data:
[`fabest-info-inventory.md`](fabest-info-inventory.md).

- Outputs: `examples/data/fabest_info/` (`manifest.json` pins the source, the pipeline CSVs, the
  protocol, the commit and the package versions, scikit-learn 1.10.0 included).
- Reproduce: `uv run python examples/fabest_info.py <pipeline_results_dir>`; check:
  `uv run python examples/fabest_info.py --check`.
- Source: FAB_v20261014. A run on FAB_v20261023 gives identical Part B tables; Part A differs by
  at most 8·10⁻⁵ (rounding of the FAB074/075 amplitudes).
- The first run was made on scratch output, then A1 and A2 were registered and the diagnostics
  added. The registered tables of the first run and of the committed run are identical.

## Short answer

**No.** In an interpretable model, the extra FABEST information (geometry, process records,
roughness, residual stress, test conditions) did not lower the error of an unseen series by the
registered margin. What did lower the error was information of another kind: how the mean
stress acts on this steel, and data from sibling series of the same lab. Both are calibration
information, not material or surface descriptors.

## Part B: predicting an unseen axial series (38 series, 340 failures)

RMS of e_L on held-out series, [95 % cluster-bootstrap interval]. Floor = each test predicted
from the other tests of its own series.

| Rung | Information | RMS | Δ to previous rung | Helps? |
|---|---|---|---|---|
| L0 | stress, Goodman with S_u, other series | 0.172 [0.130, 0.211] | – | – |
| L1 | + geometry | 0.177 [0.135, 0.217] | +0.005 [−0.006, +0.015] | no |
| L2 | + process records | 0.175 [0.132, 0.216] | −0.002 [−0.006, +0.001] | no |
| L3 | + roughness Ra | 0.175 [0.133, 0.217] | +0.001 [−0.001, +0.002] | no |
| L4 | + residual stress | 0.178 [0.135, 0.220] | +0.003 [+0.001, +0.005] | no (worse) |
| L5 | + test conditions | 0.165 [0.135, 0.196] | −0.014 [−0.028, +0.004] | no |
| L5 vs L0 | all information | | −0.007 [−0.022, +0.012] | **no** |
| black box (GBM), all information | | 0.084 [0.069, 0.098] | −0.088 vs L0 | bound |
| GBM, ln N and σ_m/S_u only (A1, post hoc) | | 0.116 [0.097, 0.134] | −0.056 vs L0 | bound |
| floor | own-series calibration | 0.064 [0.055, 0.072] | | |

Figure: `examples/data/fabest_info/fig_fabest_info.tex`.

Reading:

1. **The baseline error is mostly mean stress.** The 9 series with a mean stress (74 failures)
   carry 54 % of the L0 squared error. Goodman with S_u is too conservative here: the R = 0.1
   (UNIOVI) and R = 0, 0.3 (PBS) series lie 0.24 to 0.50 above the L0 prediction in ln strength. A model that
   learns the mean-stress effect from the other series (GBM_MS) removes about two thirds of the
   gap between L0 and the black box. This is information on the loading physics carried by
   other series, which no FABEST descriptor supplies.
2. **The mean-stress error hides the residual-stress signal.** The weakest R = −1 series
   (FAB025–029, on average 0.21 below L0 in ln strength) carry tensile surface residual stresses (+100 to +440 MPa).
   But the UNIOVI series carry even larger tensile stresses and are strong, because of the
   mean-stress error. The additive model then finds no residual-stress effect (coefficient
   −0.001 ± 0.010 per 100 MPa).
3. **At R = −1 only (A1, 29 series, 266 failures)**, the picture is cleaner but the verdict is
   the same. L0 = 0.109 [0.090, 0.127], L5 = 0.095 [0.083, 0.106], Δ = −0.014 [−0.033, +0.007];
   no rung passes the rule. Single groups added to L0 (ablation, no decision): process records
   −0.015 [−0.027, −0.003], test conditions −0.012 [−0.021, −0.002], residual stress −0.015
   [−0.027, +0.000], roughness +0.001. The black box reaches 0.080 [0.069, 0.090], the floor
   0.066.
4. **The black-box gain does not transfer to a new lab.** Leaving out a whole lab, the black box
   with all information (0.151 [0.123, 0.175]) equals the mean-stress-only black box (0.155
   [0.132, 0.177]); the grey box gets worse with every group (L0 0.244 → L5 0.295). Removing
   any one group from the black box changes its RMS by at most 0.008 (A2). The features act as
   a fingerprint of the lab and production campaign: the model recognises sibling series, it
   does not learn transferable physics.
5. **Coefficients** (L5, all series, posterior mean ± SD, ln strength per unit): roughness
   +0.015 ± 0.035 per ln(Ra), residual stress −0.001 ± 0.010 per 100 MPa, size +0.066 ± 0.064
   per ln(d), frequency −0.055 ± 0.038 per ln(Hz). None is resolved, and 5 of 7 signed
   expectations are not met. The between-series SD is σ_u = 0.14–0.16, against a within-series
   SD σ_e = 0.06.

**Within-series information (secondary W).** Inside a series, a rougher specimen is weaker:
γ = −0.048 [−0.096, −0.009] per unit of ln Ra (99 failures, 12 series). A tensile residual
stress also weakens: γ = −0.008 [−0.010, −0.005] per 100 MPa (33 failures, 5 series). Both
signs agree with physics, but the gain in RMS is −0.0005 and −0.001: far below the scatter
(0.05–0.06). The effects are real and small.

**Batch-level items** (tensile data, strain-life constants, bar hardness map, certificate)
have one value for all tests. Their value cannot be learned from FABEST. Hardness per series
exists for 7 series only.

## Part A: multiaxial (PBS tubes) and mean-stress (PBS bars) tests of the library

RMS of e_L, [95 % test bootstrap stratified by series, conditional on the series].

| Class (n) | Baseline | Baseline | + intercept from other series (A1) | + lot, frequency or Ra | Registered verdict | Value of z beyond the intercept |
|---|---|---|---|---|---|---|
| IP (18) | VM | 0.091 | 0.056 | 0.053 | helps (−0.038 [−0.061, −0.009]) | −0.003 [−0.010, +0.006] |
| IP (18) | LODO | 0.067 | 0.037 | 0.031 | helps (−0.036) | −0.006 [−0.017, +0.006] |
| IP (18) | panel median | 0.063 | 0.077 | 0.126 | no (worse) | worse |
| OP (21) | VM | 0.120 | 0.073 | 0.058 | helps (−0.061 [−0.074, −0.045]) | −0.015 [−0.023, −0.006] |
| OP (21) | LODO | 0.087 | 0.070 | 0.057 | helps (−0.030) | −0.013 [−0.026, +0.001] |
| OP (21) | panel median | 0.078 | 0.084 | 0.115 | no (worse) | worse |
| Umean (38) | VM + Goodman (S1b) | 0.332 | 0.295 | 0.295 | helps (−0.037) | +0.000 [−0.008, +0.009] |
| Umean (38) | panel median | 0.168 | 0.185 | 0.180 | no | – |

- **Lot-matched calibration** (design curve from the same lot, A1 rung of the protocol) gave
  nothing: ΔRMS = +0.000 [−0.002, +0.002] on IP and −0.002 [−0.006, +0.001] on OP.
- The registered "helps" verdicts come almost entirely from the intercept, that is from the
  bias of the criterion learned on the other multiaxial (or mean-stress) series. That is
  calibration with multiaxial data, not FABEST information. Beyond the intercept, lot and
  frequency help only the von Mises control on OP (−0.015). For the panel median, which is
  already nearly unbiased, the residual model makes the error worse.
- Per-specimen roughness of the bars adds nothing beyond the intercept.

## What this means for P1

- The FABEST material and surface descriptors do not lower the accuracy limit of these
  predictions. The limit moved only with calibration information: tests at another mean
  stress, tests of sibling series, or multiaxial tests used to correct a bias.
- This supports, on one more steel and with richer descriptors, the P1 reading that the error
  is limited by calibration information, not by the physics of the criteria.
- It does not show that roughness or residual stresses are irrelevant: within a series their
  effects have the expected sign. They are too small, and too confounded with lab and mean
  stress across series, to be learned from 38 series.
- Safe claim: "with the information of the FABEST database, an interpretable model did not
  predict an unseen series better than stress, S_u and the other series; a flexible model did,
  but only through sibling series of the same lab." Not claimable: that ML cannot do better in
  general, or that surface data have no value.

## Limits

- 38 series (29 at R = −1); the intervals are conditional on the cross-validated predictions.
- Measurements are heterogeneous: Ra cut-offs and labs differ; residual stresses were often
  measured after the fatigue test and at various positions; life ends at a 5 % frequency drop
  in some labs and at break in others.
- The tube series have no own surface data; proxies come from series with the same turning
  set-up.
- Part A rests on 4 series per dataset.
