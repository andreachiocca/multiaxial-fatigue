# Classic-figure export of the accuracy-ceiling article (P1, round 3)

Script: `examples/round3_classic_export.py`; outputs: `examples/data/round3_classic/` with
`manifest.json`; test: `tests/test_round3_classic_export.py`.

## Nature of the export

This is a descriptive export for two figures that readers of classic fatigue papers expect: a
predicted-versus-experimental life diagram and an S-N chart. It adds no new statistics, no new
estimator and no protocol. Tests, exclusions and estimators are those of the round-3 design
analyses (`examples/round3_design.py`, branch `feat/p1-r2-design`). The only change is the unit:
per-test lives instead of load errors.

## Tests

The 339 assessed fatigue-life tests of the frozen v15b cohort in the classes Um, Tm, IP, OP, IPm
and OPm (11 datasets), as returned by `examples.error_budget_goodman.load_budget_tests`. All are
failures; no run-out is in the set (`n_runouts` = 0 in the manifest).

## Predicted lives

| Estimator | N_pred |
|---|---|
| VM control | inverse of the axial power law at the von Mises amplitude; equals N_exp exp(-k e) |
| GP rule (IP, OP) | root N of (sigma_a / sigma_fit(N))^2 + (tau_a / tau_fit(N))^2 = 1, the rule's own life |
| Goodman, axial mean (Um, Tm, IPm, OPm) | inverse of the axial power law at the Goodman amplitude; equals N_exp exp(-k e) |
| LODO, oracle | `Nf_expected` of the selected method in the pipeline run |

The simple rule is the GP rule on IP and OP and Goodman (axial mean) on the classes with a mean
stress. When the pipeline gives no life for the selected method (the master curve is too flat,
`Metric_mode` DP_DIFF), the load error is converted with the S-N exponent k of the dataset,
N_pred = N_exp exp(-k e), as the article does for its life factor. These rows carry
`LODO_life_from_load_error` or `ORACLE_life_from_load_error`: LODO on 42CrMo4_FABEST and
Ti6Al4V_Berto (70 tests, WANG2018), oracle on 42CrMo4_Reis (14 tests, WANG2018).

## Check against the design numbers

The article's shares within a life factor of 2 and 3 (`d3_design_numbers.csv` of the round-3 design
run) use the converted load error |k e|. The export recomputes them from the exported pairs,
ln(N_exp / N_pred). Tolerance, declared before the run: 0.05 absolute on the pooled sets.

- Converted load errors (`ln_ratio_k_*` columns) reproduce every d3 share exactly
  (`k_reproduces_F2`, `k_reproduces_F3` true in all rows of `classic_life_check.csv`).
- VM control and Goodman lives are the converted load error, so their shares agree exactly.
- All 339 tests: every estimator within 0.03 (largest: oracle within factor 3, 0.864 against
  0.835).
- Outside the tolerance: oracle on the mean-stress classes (Tm, IPm, OPm), within factor 3
  0.888 against 0.819 (+0.069). The oracle methods' own master curves have slopes different from
  the axial S-N curve, so their lives differ from the converted load error. The difference is
  recorded in the manifest (`check_outside_tolerance`) and not hidden.

A figure that prints shares should print the shares of the points it draws
(`within_F*_pairs`), or draw the converted lives (`ln_ratio_k_*`) if it prints the d3 shares.

## S-N example (42CrMo4_FABEST, tube)

- `classic_sn_reference_tests.csv`: R = -1 axial and torsion reference tests (N, amplitude).
- `classic_sn_curves.csv`: power-law fits sigma = A N^b of the axial and the torsion tests, and the
  torsion curve implied by the VM control (axial curve / sqrt 3).
- `classic_sn_multiaxial.csv`: the 39 multiaxial tests (IP, OP) with the von Mises amplitude and
  the axial-equivalent amplitude of the GP rule, sigma_fit(N_exp) exp(e_GP), so that the vertical
  distance from the axial curve is the load error of each estimator.
