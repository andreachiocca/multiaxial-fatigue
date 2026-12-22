# Common-mode error of the criteria: pre-registered addendum to the accuracy ceiling (d163)

Status: registered 22 December 2026, before any result of
`examples/accuracy_ceiling_common_mode.py` was computed. It adds one analysis to the
[accuracy-ceiling protocol](accuracy-ceiling-protocol.md) and changes nothing in it. Changes after
the first run are listed under *Amendments* with their reason.

## Question

Do the criteria fail on the same tests? If the per-test errors of the better criteria move
together, the shared part of the error is what no choice among these criteria can remove, and
its size bounds what method selection can achieve on the present data. The plan of 22 December
2026 (`docs/audit-checkpoint.md`) quotes a median pairwise correlation of 0.89 and a common mode
that explains R^2 = 0.80 of the best method's error, from an uncommitted scratch review. This
addendum recomputes both on the frozen cohort with rules fixed in advance; the numbers are
reported whatever they are.

## Panel

- **Primary panel: the top half of the fixed full-coverage life panel.** The fixed panel is the
  one of the ceiling protocol: the 23 methods with K = 11 in
  `examples/data/v15b_cohort/ranking_life.csv`. They are ranked by their Z in that file (lower is
  better) and the 12 methods at or above the median rank (ranks 1-12 of 23) form the panel:
  MSWT, BP, MMP, PDS_SWT, EK, GSE, MMMH, MCD, KUJAWSKI2021, SINES, MATAKE, PAPADOPOULOS.
- **Why this panel.** The fixed full-coverage panel is the only method set of the ceiling
  protocol that scores every material, so the correlation matrix is computed on one complete
  test set with no method-specific gaps. Restricting it to its top half follows the wording of
  the claim being checked ("top-half methods") and uses a ranking committed before this analysis
  (v15b), not a ranking made on the results below. Methods with partial coverage (for example
  LIUMAHADEVAN, WANG2018, CAIM) are left out because their errors exist only on some materials,
  which would make each pairwise correlation rest on a different test set.
- **Best method.** The panel method with the lowest Z: MSWT.
- **Sensitivity panel.** All 23 methods of the fixed panel (same rules), reported beside the
  primary result.

## Shared test set

- The assessed observations of the 11 ranked fatigue-life datasets of v15b, as in
  `examples/data/accuracy_ceiling/ceiling_tests.csv` with `Role == assessed` (classes Umean, Tmean,
  IP, OP, IPm, OPm). Excluded, as in the ceiling protocol: the R = -1 axial design tests, the
  R = -1 torsion tests (a calibration residual, not a prediction), polygonal paths, tests with a
  radial stress and run-outs.
- A test enters only if every method of the panel has a finite error on it. Tests dropped by
  this rule are counted per material in the summary.

## Error variable

The load-equivalent error $e_L = \ln(1/s^*)$, column `Error_load` of the pipeline outputs
(Flag 1), the variable of the ceiling protocol. The zero-constant von Mises control of the
ceiling protocol (column `VM` of `ceiling_tests.csv`) is carried as a reference column; it is not
part of the panel.

## Statistics

1. **Pairwise correlation.** For every pair of panel methods, the Pearson correlation of $e_L$
   over the shared tests, pooled across materials; also the Spearman rank correlation.
   Reported: the full method x method matrix, and the median and interquartile range of the
   off-diagonal values.
2. **Within-material decomposition.** The same correlations after subtracting from each method's
   errors its mean on each material. The pooled correlation contains the per-material offsets
   (for example a design curve that is biased for one material for every method); the
   within-material correlation is the test-by-test part alone. Both are reported; the pooled
   one is the primary number, because it is the quantity of the claim.
3. **Common mode.** For a target method m, the common mode of test t is the mean of $e_L$ over
   the other panel methods, $c_{t,-m}$ (the target is left out, so the common mode does not
   contain the error it explains). The target's errors are regressed on the common mode by
   ordinary least squares with an intercept, $e_{t,m} = a + \beta c_{t,-m} + r_t$, and R^2 is
   reported. Primary: the best method (MSWT), pooled. Also reported:
   - R^2 within material (both variables centred per material);
   - the first principal component of the centred error matrix of the other panel methods as an
     alternative common mode (R^2 of the same regression on its scores);
   - the common mode including the target (the likely definition of the scratch number), marked
     as inflated by self-inclusion;
   - the shared share of the mean squared error without any fit,
     $1 - \mathrm{RMS}(e_m - c_{-m})^2 / \mathrm{RMS}(e_m)^2$, and the RMS of the common mode and
     of the residual $e_m - c_{-m}$;
   - the same R^2 for every other panel method as target (distribution), and for the von Mises
     control against the panel common mode.
4. **By loading class.** The pooled R^2 of the best method and the median pairwise Pearson
   correlation per class, descriptive (no interval), for classes with at least 10 shared tests.
5. **Intervals.** Percentile bootstrap, 2000 draws, seed 0, resampling tests within each material
   (stratified), as in the ceiling protocol, for: median pairwise Pearson and Spearman (pooled
   and within material), and the R^2 values of the best method (pooled, within material, PC1).

## Outputs (one command)

`uv run python examples/accuracy_ceiling_common_mode.py <pipeline_results_dir>` writes, in
`examples/data/accuracy_ceiling/` (new files only; the committed ceiling outputs are not touched):

- `common_mode_corr_pearson.csv`, `common_mode_corr_spearman.csv`,
  `common_mode_corr_within.csv`: method x method matrices of the primary panel;
- `common_mode_tests.csv`: per test, the material, class, the errors of the panel methods, the
  von Mises control, and the common modes (mean of all, mean without the best method, PC1);
- `common_mode_summary.csv`: one row per statistic and panel, with point value and 95 % interval;
- `common_mode_targets.csv`: R^2 and shared MSE share for every panel method as target;
- `common_mode_manifest.json`: addendum hash, cohort id, git commit, input and output hashes.

`tests/test_accuracy_ceiling_common_mode.py` checks the statistics on synthetic data with a known
common mode, and the committed outputs against their manifest.

## Interpretation fixed in advance

- The common mode is the part of the error that no choice among the panel methods removes. It
  contains the experimental scatter of the assessed tests, the information missing from the
  calibration (for example mean-stress sensitivity, batch, surface) and any physics that all
  panel methods lack in the same way. This analysis does not separate these three sources; it
  measures their joint size.
- If R^2 of the best method is high (its 95 % interval above 0.5), most of the best method's
  error is shared, and a better selection among these criteria cannot reduce it much: the
  idiosyncratic RMS, $\mathrm{RMS}(e_m - c_{-m})$, is then the order of what selection can still
  gain.
- If the within-material correlation is much lower than the pooled one, the shared error is
  mainly a per-material offset (calibration information, design curve, batch) rather than a
  test-by-test pattern.
- Claim 5 of the paper plan is kept as written only if the recomputed point values round to the
  quoted ones within 0.05; otherwise the text uses the recomputed numbers and their definition.

## Amendments

None.
