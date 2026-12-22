# Common-mode error of the criteria: results (addendum to d163)

One run of the pre-registered addendum
[`accuracy-ceiling-common-mode-protocol.md`](accuracy-ceiling-common-mode-protocol.md) on
22 December 2026, read by the rules fixed there.
- Outputs: `examples/data/accuracy_ceiling/common_mode_*.csv` and `common_mode_manifest.json`.
- Reproduce with `uv run python examples/accuracy_ceiling_common_mode.py <pipeline_results_dir>`;
  check with `--check`.
- Input: the full `--models all` pipeline run of the 23 v15b workbooks, regenerated at the source
  tree of `6e86aa4` (67 min on 4 cores). It reproduces the four committed ceiling outputs
  bit for bit (same SHA-256 as `examples/data/accuracy_ceiling/manifest.json`).

## Numbers

Panel: the top half of the full-coverage life panel (12 methods, MSWT best); 339 shared assessed
tests of 11 life datasets; no test dropped. Intervals: stratified bootstrap, 2000 draws.

| Statistic | Top half (12) | Full panel (23) |
|---|---|---|
| Median pairwise Pearson, pooled [95 % CI] | 0.63 [0.58, 0.68] (IQR 0.47-0.76) | 0.53 [0.48, 0.57] |
| Median pairwise Spearman, pooled | 0.56 [0.51, 0.61] | 0.50 [0.45, 0.53] |
| Median pairwise Pearson, within material | 0.65 [0.59, 0.70] | 0.59 [0.53, 0.64] |
| R^2 of MSWT on the common mode (others' mean) | 0.41 [0.31, 0.51] | 0.47 [0.37, 0.57] |
| same, within material | 0.33 [0.22, 0.44] | 0.41 [0.29, 0.53] |
| same, on PC1 of the others | 0.39 [0.29, 0.48] | 0.48 [0.38, 0.57] |
| same, MSWT included in the mean (inflated) | 0.47 | 0.50 |
| von Mises control on the panel mean, R^2 | 0.50 | 0.53 |

By class (top half, descriptive, no interval):

| Class | n | Median Pearson | R^2 of MSWT |
|---|---|---|---|
| IP | 93 | 0.85 | 0.94 |
| OP | 57 | 0.89 | 0.95 |
| Tmean | 67 | 0.83 | 0.78 |
| OPm | 39 | 0.66 | 0.89 |
| IPm | 10 | 0.45 | 0.62 |
| Umean | 73 | 0.65 | 0.04 |

With the other panel methods as target, R^2 is 0.50-0.83 (GSE 0.18).

## Reading by the pre-registered rules

1. **The scratch numbers are not reproduced on the pooled test set.** The median correlation is
   0.63, not 0.89, and the common mode explains R^2 = 0.41 of the best method's error, not 0.80.
   The interval of R^2 does not lie above 0.5, so the rule "most of the best method's error is
   shared" is not met when all classes are pooled.
2. **On zero-mean combined tests, the methods fail together.** On IP and OP tests the median
   correlation is 0.85-0.89 and the common mode explains 94-95 % of the variance of MSWT's
   error. Here the choice of criterion barely matters, in line with the ceiling result that LODO
   does not beat von Mises on IP life tests.
3. **The methods differ where mean stress acts.** On axial mean-stress tests (Umean), MSWT moves
   away from the others (R^2 = 0.04): its mean-stress term is what makes it the best of the
   panel. Its rank comes from the part of its error it does not share.
4. **The shared error is not a per-material offset.** The within-material correlation (0.65) is
   as high as the pooled one, so the common mode is a test-by-test pattern, not a bias of the
   design curve of each material.
5. **Proposed wording for claim 5 of the article.** "On zero-mean in-phase and out-of-phase
   tests, the errors of the top-half methods correlate at a median of 0.85-0.89, and their
   common mode explains 94-95 % of the variance of the best method's error. Pooled over all
   classes, the median correlation is 0.63 [0.58, 0.68] and R^2 = 0.41 [0.31, 0.51], because the
   methods differ in how they treat mean stress."

## Limits

- The common mode mixes three sources: scatter of the assessed tests, information missing from
  the calibration, and physics that all panel methods lack in the same way. This analysis
  measures their joint size, not their split.
- Class values carry no interval (pre-registered as descriptive); IPm rests on 10 tests.
