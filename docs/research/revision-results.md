# Revision analyses R1-R3: results

Post hoc analyses for the review of 22 December 2026 (issues 4 and 7), run once under
[revision-protocol.md](revision-protocol.md) (registered before the run, amendment A1 before any
selection variant). Script `examples/revision_analyses.py`, outputs in
`examples/data/revision/` with `manifest.json`. Differences are RMS(LODO) - RMS(VM) in ln load;
"lower" means the 95 % interval is below zero. The torsion class T (a calibration residual) is
left out.

## R1. Leakage

**Leakage table** (`leakage_table.csv`, 41 rows). What the repository can verify:

| Evidence | Criterion: datasets |
|---|---|
| source | WANG2018: Al7075_T651_Wang; RFB: 30NCD16 (rows 17-28 are Table 3 of the RFB paper, 22 states match); SIH: 34Cr4, 34Cr4_FKM105 (SIH development reports of Heidenreich, Richter & Zenner) |
| load match | GAM, VHN, ZHANGYAO: 982FA, 34Cr4, 30NCD16 (9-14 states each); NINIC: 982FA; NINIC and WANG2022: Al6082_T6_Susmel (2 tests each, same loads and lives) |
| same series | CARSPA: 982FA (Nishihara-Kawamoto hard steel, other printed values); LIUMAHADEVAN: 982FA, 34Cr4, 30NCD16 (figures only) |
| database (FatLim) | BP and CAIM: 25CrMo4, 30NCD16, 34Cr4, 34Cr4_FKM105, S65A (7-12 FatLim items each) |
| uncertain | PI on the five FatLim datasets; PAPADOPOULOS on 982FA, 34Cr4, 30NCD16; SIH on 34Cr4_Zenner1983; BP and CAIM on 982FA |

Unknowns. The item list of the BP and CAIM development sets is not in the repository: their
"database" rows say only that the dataset's states are FatLim items. Criteria whose papers are not
transcribed were not checked (a missing row is not a proof of no overlap). Six of the eight
limit datasets carry at least one leaked criterion; on the life side only Al7075_T651_Wang
and Al6082_T6_Susmel do.

**Picks.** R1a removes the leaked cells as evidence and as candidates. Life: Ti6Al4V_Berto moves
from WANG2018 to PI, and Al7075_T651_Wang from WANG2018 to MSWT. Limit: BP drops out everywhere,
because without its FatLim datasets it is scored on too few datasets (coverage rule); RFB is then
picked on seven datasets and PAPADOPOULOS on 30NCD16. Without BP and CAIM (R1b), RFB is picked on
every limit dataset.

**LODO - VM by class** [95 % interval, tests resampled within datasets]:

| Data | Class | Primary | R1a (no leaked cells) | R1b (no BP, CAIM) |
|---|---|---|---|---|
| life | IP | +0.012 [-0.005, +0.028] | +0.012 [-0.005, +0.028] | as primary |
| life | OP | -0.027 [-0.049, -0.007] | -0.027 [-0.047, -0.007] | as primary |
| life | Umean | +0.007 [-0.039, +0.052] | +0.007 [-0.040, +0.054] | as primary |
| life | Tmean | -0.094 [-0.130, -0.056] | **+0.031 [+0.015, +0.045]** | as primary |
| life | IPm | -0.212 [-0.222, -0.201] | -0.210 [-0.218, -0.200] | as primary |
| life | OPm | -0.156 [-0.176, -0.133] | -0.151 [-0.166, -0.134] | as primary |
| limit | IP | -0.021 [-0.034, -0.011] | -0.023 [-0.041, -0.013] | -0.021 [-0.034, -0.011] |
| limit | IPm | -0.052 [-0.101, +0.000] | -0.058 [-0.102, -0.008] | -0.060 [-0.109, -0.010] |
| limit | OP | +0.001 [-0.020, +0.022] | -0.005 [-0.024, +0.014] | -0.008 [-0.027, +0.011] |
| limit | OPm | -0.042 [-0.061, -0.023] | -0.037 [-0.051, -0.022] | -0.046 [-0.068, -0.025] |
| limit | Tmean | -0.068 [-0.107, -0.027] | **-0.019 [-0.080, +0.042]** | **-0.015 [-0.073, +0.046]** |
| limit | Umean | -0.228 [-0.270, -0.181] | -0.245 [-0.300, -0.186] | -0.247 [-0.301, -0.187] |

R1a+ (also the uncertain cells) and R1c (also without PI and MMP) give the same readings as R1a
and R1b. Limit IPm sits on the boundary: its reading changes with the bootstrap draws alone
(this run gives -0.052 [-0.101, -0.000] for the primary picks).

**Budget** (life, shares of the control MSE, test-level intervals):

| Set | Primary P / H / R | R1a P / H / R |
|---|---|---|
| pooled | 0.33 [0.19, 0.47] / 0.52 [0.39, 0.66] / 0.02 | **0.10 [-0.05, 0.25] / 0.75 [0.60, 0.90]** / 0.02 |
| Tmean | 0.60 / 0.28 / 0.03 | -0.26 / 1.09 / 0.07 |
| IPm | 0.90 / 0.03 / 0.00 | 0.90 / 0.08 / -0.05 |
| OPm | 0.86 / 0.04 / -0.00 | 0.84 / 0.08 / -0.02 |

IP, OP and Umean are unchanged. The largest pooled share becomes H alone (primary: H and P).

Reading. The gain on Tmean, life and limit, rests on leaked picks (WANG2018 on Ti6Al4V_Berto;
BP on 34Cr4 and 34Cr4_FKM105) and does not hold. All other class readings hold. The pooled
physics share P is mostly the Tmean gain: without leakage it falls from one third to one tenth.

## R2. Grouped LODO

- **R2a, batch** (FABEST tube and bar left out together): no pick changes, so every number equals
  the primary run.
- **R2b, grade** (all 42CrMo4, all Al 7075, all 34Cr4 left out together): the four 42CrMo4
  datasets pick FIN; the Al 7075 and 34Cr4 picks do not change. Life Tmean -0.070
  [-0.107, -0.028], IP +0.013 [-0.003, +0.029], OP -0.027 [-0.045, -0.010]; other classes as the
  primary. Pooled budget P 0.30, H 0.56.

Reading. Leaving out the batch or the grade changes no class reading.

## R3. Datasets resampled

LODO - VM with the datasets resampled within each class (R3a), or datasets then tests (R3b);
picks fixed; m is the number of datasets:

| Data | Class | m | Tests (primary) | R3a datasets | R3b two-stage | LODO better on |
|---|---|---|---|---|---|---|
| life | IP | 6 | [-0.005, +0.028] | [-0.029, +0.057] | [-0.036, +0.064] | 3 of 6 |
| life | OP | 5 | [-0.049, -0.007] | [-0.047, -0.001] | [-0.054, +0.008] | 3 of 5 |
| life | Umean | 5 | [-0.039, +0.052] | [-0.267, +0.169] | [-0.272, +0.195] | 3 of 5 |
| life | Tmean | 5 | [-0.130, -0.056] | [-0.157, +0.046] | [-0.165, +0.059] | 3 of 5 |
| life | IPm | 3 | [-0.222, -0.201] | [-0.252, +0.068] | [-0.253, +0.068] | 2 of 3 |
| life | OPm | 3 | [-0.176, -0.133] | [-0.262, +0.029] | [-0.259, +0.024] | 2 of 3 |
| limit | IP | 4 | [-0.034, -0.011] | [-0.033, +0.009] | [-0.039, +0.012] | 2 of 4 |
| limit | IPm | 3 | [-0.101, +0.000] | [-0.081, -0.010] | [-0.104, +0.006] | 3 of 3 |
| limit | OP | 4 | [-0.020, +0.022] | [-0.038, +0.083] | [-0.040, +0.084] | 2 of 4 |
| limit | OPm | 4 | [-0.061, -0.023] | [-0.073, -0.010] | [-0.079, -0.008] | 4 of 4 |
| limit | Tmean | 3 | [-0.107, -0.027] | [-0.124, -0.033] | [-0.124, -0.020] | 3 of 3 |
| limit | Umean | 5 | [-0.270, -0.181] | [-0.302, -0.155] | [-0.317, -0.145] | 5 of 5 |

On IPm and OPm (life) the one dataset where LODO is worse is Al6082_T6_Susmel. With 3 datasets a
class has only 10 distinct dataset draws, so these intervals are coarse.

Budget with datasets resampled (pooled, primary picks): P [-0.31, 0.70], H [0.16, 1.14]; the
largest share is still H and P together. By class the shares are unstable when m = 3 (IPm P
ranges down to -73): a draw made only of Susmel tests has a very small control error, and the
share divides by it.

Reading. With the datasets as the unit, the life gains of LODO over von Mises are not resolved,
except OP when only the datasets are resampled, and OP loses it in the two-stage draw. The limit
gains on Umean, OPm and Tmean hold. The class statements of the paper are statements about 3-6
datasets and must be read as such.

## Do the paper's readings hold?

- **Hold:** life IP and Umean (no better than the control); life IPm and OPm, limit Umean and OPm
  (better than the control) under leakage removal and grouping; limit Umean and OPm also with
  datasets resampled.
- **Do not hold:** the Tmean gain (life and limit) after leakage removal; the pooled split "one
  third physics, one half hindsight" (P 0.10, H 0.75 without leakage; wide with datasets
  resampled).
- **Weaker than stated:** life OP, IPm and OPm gains rest on 3-5 datasets and are not resolved
  when the datasets are resampled; limit IPm is on the boundary.
