# Value of information: results (goal 4, d163)

These results come from the protocol [`value-of-information-protocol.md`](value-of-information-protocol.md),
including amendment 1, which sets the source of Sig0 and was recorded before the L3 run, and
amendment 2, which fixes the spelling and makes the bootstrap order deterministic, and amendment 3,
which reruns the levels on the d164 fix.
- First run: 22 December 2026, with no re-cuts. Crossland, VHN, PI, PBP, Kakuno and GAM were then
  skipped at L1 on part of the materials by a rounding artefact (see "Methods lost at L1").
- Rerun: 23 December 2026, at a commit with d164 (amendment 3). The numbers below are the rerun;
  first-run values are quoted where they differ. L1 and L3 were rerun with
  `multifat-pipeline --models all`; L2 is the same command on every workbook at the d164 commit,
  taken from the regression snapshot of that commit (d164 changes no production output).
- What changed: only Crossland, VHN, PI, PBP and GAM at L1. Every other output value, the L3
  comparison included, is identical to the first run (the bootstrap is deterministic since
  amendment 2).
- Outputs: `examples/data/value_of_information/` (`manifest.json` pins the protocol, the cohort
  and the commit).
- Check: `uv run python examples/value_of_information.py --check`.

## L1 against L2: what the torsion S-N curve buys

**Scoring set.** 278 assessed tests in 10 life datasets (classes Umean, IP, OP, IPm, OPm), and 44
methods scored at both levels on complete materials. $\Delta = \mathrm{RMS}_{L1} -
\mathrm{RMS}_{L2}$; $\Delta > 0$ means that dropping the torsion curve makes the method worse.

**By the pre-registered rule, the torsion curve does not pay across the panel.**
- The panel median of $\Delta$ is 0.000, with a bootstrap interval of [0.000, 0.000].
- The median hides three distinct groups.

| Group | Methods | $\Delta$ |
|---|---|---|
| **Torsion data pays**: worse without it, 95 % interval above zero | MSWT, FIN, FS, SIH, PDS_FS, PI, Crossland, VHN, MGSE_ZHU, KHALIJ, MCD | +0.007 to +0.088 |
| **Torsion data costs**: better with $\tau_{-1} = \sigma_{-1}/\sqrt{3}$ than with the measured value | CARSPA, MWCM, GAM, NINIC, Papadopoulos, LI, RFB, MMMH, OTT, GOLOS | -0.002 to -0.219 |
| **No effect**: the criterion never reads torsion information | LIU2025, MATSUBARA, MGSE_YU, GSA, EK, MKBM, LIU2021, PDS_SWT, SWT, VSE, SWTD, GSE, SINES, KUJAWSKI2021 | 0 |

The remaining 9 methods have an interval that includes zero (BP, CAIM, COIN, DANGVAN, MATAKE, MMP,
MOREL, PBP, ZHANGYAO).

**What the rerun changed (d164).** Counts: 11 methods worse without torsion data (first run 12),
10 better (10), 23 undecided (22); the panel median is unchanged.

| Method | Materials (first run) | Tests (first run) | $\Delta$ [95 % interval] | First run |
|---|---|---|---|---|
| Crossland | 7 (4) | 201 (158) | +0.042 [0.028, 0.057] | +0.036 [0.019, 0.054] |
| VHN | 7 (4) | 201 (158) | +0.040 [0.020, 0.058] | +0.026 [0.001, 0.049] |
| PI | 7 (4) | 201 (158) | +0.045 [0.024, 0.065] | +0.041 [0.013, 0.066] |
| GAM | 6 (4) | 188 (158) | -0.059 [-0.096, -0.019] | -0.079 [-0.121, -0.032] |
| PBP | 6 (3) | 163 (120) | -0.072 [-0.198, 0.061] | +0.060 [0.039, 0.084] |

Crossland, VHN, PI and GAM keep their group. PBP leaves "torsion data pays": with the three added
materials its L2 error grows (RMS at L2 0.266 on 6 materials, 0.116 on the first 3) and its
$\Delta$ becomes undecided. The first-run PBP result rested on half its materials. Kakuno is not
scored on these life datasets at either level.

Two observations matter beyond the median:

1. **For a third of the criteria the measured torsion strength makes multiaxial predictions
   worse.**
   - Their constants follow from the ratio $\tau_{-1}/\sigma_{-1}$.
   - Where the measured ratio is far from $1/\sqrt{3}$, the criterion extrapolates it into a
     mean-stress or out-of-phase sensitivity that the multiaxial tests do not show. Examples: Kim
     1.21, Santus 0.80, Ti6Al4V 0.82, the FABEST bar with its torsion value borrowed from the
     tube (0.89).
   - The information is real, but the model that consumes it is wrong about how it transfers.
2. **The criteria that gain most from the torsion curve are those calibrated on it** (MSWT, FIN,
   FS, PDS_FS: +0.05 to +0.09). Their constants are fitted on the torsion tests. Without them the
   calibration has no second loading mode and falls back to defaults or to bounds.

**Methods lost at L1.** 32 material-method cells (first run 46) cannot run without torsion data:
- methods designed or fitted on torsion: MWHS and WANG2018 (8 materials each), WANG2022 (3; its
  master curve is fitted on pure-torsion R = -1 tests);
- native torsion S-N laws: LIUMAHADEVAN (5), MDC (3), MMCCM (2);
- RFB (2): its source validity range $0.577 < \tau_{-1}/\sigma_{-1} < 0.866$ is open, so
  $1/\sqrt{3}$ is out of scope;
- ZHANGYAO (1, 42CrMo4_FABEST_bar): its L1 master curve is not identifiable (slope not distinct
  from zero).

In the first run, 14 further cells were lost: Crossland, VHN, PI and PBP (3 materials each) and
GAM (2). There the ratio $1/\sqrt{3}$ landed one rounding error below their bound
$\tau_{-1}/\sigma_{-1} \ge 1/\sqrt{3}$, although the hydrostatic weight is then zero, not
negative. d164 fixed this implementation artefact (GAM runs with its hard-metal-range warning,
since its source range is open at $\sqrt{3}$), and the rerun scores those cells.

**Per material.** The material medians of $\Delta$ are -0.015 (AISI316L, one method) to 0.017
(42CrMo4_Reis, where Crossland, VHN, PI, PBP and GAM now run; first run 0.005, FABEST),
because most methods are unaffected. The registered link to the ratio gap $|\ln(\tau_{-1}/(\sigma_{-1}/\sqrt{3}))|$
(0.0002 for Susmel, 0.74 for Kim) shows no trend at the median. The effect is
criterion-specific, not material-specific.

## L3 against L2: what an R = 0 series buys (42CrMo4_FABEST_bar)

**Setup.** Sig0 is 763.8 MPa, twice the authors' `SN_FL` of FAB111. The scoring set is the 28
mean-stress tests at R = 0.3, -2 and -5.

**Results.** 37 methods were scored:
- 32 do not read Sig0 and are unchanged.
- The five that read it all get worse with the measured value than with their estimate from Su
  (Böhme et al. 2026 Eq. 1). BP and CAIM worsen by +0.040 [0.004, 0.070], from 0.081 to 0.121.
  MMMH and OTT worsen by +0.028, and MMP by +0.014; these three intervals include zero.

The measured R = 0 strength implies a mean-stress sensitivity of only $\sigma_{-1}/\sigma_{a,R=0} - 1
= 412.3/381.9 - 1 = 0.08$, below the estimate from Su. Both strengths are Basquin extrapolations to $10^6$ cycles below the
run-out levels of their series (`Experimental_Data/PROVENANCE.md`). One R = 0 series, read
through an extrapolated strength, does not pay on this dataset. This is a single case, not a
rule.

## Strength normalisation across batches (quoted, no new run)

`docs/batch-comparison.md` reports two results for 42CrMo4:
- Dividing the axial strengths by Su reduces the batch part of the scatter from about 0.13 to
  0.05 in ln S. A static tensile test, the cheapest item in the list, removes most of the
  batch-to-batch difference in axial strength.
- In torsion the same normalisation increases the spread, because the torsion strengths of the
  three batches do not follow Su.

## What the three comparisons say together

- **The value of a characterisation test is a property of the criterion that consumes it.** It
  is not a property of the test alone:
  - the same torsion curve gains up to 0.09 for one criterion and costs up to 0.22 for another;
  - for 14 criteria it is invisible.
- **Information enters through a transfer model**, such as a strength ratio becoming a
  mean-stress sensitivity, or an R = 0 strength becoming a Haigh line. Where that model is wrong
  or the strength is extrapolated, more data makes the prediction worse. The ceiling found in
  goal 3 is therefore not only missing information but also information used through the wrong
  transfer.
- **The cheapest item, Su, removes most of the axial batch effect.** No multiaxial or
  mean-stress test showed a comparable, criterion-independent gain on these data.

## Limits

- L1 changes two things together: the torsion tests leave the calibration, and $\tau_{-1}$ is
  replaced by $\sigma_{-1}/\sqrt{3}$. The protocol does not separate the two effects.
- Pure-torsion tests cannot be scored at L1, so the classes where torsion information should
  matter most (T, Tmean) are absent from the comparison.
- L3 rests on one dataset, one series and the authors' extrapolated strengths.
- L2 is taken from the regression snapshot of the d164 commit, not from a separate run; it is
  the same pipeline command, and the identical L3 comparison confirms it matches the first run's
  L2.
- PBP's L1 result changed sign between the runs when its material set doubled; with 6 materials
  and an interval from -0.20 to +0.06 it should not be read as either a gain or a cost.
