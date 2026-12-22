# Revision analyses R1-R3 of the accuracy-ceiling paper: post hoc protocol

Status: registered 22 December 2026, **post hoc**. It is committed before any number of R1-R3
was computed, but after the primary run (`accuracy-ceiling-protocol.md`), the error budget
(`error-budget-protocol.md`), the sensitivity analyses (`accuracy-ceiling-sensitivity-protocol.md`)
and a hostile review of the manuscript were all known. Changes after the first run are listed
under *Amendments* with their reason.

## Reasons

The review of 22 December 2026 (manuscript "What limits the accuracy of multiaxial fatigue
criteria?") raised two major issues that these analyses address:

- **Issue 4, leakage.** Some criteria were proposed, calibrated or trained on cohort datasets:
  WANG2018 on `Al7075_T651_Wang`; BP (Böhme & Papuga 2024, data-driven) and CAIM (Böhme, Papuga &
  Lange 2026) on the FatLim database, the source of several limit datasets; the reviewer also
  names RFB with 30NCD16, SIH with 34Cr4 and GAM with 982FA. LODO also leaves out a dataset, not
  a material batch (42CrMo4 FABEST tube and bar are the same batch).
- **Issue 7, uncertainty.** The intervals resample tests within datasets and keep the datasets
  fixed, while a class rests on 3-6 datasets.

## What was known before this protocol

- Every per-dataset RMS of every criterion (`examples/data/v15b_cohort/cell_stats_all.csv`), the
  LODO and oracle picks and all class readings of the primary run and of S1-S4, including the
  S2.2 leakage variants for (WANG2018, `Al7075_T651_Wang`) and the `LODO_NO_BP` variant.
- The review's own numbers for these points.

Nothing below is chosen to change or keep a reading. The variants are fixed here, and every one is
reported.

## Inputs

- `examples/data/v15b_cohort/`: cohort manifest and `cell_stats_all.csv` (selection evidence).
- The v15b pipeline run the cohort was frozen from (per-method, per-test errors `Error_load` and
  `FI_load`), read exactly as `examples/accuracy_ceiling.py` reads it.
- `examples/data/accuracy_ceiling/ceiling_tests.csv`: tests, classes, roles and the VM control.
- `examples/data/accuracy_ceiling/ceiling_by_material.csv` and `manifest.json`: floors and the
  batch scale of the error budget.
- `tests/data/papers/*.csv`, `Experimental_Data/PROVENANCE.md`, the workbook Summary sheets and
  `src/multifat/models/references.py`: sources for the leakage table.

The estimators, error metric, LODO rule (lowest mean z on the other datasets, coverage 75 %),
budget ladder (`examples/error_budget.py::budget_levels`, same floors and batch scale), bootstrap
size (2000) and seed (0) are those of the primary run. A variant changes only what is stated.

## R1. Leakage between criteria and datasets

### R1.0 Leakage table

A machine-readable table `examples/data/revision/leakage_table.csv` lists, for each criterion of
the panel, the cohort datasets (life and limit, including `25CrMo4`, which enters the selection
evidence) whose tests the criterion's original paper used to propose, calibrate, train or
validate it. Each row has an evidence level:

- `source`: the dataset's rows are taken from the criterion's paper, as recorded in the
  workbook Summary or `Experimental_Data/PROVENANCE.md`.
- `load_match`: a table of the criterion's paper, transcribed in `tests/data/papers/`, prints at
  least two multiaxial (not pure R = -1 axial or torsion) states of the dataset. A state matches
  when the axial and shear amplitudes and means agree within 1.5 MPa and the phase within
  1.5 deg (the rule of `tools/crosscheck_fatlim.py`, with 1.5 MPa to absorb rounding of
  bending-torsion tables). Only criteria whose original paper is the transcribed paper count;
  comparative papers (e.g. Papadopoulos et al. 1997 for Crossland or Sines) do not.
- `database`: the criterion was developed on a database (FatLim) and at least two multiaxial
  states of the dataset are FatLim items (load match to `tests/data/papers/cizova2021_fatlim.csv`,
  the FatLim validation set of Papuga et al. 2018, same tolerance). The item list of the
  development set itself is not in the repository, so this level is uncertain item by item.
- `uncertain`: a possible overlap that the repository cannot check (same laboratory or authors,
  same material name with other constants, a paper not transcribed). Listed, with the reason.

Unknowns are written as unknown; nothing is guessed. The table is built and committed before the
selection variants below are run.

### R1.1 Variants

For a leaked cell (criterion c, dataset d):

- *scoring*: c is not a LODO candidate when d is held out, and not an oracle candidate on d;
- *selection*: the cell (c, d) is removed from the evidence used to select a method for every
  other held-out dataset.

Variants, each with both mechanisms:

- **R1a** (primary of R1): cells with evidence `source`, `load_match` or `database`.
- **R1a+**: R1a plus the `uncertain` cells.
- **R1b**: BP and CAIM removed from every fatigue-limit selection and oracle (the `LODO_NO_BP` row
  of S2 removed BP only, as a LODO candidate).
- **R1c**: as R1b, also without PI and MMP (the four criteria co-authored by an author of the
  manuscript).

The fatigue-life variants R1b and R1c equal the primary run (the four criteria are not LODO picks
there) and are reported only for the limit datasets.

### R1.2 Reported

- Picks per dataset (LODO and oracle) under each variant.
- By class: RMS of LODO and ORACLE, and LODO - VM with its 95 % interval (stratified test
  bootstrap of the primary run, picks fixed), with the reading rule of the primary protocol.
- Budget shares P, H, R (and B, F) by life class and pooled, with the budget's stratified
  bootstrap. Fatigue-limit datasets have no budget (no floor).
- Whether each class reading of LODO - VM and each largest-share reading changes.

## R2. Grouped LODO

LODO leaves out a group of datasets together; the method for every dataset of the group is
chosen on the datasets outside the group (coverage 75 % of those).

- **R2a, batch** (primary of R2): datasets of the same material batch form one group. From the
  workbook metadata and `Experimental_Data/PROVENANCE.md`: `42CrMo4_FABEST` and
  `42CrMo4_FABEST_bar` are one batch (PBS, same steel and laboratory; the bar workbook takes E,
  nu, Su, Sy and Taum1 from the tube, d119). Every other cohort dataset is its own batch:
  `42CrMo4_Reis` and `42CrMo4_Santus` are separate batches (d055, issue #71); the three Al 7075
  datasets come from three sources (Pedranz/Benedetti bar, Wang tubes, Karolczuk); the three 34Cr4
  datasets are the three charges of Heidenreich, Richter & Zenner 1984 (charge 1 solid bars
  Rm 795, charge 2 solid bars Rm 858, charge 3 tubes Rm 710, d149).
- **R2b, grade** (secondary): datasets of the same nominal material form one group: 42CrMo4
  (FABEST, FABEST_bar, Reis, Santus), Al 7075 (T6, T651_Wang, T651_Karolczuk) and 34Cr4 (34Cr4,
  Zenner1983, FKM105). This is a user who has seen no multiaxial test of the grade.

Reported as R1.2 (picks, LODO - VM by class with interval, budget shares). The oracle does not
change.

## R3. Cluster bootstrap

The primary intervals resample tests within datasets. Here the datasets are resampled:

- **R3a, datasets only** (primary of R3): within each class, the datasets that contribute tests
  to the class are drawn with replacement, and each drawn dataset brings all its tests of the
  class. Statistics: LODO - VM by class (life and limit), and the budget shares P, H, R, B, F by
  life class. For the pooled budget, each class is drawn this way and the draws are pooled, so
  every class keeps its place in the pool.
- **R3b, two-stage**: as R3a, then the tests of each drawn dataset are drawn with replacement.
- Picks are fixed (the selection is not redone inside a draw): the intervals are conditional on
  the picks. With m datasets a class has at most C(2m - 1, m) distinct draws (10 for m = 3), so
  its percentile interval is coarse; m is reported with each row.
- **Sign count**: for each class, the number of datasets on which LODO has a lower RMS than VM,
  out of the datasets of the class.
- R3 is applied to the primary picks and to R1a and R2a.

Same reading rule (95 % interval excludes 0). Number of draws 2000, seed 0.

## Outputs

`examples/data/revision/` with a `manifest.json` (input and output SHA-256, protocol SHA-256,
commit), written by `examples/revision_analyses.py`; the reading in
`docs/research/revision-results.md`.

## Amendments

**A1 (22 December 2026, while building the leakage table, before any selection variant or
budget of R1-R3 was computed).** A first load match of the transcribed tables against every
cohort dataset gave coincidental hits on large life datasets (for example one Karolczuk test at
245/123 MPa against a hard-steel fatigue limit of 245.3/122.6 MPa, or one FABEST test against a
30NCD16 limit), and showed that Carpinteri & Spagnoli (2001) print the Nishihara-Kawamoto hard
steel limits of `982FA` with other values (e.g. 308.0/63.9 against 304.4/63.9 MPa, same
f_-1 = 313.9 and t_-1 = 196.2 MPa). The R1.0 rules are made precise:

- `load_match` counts distinct paper rows within one material group of the paper (its material
  label, or its pair of reference limits when it has no label). For a fatigue-life dataset a hit
  also needs the life printed by the paper to agree within 1 %, or, if the paper prints no life,
  the paper's material label to name the grade of the dataset (e.g. "Al 6082-T6").
- A fifth level, `same_series`, is added and counts as leaked in R1a: the paper names the test
  series of the dataset (or its figures use the same series with the same reference limits and
  phases), but its loads are printed with other values or only in figures, so the numeric rule
  cannot apply. The note gives the evidence.
