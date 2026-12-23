# Value of information: what one more characterisation test buys (pre-registered, d163, goal 4)

Status: registered 22 December 2026, before any result of `examples/value_of_information.py` was
computed. Changes after the first run are listed under *Amendments* with their reason.

## Question

The accuracy-ceiling benchmark ([results](accuracy-ceiling-results.md)) found residual errors that
selecting among more criteria cannot remove. How much accuracy does one more characterisation
item buy? Three comparisons answer this with the data at hand:

1. **L1 against L2, the value of a torsion S-N curve.**
   - L2 is the production level: an axial and a torsion S-N curve at R = -1.
   - L1 removes every torsion test and estimates $\tau_{-1} = \sigma_{-1}/\sqrt{3}$.
2. **L3 against L2, the value of an R = 0 series.** This is a case study on 42CrMo4_FABEST_bar,
   the only life dataset with an axial R = 0 series.
3. **Strength normalisation across batches.** No new run: the result of
   `docs/batch-comparison.md` is quoted. It shows that dividing the 42CrMo4 axial strengths by Su
   reduces the batch scatter from about 0.13 to 0.05 in ln S, and that torsion strengths do not
   follow Su.

## Levels, built as workbook copies (methods unchanged)

Each copy starts from the supplied workbook with its overlay applied, in memory. It is written
under the output directory with the suffix `_L1` or `_L3`, so that no overlay or design basis
matches it a second time.

- **L2 (production):** the v15b pipeline run as committed. Nothing is rebuilt.
- **L1, applied to the 11 ranked life datasets:**
  - **Tests removed.** Every pure-torsion test leaves the copy: zero axial amplitude and a
    non-zero shear amplitude, at any mean. The Tmean tests must leave as well. Otherwise the
    calibration's any-R fall-back (`cli/calibrate.py`) would calibrate on them in place of the
    missing R = -1 torsion tests.
  - **Summary changes.** `Torsional fatigue limit` is set to $\sigma_{-1}/\sqrt{3}$, the von
    Mises ratio. The torsion S-N constants (`tau_f`, `b0`, `gamma_f`, `c0`) are cleared where
    present.
  - **Methods that cannot run.** A method that needs torsion data is skipped by the pipeline and
    counted as such: a calibrated plane constant, a torsion design set, or fitted torsion S-N
    constants.
- **L3, applied to 42CrMo4_FABEST_bar only:**
  - **Tests removed.** The R = 0 series FAB111 (10 failures, 3 run-outs) leaves the copy.
  - **Summary change.** `Sig0` is set to the maximum stress of the R = 0 cycle at the dataset's
    reference life of $10^6$ cycles: $2\,\sigma_{a,fit}(10^6)$. Here $\sigma_{a,fit}$ is the power
    law of `eval.fitting.fit_power_law_with_survival_std` on the FAB111 failures.
  - **Methods affected.** Only methods that read `Sig0` change. Without it they estimate the
    value from Su (Böhme et al. 2026 Eq. 1) or skip.

Both levels run `multifat-pipeline <copies> --models all`, with the same settings as the v15b run.

## Scoring set

The scoring set is the v15b pinned shared assessed observation ids of each material, restricted
to the classes of the accuracy-ceiling protocol.
- **L1 against L2:** Umean, IP, OP, IPm and OPm. Pure torsion is absent at L1 by construction.
- **L3 against L2:** the FABEST_bar Umean tests that are not FAB111.

A method enters a comparison on a material only when it scores every test of the set at both
levels. Observation ids do not depend on the file, so they match across the copies.

## Statistics and outputs

- **Statistics.**
  - For each method: pooled RMS of $e_L$ at both levels, and $\Delta = \mathrm{RMS}_{L1} -
    \mathrm{RMS}_{L2}$ (or $L3 - L2$).
  - Percentile bootstrap: 2000 draws, seed 0, tests resampled within each material.
  - Panel summary: the median $\Delta$ over methods, with its bootstrap interval. The interval is
    built by resampling tests and recomputing every method's $\Delta$.
  - The number of methods with an interval above zero, below zero, or including zero.
  - The number of methods lost at the lower level.
- **Descriptive link (no test):** per material, $|\ln(\tau_{-1}/(\sigma_{-1}/\sqrt{3}))|$
  against the material's median $\Delta$. This asks whether the value of the torsion test grows
  with how far the material is from the von Mises ratio.
- **Outputs.**
  - `examples/data/value_of_information/`: `voi_methods.csv`, `voi_summary.csv`,
    `voi_materials.csv`, and `manifest.json` (protocol hash, cohort, commit, input hashes).
  - `tests/test_value_of_information.py`: unit checks of the copy builder, plus the committed
    outputs against their manifest.

## Interpretation fixed in advance

- **The torsion curve "pays"** if the panel median $\Delta_{L1-L2}$ has an interval above zero.
  It "does not pay" if the interval includes zero. The size of $\Delta$ is read against the life
  equivalent ($k = 9.7$) and the floor (0.043).
- **Lost methods are a cost of L1.** They are not dropped silently: they are the criteria that
  cannot be used without the torsion test.
- **The R = 0 series** is read the same way. It is a single dataset, so the conclusion is a case,
  not a rule.

## Amendments

1. **22 December 2026, before any L3 result was computed: source of Sig0.**
   - **Why the registered rule fails.**
     - The registered rule, a power law on the FAB111 failures, includes FAB111_2: amplitude
       600 MPa and maximum stress 1200 MPa > Su, failing after 19 cycles, a quasi-static failure
       (`Experimental_Data/PROVENANCE.md`).
     - Without FAB111_2 the failures span 0.66 decades of life. That is below the 1-decade
       identifiability rule of the repository's curve fits (`eval/fitting.py`, #74).
     - With FAB111_2 the fit gives an R = 0 amplitude of 447 MPa at 1e6 cycles, above the
       R = -1 strength of 412 MPa, which is physically implausible.
   - **What replaces it.** Sig0 is twice the authors' Basquin strength of FAB111 at 1e6 cycles,
     `SN_FL` = 381.9 MPa in the FABEST record FAB_v20261014 (9 failures, FAB111_2 excluded by the
     authors): Sig0 = 763.8 MPa. This is the same rule that gives Sigm1 = 412.3 MPa from `SN_FL`
     of FAB110 (d119).
2. **22 December 2026, after the run: editorial and reproducibility.**
   - **Spelling.** The author's name is spelled "Böhme", following the repository's spelling rule
     for hand-written documentation.
   - **Bootstrap order.** The order of the resampled tests depended on Python's hash seed: the
     observation ids were iterated as a set. They are now sorted, so a rerun gives identical files.
   - **Effect.** Re-scoring left every point estimate and every method's classification unchanged.
     The interval bounds moved by up to 0.005; for example, the L3 interval of BP and CAIM is now
     [0.004, 0.070].
3. **22 December 2026, after the first run, before any rerun result was computed: L1 rerun on
   the d164 fix.**
   - **Why.** In the first run, Crossland, VHN, PI, PBP, Kakuno and GAM were skipped at L1 on
     about half of the materials: $\tau_{-1} = \sigma_{-1}/\sqrt{3}$ computed in floating point
     fell one rounding error below their bound $t_{-1}/f_{-1} \ge 1/\sqrt{3}$, where the
     hydrostatic weight is zero, not negative. This was an implementation artefact, not a
     property of the level. d164 compares the bound with a relative tolerance of $10^{-12}$; RFB
     keeps its strict source interval.
   - **What changes.** Nothing in the protocol: same copies (the rebuilt `build_log.json` is
     identical), cohort, scoring sets, metrics, bootstrap and decision rule. L1, L2 and L3 are
     run again at a commit that contains d164, and the outputs replace those of the first run.
     The first-run numbers stay in the Git history and are quoted next to the rerun in the
     results.
   - **Expected effect.** Only the six methods above can change; d164 changes no production
     output (regression snapshot), so L2 and L3 are expected to be identical to the first run.
