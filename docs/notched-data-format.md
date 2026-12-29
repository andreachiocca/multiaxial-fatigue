# Notched-specimen datasets

Notched fatigue tests live in `Experimental_Data/notched/<dataset>/`, one folder per dataset, as
plain-text CSV files. They are kept apart from the plain-specimen workbooks: the workbook importer
(`multifat.imp.schema`, [workbook format](workbook-format.md)) does not read subfolders, so the
plain datasets and their fingerprints (`Experimental_Data/MANIFEST.json`) do not change. The reader
is `multifat.imp.notched.load_notched_dataset`, which validates the files and lists every problem
it finds.

## Files

Each file starts with `#` lines that give the provenance: the reference with its doi, the tables
and pages, how the values were read and every inference. At least one header line cites a doi.

| File | One row per | Columns |
| --- | --- | --- |
| `summary.csv` | material quantity | `quantity, value, unit, source, status` |
| `geometry.csv` | specimen type | `specimen_type, description, fe_case, fe_case_axi, notch_radius, opening_angle, kt_axial, kt_torsion, kt_basis, nominal_section, source, status, note`, then optionally any of `production_route, material, process, weld_zone, build_orientation, post_treatment, surface_state` |
| `tests.csv` | test | `test_id, specimen_type, load, R, sigma_a, tau_a, sigma_b_a, sigma_m, tau_m, sigma_b_m, phase_deg, frequency_Hz, N_f, runout, runout_basis, source, note`, then optionally `ci_site, sqrt_area_um` (initiation site and initiating defect size) and `u_stress_pct, u_log10_N` (1-sigma uncertainty of a digitised point; digitised datasets only), d170 |
| `metadata.json` | dataset | material conditions, specimen types and test conditions with status and source ([material metadata](material-metadata.md), d170) |
| `curves.csv` (optional) | published fitted curve | `specimen_type, load, R, k, amplitude_A, N_A, T, n_data, source, note` |

Rules:

- `status` is `published`, `derived` or `assumed`. An assumed value (e.g. a Poisson's ratio the
  paper does not give) stays visible as such.
- `summary.csv` must hold `material`, `reference`, `E` and `nu` (MPa and -). Other quantities
  (`sigma_UTS`, `sigma_y`, `K_Ic`, thresholds, fatigue limits) are added when the source prints
  them.
- `summary.csv` must hold `production_route`, one of `wrought`, `cast`, `additive`, `welded`, or
  `mixed` for a dataset that holds several (maintainer, 28 December 2026,
  [d165](decision-log.md#d165)). Base material (wrought, cast), additively manufactured material
  and welded material (weld metal, heat-affected zone, welded joint) have different properties
  and failure drivers (defects, residual stresses, process parameters): they are never mixed in a
  calibration or a statistic, and each needs its own calibration. The same name and values are
  used for the plain-specimen workbooks (d166). `material_class` is a different attribute: the
  material family of d147 (steel, cast iron, aluminium alloy, ...), not the production route.
  - `additive` material states `process` (e.g. L-PBF with its parameters), `build_orientation`,
    `post_treatment` (heat treatment, HIP) and `surface_state` (as built, machined, polished).
  - `welded` material states `weld_zone` (`WM` weld metal, `HAZ` heat-affected zone, `joint`
    welded joint) and `process` (welding process, joint, passes); `post_treatment` (e.g. stress
    relief) where the source gives it.
  - A `mixed` dataset gives, on every geometry row, `production_route` and `material` (grade and
    zone, e.g. `S355J2+N HAZ`) and the notes above, in the optional trailing geometry columns.
    A geometry column overrides the summary quantity of the same name for its specimen type.
  - `weld_zone` is for welded rows only and `build_orientation` for additive rows only; the
    reader rejects a route outside the list, a `mixed` dataset with one route, and missing notes.
  - The status says how the route is known: `published` where the source names the product form
    (cold-rolled, cast, L-PBF, MAG-welded), `derived` where it follows from the designation
    (e.g. `42CrMo4 +QT`, a wrought quenched and tempered steel).
- `summary.csv` may hold `calibration_basis`: `plain_and_notched` (default) or `notched_only`,
  with status `decision`, its reason and its sources. `notched_only` means that no plain
  specimen calibrates any method: for EN-GJS-600 the plain specimens fail from defects the notch
  methods do not model; for En8 there are no plain stress-life data (the plain tests are
  strain-controlled and not imported, [d174](decision-log.md#d174)); see the evaluation below.
- `geometry.csv` links each specimen type to its FE case in `tools/fe_notched/cases.csv`
  (`fe_case`, checked by the reader) and to the 2D axisymmetric case (`fe_case_axi`, suffix
  `_AXI`). Plain reference specimens are specimen types without an FE case. `kt_*` are the
  published values on the basis `kt_basis`; `nominal_section` is the section of the nominal
  stresses of the tests.
- `tests.csv`: nominal stress amplitudes and means in MPa for the axial (`sigma`), torsional
  (`tau`) and bending (`sigma_b`) channels, 0 when not applied; `load` names the loaded channels
  (`axial`, `torsion`, `bending`, joined by `+`). Means are written out and must agree with `R`
  on every loaded channel: `mean = amplitude (1 + R)/(1 - R)`. `phase_deg` is the phase of the
  torsional channel relative to the axial one, positive when the torsion leads:
  `tau(t) = tau_m + tau_a sin(w t + phase_deg)`. `N_f` is the number of cycles to failure, or
  to the stop for a run-out (`runout = 1`). `runout_basis` says how the run-out is known: marked
  by the source, or by a rule the source states (explained in the header). A test whose status
  the source leaves open keeps `runout = 0` with a `runout_basis` starting with `unclear`;
  `NotchedDataset.failures` leaves it out unless `include_unclear=True`.
- `curves.csv` holds published curves `N_f = N_A (amplitude_A / amplitude)^k` where the per-test
  values are not printed, so that a calibration can still be traced to a printed number.

```python
from multifat.imp.notched import NOTCHED_DIR, load_notched_dataset

ds = load_notched_dataset(NOTCHED_DIR / "GJS600_Pedranz2023")
sharp = ds.failures("sharp_c")
print(ds.constant("E"), len(sharp), ds.geometry["sharp_c"]["fe_case"])
print(ds.production_route("sharp_c"), ds.material_key("sharp_c"))  # cast, (dataset, route, material)
```

`require_one_material(ds, specimen_types, what)` returns the one `(dataset, production_route,
material)` of the specimen types and raises `MaterialMixError` if they span several, and
`require_one_route_family(routes, what)` does the same for the route families of pooled results,
one per route (`wrought`, `cast`, `additive`, `welded`: wrought and cast base material are never
pooled either, [d169](decision-log.md#d169)): the evaluation calls both before every calibration
and every statistic.

## Datasets

| Dataset | Route | Source | Tests (run-outs) | Loading | FE cases |
| --- | --- | --- | --- | --- | --- |
| `En3B_SusmelTaylor2008` | wrought | Susmel & Taylor 2008, FFEMS 31:1047, Tables 1-3 (pp. 1058-1059) | 101 (10) | tension-torsion in and 90° out of phase, torsion; R = -1, 0 | `EN3B08_R020`, `_R125`, `_R400` |
| `En3B_SusmelTaylor2007` | wrought | Susmel & Taylor 2007, FFEMS 30:567, Figs. 6-7: points digitised by the ECP authors (github.com/andreachiocca/ecp, relicensed MIT by A. Chiocca, 2026-12-23) and 5 points of `10_En3B.xlsx` | 74 (0) | axial, R = -1, 0.1 | `EN3B07_V`, `_U`, `_H80`, `_H35` |
| `GJS600_Pedranz2023` | cast | Pedranz et al. 2023, IJF 175:107824, Appendix A (pp. 19-24) | 233 (40) | axial, torsion, tension-torsion (λ = 1, 2; φ = 0, 45, 90°); R = -1, 0.1, 0.5 | `GJS_C`, `_D`, `_E`, `_F`, `_G`, `_I` (`(h)` has none) |
| `AISI316L_Braun2024` | wrought | Braun et al. 2024, Mater Des 244:113122, Tables 5-6 (p. 13), wrought | 42 (15) | axial, R = 0 | `BRAUN_U`, `BRAUN_V` |
| `42CrMo4_FABEST_notched` | wrought | FABEST database FAB_v20261014 (doi:10.5281/zenodo.23359038), FAB050-FAB056 and the plain curves of the same lots, by `tools/convert_fabest_notched.py` | 169 (21) | axial or torsion, R = -1 | `FAB050_H20`, `FAB051_V05`, `FAB052_V20`, `FAB055_V0375`, `FAB056_V12` |
| `CSN411523_Nesladek2024` | wrought | Nesládek et al. 2024, Mendeley Data doi:10.17632/gsyctsgvpj.2 (CC BY 4.0), `FF2.xlsm` cell values | 66 (7) | axial or torsion, R = -1 (plain hollow, V, U, fillet) | none yet |
| `Steels_Braun2022_weldlike` | mixed: 8 base-metal series wrought, 18 HAZ and WM series welded | Braun et al. 2022, Metals 12:615 (CC BY 4.0), data Zenodo doi:10.5281/zenodo.6020696 (CC BY 4.0) | 340 (43) | axial, R = 0 (series 1-17) or -1 (18-29) | none yet |
| `En8_FaruqSusmel2019` | wrought | Faruq & Susmel 2019, FFEMS 42:1849, Tables 2-4 of the accepted manuscript (CA rows) | 24 (0) | axial, tension-torsion in and 90° out of phase, R = -1 | `EN8_R150`, `_R300`, `_R600` |
| `AM316L_WangWangSusmel2021` | additive (L-PBF) | Wang et al. 2021, IJF 152:106412, Tables 1-4 of the accepted manuscript (CC BY-NC-ND) | 135 (22) | axial, torsion, tension-torsion 0 and 90°; R = -1, 0 | `AM316L_R007`, `_R200`, `_R500` |
| `GJS400_BertoLazzarinTovo2014` | cast | Berto, Lazzarin & Tovo 2014, IJF 67:15, Appendix A (p. 26) | 78 (7) | axial, torsion, tension-torsion (λ = 1, 0.6; φ = 0, 90°); R = -1, 0 | none yet |
| `C40_Atzori2006` | wrought | Atzori et al. 2006, IJF 28:485, Tables 2-4 (pp. 487-489): curves only | 0 | (curves: axial, torsion, tension-torsion λ = 1, φ = 0, 90°; R = -1, 0) | none yet |
| `C40_SusmelTaylor2012` | wrought | Susmel & Taylor 2012, IJF 38:7, Table 1 (p. 14): curves only | 0 | (curves: plain axial R = -1, 0, torsion; sharp notch axial R = -1) | none yet |

Known limits of the data, all in the file headers:

- Susmel & Taylor 2008 print no plain or axial sharp-notch tests (only the Table 4 curves, in
  `curves.csv`); Table 1 prints Ktt = 2.0, Table 4 2.1; the out-of-phase R = 0 rows of Table 3
  repeat the in-phase codes (kept with the suffix `@90`).
- Susmel & Taylor 2007 tabulate no test: the values are digitised points, and run-outs are
  missing (see the counts in the header). Five points come from `10_En3B.xlsx`; they were located
  in Figs. 6a-6b of the paper before being kept. The three-point-bending series have no data.
- Pedranz et al. 2023 do not mark run-outs. Run-outs are the rows terminated at 5 x 10^6
  cycles (the rule of the original article, Benedetti et al. 2022, p. 4) and the 15 rows stopped
  at exactly 2 or 3 million cycles (maintainer decision, 26 December 2026; Benedetti's Fig. 2
  draws several of them as run-outs). The failures then equal the Zenodo files of Chiocca et
  al. 2025 series by series (`tests/test_notched_data.py`).
- Braun et al. 2024 print stress ranges (halved here), no static properties (E and nu assumed),
  and a Kt "determined by finite element simulations" (p. 3) with no basis or reference, which
  the FE models miss by 26 % and 31 %.
- FABEST publishes no Kt; FAB055 is modelled with the database radius 0.375 mm (maintainer
  decision; the drawing prints 0.3); FAB053 is on the gross section.
- Nesládek et al. 2024: the dataset defines no dimensions (only the specimen descriptions and
  "related to net section"); the FatLim parameters `SP_V*` are kept uninterpreted in the geometry
  notes and the radii and Kt are empty until the companion paper (J Constr Steel Res 2024,
  doi:10.1016/j.jcsr.2024.108789) is available. E and nu are assumed. Four run-out specimens were
  re-tested at a higher load (`_1` suffix).
- Braun et al. 2022: the R column of Tables 1-2 is the reverse of the text (p. 7) and of the
  file's local notch ratio; the text is followed (R = 0 for series 1-17, -1 for 18-29). The file
  Kt differs from the Tables for series 1-17 and its basis is not stated; series 14 and 16 have
  ω = 160° in Table 2, 180° in the file. Misalignment gives a local R and secondary bending
  (kept in the notes, no bending channel). Six steel grades and zones in one dataset: never pool
  series. Production route per series (geometry columns, pp. 4-6): series 4, 13-15 and 18-21 are
  base metal from non-welded plates (`wrought`); series 1, 2, 5-8, 10, 11, 16, 17 and 22-29 are
  machined from MAG-welded X-butt joints with the notch in the HAZ or the weld metal (`welded`,
  stress relieved after welding). Five rows without stress or life are left out (listed in the header). E and nu assumed.
- Faruq & Susmel 2019 print forces and torques: the nominal net stresses are derived with
  d_n = 18 mm (Fig. 5a); N_f is a 5 % stiffness drop. The plain tests are strain-controlled and
  the variable-amplitude rows (84) need a load-history reference the format does not have: not
  imported.
- Wang et al. 2021: no Kt printed; re-tests of run-out specimens keep the printed code with
  `@retest`; the variable-amplitude Table 6 and the fitted curves of Table 7 are not imported.
- Berto, Lazzarin & Tovo 2014 (EN-GJS400, not the EN-GJS-600 of Pedranz: no shared test) print no
  Young's modulus (169 GPa assumed, EN-GJS-400 typical value). Table 3 fits only the failures between
  1e4 and 5e6 cycles; refitting the transcribed tests in that window reproduces every printed slope
  and amplitude (`tests/test_notched_data.py`). One torsion life beyond 5e6 cycles (5,055,500) carries
  no run-out mark and stays a failure.
- Atzori et al. 2006 and Susmel & Taylor 2012 (two C40 batches: normalised Su 715 MPa, and Su
  852 MPa) plot their constant-amplitude tests and tabulate only the fitted curves, kept in
  `curves.csv`; the figures are vector drawings and could be digitised (not done). The 124 tests of
  Susmel & Taylor 2012 Tables 2-4 are variable amplitude (block spectra drawn only as exceedance
  plots, random cycle order): transcribed apart in
  `Experimental_Data/sources/SusmelTaylor2012/` and used by no evaluation. Gates & Fatemi
  (2014, notched 2024-T3 tubes with a transverse hole) print their constant-amplitude notched tests
  only in life-prediction plots, and Gates & Fatemi 2018 Part II hold variable-amplitude service-history
  tests (Table 1, in `Experimental_Data/sources/GatesFatemi2018/`): no notched 2024-T3 dataset.
- Pending: Klusák et al. 2025 (S460, S690, S960; Zenodo 17257889), whose sheet headers are
  inconsistent and do not say whether the stress is an amplitude or a maximum.
- The phase sign of the 90° out-of-phase tests of Faruq & Susmel and of Wang et al. is not defined
  by the papers (written +90; a mirror τ → -τ, immaterial for isotropic criteria).
- Nesládek, Braun, Berto 2014 and the two C40 sets have no FE case (`fe_case` empty) and are not
  evaluated. Berto 2014 defines the notch zone fully (Fig. 2: d 20/12, 90°, ρ 0.095 mm; length not
  given); Atzori 2006 (V notch and shouldered shaft) and the three notched bars of Susmel & Taylor
  2012 are fully dimensioned; the Susmel & Taylor plain profiles are not.
- En8 and AM 316L link the FE cases of package v7 (`tools/fe_notched`), run on 28 December 2026
  (`kt_summary_2026-12-28.csv`, `tests/data/notch/en8_*.csv` and `am316l_*.csv`), and are
  evaluation groups since [d174](decision-log.md#d174) (see the evaluation below). The En8 FE
  factors differ from the published analytical ones (R6 axial -7 %, R1.5 and R3 torsion +24 % and
  +11 %), and the 0.07 mm root of AM 316L is resolved only by the axisymmetric model (see
  `tools/fe_notched/README.md`).
- Not transcribed: the plain per-test data of Susmel & Taylor 2007 and 2008 (not printed); the
  WAAM and PBF-LB/M rows of Braun and the HSi grade of Pedranz 2023 (other materials).

The supplied workbooks `10_En3B.xlsx` and `11_GJS600.xlsx` hold notched rows of the same sources
and are not modified; a test checks that each of their rows is a test of the matching dataset.

## Evaluation and homepage figure

`examples/notched_evaluation.py` calibrates the notch methods on these datasets and writes
`examples/data/notched/` (predictions, summary, calibration record, skipped series with their
reasons); `examples/plot_notched_methods.py` draws `docs/images/notched_methods.png` (base material) and
`docs/images/notched_methods_additive.png` (additive). The
calibration rules, all in the script docstring:

- **One material per calibration** ([d165](decision-log.md#d165)). A group calibrates and
  assesses specimen types of one dataset, one `production_route` and one material; the script raises
  `MaterialMixError` before any fit otherwise. In `summary.csv` the cross-group rows pool one
  production route: `all wrought` and `all cast` (always separate rows, maintainer, "Righe
  separate", [d169](decision-log.md#d169)); additive and welded groups get rows `all additive`
  (AM 316L since d174) and `all welded` and figures of their own
  (`docs/images/notched_methods_additive.png`). The two base-material homepage figures show base
  material only, wrought and cast apart. No evaluated group pooled routes, so d165
  changed no output; d169 replaced the former base-material row `all` (wrought and cast pooled) by
  `all wrought` and `all cast`, and the per-group rows are unchanged.

- **Plain curve.** The plain failures of the same dataset. Candidate curves are pooled only if
  an F-test of one common line against separate lines does not reject at 5 %; otherwise the most
  discordant curve is dropped and the test repeated; if the candidates disagree and no pool
  remains, the group is skipped. For FABEST the candidates are every solid plain batch turned at
  VSB and tested axially at R = -1 at CTU, the laboratory of the axial notched curves (one heat
  for the whole database): FAB001, FAB004, FAB014, FAB025-FAB029, FAB035-FAB037 and FAB038.
  The test keeps FAB001, FAB027, FAB029, FAB035-FAB037 and FAB038 (p = 0.06; FAB004, FAB014,
  FAB025, FAB026 and FAB028 dropped): two geometries (hourglass d 4 and d 8) whose curves the
  test cannot tell apart. Ground, hollow and CNC-Invest series are not candidates. With this
  pool the May 2021 notched lot (FAB051, FAB052) is calibrated; the November 2021 lot is not:
  its sharpest notch is weaker than its Kt predicts at long life.
- **notched_only datasets** (EN-GJS-600: the plain specimens fail from shrinkage pores,
  Benedetti et al. 2022 and Pedranz et al. 2023; maintainer decision). The calibrating series:
  TCD and SED, sharp (c) and blunt (f) axial at R = -1 (two-notch crossing of the stress-distance
  curves; equal averaged energy for `R_0`); MWCM + TCD, (c) and (f) axial plus sharp (d) torsion
  (local shear at `L_M/2`); ECP, (c) and (f) axial for SWT, plus (d) torsion for FS and
  Findley, whose constant the axial tests alone do not identify; ECP-CAIM limits from the notched
  reference strengths. The plain series stay in the dataset and enter no statistic.
- **En8 and AM 316L** ([d174](decision-log.md#d174)). En8 is `notched_only` with one axial
  notch (sharp R1.5, 6 failures) and no pure-torsion test; the notched-only calibration needs two
  axial notches (TCD, SED, ECP) and a torsion notch (MWCM + TCD), so every method is reported as
  skipped with that reason and no En8 test enters `all wrought`. AM 316L (additive, row
  `all additive`, never pooled with base material) calibrates TCD, SED and MWCM + TCD on its plain
  axial and torsion R = -1 curves and the sharp R0.07 axial notch, `m` by Eq. 10 from its plain
  axial R = 0 curve; R0.07 uses the axisymmetric fields (bisector beyond 0.1 mm,
  `PROFILE_MIN_DISTANCE`; SED nodes `am316l_axi_sed_nodes.csv`), R2 and R5 the 3D fields. ECP
  needs two axial notch geometries and is skipped on both datasets.
- **Calibration lives.** 1e4 and min(2e6, the longest failure life of each fitted curve), so
  that no Basquin line is extrapolated beyond its failures (FABEST knees and run-outs lie between
  4e5 and 1e7 cycles).
- **TCD** (Point and Line Methods, strategy 2 of Susmel & Taylor 2007); **SED** with `R_0` from
  the equal-energy condition at the second calibration life on the calibration notch and the
  fatigue curve fitted on the design failures; **MWCM + TCD** with the plain axial and torsion
  curves at `N_A` (`m` by Eq. 10 where a plain R = 0 curve exists, else 1). A calibration whose
  critical distance falls below the first profile point, or whose `R_0` cannot be found, is
  reported as skipped (the November 2021 FABEST lot: its sharpest notch is as weak as its Kt
  predicts at long life).
- **ECP** on the 2D axisymmetric models (`tests/data/notch/ecp_axi_elements.csv`, written by
  `tools/fe_notched/extract_axi_elements.py`; level 1, 0.02 mm around the root): the tensors are
  averaged over the circle of radius `r_c` with element areas as weights; the centre follows
  the iterative search of Chiocca et al. (2025). Calibration on the axial R = -1 failures of two
  notch geometries (EN-GJS-600: sharp (c) and blunt (f), the calibration sets of the paper):
  SWT `r_c* = arg min S(r_c)`; FS and Findley (repository extension) `(k*, r_c*) = arg min
  S(k, r_c)` on a grid (r_c 0.04-0.30 mm, k_FS 0-20, k_FI 0-3), with the scatter surface in
  `examples/data/notched/ecp_scatter_surface.csv` and grid edges flagged in
  `calibration.csv`. The authors' calibration polynomials are not used. `Sy` = 363 MPa
  (Pedranz et al. 2023, Table 1). The En3B round bars have no axial notched tests to calibrate
  on, and the flat and FABEST models are 3D only.
- **GJS (i).** The published Kt = 4.46 (Benedetti et al. 2022, Table 2) is kept as published but
  flagged as a probable misprint: the notch stress intensity factor of exactly this geometry
  (Santus, Taylor & Benedetti 2018, IJF 106:208, K_N,UU = 0.3210 at 90 deg) gives Kt,net = 5.45
  at rho = 0.22 mm by the Lazzarin-Filippi blunt relation, and the axisymmetric FE 5.47 (L1/L2
  within 0.2 %). The series is evaluated with the axisymmetric field (MWCM + TCD and ECP; its
  R = 0.1 has no TCD or SED calibration curve).
- **Transverse holes** (FAB050, FAB053) are skipped: a hole in a round bar has no notch bisector,
  and the hot spot on the bore moves with the load type. The general alternative is the focus
  path (the stress along the normal to the surface from the hot spot of each load case, Taylor
  2007), not yet implemented.
- **Braun** stays out: the paper states only that its Kt was "determined by finite element
  simulations" (p. 3), with no basis or reference, and the FE differs by 26-31 %.
- **Errors**: the load-equivalent error `e_L` of the homepage ranking, closed form for the three
  methods, and the life error; design (calibration notch) and assessed tests are kept apart.
