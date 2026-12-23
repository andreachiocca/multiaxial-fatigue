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
| `geometry.csv` | specimen type | `specimen_type, description, fe_case, fe_case_axi, notch_radius, opening_angle, kt_axial, kt_torsion, kt_basis, nominal_section, source, status, note` |
| `tests.csv` | test | `test_id, specimen_type, load, R, sigma_a, tau_a, sigma_b_a, sigma_m, tau_m, sigma_b_m, phase_deg, frequency_Hz, N_f, runout, runout_basis, source, note` |
| `curves.csv` (optional) | published fitted curve | `specimen_type, load, R, k, amplitude_A, N_A, T, n_data, source, note` |

Rules:

- `status` is `published`, `derived` or `assumed`. An assumed value (e.g. a Poisson's ratio the
  paper does not give) stays visible as such.
- `summary.csv` must hold `material`, `reference`, `E` and `nu` (MPa and -). Other quantities
  (`sigma_UTS`, `sigma_y`, `K_Ic`, thresholds, fatigue limits) are added when the source prints
  them.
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
  by the source, or inferred (for example a round test-end count), which is then explained in
  the header.
- `curves.csv` holds published curves `N_f = N_A (amplitude_A / amplitude)^k` where the per-test
  values are not printed, so that a calibration can still be traced to a printed number.

```python
from multifat.imp.notched import NOTCHED_DIR, load_notched_dataset

ds = load_notched_dataset(NOTCHED_DIR / "GJS600_Pedranz2023")
sharp = ds.failures("sharp_c")
print(ds.constant("E"), len(sharp), ds.geometry["sharp_c"]["fe_case"])
```

## Datasets

| Dataset | Source | Tests (run-outs) | Loading | FE cases |
| --- | --- | --- | --- | --- |
| `En3B_SusmelTaylor2008` | Susmel & Taylor 2008, FFEMS 31:1047, Tables 1-3 (pp. 1058-1059) | 101 (10) | tension-torsion in and 90° out of phase, torsion; R = -1, 0 | `EN3B08_R020`, `_R125`, `_R400` |
| `En3B_SusmelTaylor2007` | Susmel & Taylor 2007, FFEMS 30:567, Figs. 6-7: points digitised by the ECP authors (github.com/andreachiocca/ecp, relicensed MIT by A. Chiocca, 2026-12-23) and 5 points of `10_En3B.xlsx` | 74 (0) | axial, R = -1, 0.1 | `EN3B07_V`, `_U`, `_H80`, `_H35` |
| `GJS600_Pedranz2023` | Pedranz et al. 2023, IJF 175:107824, Appendix A (pp. 19-24) | 233 (40, inferred) | axial, torsion, tension-torsion (λ = 1, 2; φ = 0, 45, 90°); R = -1, 0.1, 0.5 | `GJS_C`, `_D`, `_E`, `_F`, `_G`, `_I` (`(h)` has none) |
| `AISI316L_Braun2024` | Braun et al. 2024, Mater Des 244:113122, Tables 5-6 (p. 13), wrought | 42 (15) | axial, R = 0 | `BRAUN_U`, `BRAUN_V` |
| `42CrMo4_FABEST_notched` | FABEST database FAB_v20261014 (doi:10.5281/zenodo.23359038), FAB050-FAB056 and the plain curves of the same lots, by `tools/convert_fabest_notched.py` | 169 (21) | axial or torsion, R = -1 | `FAB050_H20`, `FAB051_V05`, `FAB052_V20`, `FAB055_V0375`, `FAB056_V12` |

Known limits of the data, all in the file headers:

- Susmel & Taylor 2008 print no plain or axial sharp-notch tests (only the Table 4 curves, in
  `curves.csv`); Table 1 prints Ktt = 2.0, Table 4 2.1; the out-of-phase R = 0 rows of Table 3
  repeat the in-phase codes (kept with the suffix `@90`).
- Susmel & Taylor 2007 tabulate no test: the values are digitised points, and run-outs are
  missing (see the counts in the header). The three-point-bending series have no data.
- Pedranz et al. 2023 do not mark run-outs: tests at exactly 2, 3 or 5 million cycles are
  flagged by inference; every series agrees with the failures of the Zenodo files of Chiocca
  et al. 2025 (`tests/test_notched_data.py`).
- Braun et al. 2024 print stress ranges (halved here), no static properties (E and nu assumed),
  and a Kt whose basis does not match the FE models (+26 % and +31 %).
- FABEST publishes no Kt; FAB055 has a radius conflict (0.3 on the drawing, 0.375 in the
  database); FAB053 is on the gross section.
- Not transcribed: the plain per-test data of Susmel & Taylor 2007 and 2008 (not printed); the
  WAAM and PBF-LB/M rows of Braun and the HSi grade of Pedranz 2023 (other materials).

The supplied workbooks `10_En3B.xlsx` and `11_GJS600.xlsx` hold notched rows of the same sources
and are not modified; a test checks that each of their rows is a test of the matching dataset.

## Evaluation and homepage figure

`examples/notched_evaluation.py` calibrates and evaluates the notch methods on these datasets
and writes `examples/data/notched/` (predictions, summary, calibration record, skipped series with
their reasons); `examples/plot_notched_tcd.py` draws `docs/images/notched_tcd.png`. See the
docstring of the script for the calibration and the error measures.
