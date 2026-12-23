# FABEST database: inventory of the information per test, per series and per batch

Status: written 22 December 2026, before any model of
[`fabest-info-protocol.md`](fabest-info-protocol.md) was fitted. Counts come from
`examples/fabest_info.py --inventory` (table `examples/data/fabest_info/inventory_series.csv`).

## Source and versions

- File read: the public participant workbook of the FABEST benchmark, 42CrMo4 +QT,
  doi:10.5281/zenodo.23359038 (CC BY 4.0). Read with openpyxl in read-only, values-only mode;
  macros are never executed.
- The library holds `FAB_v20261014.xlsm` (`Experimental_Data/sources/FABEST/`, SHA-256
  `720f637f…`). The PI supplied `FAB_v20261023.xlsm` (SHA-256 `3c5c21e0…`), not committed.
- What changed in v20261023 (sheet *Versions*, checked cell by cell on a dump of all sheets):
  - `csv` sheet, cells AP192:AQ202: the D1 values of FAB074 and FAB075 now give the axial lead
    value; before, they gave the torsion channel. The curve sheets were already right.
  - Curve sheets FAB074 and FAB075: the axial and shear amplitudes are given with more digits
    (for example 565.7 → 565.66 MPa, 530.4 → 530.33 MPa). The largest relative change is below
    0.03 %, that is below 3·10⁻⁴ in ln stress.
  - Every other sheet is identical.
- Consequence: the library workbooks 16 and 19 (built from v20261014 curve sheets) are not
  affected in any reported digit of this study. The analysis reads v20261014 by default, so it
  can be reproduced from the repository; the manifest records a check run on v20261023.
- No blind or participant-prediction content was found (search for "blind", "predict",
  "participant", "competition": only the *Versions* note on the competition release). Withheld
  benchmark series, if any, are not in this file.

## Sheets (74)

| Sheet | Content | Resolution |
|---|---|---|
| READ ME, Data_dictionary, Nomenclature, Versions | description, FinLiv field codes (Papuga & Lutovinov 2014), symbols, change log | – |
| Master Index | one row per curve: manufacturer, sponsor, date made, final surface operation, drawing, position in the bar, specimen type, minimum/inner diameter, critical length, lab, load case, control, machine, experimenter, R, number of points, flags for roughness, hardness, residual stress, process data | per series |
| csv | FinLiv curve columns: specimen code and dimensions SP_V1–SP_V6, orientation (all L), net section, treatments TREAT_S1/S2 with comments, frequency, END criterion, point marks and values | per series (points also per test) |
| SumUP | authors' regressions per curve: Basquin, Kohout-Věchet and log-lin fits, strengths at 10³–10⁸ cycles | per series (derived, not raw) |
| Certificate | an image only (no cell values) | per batch |
| Tensile test | 4 PBS tensile tests: ReH, ReL, Rm, Agt, E, ν | per batch |
| CrossSec_Hardness | HV10 maps of the 35 mm bar (4 sections, CTU); HV10 within the gauge diameter for 7 series | per batch, per series |
| Production | turning parameters of the outer surface (speed, feed, nose radius, cut depths, coolant, insert, machine) for 15 curve groups; bore tools; process sequence | per series group |
| Roughness | Ra, Rz, RSm per specimen and location, cut-off 0.25 or 0.8 mm, 6 institutions | per specimen (subset of tests) |
| Residual stress | XRD (sin²ψ), axial and tangential stress, often after the fatigue test, by position and depth | per specimen (subset), or shared |
| FAB001–FAB114 (60 sheets) | test points: amplitude, mean, frequency, phase of 1 or 2 channels, cycles to END and to break, status, comment; regression curves | per test |
| FAB501 | strain-life test (8 points) and Coffin–Manson/Ramberg–Osgood constants | per batch |

## Test series

All tests are stress controlled, constant amplitude, one batch of 42CrMo4 +QT (35 mm bar).
Status "finished" is a failure (break, or END = 5 % frequency drop at CTU and UNIOVI);
"interrupted" is a run-out.

| Family | Load case | Series | Tests | Failures | Run-outs |
|---|---|---|---|---|---|
| unnotched | axial | 38 | 399 | 343 | 56 |
| unnotched | torsion | 3 (FAB017, FAB062, FAB072) | 33 | 28 | 5 |
| unnotched | tension–torsion | 4 (FAB064, FAB065, FAB074, FAB075) | 43 | 39 | 4 |
| notched (holes, V-notches) | axial | 5 (FAB050–052, 055, 056) | 64 | 50 | 14 |
| notched | torsion | 2 (FAB053, FAB054) | 18 | 16 | 2 |
| fretting | axial | 8 (FAB101–108) | 105 | 91 | 14 |
| **total** | | **60** | **662** | **567** | **95** |

Unnotched axial series by stress ratio: R = −1 (29), −5, −3, −2, 0, 0.3 (one each), 0.1 (4).
By lab: CTU 22, PBS 7, UNIOVI 4, PSI 3, TUO 2. By final surface operation (Master Index):
turned 32, ground 4, polished 2. Specimen types: solid hourglass, solid dog-bone, hollow
hourglass, hollow dog-bone; minimum diameter 4, 6, 8, 8.1, 12 and 19.7 mm. Frequency 10 to
164 Hz across series; within a series it is constant except at PBS (5–39 Hz, per test).

The library uses 10 of these series: workbook 16 (PBS hollow tubes FAB060, 062, 064, 065, 070,
072, 074, 075) and workbook 19 (PBS solid bars FAB110–114).

## Extra information and its resolution

Coverage counts are for the 38 unnotched axial series (343 failures) unless stated.

| Item | Unit | Resolution | Coverage | Variation usable for learning? |
|---|---|---|---|---|
| Tensile ReL, Rm, E, ν | MPa, – | per batch (4 tests) | all | no: one value for all tests |
| Strain-life constants (FAB501) | MPa, – | per batch | all | no |
| Bar hardness map | HV10 | per batch | all | no |
| Gauge hardness | HV10 | per series | 7 series (FAB001–004, 014 CTU; FAB021, 022 TUO) | barely: CTU 331–340 HV; TUO 374–423 HV is another lab and method of averaging |
| Specimen geometry (type, d_min, hollow, critical length) | mm | per series | all | yes, 6 geometries |
| Position in the bar (centre or R = 10–11 mm) | – | per series | all | yes, 6 off-centre axial series (FAB021, PSI FAB045–047, PBS FAB060, FAB070); all PBS tubes are off-centre |
| Final surface operation | turned/ground/polished | per series | all | yes (32/4/2) |
| Turning parameters | m/min, mm/rev, mm | per series group | 15 axial series + 8 PBS tube series | partly; many fields constant |
| Treatment codes in `csv` | FinLiv ids | per series | all | conflicts with the Master Index (below) |
| Roughness Ra, Rz, RSm | µm (sheet header says mm) | per specimen | 35 series; 139 of 343 failures link to their own specimen (100 of them in the PSI, UNIOVI and PBS bar series) | yes, between series; within series for PSI, UNIOVI, PBS bars |
| Surface residual stress, axial and tangential | MPa (± XRD uncertainty) | per specimen; shared for FAB110–114 | 35 series (5 share one measurement); 78 failures link to their own specimen (28 UNIOVI, the rest 1–2 per CTU, TUO or PSI series) | yes, between series; within series only at UNIOVI |
| Test frequency | Hz | per series; per test at PBS | all | yes |
| Lab, machine, experimenter, END criterion | – | per series | all | yes, but confounded with each other |
| Self-heating temperature | °C | per test (comment) | 8 tests of FAB081/082 | no (too few) |
| Crack location, failure mode | text | per test (comment) | CTU series mainly | used only to exclude non-gauge failures |
| Microstructure, inclusions, chemical analysis | – | – | not in the cell data (Certificate is an image) | no |
| Environment | – | – | not reported (ENV = 0, "not set") | no |

The PBS tube series that carry all torsion and multiaxial tests (FAB060–075) have **no**
roughness, residual stress or hardness measurement. They share their turning set-up with
measured series: set-up 37 for FAB06X with FAB037 and FAB047; set-up 35 for FAB07X with FAB035,
FAB038 and FAB045 (Production sheet and C_COMMENT). These are the only links from the
multiaxial tests to surface measurements, and they are proxies.

## Inconsistencies and caveats found

1. Surface finish: the Master Index gives FAB001, 004, 006, 008, 010 as turned and FAB021/022
   as polished, while the `csv` sheet codes grinding (TREAT_S2 = 18, "manual grinding to below
   Ra = 0.8") for FAB001–FAB010 and FAB021/022.
2. Roughness of FAB017 repeats the values of FAB001 specimen 10 and FAB010 (0.414/3.356/100.56
   µm, 0.552/4.517/62.249 µm): probably a copy error.
3. Roughness unit label "[mm]": values are in µm. Cut-off lengths differ (0.25 or 0.8 mm), and
   PSI values (Ra ≈ 1–2.4 µm) are about twice the CTU values of the same turning set-up.
4. Residual stresses were often measured after the fatigue test, on selected specimens and at
   various positions; values range from −578 to +690 MPa (UNIOVI FAB092/093 tensile, +318 to
   +690 MPa).
5. Failure definition: END = 5 % frequency drop (CTU, UNIOVI; many "no crack" comments) or
   complete break (PBS, TUO, VŠB). Lives are not strictly comparable across labs.
6. Data-owner flags: FAB022_C5 and C5B are marked "Excluded" (hardness suggests a mixed-up
   specimen); FAB111_2 is a "mistake" (N = 19); several CTU failures are in the thread; FAB075
   A35-40 failed at the grip; FAB110 retests (B, C) follow "too low stress increase"; three
   FAB114 points carry "buckling?".

## What this means for learning

- Items with one value per batch (tensile data, strain-life constants, bar hardness,
  certificate) cannot change any prediction made inside this database. Their value cannot be
  learned from these data; this is a result, not a gap of the method.
- Between-series items (geometry, finish, position, roughness, residual stress, lab,
  frequency) vary over at most 38 axial series, and several are confounded with the lab.
  Their effects can only be estimated as a few series-level coefficients.
- Within-series items (per-specimen Ra or residual stress) exist for 12 series only.
