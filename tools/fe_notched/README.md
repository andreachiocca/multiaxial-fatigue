# Notched specimens: APDL models for the FE input of multifat

Linear-elastic ANSYS MAPDL models of the notched specimens of five sources. They produce the
stress fields that notch-effect criteria (Theory of Critical Distances and others) need. No FE
result is in the repository yet: this folder holds the models, a batch file to run them, and a
converter for the results. Software checks only, not a scientific validation.

## The cases (`cases.csv`)

Each row gives one geometry with its source, the published stress concentration factor where the
source prints one, and the assumptions it needs. Each case runs at two mesh levels (`_L1`, `_L2`:
the root element size is halved), so every factor comes with a convergence check.

| Source | Cases | Specimen | Unit load cases | Published Kt |
|---|---|---|---|---|
| FABEST database (42CrMo4) | FAB051_V05, FAB052_V20, FAB055_V03, FAB055_V0375, FAB056_V12 | round bar, circumferential 90° V notch | axial, torsion, bending | none |
| FABEST database | FAB050_H20 | round bar D12, transverse hole D2 | axial, torsion, bending about X and Y | none |
| Susmel & Taylor 2008 (En3B) | EN3B08_R020, _R125, _R400 | round bar D8/D5, 60° V (R0.2, R1.25), R4 groove | axial, torsion, bending | 3.8/2.1, 1.8/1.3, 1.3/1.1 (net) |
| Benedetti et al. 2022 (EN-GJS-600-3) | GJS_C … GJS_I (6) | round bar D20 or D18.6 / D14, 60° and 90° V notch | axial, torsion, bending | 1.68 to 5.61 (net, inferred) |
| Braun et al. 2024 (AISI 316L) | BRAUN_U, BRAUN_V | flat 14 × 4, single-edge U (R2) or V (R0.05, 135°), opposite R30 cutout | axial | 1.87, 5.75 (basis not stated) |
| Susmel & Taylor 2007 (En3B) | EN3B07_V, _U, _H80, _H35 | flat 25 × 6, single-edge V/U, central hole D8/D3.5 | axial | 16.2, 6.1, 3.4, 3.1 (gross) |

Open points:
- **FAB052:** its radius of 2 mm comes from the database only; the drawing shows R0.5.
- **FAB055:** the drawing gives 0.3 and the database 0.375, so both are run and the published
  lives decide.
- **Not modelled:** the R50 transitions of the FABEST bars, and the grips and 3-point-bending
  spans of Susmel & Taylor 2007, which are not dimensioned.
- **Assumed constants:** Poisson's ratio of En3B is assumed 0.3, and the modulus of Braun's 316L
  200 GPa. Neither changes a stress concentration factor appreciably.

## The models (`macros/`)

| Macro | Specimens | Model |
|---|---|---|
| `notched_bar.mac` | circumferential notch in a round bar | profile in the XY plane revolved through 360° about Y, SOLID186 |
| `flat_notch.mac` | flat specimen, edge notch or central hole | profile in the XY plane extruded through the thickness, SOLID186 |
| `bar_hole.mac` | round bar with a transverse hole | Boolean of two cylinders, SOLID187 |

Common to all three macros:
- **Supports.** The bottom face is fixed. The top face is tied to a pilot node (rigid surface
  constraint, TARGE170/CONTA174) that carries the load. The model half-length is three widths,
  far from the notch.
- **Grips.** Flat specimens keep the loaded end clamped (`CLAMP = 1`, hydraulic grips).
- **Unit load cases.** Each unit load case is a load step with 1 MPa nominal stress: on the net
  section for notches, on the gross section for the transverse hole. Combined and out-of-phase
  loads are superposed later in multifat.

Each job writes four files in its folder:

| File | Content |
|---|---|
| `fe_result.txt` | `NLIST` and `PRNSOL,S,COMP` for every load step, restricted to the nodes near the notch (global Cartesian, nodal averaging), the input of the multifat converter |
| `elem_result.txt` | `PRETAB` of `ETABLE` items for the elements whose nodes are all exported: volume, centroid, and element-average stresses for every load step (global frame). `convert_results.py` writes it as `<job>_elements.csv`, the input of volume-weighted averages (Effective Critical Plane, strain energy density) |
| `path_result.txt` | the stress components along the notch bisector, root to axis or opposite edge (Theory of Critical Distances) |
| `kt_result.txt` | the stress concentration factors at the root, or the maximum over the nodes near the hole |

The converter refuses a listing that contains `CYLINDRICAL`, `SPHERICAL`, `LOCAL COORDINATE`,
`TOP/BOTTOM`, `ELEMENT NODAL`, `ELEMENT=`, `SECTION POINT`, or `RSYS` other than 0. The macros
therefore write `fe_result.txt` through `/OUTPUT`, never use a non-Cartesian system, and must keep
those words out.

## Running (Windows, ANSYS 2025 R2)

1. Unzip `fe_notched.zip`.
2. If ANSYS is not at the default path, set the variable before running:
   `set ANSYS_EXE="C:\Program Files\ANSYS Inc\v252\ansys\bin\winx64\ANSYS252.exe"`.
   `NPROC` (default 4) sets the number of cores.
3. Run one job first to check the setup, then all of them:

   ```
   run_all.bat GJS_C_SHARP_AX_L1
   run_all.bat
   ```

   Each job runs in `results\<job>`. The batch file reports any job whose MAPDL exit code is not
   0 or that wrote no `fe_result.txt`. Then look at `<job>.out` and `<job>.err` in that folder.
4. After each job the batch file runs `clean_results.bat`, which deletes everything multifat does
   not need: `.rst`, `.db`, `.esav`, `.full`, `.emat`, monitor files and the copies of the macros.
   - It keeps `fe_result.txt`, `elem_result.txt`, `path_result.txt`, `kt_result.txt`, `<job>.out`, `<job>.err` and
     the case macro.
   - Set `KEEP_ALL=1` to keep everything.
   - Run `clean_results.bat` alone to clean a `results` folder that has already run.
5. Send back the `results` folder, zipped.

## First run (GJS_C_SHARP_AX_L1, ANSYS 2025 R2, 23 December 2026)

- **Axial factor:** 4.897 against the published 4.95 (Benedetti et al. 2022), -1.1 % at mesh
  level 1.
- **Torsion factor:** 2.49. None is published for this specimen; the sharper torsion notches
  give 2.69 and 2.74.
- **Fixes after this run:**
  - **Bending.** The factor came out 0.92: the pilot TARGE170 had the default `KEYOPT(2)=0`, which
    fixes every unloaded pilot degree of freedom. The bending case became a propped cantilever,
    leaving M/4 at mid-length. The pilot now has `KEYOPT(2)=1`.
  - **Listing format.** With the default field width 13, negative E-format numbers ran into each
    other and the converter refused the listing. The macros now set `/FORMAT,9,G,16,7,,240`.
  - **Rerun.** The same job was rerun with the fixes (23 December 2026):
    - axial 4.897 and torsion 2.494, unchanged;
    - bending 3.910, with a bending to axial ratio of 0.80;
    - the listing converts to an FE CSV of 5429 nodes and 3 unit cases;
    - the cleaned job folder holds 3.6 MB.

    Mesh level 2 is still to run for the convergence check.

## Full run (40 of 42 jobs, ANSYS 2025 R2, 23 December 2026)

`kt_summary.csv` compares each factor with the published one on the published basis: net for
the round bars, gross for the En3B plates (`KT_AXIAL_GROSS`).

| Group | FE against published | Change from mesh level 1 to 2 |
| --- | --- | --- |
| En3B round bars (Susmel & Taylor 2008) | axial -0.5 to -2.1 %, torsion -0.3 to -2.9 % | at most 1.7 % |
| En3B plates (Susmel & Taylor 2007), gross | -1.2 to +5.0 % | at most 0.4 % |
| GJS C, D, F, G (Benedetti et al. 2022) | -0.3 to +0.5 % | at most 1.3 % |
| GJS E (nominal radius 0.2) | +4.8 % axial, +5.1 % torsion | 0.2 % |
| FABEST round bars | no published factor | at most 1.4 % |

The jobs completed, but these factors are still open:

- **GJS I (90 degrees, measured radius 0.22).** FE gives 5.61 against the published 4.46
  (+26 %). With the same diameters, specimen C (60 degrees, radius 0.30) agrees within 0.2 %.
  A sharper radius should raise the factor, which only the FE value does, so the published value
  does not fit specimen C's. The geometry has to be checked against the authors.
- **Braun U and V.** The FE net factors are 2.36 and 7.53 against the published 1.87 and 5.75
  (+26 % and +31 %); the gross factors are higher still. The published basis is not stated, so
  the geometry and the basis have to be checked in the paper before these cases are used.
- **EN3B08_R400.** Both mesh levels give the same mesh, so this case has no convergence
  check.

### FAB050_H20 (bar with a transverse hole): failed

Both levels meshed the whole 72 mm bar with about 1.05 million SOLID187 elements:

- level 1 stopped with SIGSEGV after two hours;
- level 2 asked for a 781 GB solver file and ran out of disk.

The macro now:

- splits the bar at z = ±max(3 DH, DG/2), so the bore refinement stays in the middle slice;
- shortens the bar to ±2 DG;
- sets coarser sizes and lets the tetrahedra grow away from the bore;
- stops before the solution when the mesh exceeds 400 000 elements, writing the count to
  `kt_result.txt`.

These changes are untested: rerun with `run_all.bat FAB050_H20_L1 FAB050_H20_L2`.

## Converting the results

```
uv run python tools/fe_notched/convert_results.py <results_dir> <out_dir>
```

- **FE CSV.** Every `fe_result.txt` becomes `<out_dir>/<job>.csv`, an FE CSV whose steps are the
  unit load cases (`step_role = unit_case`), read by `multifat.fe.csvio.import_fe_csv`.
- **Factors.** `kt_summary.csv` compares the factors of both mesh levels with the published ones.
- **Acceptance rule.**
  - A case is accepted when the two levels agree within 2 %, and, where a published factor
    exists, its level 2 agrees with it within the uncertainty of its basis. A large gap points to
    a geometry or basis question, to be raised with the maintainer.
  - The published factors of Benedetti et al. 2022 and Susmel & Taylor 2008 are the main checks:
    their geometry is fully dimensioned.

## Bisector tensors and MWCM + TCD lives

```
uv run python tools/fe_notched/extract_bisector_tensors.py OUT.csv CASE=<job>/path_result.txt:1+2 ...
uv run python tools/fe_notched/mwcm_tcd_lives.py OUT.csv
```

- **Tensors.** `extract_bisector_tensors.py` reads the PRPATH listing of `path_result.txt` (six
  components per unit load case, interpolated with the element shape functions, so midside nodes
  count) and writes `case, step, r, S_xx ... S_xz` with the sha256 of each listing. The step is
  the ordinal of the component group, because ANSYS echoes only the first `SET`.
  `tests/data/notch/en3b08_bisector_tensors.csv` holds EN3B08_R020/R125/R400 at mesh level 2,
  unit axial and unit torsion.
- **Lives.** `mwcm_tcd_lives.py` estimates the lives of Susmel & Taylor (2008), Tables 1-3, with
  `multifat.notch.mwcm_tcd` on those tensors (about one minute). This is a validation on the
  repository FE; see `docs/method-guides/notch/MWCM_TCD.md`.

## Regenerating the package

```
uv run python tools/fe_notched/build_package.py --zip fe_notched.zip
```

The case macros and `run_all.bat` are generated from `cases.csv`; `tests/test_fe_notched.py` checks
that the committed files are the generated ones.
