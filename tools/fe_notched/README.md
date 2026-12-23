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
| Axisymmetric twins of the GJS and En3B 2008 bars | `<case>_AXI` (9) | same geometry, source and published Kt as the 3D row | axial, torsion | as the 3D row |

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
| `notched_bar_axi.mac` | circumferential notch in a round bar | meridional section, 2D axisymmetric with torsion, PLANE183 `KEYOPT(3)=6`, uniform mesh around the root |
| `flat_notch.mac` | flat specimen, edge notch or central hole | profile in the XY plane extruded through the thickness, SOLID186 |
| `bar_hole.mac` | round bar with a transverse hole | Boolean of two cylinders, SOLID187 |

Common to the three 3D macros (the axisymmetric macro is described in its own section below):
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

### The axisymmetric model (`notched_bar_axi.mac`)

**What it is for.** The Effective Critical Plane method averages the stress tensors over a circle
of radius r_c (0.05 to 0.3 mm) centred on the notch root in the meridional plane, and its authors
used 2D axisymmetric models with a uniform fine mesh. The 48 sectors of the revolved 3D model
cannot resolve such a circle. The `_AXI` cases are the GJS and En3B 2008 bars again, with the axial
and torsion unit cases only (an axisymmetric model has no bending).

**Coordinates and stresses.**
- x is the radius (0 to DG/2), y the specimen axis, z the hoop direction; every node has z = 0.
- The notch root is at (DN/2, 0); the bisector is the x axis.
- `SX` radial, `SY` axial, `SZ` hoop, `SXY` radial-axial, `SYZ` axial-hoop (the torsion shear),
  `SXZ` radial-hoop. The FE CSV keeps these global labels (`S_xx` … `S_xz`).

**Model.**
- **Element.** PLANE183 with `KEYOPT(3)=6`: axisymmetric with torsion, degrees of freedom UX,
  UY and UZ, where UZ is the hoop (torsional) displacement.
- **Length.** The full length -3 DG to 3 DG is modelled. The plane y = 0 would be a symmetry plane
  for the axial case and an antisymmetry plane for torsion; the full length avoids relying on
  either.
- **Supports.**
  - The bottom end is fixed.
  - The axis nodes have UX = UZ = 0.
  - The top end carries the loads:
    - axial: its UY are coupled (`CP`), and the force FY = π DN²/4 acts on the outer corner node;
    - torsion: constraint equations `UZ_i = (x_i / RG) UZ_m` make the end rotate rigidly. The
      master node m is the outer corner (RG, 3 DG), and a hoop force FZ = T / RG on it gives the
      torque T = π DN³/16.
  - Both unit cases give 1 MPa on the net section. Nodal forces are on a full 360° basis (the
    axisymmetric convention).
- **Mesh.**
  - The square of half-side `HSQ` = 0.5 mm around the root is a separate area: the bar is
    overlapped with the square, then the notch is subtracted.
  - Its quadrilaterals have the uniform size `SUNI` (0.02 mm at level 1, 0.01 at level 2). The
    square minus the notch is not four-sided, so the mesh there is free (`MSHKEY,2`: mapped only
    where possible), with every line divided at `SUNI` and `AESIZE` `SUNI`.
  - Outside the square the mesh is free and grades out to DG/10 (at most 2 mm).
  - A circle of radius up to `HSQ` around the root lies in the uniform mesh.
- **Square limits.** `HSQ` is reduced to 0.8 times the notch depth and to DN/4, and moved
  2 `SUNI` away from a flank tangent point. Any reduction is reported as `# WARNING` in
  `kt_result.txt`. No current case triggers one.
- **Element limit.** The job stops before the solution when the mesh exceeds 300 000 elements,
  writing the count to `kt_result.txt`.

**Outputs.** The same four files as the 3D macros, with two steps:
- `fe_result.txt` holds the nodes of the square plus a margin of 0.2 `HSQ`;
- `elem_result.txt` gives `VOLU`, which for an axisymmetric element is the volume of
  revolution over 360°. The meridional area is about `VOLU / (2π x_c)` (Pappus, with the ETABLE
  centroid);
- in `kt_result.txt`, `KT_AXIAL_NET SY … S1 …` and `KT_TORSION_NET SYZ … TMAX …` are written as in
  `notched_bar.mac`.

**Not verified on ANSYS.** The macro was written without access to ANSYS. Two points come from the
element documentation as recalled, not from a run:
- that PLANE183 accepts `KEYOPT(3)=6`;
- that FZ is on a 360° basis.

`kt_result.txt` therefore prints two checks, each of which must be 1 within about 0.5 %:
- `# CHECK FAR`: `SY` and `SYZ` at the outer surface at y = -1.5 DG, against (DN/DG)² and
  (DN/DG)³;
- `# CHECK REACTION`: the reactions of the bottom end, against FY and T.

If the torsion check is off, the only parameter to correct is `FTOR` in the macro.

**Expected first run.** The net factors should agree with the 3D results of `kt_summary.csv`
within the mesh tolerance: GJS_C axial 4.96, GJS_D torsion 2.70, GJS_F axial 2.88,
EN3B08_R020 3.78 and 2.04.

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
   run_all.bat GJS_C_SHARP_AX_AXI_L1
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

## Regenerating the package

```
uv run python tools/fe_notched/build_package.py --zip fe_notched.zip
```

The case macros and `run_all.bat` are generated from `cases.csv`; `tests/test_fe_notched.py` checks
that the committed files are the generated ones.
