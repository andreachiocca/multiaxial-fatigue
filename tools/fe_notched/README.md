# Notched specimens: APDL models for the FE input of multifat

Linear-elastic ANSYS MAPDL models of the notched specimens of seven sources. They produce the
stress fields that notch-effect criteria (Theory of Critical Distances and others) need. This
folder holds the models, a batch file to run them, and a converter for the results. The FE CSV of
a job is not committed; the factors (`kt_summary_<date>.csv`) and the extracts the notch methods
read (`tests/data/notch/`) are. Software checks only, not a scientific validation.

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
| Faruq & Susmel 2019 (En8) | EN8_R150, _R300, _R600 | round bar D38/D18, U notch R1.5, R3, R6 (depth 10, parallel flanks) | axial, torsion, bending | 2.69/1.34, 2.12/1.24, 1.72/1.20 (net, analytical) |
| Wang et al. 2021 (AM 316L) | AM316L_R007, _R200, _R500 | round bar D12/D8, 90° V R0.07, semicircular R2, circular groove R5 | axial, torsion, bending | none |
| Axisymmetric twins of the GJS, En3B 2008, En8 and AM 316L bars | `<case>_AXI` (15) | same geometry, source and published Kt as the 3D row | axial, torsion | as the 3D row |

Open points:
- **FAB052:** its radius of 2 mm comes from the database only; the drawing shows R0.5.
- **FAB055:** the drawing gives 0.3 and the database 0.375, so both are run and the published
  lives decide.
- **Not modelled:** the R50 transitions of the FABEST bars, and the grips and 3-point-bending
  spans of Susmel & Taylor 2007, which are not dimensioned.
- **Assumed constants:** Poisson's ratio of En3B is assumed 0.3, and the modulus of Braun's 316L
  200 GPa. Poisson's ratio of En8 is not printed: 0.3, which E/(2G) - 1 = 0.2995 with E and G of
  Faruq & Susmel's Fig. 5d-e confirms. None changes a stress concentration factor appreciably.
- **En8 profile:** the text of Faruq & Susmel says V-notched, but Fig. 5a draws U notches
  (semicircular root, parallel flanks) and is not to scale. In the blunt notch the arc reaches
  almost to the outer surface, yet its depth of 10 mm exceeds R6, so it is modelled as a U notch
  with 4 mm flanks too. The FE factor is 7 % below the published 1.72, but the flanks are not the
  cause: Peterson's U-groove fit gives 1.53 with them and without them (D30/D18). See the v7
  results below.
- **AM 316L sharp radius:** 0.07 mm is in the Table 2 caption (p.26) and the text (p.17), not in
  Fig. 7.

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
cannot resolve such a circle. The `_AXI` cases are the GJS, En3B 2008, En8 and AM 316L bars again,
with the axial and torsion unit cases only (an axisymmetric model has no bending).

**Coordinates and stresses.**
- x is the radius (0 to DG/2) and y the specimen axis; every node has z = 0. The element reference
  describes global z as the reverse of the hoop direction. `SYZ` and `SXZ` are global components,
  so only their sign depends on this. The torque has the sign of the 3D macro, and the converter
  takes the absolute value of `SYZ`.
- The notch root is at (DN/2, 0); the bisector is the x axis.
- `SX` radial, `SY` axial, `SZ` hoop, `SXY` radial-axial, `SYZ` axial-hoop (the torsion shear),
  `SXZ` radial-hoop. The FE CSV keeps these global labels (`S_xx` … `S_xz`).

**Model.**
- **Element.** PLANE183 with `KEYOPT(3)=6`: axisymmetric with torsion. The degrees of freedom are
  UX, UY and the twist ROTY about the axis (there is no UZ). Stresses keep their 3D meaning.
- **Length.** The full length -3 DG to 3 DG is modelled. The plane y = 0 would be a symmetry plane
  for the axial case and an antisymmetry plane for torsion; the full length avoids relying on
  either.
- **Supports.**
  - The bottom end is fixed in UX, UY and ROTY.
  - The axis nodes have UX = 0; their ROTY is left free.
  - The top end nodes are coupled in UY and in ROTY (`CP`), so the end translates and twists
    rigidly. The loads act on the outer corner node (RG, 3 DG):
    - axial: FY = π DN²/4;
    - torsion: MY = π DN³/16, with the same sign as `F,NPIL,MY` in `notched_bar.mac`.
  - Both unit cases give 1 MPa on the net section. Forces and moments are on a full 360° basis
    (the axisymmetric convention).
- **Mesh.**
  - The square of half-side `HSQ` around the root is a separate area: the bar is overlapped with
    the square, then the notch is subtracted.
  - The square is cut at y = 0 and at x = RN - 2 `SUNI`. `SUNI` is 0.02 mm at level 1 and
    0.01 at level 2, except where the root radius is below 4 `SUNI`: `build_package.axi_suni`
    halves it until `SUNI` <= RHO/4, so that at least four elements span the root radius (eight
    at level 2). Only AM316L_R007 (RHO 0.07 mm) changes: 0.01 and 0.005 mm. Its 90° flank runs
    parallel to the square diagonal, 0.0205 mm from the corner, above the 2 `SUNI` clearance.
  - The two rectangles on the material side are **mapped** with exactly uniform divisions:
    `HSQ / SUNI` along the axis and `HSQ / SUNI - 2` across.
  - The strip between them and the notch surface is bounded by the curved root and the flanks,
    so it cannot be mapped. It is **free-meshed** with quadrilaterals of size `SUNI` (every line
    divided at `SUNI`, `AESIZE` `SUNI`).
  - Outside the square the mesh is free and grades out to DG/10 (at most 2 mm).
- **Averaging.** The free strip touches the notch surface, so the circle around the root always
  crosses it. An arithmetic mean over the nodes in the circle is therefore only approximately
  uniform. The exact average weights each element by its meridional area, `VOLU / (2π x_c)`, from
  `elem_result.txt`: area weights give the average over the circle in the meridional plane.
- **Square size (`build_package.axi_half_side`).**
  - `HSQ` is a whole number of elements, at most 0.8 times the notch depth and DN/4.
  - The square corner keeps 2 `SUNI` from the notch surface, so the flanks cross the square edges
    at least 2 `SUNI` from the corner. The flank tangent points keep 2 `SUNI` from the top and
    right edges.
  - Starting from 0.5 mm, `HSQ` is raised one element at a time, then lowered. The case macro
    states any change.
  - Only GJS_C at level 1 moves, to 0.52 mm: at 0.5 its flank crosses the right edge 0.038 mm
    below the corner.
  - `kt_result.txt` warns when `HSQ` is below the nominal 0.5 mm.
- **Element limit.** The job stops before the solution when the mesh exceeds 300 000 elements,
  writing the count to `kt_result.txt`.

**Outputs.** The same four files as the 3D macros, with two steps:
- `fe_result.txt` holds the nodes of the square plus a margin of 0.2 `HSQ`;
- `elem_result.txt` gives `VOLU`, `CENT` and the element stresses;
- in `kt_result.txt`, `KT_AXIAL_NET SY … S1 …` and `KT_TORSION_NET SYZ … TMAX …` are written as in
  `notched_bar.mac`.

**Not verified on ANSYS.** The macro was written without access to ANSYS. Three points come from
the PLANE183 element reference, not from a run:
- the ROTY degree of freedom;
- the 360° basis of MY;
- the meaning of `VOLU`.

`kt_result.txt` therefore prints checks, each of which must be 1 within about 0.5 %:
- `CHECK_FAR_RATIO`: `SY` and `SYZ` at the outer surface at y = -1.5 DG, against (DN/DG)² and
  (DN/DG)³;
- `CHECK_REACTION_RATIO`: the reactions FY and MY of the bottom end, against the applied loads;
- `CHECK_VOLUME_RATIO`: the sum of `VOLU` over all elements, against `VREV`. `VREV` is the
  analytic volume of revolution of the modelled section, written by `build_package.py` into the
  case macro.

`convert_results.py` prints a warning for any ratio that is not 1. It reads the volume ratio as
follows:
- about 1: `VOLU` is the volume over 360°, and the meridional area of an element is
  `VOLU / (2π x_c)`;
- about 1/(2π) = 0.159: `VOLU` is per radian;
- much smaller: `VOLU` is the meridional area itself.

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

## First axisymmetric run (GJS_C_SHARP_AX_AXI_L1, ANSYS 2025 R2, December 2026)

- 4752 PLANE183 elements (KEYOPT(3)=6), 0 errors. The 9 warnings are the deleted Boolean
  components, 3 shape warnings, the PATH reissue note and the far-field check described below.
- Net Kt: axial 4.892, torsion 2.490. The 3D level-1 values are 4.897 and 2.494, and the
  published axial value is 4.95.
- `CHECK_REACTION_RATIO FY 1.00000 MY 1.00000`: the torsion on ROTY with `F,MY` carries the full
  torque.
- `CHECK_VOLUME_RATIO VOLU 1.00000`: `ETABLE VOLU` is the 360 deg volume of revolution, so the
  element area is VOLU/(2 pi x_c).
- `CHECK_FAR_RATIO` printed 0: `NODE(RG,-LH/2,0)` picked a midside node (12014), and PLANE183
  stores no nodal stress there. The check node is now chosen among corner nodes
  (`NSLE,S,CORNER`).
- GJS_E now uses the measured root radius 0.23 mm (Pedranz et al. 2023, Table 2) in both the 3D
  and the axisymmetric cases. Rerun GJS_E_SHARP_COMB_L1/L2 and the `_AXI` jobs.

## Package v7: En8 and AM 316L round bars (28 December 2026)

`fe_notched_v7.zip` holds every case, but only the 24 new jobs need to run. `run_new.bat` (in the
zip only, written by `build_package.py --new`) calls `run_all.bat` with exactly these jobs:

```
run_new.bat
```

| Case | Geometry (mm) | Source | Published Kt (net) |
| --- | --- | --- | --- |
| EN8_R150 | D38/D18, U notch R1.5, depth 10 | Faruq & Susmel 2019, Fig. 5a p.29 | 2.69 axial, 1.34 torsion |
| EN8_R300 | D38/D18, U notch R3, depth 10 | same | 2.12, 1.24 |
| EN8_R600 | D38/D18, U notch R6, depth 10 | same | 1.72, 1.20 |
| AM316L_R007 | D12/D8, 90° V notch R0.07, depth 2 | Wang et al. 2021, Fig. 7 p.38, Table 2 caption | none |
| AM316L_R200 | D12/D8, semicircular groove R2, depth 2 | same, Table 3 | none |
| AM316L_R500 | D12/D8, circular groove R5, depth 2 | same, Table 4 | none |

Each case runs as `_L1`, `_L2`, `_AXI_L1` and `_AXI_L2`.

- **Constants.** En8: E = 210 GPa (p.10), nu 0.3 assumed. AM 316L: E = 190.8 GPa and nu = 0.3 (p.13).
- **Checks.** The En8 published factors come from analytical solutions (Peterson; Zappalorto et
  al. 2010), so a few per cent of difference is expected. The `_AXI` runs must print every
  `CHECK_` ratio within 0.5 % of 1, and their factors must agree with the 3D level-1 values.
- **Listing size.** The En8 bars export the nodes with |y| <= max(1.5 depth, 4 RHO), that is 15 to
  24 mm of a D38 bar, so their `fe_result.txt` can reach about 100 MB; zip the results folder before
  sending it.
- **Not modelled.** Nesládek et al. 2024 (CSN 41 1523): its dimensions are not in the dataset
  (J Constr Steel Res 2024, doi:10.1016/j.jcsr.2024.108789, needed). Braun et al. 2022 (weld-like
  notches): Tables 1-2 give radius, angle, depth, width and thickness, but not the length,
  the shape of the second notch or the grips, and its R and Kt columns are still to be checked.

## Package v7 results (24 jobs, ANSYS 2025 R2, 28 December 2026)

**Runs.** All 24 jobs completed:
- each folder holds the seven expected files (`fe_result.txt`, `elem_result.txt`,
  `path_result.txt`, `kt_result.txt`, `.out`, `.err`, case macro);
- no `*** ERROR ***`;
- the warnings are the Boolean notes, the PATH reissue note and shape warnings;
- every `_AXI` `CHECK_` ratio is within 0.2 % of 1 (far field: SY 1.0006 to 1.0019, SYZ 0.9999 to
  1.0000; reactions 1.00000; VOLU 1.00000);
- element counts are far below the guards: 3D 19 297 to 66 241 SOLID186, `_AXI` 3825 to 38 111
  PLANE183 against `NELMAX` 300 000.

The shape warnings are aspect-ratio warnings of the revolved 3D mesh: a root element of
0.0044 mm meridionally against 0.52 mm in the hoop direction (48 sectors). They concern
2016/3552 of about 20 000 elements in AM316L_R007 (levels 1/2), and 0 to 576 in the other 3D
jobs.

**Factors** (`kt_summary_2026-12-28.csv`, net):

| Case | Axial 3D L1 / L2 | Axial AXI L1 / L2 | Torsion 3D L1 / L2 | Torsion AXI L1 / L2 | Published |
| --- | --- | --- | --- | --- | --- |
| EN8_R150 | 2.783 / 2.779 | 2.780 / 2.780 | 1.659 / 1.658 | 1.658 / 1.658 | 2.69 / 1.34 |
| EN8_R300 | 2.066 / 2.065 | 2.065 / 2.065 | 1.382 / 1.382 | 1.381 / 1.381 | 2.12 / 1.24 |
| EN8_R600 | 1.595 / 1.594 | 1.594 / 1.594 | 1.213 / 1.213 | 1.212 / 1.212 | 1.72 / 1.20 |
| AM316L_R007 | 7.522 / 7.548 | 7.133 / 7.161 | 3.184 / 3.204 | 3.112 / 3.116 | none |
| AM316L_R200 | 1.781 / 1.774 | 1.774 / 1.774 | 1.267 / 1.267 | 1.267 / 1.267 | none |
| AM316L_R500 | 1.351 / 1.351 | 1.350 / 1.350 | 1.121 / 1.121 | 1.120 / 1.120 | none |

- **Mesh and model.** Levels 1 and 2 agree within 0.4 % (0.62 % for AM316L_R007 torsion).
  The 3D and axisymmetric models agree within 0.1 % at level 2 for five of the six cases.
  Their bisector profiles agree within 1.5 % up to r = LP1.
- **En8 against Faruq & Susmel 2019.** Axial: R1.5 +3.3 %, R3 -2.6 %, R6 -7.3 %. Torsion:
  R1.5 +23.7 %, R3 +11.5 %, R6 +1.1 %.
  - The FE values are converged, so the gaps lie in the published values. These come from "ad
    hoc analytical solutions" (p.10, refs. 56-57: Peterson's handbook, 3rd ed., and Zappalorto,
    Lazzarin & Filippi 2010 for torsion), and no factor or equation is printed.
  - Peterson's U-groove curve fits give 2.56/1.93/1.53 axial and 1.60/1.36/1.21 torsion. The
    coefficients come from a secondary transcription, not checked against the book. These values
    lie 4 to 8 % below the FE axially and are close to it in torsion.
  - So the R1.5 and R3 torsion values (1.34, 1.24) and the R6 axial value (1.72) agree with
    neither estimate.
  - **The R6 flanks cannot explain the gap.** A flankless R6 groove (D30/D18) gives the same
    Peterson value, 1.53, as the modelled U notch with 4 mm flanks. Changing the flank angle
    lowers the factor, but 1.72 is higher. Zappalorto et al. 2010 is needed to trace the
    torsion values.
  - Strict `xfail`s in `tests/test_fe_notched.py` record the three gaps.
- **AM316L_R007 (90° V, R0.07).** Both models converge between levels, to different values:
  3D 7.548 / 3.204 against axisymmetric 7.161 / 3.116 (+5.4 % axial, +2.8 % torsion).
  - The axisymmetric model resolves the root: a uniform 0.01/0.005 mm square, 7/14 elements per
    root radius. Beyond the root its bisector profile changes by less than 0.1 % between levels,
    and at the root by 0.4 %. The free surface stays traction-free (SX 0.007 at the root).
  - The revolved 3D mesh refines only the root lines: 397 meridional elements at level 1, 426 at
    level 2. Its profile changes by 10 % at r = 0.05-0.1 mm between the levels and approaches the
    axisymmetric one at level 2. Its peak overshoots: SX 0.04 at the root, and the surface
    stresses are not symmetric about the bisector.
  - **Use the `_AXI` fields for this notch.** No test of the dataset uses bending.
  - The bisector path has points 0.02 mm apart (LP1 = 2 mm, 100 divisions), only 3.5 per root
    radius. Linear interpolation between them overestimates S_yy by 5 % at r = 0.01 mm and by
    2.5 % at 0.03 mm. For lengths below 0.1 mm, use the axisymmetric nodes on y = 0 (0.005 mm
    apart at level 2) or the element table.
  - **Flank guard.** The 90° flank runs parallel to the square diagonal, 0.0205 mm from the
    corner. That is above 2 `SUNI` = 0.02 mm at level 1 (0.0005 mm of margin) and 0.01 mm at
    level 2. Only 9 and 10 elements carry shape warnings.

**Stored** (extracts of the converted CSVs; the job folders and FE CSVs are not committed):

| File | Content |
| --- | --- |
| `tests/data/notch/en8_bisector_tensors.csv`, `am316l_bisector_tensors.csv` | bisector tensors, level 2, steps 1+2, the 3D and the `_AXI` case of each notch |
| `tests/data/notch/en8_sed_nodes.csv`, `am316l_sed_nodes.csv` | 3D level-2 nodes within 3 mm of the tip, checked for R_0 = 0.1, 0.5, 1.0 mm |
| `tests/data/notch/en8_axi_elements.csv`, `am316l_axi_elements.csv` | `_AXI` level-1 elements within 0.5 mm of the root (ECP circle) |
| `tests/data/notch/am316l_axi_sed_nodes.csv` | `AM316L_R007_AXI` level-1 nodes within 0.6 mm of the tip, step 1, for the SED of the 0.07 mm root (added with the evaluation groups, d170) |

Commands (results unzipped into `results/`, converted into `conv/`):

```
uv run python tools/fe_notched/convert_results.py results conv
uv run python tools/fe_notched/extract_bisector_tensors.py tests/data/notch/en8_bisector_tensors.csv EN8_R150=results/EN8_R150_L2/path_result.txt:1+2 ... EN8_R150_AXI=results/EN8_R150_AXI_L2/path_result.txt:1+2 ...
uv run python tools/fe_notched/extract_sed_nodes.py tests/data/notch/en8_sed_nodes.csv EN8_R150_L2=conv/EN8_R150_L2.csv ... --radius 3.0 --check-radii 0.1 0.5 1.0 --run-date "28 December 2026"
uv run python tools/fe_notched/extract_axi_elements.py tests/data/notch/en8_axi_elements.csv EN8_R150_AXI=conv/EN8_R150_AXI_L1_elements.csv ...
```

The same commands with `AM316L_*` write the `am316l_*` files.

The axisymmetric SED nodes of the 0.07 mm root (its 3D nodes are not converged) come from the
`_AXI` listing, which covers a box of about 0.6 mm around the root:

```
uv run python tools/fe_notched/extract_sed_nodes.py tests/data/notch/am316l_axi_sed_nodes.csv AM316L_R007_AXI_L1=conv/AM316L_R007_AXI_L1.csv --radius 0.6 --check-radii 0.1 0.3 0.45 --check-rtol 1e-3 --steps 1 --run-date "28 December 2026"
```

The kept nodes reproduce the average over the whole listing within 1e-4, not 1e-6: near the
curved root the quadrature points between the chord and the arc fall in Delaunay triangles across
the notch opening, which depend on the farthest nodes. Levels 1 and 2 give averages within 0.3 %
at R_0 = 0.1 mm and 0.1 % at 0.4 mm.

- **Use of the v7 fields in the evaluation** (`examples/notched_evaluation.py`, d170). AM316L_R007
  uses the `_AXI` bisector (level 2) and these nodes; R200 and R500 the 3D fields. The 0.02 mm
  path is read only beyond 0.1 mm (`PROFILE_MIN_DISTANCE`; every L_M/2 of the AM 316L tests is
  above it). En8 enters no calibration: its dataset has one axial notch only.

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
uv run python tools/fe_notched/build_package.py --zip fe_notched_v7.zip --new EN8_R150 ...
```

`--new` adds `run_new.bat`, which runs only the jobs of the named cases.

The case macros and `run_all.bat` are generated from `cases.csv`; `tests/test_fe_notched.py` checks
that the committed files are the generated ones.
