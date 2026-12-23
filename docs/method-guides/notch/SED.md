# Averaged strain energy density (`multifat.notch.sed`)

> **Module:** [`sed.py`](../../../src/multifat/notch/sed.py) · **Sources:** Lazzarin & Zambardi
> (2001), [doi:10.1023/A:1013595930617](https://doi.org/10.1023/A:1013595930617); Lazzarin &
> Berto (2005), [doi:10.1007/s10704-005-3943-6](https://doi.org/10.1007/s10704-005-3943-6);
> Berto & Lazzarin (2009), [doi:10.1016/j.tafmec.2009.10.001](https://doi.org/10.1016/j.tafmec.2009.10.001);
> Berto, Lazzarin & Yates (2011), [doi:10.1111/j.1460-2695.2011.01585.x](https://doi.org/10.1111/j.1460-2695.2011.01585.x)

## Overview

The SED method averages the linear-elastic strain energy density over a small control volume at
the notch tip. Static failure (brittle materials) and the fatigue curve of notched components are
read against that average. The volume is a circular sector of radius $R_0$ at a sharp V-notch and
a crescent of width $R_0$ at a blunt notch. $R_0$ is a material property, calibrated from a plain
strength and a notch (or crack) strength at the same life.

It reads a stress field, not a stress state, so it is a notch module (`multifat.notch`) and not
a registered case-level model. Two routes are provided:

- **closed form:** from the notch stress intensity factors (sharp notches, modes I, II, III) or
  from the peak stress (blunt notches, mode I);
- **numerical:** from the nodal stresses of a linear-elastic FE analysis, integrated over the exact
  control volume
  ([tools/fe_notched](../../../tools/fe_notched/README.md)).

## Original formulation

The elastic strain energy density is Beltrami's (Lazzarin & Zambardi 2001, Eq. 1):

```math
W = \frac{1}{2E}\left[\sigma_{11}^2+\sigma_{22}^2+\sigma_{33}^2
  - 2\nu(\sigma_{11}\sigma_{22}+\sigma_{11}\sigma_{33}+\sigma_{22}\sigma_{33})
  + 2(1+\nu)(\sigma_{12}^2+\sigma_{13}^2+\sigma_{23}^2)\right].
```

**Sharp V-notch.** With the Williams fields of modes I and II (Eqs. 2a-2b) and the mode III field,
the average over the sector of radius $R_0$ and half-angle $\gamma = \pi - \alpha$ is (Eq. 10;
Berto & Lazzarin 2009, Eq. 16; Berto et al. 2011, Eq. 14)

```math
\overline{W} = \frac{e_1}{E}\frac{K_1^2}{R_0^{2(1-\lambda_1)}}
 + \frac{e_2}{E}\frac{K_2^2}{R_0^{2(1-\lambda_2)}}
 + \frac{e_3}{E}\frac{K_3^2}{R_3^{2(1-\lambda_3)}},\qquad
e_i = \frac{I_i(\gamma)}{4\lambda_i\gamma},
```

```math
I_i(\gamma) = \int_{-\gamma}^{+\gamma}\left[\tilde\sigma_{\theta\theta}^2+\tilde\sigma_{rr}^2+\tilde\sigma_{zz}^2
 - 2\nu(\tilde\sigma_{\theta\theta}\tilde\sigma_{rr}+\tilde\sigma_{\theta\theta}\tilde\sigma_{zz}+\tilde\sigma_{rr}\tilde\sigma_{zz})
 + 2(1+\nu)\tilde\sigma_{r\theta}^2\right]\mathrm{d}\theta ,
```

with $\tilde\sigma_{zz} = \nu(\tilde\sigma_{\theta\theta}+\tilde\sigma_{rr})$ in plane strain and 0
in plane stress (Eqs. 8a-8b). The $K_i$ are the Gross-Mendelson notch stress intensity factors,
$K_1 = \sqrt{2\pi}\lim_{r\to0} r^{1-\lambda_1}\sigma_{\theta\theta}(r,0)$ (Eq. 22). The deviatoric
variant replaces the integrand by
$\tilde\sigma_{\theta\theta}^2+\tilde\sigma_{rr}^2+\tilde\sigma_{zz}^2-(\ldots)+3\tilde\sigma_{r\theta}^2$
and the prefactor by $(1+\nu)/(6E\lambda_1\gamma)$ (Eqs. 31-32).

**Control radius.** With $\overline W = W_c$ at the critical NSIF (Eqs. 13-16, 25; Lazzarin &
Berto 2005, Eqs. 13-14; Berto & Lazzarin 2009, Eq. 17; Berto et al. 2011, Eqs. 15a-15b):

```math
R_0 = \left(\frac{\sqrt{2e_1}\,\Delta K_{1A}}{\Delta\sigma_A}\right)^{\frac{1}{1-\lambda_1}},\qquad
R_{3C} = \left(\sqrt{\frac{e_3}{1+\nu}}\,\frac{\Delta K_{3A}}{\Delta\tau_A}\right)^{\frac{1}{1-\lambda_3}},\qquad
R_0^{\text{crack}} = \frac{(1+\nu)(5-8\nu)}{4\pi}\left(\frac{K_{Ic}}{\sigma_t}\right)^2 .
```

**Blunt V-notch** (Lazzarin & Berto 2005). The mode I field of Filippi et al. (2002) is written
from the origin at $r_0 = \rho(\pi-2\alpha)/(2\pi-2\alpha)$ behind the tip (Eqs. 1-3, 16). The
crescent $\Omega$ lies between the notch edge $R_1(\theta)$ (root arc, Eq. 31; flank, Eq. 32;
transition $\theta^\ast$, Eq. 33) and the circle $R_2 = R_0 + r_0$. Then (Eqs. 29-30)

```math
\overline{W} = F(2\alpha)\,H\!\left(2\alpha,\frac{R_0}{\rho}\right)\frac{\sigma_{\max}^2}{E},\qquad
F(2\alpha) = \left(\frac{q-1}{q}\right)^{2(1-\lambda_1)}\left(\frac{\sqrt{2\pi}}{1+\tilde\omega_1}\right)^2,
\qquad H = \frac{I_1\,\rho^{2(1-\lambda_1)}}{2\Omega}.
```

**Fatigue** (Berto et al. 2011). Ranges give $\Delta\overline W$. Modes I and III are averaged over
their own radii $R_{1C}$ and $R_{3C}$ (Eq. 14), and $c_W\,\Delta\overline W$ is plotted against
$N$, with $c_W = 1$ for $R = 0$ and $0.5$ for $R = -1$ (p. 938). Mean scatter bands (Figs. 14-17):

| Band (key of `BANDS_BLY2011`) | $c_W\Delta\overline W$ at $2\times10^6$ (N mm/mm³) | $k$ | $T_W$ | Figure |
| --- | --- | --- | --- | --- |
| `in_phase_R-1_sharp` ($\Delta\overline W$, $R=-1$) | 1.14 | 3.12 | 2.24 | 14 |
| `in_phase_sharp` | 0.55 | 3.05 | 2.25 | 15 |
| `out_of_phase_sharp` | 0.40 | 3.82 | 1.39 | 16 |
| `in_phase_blunt` ($\rho = 0.1$ mm) | 0.49 | 3.0 | 2.24 | 17 |

## Repository implementation

- **Closed form.** `lambda_1`, `lambda_2`, `lambda_3`, `I_1`, `I_2`, `I_d1`, `I_d2`, `e_1`,
  `e_2`, `e_3`, `sed_sharp`, `sed_deviatoric_sharp`, `control_radius`, `control_radius_W_c`,
  `control_radius_crack`, `control_radius_3`, `control_radius_deviatoric`.
- **Blunt notches.** `r_0`, `filippi_parameters`, `F_2alpha`, `H_blunt`, `sed_blunt`,
  `control_area`.
- **FE route.** `strain_energy_density`, `section_axisymmetric`, `section_planar`,
  `control_volume_points`, `average_sed_nodal`; `flank_threshold`. The element-centroid average
  (`control_volume_mask`, `average_sed`) is kept as a diagnostic.
- **Fatigue.** `c_W`, `life` and the bands `BANDS_BLY2011`.

**Repository choices**

- **Mode III coefficient.** $e_3 = (1+\nu)/(2\pi\lambda_3)$, with $\lambda_3 = \pi/(2\gamma)$, is
  derived from the mode III Williams field, whose squared amplitude does not depend on $\theta$.
  The papers print $e_3$ only as numbers, which this expression reproduces.
- **Mode II field.** Eq. (2b) of Lazzarin & Zambardi prints the sine coefficients as
  $(-1+\lambda_2)$ and $(-3-\lambda_2)$. That field is not the Williams mode II field: for the
  crack it gives $I_2 = 6.70$ against the tabulated 2.145. The repository uses $-(1+\lambda_2)$ and
  $-(3-\lambda_2)$, which reproduce every $I_2$ and $I_{d2}$ of Table 1. $\chi_2$ follows from the
  traction-free flank, $\chi_2 = -\sin((1-\lambda_2)\gamma)/\sin((1+\lambda_2)\gamma)$; the paper
  does not print it.
- **Numerics.** The eigenvalues are computed (the rigid-rotation root $\lambda = 1$ of mode II is
  divided out), and the integrals use Gauss-Legendre quadrature.
- **Blunt-notch parameters.** $\mu_1$, $\chi_{b1}$, $\chi_{c1}$, $\chi_{d1}$ and $\tilde\omega_1$
  have no closed form in the sources held. The blunt functions therefore accept only the eight
  angles of Lazzarin & Berto (2005) Table 1 and use its printed values. $H$ is integrated
  numerically; Table 3 is the test target, not an input. Beyond `flank_threshold` (the
  $R_0/\rho$ at which the crescent reaches the rectilinear flanks: 0.618 for U-notches, 0.472 at
  60°, 0.375 at 90°, 0.202 at 135°) the integral departs from Table 3 by up to 12 %, and
  `sed_blunt` warns.
- **Control volume of the FE average.** It is the set of material points within $R_0 + r_0$ of the
  point $r_0$ behind the tip on the bisector, bounded inside by the root arc and the flanks
  (Lazzarin & Berto 2005, Eqs. 31-33, with $q = (2\pi-2\alpha)/\pi$). For $\rho = 0$ this is the
  sector of radius $R_0$.
  - A circumferential notch in a round bar takes the crescent revolved about the bar axis
    (`root_radius`, Pappus weights), from the nodes of one meridional half-plane.
  - A plate takes the crescent through its full thickness by default (`layer`): each node layer
    is integrated in its plane and the layers are combined by the trapezoidal rule. A
    symmetric half thickness gives the same average.
  - The papers define the plane case only.
- **Integration.** Gauss-Legendre points cover the exact section (`control_volume_points`). The
  nodal stress components are interpolated linearly (Delaunay in the section plane, nearest node
  outside the convex hull), and Eq. (1) is applied to the interpolated stresses.
- **Element centroids** are not a route for free meshes. Without clipping, the selected volume
  differs from the exact one by up to 25 % on the repository meshes, and the average moved by up
  to 11 % between mesh levels.
- **Load ratio.** $c_W$ is given only for $R = 0$ and $R = -1$; any other ratio raises
  `LoadingScopeError`.
- **Phase.** $\Delta\overline W$ from ranges does not depend on the phase. Berto et al. (2011)
  plot out-of-phase tests on a separate band (Fig. 16), kept here as a separate band.
- **Units.** Lengths in mm, stresses in MPa, $K_i$ in MPa mm$^{1-\lambda_i}$, energies in MPa
  (N mm/mm³). `two_alpha` is in degrees.

## Material constants and inputs

| Symbol | Python name | Unit | Source | Required |
| --- | --- | --- | --- | --- |
| $E$, $\nu$ | `E`, `nu` | MPa, – | material | always |
| $2\alpha$, $\rho$ | `two_alpha`, `rho` | deg, mm | notch geometry | always |
| $R_0$ ($R_{1C}$), $R_{3C}$ | `R_0`, `R_3` | mm | `control_radius`, `control_radius_3` | always |
| $\Delta K_{1A}$, $\Delta\sigma_A$ | `K_1A`, `sigma_A` | MPa mm$^{1-\lambda_1}$, MPa | notched and plain strength at $N_A$ | calibration of $R_0$ |
| $\Delta K_{3A}$, $\Delta\tau_A$ | `K_3A`, `tau_A` | MPa mm$^{1-\lambda_3}$, MPa | notched and plain torsion strength at $N_A$ | calibration of $R_{3C}$ |
| $K_1$, $K_2$, $K_3$ | `K_1`, `K_2`, `K_3` | MPa mm$^{1-\lambda_i}$ | FE or handbook | sharp closed form |
| $\sigma_{\max}$ | `sigma_max` | MPa | linear-elastic peak stress | blunt closed form |
| nodal stresses and section coordinates | `S`, `s`, `t` (`layer` for plates) | MPa, mm | FE nodal CSV | numerical average |

## Calibration

1. **Authors.** $R_0$ is fixed so that a sharp notch (or crack) and a plain specimen carry the same
   $\overline W$ at the same life:
   - $\Delta K_{1A}$ from the notched curve;
   - $\Delta\sigma_A$ from the plain curve (or from butt-ground welded joints).

   Under torsion Berto et al. (2011) calibrate a separate $R_{3C}$, which they call
   "non-conventional" and attribute to crack-surface interference.
2. **Repository.** `control_radius` and `control_radius_3` implement Eqs. (15a)-(15b); nothing
   is fitted silently. The fatigue bands are the published mean curves; a new material needs its
   own band.
3. **Records.** The tables transcribed for the tests are in `tests/data/papers/`:
   `lazzarin_zambardi_2001_*.csv`, `lazzarin_berto_2005_blunt.csv`,
   `berto_lazzarin_2009_tables.csv` and `berto_lazzarin_yates_2011.csv`.

## Worked example

39NiCrMo3, circumferential V-notch $2\alpha = 90°$ (Berto et al. 2011): control radii from the
values printed on p. 938, then the in-phase SED of series F at $2\times10^6$ cycles (Table 4,
$\sigma_a = \tau_a = 149.63$ MPa, $R = -1$), with $K_1 = 2.223\sigma$ and $K_3 = 2.072\tau$
(Eq. 7).

```python
from multifat.notch import sed

E, nu = 206000.0, 0.3
R1C = sed.control_radius(700.0, 630.0, 90, nu)       # Eq. (15a): 0.327 mm
R3C = sed.control_radius_3(1217.0, 530.0, 90, nu)    # Eq. (15b): 1.412 (printed 1.426)
dK1, dK3 = 2.223 * 2 * 149.63, 2.072 * 2 * 149.63    # ranges of series F
dW = sed.sed_sharp(90, E, nu, R1C, K_1=dK1, K_3=dK3, R_3=R3C)
cWdW = sed.c_W(-1) * dW
W_A, k, *_ = sed.BANDS_BLY2011["in_phase_sharp"]
N = sed.life(cWdW, W_A, k)
print(f"R1C = {R1C:.3f} mm, R3C = {R3C:.3f} mm, cW dW = {cWdW:.3f} N mm/mm3, N = {N:.3g}")
assert round(R1C, 3) == 0.327
```

Output:

```text
R1C = 0.327 mm, R3C = 1.412 mm, cW dW = 0.665 N mm/mm3, N = 1.12e+06
```

The series-F mean life at this amplitude is $2\times10^6$ cycles (Table 4). Read on the published
mean band it is $1.1\times10^6$, a factor 1.8 short. That is inside the band of Fig. 15, whose
10-90 % width $T_W = 2.25$ in energy is a factor of about 12 in life with $k = 3.05$.

## Comparison capabilities and outputs

The module returns numbers only: averages, radii, $e$-coefficients and lives. It is not part of
`multifat-run`, the comparison or the README ranking, because no notched dataset is imported yet.

## Verification and limitations

- **Paper reproduction** (`tests/methods/test_sed.py`). These match to the printed digit:
  - Lazzarin & Zambardi (2001) Table 1 ($\lambda_1$, $\lambda_2$; $I_1$, $I_2$ in plane stress and
    strain; $I_{d1}$, $I_{d2}$, with the printed four-decimal eigenvalues);
  - the $I_1$ tables of Lazzarin & Berto (2005) and Berto & Lazzarin (2009) for
    $\nu = 0.1$–$0.4$;
  - $e_1$, $e_2$, $e_3$ of Berto & Lazzarin (2009) Table 5;
  - the static radii of Table 4, the weld radius of Eq. (26) and the $\Delta\overline W_1$ column
    of Table 3, with $E = 206$ GPa and $R = 0.265$ mm (both assumed, the paper does not print
    them for Table 3);
  - the radii 0.28 and 0.36 mm of Berto & Lazzarin (2009) Eq. (17), and $R_c = 0.011$ mm of
    Lazzarin & Berto (2005);
  - Berto et al. (2011): $\lambda$, $e$, Eq. (7), Table 5 from Table 4 for series E-M,
    $R_{1C} = 0.327$ mm, and Table 6.
- **Blunt notches.** $H$ reproduces Tables 3-4 of Lazzarin & Berto (2005) and Berto & Lazzarin
  (2009) to the printed digit for U-notches and for 30°-60° V-notches while the crescent stays on
  the root arc.
- **Open (strict `xfail`):**
  - **Flank rows.** Once the crescent reaches the rectilinear flanks, the printed $H$ is lower
    than the integral over the printed boundary: −0.1 % (U) to −12 % (120°, $R_0/\rho = 1$).
  - **Constant offsets** at 90° (−0.41 %), 120° (+0.08 %) and 135° (−0.12 %); at 90° Table 1 also
    prints $\lambda_1 = 0.5448$ and $F = 0.7049$, which Eq. (30) does not give.
  - **Berto et al. (2011):** $R_{3C}$ is 1.412 mm against the printed 1.426; the tension series D
    of Table 5 implies $K_1/\sigma = 2.229$; Table 6 row 0.9 mm is a misprint; the $T_\sigma$ of
    Fig. 17 does not follow from its $T_W$.
  - **Other papers:** the $\Delta\overline W_2$ column of Lazzarin & Zambardi Table 3 is 8 % off,
    and $R_c = 0.035$ mm of Lazzarin & Berto (2005, −60 °C) comes out 0.0385 mm.
  - **The paper's own torsion FE value** (0.286 against 0.383 from its closed form).
- **Closed-form checks of the numerical average.** Sampled Williams and Filippi fields, on cells
  that conform to the control volume, reproduce Eq. (10) and Eq. (29) within 0.2 %. A uniform
  field gives $\sigma^2/(2E)$ in any volume.
- **FE consistency** (repository models, not a paper reproduction). Nodal stresses near the
  notch (`tests/data/notch/sed_nodes.csv`, from `tools/fe_notched/extract_sed_nodes.py`), per unit
  net stress, integrated over the exact control volume.
  - **Plate EN3B07_V** (60°, $\rho = 0.12$ mm, whole 6 mm thickness). An independent blind
    integration of the same results agrees within 0.3 %. A clipped Cartesian grid agrees within
    0.11 %.

    | $R_0$ (mm) | L1 | L2 | L1 vs L2 | mid-plane (L2) |
    | --- | --- | --- | --- | --- |
    | 0.1 | 1.046e-4 | 1.059e-4 | −1.2 % | 1.121e-4 |
    | 0.28 | 3.960e-5 | 3.945e-5 | +0.4 % | 4.144e-5 |
    | 0.5 | 2.260e-5 | 2.310e-5 | −2.2 % (strict `xfail`) | 2.417e-5 |

  - **Round bars** (meridional nodes of the revolved 3D meshes, about 160 per plane). Axial and
    torsion energies add with no coupling.

    | Case | $R_0$ (mm) | L1 vs L2, axial / torsion | FE (L2) / Eq. (29) |
    | --- | --- | --- | --- |
    | EN3B08_R125 (60°, 1.25) | 0.1 / 0.3 | −0.6 % / −0.5 %; +0.2 % / −0.1 % | 1.03 / 1.02 |
    | FAB051_V05 (90°, 0.5) | 0.1 / 0.3 | +2.1 % (strict `xfail`) / +0.4 %; −1.7 % / −1.6 % | 1.06 / 1.00 |

    Eq. (29) assumes plane strain, which a round bar is not, so that comparison is a strict
    `xfail` with no tolerance defined.
- **Scope.**
  - Linear elasticity; mode I blunt closed form; plane strain for the blunt and tabulated sharp
    expressions.
  - Mixed mode I + II at blunt notches (rotated volume) is not implemented.
  - No mean-stress correction other than $c_W$ at $R = 0$ and $-1$.

## References

- Lazzarin P., Zambardi R. (2001), A finite-volume-energy based approach to predict the static
  and fatigue behavior of components with sharp V-shaped notches, Int J Fract 112:275-298.
- Lazzarin P., Berto F. (2005), Some expressions for the strain energy in a finite volume
  surrounding the root of blunt V-notches, Int J Fract 135:161-185.
- Berto F., Lazzarin P. (2009), A review of the volume-based strain energy density approach
  applied to V-notches and welded structures, Theor Appl Fract Mech 52:183-194.
- Berto F., Lazzarin P., Yates J.R. (2011), Multiaxial fatigue of V-notched steel specimens: a
  non-conventional application of the local energy method, Fatigue Fract Engng Mater Struct
  34:921-943.
- Filippi S., Lazzarin P., Tovo R. (2002), Developments of some explicit formulas useful to
  describe elastic stress fields ahead of notches in plates, Int J Solids Struct 39:4543-4565
  (parameters through Lazzarin & Berto 2005, Table 1; not held).
