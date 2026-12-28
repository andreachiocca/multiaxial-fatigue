# Effective Critical Plane (`multifat.notch.ecp`)

> **Module:** [`ecp.py`](../../../src/multifat/notch/ecp.py) · **Sources:** Chiocca & Frendo (2024),
> [doi:10.1016/j.ijfatigue.2024.108565](https://doi.org/10.1016/j.ijfatigue.2024.108565);
> Chiocca et al. (2025), [doi:10.1016/j.ijfatigue.2024.108716](https://doi.org/10.1016/j.ijfatigue.2024.108716);
> Chiocca & Frendo (2026), [doi:10.1111/ffe.70429](https://doi.org/10.1111/ffe.70429)

## Overview

The Effective Critical Plane (ECP) method assesses notched components under uniaxial and
multiaxial, proportional and non-proportional loading. It averages the linear-elastic stress
and strain tensors over a small sphere centred on the critical node, then evaluates a
critical-plane factor (Fatemi-Socie or Smith-Watson-Topper) on the averaged tensors. The sphere
radius, the control radius $r_c$, is a material parameter, calibrated by minimising the life
scatter of at least two notched geometries. It reads a stress field, so it is a notch module
(`multifat.notch`) and not a registered case-level model. Its inputs are the nodal (or element)
tensors of unit load cases, for example from [tools/fe_notched](../../../tools/fe_notched/README.md),
and the elastic constants.

## Original formulation

The critical node $j$ is the node with the largest local critical-plane factor (2024, Eq. 3).
Node $i$ belongs to the averaging sphere when $\lVert \mathbf{x}_i - \mathbf{x}_j\rVert \le r_c$
(Eq. 4), and the averaged tensors are the arithmetic means over the $N$ nodes in the sphere
(Eqs. 5-6):

```math
\bar{\boldsymbol\sigma} = \frac{1}{N}\sum_i \boldsymbol\sigma_i\,\mathrm{IND}(\lVert \mathbf{x}_i - \mathbf{x}_j\rVert \le r_c),
\qquad
\bar{\boldsymbol\varepsilon} = \frac{1}{N}\sum_i \boldsymbol\varepsilon_i\,\mathrm{IND}(\lVert \mathbf{x}_i - \mathbf{x}_j\rVert \le r_c).
```

Chiocca & Frendo (2026, after Eq. 3) add that the arithmetic mean holds for a uniform mesh
around the notch; otherwise element volumes must be used as weights, and the refined region must
cover at least the sphere. The factors on the averaged tensors under the load $F$ (Eqs. 7-8) are

```math
\widetilde{FS} = \frac{\Delta\tilde\gamma_{max}}{2}F + k\frac{\Delta\tilde\gamma_{max}}{2\sigma_y}\tilde\sigma_n F^2,
\qquad
\widetilde{SWT} = \frac{\Delta\tilde\varepsilon_{max}}{2}\tilde\sigma_n F^2 ,
```

with $\Delta\tilde\gamma_{max}$ and $\tilde\sigma_n$ (or $\Delta\tilde\varepsilon_{max}$) from the
averaged unit-load tensors. The shear amplitude of non-proportional paths is the minimum
circumscribed circle (2024 and 2025 papers; the 2024 paper uses the maximum path half perimeter
for its 90° out-of-phase tests). The control radius minimises the scatter of the calibration
tests (2026, Eqs. 6-7):

```math
S(r_c) = \operatorname{std}\left(\log N_{f,exp} - \log N_{f,pred}(r_c)\right), \qquad
r_c^\star = \arg\min_{r_c} S(r_c),
```

and the design curve is the power law $\widetilde{CP} = A N_f^{b}$ at $r_c^\star$. For complex
notches (pores), the 2025 paper visits nodes in decreasing order of the local factor and keeps
the largest ECP; the search stops at the first node $j$ with
$CP_j \le \max_k \widetilde{CP}_k(r_c)$ (Eqs. 12-13).

## Repository implementation

`in_sphere`, `sphere_count`, `nodal_average`, `volume_average`, `harmonic_tensors`,
`cp_factor`, `local_cp_factors`, `critical_node`, `ecp_factor`, `max_ecp_search`,
`fit_design_curve`, `scatter_curve`, `calibrate_control_radius` and
`calibrate_radius_and_constant` implement the steps above. `cp_factor` runs the repository plane
methods `FatemiSocie`, `SWT` and `Findley` through the refined plane search of `multifat.eval`.

**Repository choices**

- **Plane rules.** FS takes the plane of largest shear-strain amplitude, SWT the plane of largest
  normal-strain range. Both clip the largest normal stress at zero; the papers do not clip.
- **FS scale.** FS is $\gamma_a(1 + k\sigma_n/\sigma_y)$ with $\gamma_a$ the engineering shear
  amplitude (Fatemi & Socie 1988, Eq. 8). The authors' published ECP values are consistent with
  half of it. This constant changes $A$ only, not $r_c^\star$ nor any life. The scale and the
  value of $k$ used for the GJS data (not printed in the 2025 paper) are open with the maintainer.
- **Loading.** Constant amplitude, $F_k(t) = F_{m,k} + F_{a,k}\sin(\omega t - \varphi_k)$ on each
  unit case $k$. On each plane the shear path is then an ellipse; its minimum circumscribed circle
  has the major axis as diameter, which is the repository `longest_chord` range. The maximum path
  half perimeter is not implemented.
- **Strains.** The averaged strain is the Hooke strain of the averaged stress, exact for one
  isotropic linear-elastic material.
- **Volume weighting.** `volume_average` weights element-average tensors whose centroids lie in
  the sphere. Both means raise `UnderResolvedSphereError` below `min_count` points. A count above
  it does not prove the mesh uniform: an arithmetic mean on a graded mesh is biased towards the
  finer region.
- **2D axisymmetric models.** The GJS analyses of the 2025 paper used 2D axisymmetric models with
  a circular area (maintainer, 2026-12-23). Give the meridional nodes with $z = 0$ ($x$ radius,
  $y$ axis, the torsion shear $\tau_{y\theta}$ in the `S_yz` slot): the sphere test then selects
  the circle of radius $r_c$, and the arithmetic mean holds on a uniform mesh.
- **3D revolved meshes are not usable.** The `notched_bar` models of `tools/fe_notched` are
  revolved in 48 sectors of 7.5° (about 0.46 mm at the root) and list corner nodes only. A sphere
  of $r_c \le 0.3$ mm holds no element centroid, so `volume_average` refuses it, and only a few
  meridional nodes of a graded mesh, so the nodal mean is biased. Use 2D axisymmetric (or
  uniformly refined) models and set `min_count`.
- **Design curve.** Least squares of $\ln\widetilde{CP}$ on $\ln N_f$, lives from
  $N_f = (\widetilde{CP}/A)^{1/b}$. The papers do not state the regression direction; this one
  reproduces the published Zenodo lives to $10^{-14}$.
- **Scatter.** $S$ is the sample standard deviation ($n-1$) of the natural-log residuals (the
  2026 paper writes log10; the arg min is the same). The scatter index is
  $T_{ECP} = \exp(2zS\lvert b\rvert)$, the ratio of the P10 and P90 curves, with $z$ the 90 %
  normal quantile (the authors' script rounds it to 1.282).
- **Ties.** $r_c^\star$ is the grid value of least $S$, the smaller radius on a tie; the
  critical node is the lowest index among tied maxima.
- **Findley (repository extension).** `criterion="FIN"` evaluates
  $\tau_a + k_{FI}\,\sigma_{n,\max}$ on the averaged tensors with the repository Findley plane
  method (signed $\sigma_{n,\max}$, plane of largest value). The papers apply FS and SWT only and
  state that the approach "can be easily adapted to other critical plane formulations" (Chiocca
  et al. 2025, Section 2). The shear amplitude is the minimum circumscribed circle of the papers
  (`longest_chord`), not the `rss` default of the plain FIN model; both agree under proportional
  loading.
- **CAIM (repository extension).** `criterion="CAIM"` evaluates the repository CAIM criterion
  (Böhme, Papuga & Lange 2026) on the averaged tensors. Its coefficients follow from the plain
  limits (`Sigm1`, `Taum1`, and `Sig0`, `Tau0` or their estimates from `Su`) as CAIM prescribes;
  only $r_c$ is calibrated. CAIM has no life law here, so its index $\sigma_{eq}/f_{-1}$ takes the
  design curve $A N_f^b$ of the other factors. Its material scope ($f_{-1} \ge t_{-1}$) applies.
- **Joint calibration of $r_c$ and the constant.** `calibrate_radius_and_constant` extends
  Eq. (7) of the 2026 paper to $(k^\star, r_c^\star) = \arg\min S(k, r_c)$ on a grid, for the
  constant of FS ($k_{FS}$) or Findley ($k_{FI}$); `JointCalibration.on_bound` flags a minimum on a
  grid edge. The constant then enters through the notch calibration sets, not through plain
  specimens.
- **Not implemented.** The life-dependent control radius of the authors' script, which the papers
  do not describe.
- Units: lengths in mm, stresses in MPa.

## Material constants and inputs

| Symbol | Python name | Unit | Source | Required |
| --- | --- | --- | --- | --- |
| $r_c$ | `r_c` | mm | calibrated, Eq. (7) of the 2026 paper | always |
| $E$, $\nu$ | `E`, `nu` | MPa, – | elastic constants of the FE model | always |
| $k$, $\sigma_y$ | `k_FS`, `Sy` | –, MPa | FS constant and monotonic yield strength | FS |
| $k_{FI}$ | `k_FI` | – | Findley constant (repository extension) | FIN |
| $f_{-1}$, $t_{-1}$, $f_0$, $t_0$, $S_u$ | `Sigm1`, `Taum1`, `Sig0`, `Tau0`, `Su` | MPa | plain limits (CAIM, repository extension) | CAIM |
| $\mathbf{x}_i$, $\boldsymbol\sigma_i$ | `x_i`, `S_hist` | mm, MPa per unit load | linear-elastic FE, unit load cases | always |
| $V_i$ | `volume` | mm$^3$ | element volumes (volume-weighted mean) | optional |
| $F_{a,k}$, $F_{m,k}$, $\varphi_k$ | `F_a`, `F_m`, `phi` | load unit, degrees | loading of each unit case | always |
| $A$, $b$ | `DesignCurve.A`, `DesignCurve.b` | –, – | design curve at $r_c^\star$ | life |

## Calibration

1. **Authors.** Fully reversed axial tests on at least two notched geometries of different
   severity; $r_c^\star$ on a grid (0 to 0.7 mm in 2024), high-cycle data only ($N_f > 3\times10^4$
   in 2024). Published values: En3B $r_c$ = 0.20 mm (FS) and 0.25 mm (SWT); EN-GJS-600-3 0.12 mm
   (FS) and 0.14 mm (SWT); S355 HAZ/WM 0.06 mm, base metal 0.10 mm (FS) and 0.13 mm (SWT).
2. **Repository.** `calibrate_control_radius` takes the ECP factor of every calibration test at
   every trial radius and returns $r_c^\star$, $S(r_c)$ and the design curve;
   `calibrate_radius_and_constant` does the same on a grid of $(k, r_c)$ pairs for FS and
   Findley. Nothing is fitted silently. `examples/notched_evaluation.py` applies them to the
   repository datasets and FE (the authors' polynomials are never used there).
3. **Authors' inputs.** The unit-load polynomials of the 2024 FS calibration (V notch and 8 mm
   hole) from the authors' repository, relicensed MIT by the copyright holder, are in
   `tests/data/ecp/`. They reproduce the published $\widetilde{FS}$ at $r_c = 0.2004$ mm, but
   their scatter curve is minimal at $r_c = 0.219$ mm, not 0.20 mm (strict `xfail`, open).
4. **Records.** The published ECP values and lives of the tests are in
   `tests/data/papers/chiocca_frendo_2024_ecp_zenodo.csv` and
   `tests/data/papers/chiocca_2025_ecp_gjs_zenodo.csv` (Zenodo, CC BY 4.0).

## Worked example

En3B, FS at $r_c = 0.20$ mm, calibration on the V notch and 8 mm hole at $R=-1$ (2024 paper,
Zenodo data). The fit returns the printed scatter of Table 4 and the published expected lives.

```python
import numpy as np
from multifat.notch import ecp

# IJF 108565, Zenodo 10.5281/zenodo.12721131: FS~ at r_c = 0.20 mm of the calibration tests
N_f = [54368.21236, 205935.5623, 246266.9075, 715477.0246, 1624734.328, 1860847.501,   # V notch
       49582.37603, 85835.26308, 94737.72196, 278724.3922, 625160.6386, 689935.7974]   # hole 8 mm
FS = [0.00244006576163386, 0.00164713500808032, 0.00163398504268627, 0.00108221191945699,
      0.000955084401412017, 0.000954814037597309, 0.00196856375171647, 0.0017687763218824,
      0.00176895666583348, 0.0014629058174658, 0.00126454871318319, 0.00117201648569465]
curve = ecp.fit_design_curve(FS, N_f)
print(f"A = {curve.A:.5f}, b = {curve.b:.4f}, T_ECP = 1:{curve.T_ECP:.3f}")
assert round(curve.T_ECP, 3) == 1.202                       # Table 4, calibration dataset
print(f"N_fe(FS~ = 0.00244) = {curve.life(0.00244006576163386):.0f}")  # Zenodo: 29553

# ECP of a uniform field equals the local factor (R = -1 tension, 200 MPa)
x = np.random.default_rng(0).uniform(-0.3, 0.3, (200, 3))
T = np.broadcast_to(np.diag([1.0, 0.0, 0.0]), (200, 1, 3, 3))
swt = ecp.ecp_factor(x, T, np.zeros(3), 0.14, [200.0], "SWT", E=174000.0, nu=0.27)
assert abs(swt - 200.0**2 / 174000.0) < 1e-12
print(f"SWT~ = {swt:.4f} MPa")
```

Output:

```text
A = 0.02591, b = -0.2295, T_ECP = 1:1.202
N_fe(FS~ = 0.00244) = 29553
SWT~ = 0.2299 MPa
```

## Comparison capabilities and outputs

The module returns numbers only: averaged tensors, ECP factors, the scatter curve, $r_c^\star$,
the design curve and lives. It is not part of `multifat-run`, the comparison or the README
ranking, because no notched dataset is imported yet.

## Verification and limitations

- **Paper reproduction** (`tests/methods/test_ecp.py`, published ECP values only, no FE):
  - 2024: the fit on the calibration sets returns all 318 published expected lives (FS and SWT)
    to $10^{-9}$, the FS calibration scatter 1.202, and the 21 single-dataset scatters of Table 4
    within one unit of the last printed digit;
  - 2025: all published lives within the three-digit rounding of the data, and $T_{ECP}$ 1.177
    and 1.246 against the printed 1.17 and 1.25;
  - 2026: Table 6, $\widetilde{CP}(2\times10^6) = A(2\times10^6)^b$.
- **Open (strict `xfail`).** The authors' calibration polynomials give $r_c^\star = 0.219$ mm
  ($S = 0.258$) against the published 0.20 mm ($S = 0.313$ there). Table 4 of 2024 prints 1.318 for the SWT calibration scatter, but
  the published SWT values give 1.3255. The "prevision dataset" scatters (1.773 and 4.549) are not
  reproduced by any pooling of the published datasets that was tried.
- **Closed forms.** 2D axisymmetric circle average of a linear field at a free edge (half-disc
  centroid $4r_c/3\pi$), uniform field ($\widetilde{CP}$ = local value for any $r_c$), $r_c\to0$,
  tension and torsion values, the load scaling of Eqs. (7)-(8), the iterative search and a
  constructed calibration.
- **FE consistency** (our FE, not the authors'). The repository V-notch model gives unit-load
  ECP factors 2.1 (SWT) and 2.6 (FS linear term) times those implied by the published values
  (strict `xfail`). Its mesh is graded in the plane and has nodes only every 0.375 mm through the
  thickness, whereas the authors used a uniform 0.02 mm mesh. The 8 mm hole model holds one node
  within 0.20 mm and is refused. The GJS bars are revolved in 7.5° sectors (about 0.46 mm at the
  root), so a sphere of $r_c \le 0.3$ mm holds no element centroid. The repository models need
  refinement over the sphere before they can calibrate $r_c$.
- **Scope.** Linear elasticity, constant-amplitude sinusoidal loads of one frequency, one
  isotropic material.

## References

- Chiocca A., Frendo F. (2024), Fatigue assessment of structural components through the Effective
  Critical Plane factor, Int J Fatigue 189:108565.
- Chiocca A., Pedranz M., Zanini F., Carmignato S., Fontanari V., Benedetti M., Frendo F. (2025),
  Application of the Effective critical plane approach for the fatigue assessment of ductile cast
  iron under multiaxial and non-proportional loading conditions, Int J Fatigue 192:108716.
- Chiocca A., Frendo F. (2026), Fatigue assessment of welded joints subjected to multiaxial
  loading conditions through the Effective Critical Plane approach, Fatigue Fract Eng Mater Struct,
  doi:10.1111/ffe.70429.
- Frendo F., Chiocca A., Sgamma M. (2025), A perspective on the structural integrity of notched
  components through the Effective Critical Plane approach, Eng Fail Anal 175:109517.
