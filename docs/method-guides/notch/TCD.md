# Theory of Critical Distances, Point and Line Methods (`multifat.notch.tcd`)

> **Module:** [`tcd.py`](../../../src/multifat/notch/tcd.py) · **Sources:** Taylor (1999),
> [doi:10.1016/S0142-1123(99)00007-9](https://doi.org/10.1016/S0142-1123(99)00007-9);
> Susmel & Taylor (2007), [doi:10.1111/j.1460-2695.2007.01122.x](https://doi.org/10.1111/j.1460-2695.2007.01122.x)

## Overview

The TCD is a stress-based method for notched components under uniaxial (Mode I) fatigue. It
compares an effective stress, taken from the linear-elastic maximum principal stress near the
notch root, with the plain-specimen strength. It reads a stress field, not a stress state.
For that reason it is a notch module (`multifat.notch`) and not a registered case-level model:
the workbook pipeline has no notched specimens yet. Its inputs are a bisector stress profile
(for example from [tools/fe_notched](../../../tools/fe_notched/README.md)) and the
plain-specimen properties.

## Original formulation

Taylor (1999) defines the characteristic length from the plain fatigue limit and the threshold
stress intensity factor, both at the same load ratio:

```math
L = \frac{1}{\pi}\left(\frac{\Delta K_{th}}{\Delta\sigma_0}\right)^2 .
```

The notch fatigue limit is reached when the effective stress equals the plain fatigue limit.
$\sigma_1(r)$ is the maximum principal stress at distance $r$ from the root along the bisector
($\theta = 0$):

```math
\text{PM: } \sigma_\mathrm{eff} = \sigma_1(r = L/2), \qquad
\text{LM: } \sigma_\mathrm{eff} = \frac{1}{2L}\int_0^{2L}\sigma_1(r)\,\mathrm{d}r .
```

These are Eqs. (12)-(13) of Taylor (1999) and Eqs. (1)-(2), (4) of Susmel & Taylor (2007).

Susmel & Taylor (2007) extend the method to the medium-cycle regime. The length becomes a power
function of the life, $L_M(N_f) = A N_f^{B}$ (Eq. 6), and the life is the $N_f$ that satisfies
the plain Wöhler curve $N_f = N_A(\sigma_A/\sigma_\mathrm{eff})^k$ (Eq. 13), with
$\sigma_\mathrm{eff}$ computed at $L_M(N_f)$. The paper solves this by the fixed-point iteration
of Fig. 4. $A$ and $B$ come from one of two strategies:

1. **Static and fatigue-limit lengths** (Eqs. 7-9). $L_M(N_S) = L_S$ with
   $L_S = (K_{Ic}/\sigma_\mathrm{UTS})^2/\pi$ (Eq. 5), where $N_S$ is the plain-curve life at
   $\sigma_S = (1-R)\sigma_\mathrm{UTS}/2$. $L_M(N_0) = L$ at the life $N_0$ of the plain fatigue
   limit.
2. **Two calibration curves**, a plain and a notched one (Fig. 3). At each of two lives the
   Point Method argument gives $L = 2r^\ast$, where $\sigma_1(r^\ast)$ times the notched nominal
   amplitude equals the plain amplitude. The paper uses $10^4$ and $2\times10^6$ cycles.

## Repository implementation

`characteristic_length`, `static_length`, `effective_stress` (PM, LM), `woehler_life`,
`length_curve`, `static_fatigue_length_curve`, `pm_length`, `two_curve_length_curve` and
`predict_life` implement the equations above on a sampled profile `r`, `sigma_1`. The profile
starts at the root and is given per unit nominal stress.

**Repository choices**

- The life equation of Fig. 4 is solved by bisection on $\ln N_f$ within `N_bounds` (default
  $10^3$–$10^8$). The residual is monotonic when $B<0$ and $\sigma_1$ decreases from the root, so
  the root is unique and equals the published fixed point whenever the iteration converges.
- $\sigma_1$ is interpolated linearly between samples, and the LM integral uses the trapezoidal
  rule.
- The Area Method (Eq. 3) needs the two-dimensional field and is not implemented.
- Units: lengths in mm, $K_{th}$ and $K_{Ic}$ in MPa m$^{0.5}$. $K_{th}$ and $\sigma_0$ must use
  the same convention (both ranges or both amplitudes).
- Bisector profiles from `tools/fe_notched` are read at mid-thickness of the 3D model. The
  paper's FE model is not described in detail; see *Verification and limitations*.

## Material constants and inputs

| Symbol | Python name | Unit | Source | Required |
| --- | --- | --- | --- | --- |
| $\Delta K_{th}$ | `K_th` | MPa m$^{0.5}$ | threshold test at the design load ratio | high-cycle, strategy 1 |
| $\sigma_0$ | `sigma_0` | MPa | plain fatigue limit at the same load ratio | high-cycle, strategy 1 |
| $K_{Ic}$ | `K_Ic` | MPa m$^{0.5}$ | fracture toughness | strategy 1 |
| $\sigma_\mathrm{UTS}$ | `su` | MPa | tensile test | strategy 1 |
| $\sigma_A$, $k$, $N_A$ | `sigma_A`, `k`, `N_A` | MPa, –, cycles | plain (and notched) Wöhler curves | medium-cycle |
| $A$, $B$ | `A`, `B` | mm, – | calibrated, Eq. (6) | medium-cycle |
| $\sigma_1(r)$ | `r`, `sigma_1` | mm, MPa/MPa | linear-elastic FE along the bisector | always |

## Calibration

1. **Authors.** $L$ from $\Delta K_{th}$ and $\sigma_0$. For finite life, the two-curve strategy
   with a sharp notch is recommended over the static strategy: for En3B the static strategy
   predicted poorly at $R = 0.1$ (Susmel & Taylor 2007, p. 576-577).
2. **Repository.** Both strategies are functions; nothing is fitted silently. The calibration
   notch's profile must come from the same FE modelling as the assessed notches.
   `two_notch_length` gives $L$ and the reference strength where the stress-distance curves of
   two notches at their amplitudes of equal life cross (PM argument of Fig. 2), for materials
   whose plain specimens cannot calibrate the method (ductile cast iron: defect-driven plain
   failures); `examples/notched_evaluation.py` uses it at two lives to obtain $L_M(N_f)$ and the
   reference curve.
3. **Records.** The calibration constants used in the tests are in
   `tests/data/papers/susmel_taylor_2007_en3b.csv`, and the V-notch profile in
   `tests/data/notch/en3b07_bisector.csv`.

## Worked example

En3B at $R=-1$ (Susmel & Taylor 2007, Tables 1, 2 and 4), static and fatigue-limit strategy,
Eqs. (14)-(16). The paper rounds $N_S$ to 35 cycles before Eq. (16).

```python
from multifat.notch import tcd

L_S = tcd.static_length(97.4, 638.5)                 # Eq. (14): 7.41 mm
N_S = tcd.woehler_life(638.5, 197.5, 9.34)           # sigma_S = sigma_UTS at R = -1
N_0 = tcd.woehler_life(206.3, 197.5, 9.34)           # Eq. (15): 1 331 079 cycles
A, B = tcd.length_curve(round(N_S), 7.41, round(N_0), 0.485)
print(f"L_S = {L_S:.2f} mm, N_S = {round(N_S)}, N_0 = {round(N_0)}, A = {A:.1f} mm, B = {B:.3f}")
assert (round(A, 1), round(B, 3)) == (18.6, -0.259)  # Eq. (16)

# Line Method of a linear profile: closed form a - b L
r = [0.0, 1.0, 2.0, 3.0]
s1 = [4.0 - 0.5 * x for x in r]
assert abs(tcd.effective_stress(r, s1, 1.2, "LM") - (4.0 - 0.5 * 1.2)) < 1e-12
```

Output:

```text
L_S = 7.41 mm, N_S = 35, N_0 = 1331079, A = 18.6 mm, B = -0.259
```

## Comparison capabilities and outputs

The module returns numbers only: effective stresses, lengths, $A$, $B$ and lives. It is not
part of `multifat-run`, the comparison or the README ranking, because no notched dataset is
imported yet. Integration waits for the notched-data format.

## Verification and limitations

- **Paper reproduction** (`tests/methods/test_tcd.py`). These quantities follow from the printed
  tables and match to the printed precision:
  - Eq. (14) and Table 4 lengths (within the rounding of $\Delta K_{th}$);
  - $N_S$, $N_0$ and $\sigma_S$;
  - Eqs. (16) and (21).
- **FE consistency of the two-curve strategy.** The repository V-notch profile (3D, mesh level 2,
  mid-thickness, $K_{tg} = 16.7$ against the published 16.2) gives the stress implied by Eq. (17),
  $R = -1$, within 0.35 % at $10^4$ and $2\times10^6$ cycles. It recovers $L(10^4) = 2.88$ mm and
  $L(2\times10^6) = 0.475$ mm, against 2.89 and 0.472 from Eq. (17).
- **Eq. (22), $R = 0.1$.** At $10^4$ cycles the implied stress is 3.0 % above the repository
  profile, which rounding of $A$ and $B$ cannot explain. This is a strict `xfail`, open with the
  maintainer.
- **Table 5 (high-cycle errors)** is not used as a test, because it depends on the authors' FE.
  With the repository profiles, $L = 0.485$ mm and the notched strengths of Tables 2-3:

  | Notch | PM paper | PM repository | LM paper | LM repository |
  | --- | --- | --- | --- | --- |
  | V | −8.4 % | +1.8 % | −15.4 % | −4.8 % |
  | U | +9.1 % | +8.2 % | −6.9 % | −7.8 % |
  | Hole 8 mm | +22.2 % | +27.4 % | +10.5 % | +15.5 % |
  | Hole 3.5 mm | +20.6 % | +25.5 % | +4.8 % | +9.4 % |

  - **Holes.** The repository gross factors are 3.57 and 3.19 against 3.4 and 3.1. 3.4 matches
    Heywood's plane-stress value, so the authors probably used a 2D model. The mid-thickness
    of a 6 mm plate raises the peak by 3-5 %, which explains the hole rows.
  - **V notch.** The V row is internally inconsistent with Eq. (17) of the same paper, whatever
    the FE: Eq. (17) with Table 2 implies $\sigma_1(0.236\ \text{mm}) = 4.115$ per unit gross
    stress, while the Table 5 error implies $\sigma_1(0.2425\ \text{mm}) = 3.655$. That is an
    11 % drop over 6.5 µm, where a notch profile drops about 0.4 %. Unless the two parts used
    different FE models (the paper does not say), the V row is a likely error. It is a strict
    `xfail`, as is Eq. (22), by the maintainer's decision; confirming it needs the authors.
- **Scope.** Uniaxial Mode I loading, linear elasticity, small-scale yielding. Torsion needs the
  Mode III length $L_T$ (Santus et al. 2021), and multiaxial loading needs MWCM + TCD (Susmel &
  Taylor 2003, 2008). Neither is implemented here.

## References

- Taylor D. (1999), Geometrical effects in fatigue: a unifying theoretical model, Int J Fatigue
  21:413-420.
- Susmel L., Taylor D. (2007), A novel formulation of the theory of critical distances to estimate
  lifetime of notched components in the medium-cycle fatigue regime, Fatigue Fract Engng Mater
  Struct 30:567-581.
- El Haddad M.H., Topper T.H., Smith K.N. (1979), Prediction of non propagating cracks, Eng Fract
  Mech 11:573-584.
