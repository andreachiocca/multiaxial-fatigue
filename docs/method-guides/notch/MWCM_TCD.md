# Modified Wöhler Curve Method with the Theory of Critical Distances (`multifat.notch.mwcm_tcd`)

> **Module:** [`mwcm_tcd.py`](../../../src/multifat/notch/mwcm_tcd.py) · **Sources:** Susmel &
> Taylor (2003), [doi:10.1046/j.1460-2695.2003.00683.x](https://doi.org/10.1046/j.1460-2695.2003.00683.x);
> Lazzarin & Susmel (2003), [doi:10.1046/j.1460-2695.2003.00723.x](https://doi.org/10.1046/j.1460-2695.2003.00723.x);
> Susmel (2008), [doi:10.1111/j.1460-2695.2008.01228.x](https://doi.org/10.1111/j.1460-2695.2008.01228.x);
> Susmel & Taylor (2008), [doi:10.1111/j.1460-2695.2008.01296.x](https://doi.org/10.1111/j.1460-2695.2008.01296.x)

## Overview

The MWCM + TCD assesses notched components under multiaxial fatigue loading. It applies the
Modified Wöhler Curve Method (MWCM, a critical-plane criterion on the shear stress amplitude and
the stress normal to the plane) to the linear-elastic stress state at the critical distance of
the Point Method (PM) from the notch root, along the focus path (the notch bisector). In the
high-cycle regime the distance is $L/2$, with the material length $L$ of the TCD (Susmel &
Taylor 2003). In the medium-cycle regime it is $L_M(N_f)/2$, with $L_M = A N_f^B$ (Susmel &
Taylor 2008). The tensor history at a point is superposed from linear-elastic unit load cases,
which keeps the phase between loads.

The plain-specimen MWCM is the registered model [MWCM](../MWCM.md) (Susmel & Lazzarin 2002). This
notch module reuses its plane search and reference shear, and adds the mean stress sensitivity
index $m$, the limit ratio $\rho_\mathrm{lim}$, the finite-life curves $k_\tau(\rho)$ and the
critical distance. It is not a registered case-level model: no notched dataset is imported yet.

## Original formulation

On the plane of maximum shear stress amplitude $\tau_a$ (among tied planes, the one of largest
$\sigma_{n,\max}$, Susmel 2008, p. 296) the effective critical-plane stress ratio is (Susmel 2008,
Eq. 10; Susmel & Taylor 2008, Eq. 4):

```math
\rho_\mathrm{eff} = \frac{m\,\sigma_{n,m} + \sigma_{n,a}}{\tau_a}, \qquad
R_{CP} = \frac{\sigma_{n,\min}}{\sigma_{n,\max}} .
```

With $m = 1$ and fully reversed loading this is the $\rho = \sigma_{n,\max}/\tau_a$ of Susmel &
Taylor (2003), Eq. (4). The modified Wöhler curves are linear in $\rho_\mathrm{eff}$ (Susmel &
Taylor 2008, Eqs. 6-9; Lazzarin & Susmel 2003, Eqs. 5-6):

```math
k_\tau(\rho_\mathrm{eff}) = a\,\rho_\mathrm{eff} + b, \quad
\tau_{A,\mathrm{Ref}}(\rho_\mathrm{eff}) = \alpha\,\rho_\mathrm{eff} + \beta, \quad
a = k_\tau(1) - k_\tau(0),\; b = k_\tau(0),\; \alpha = \frac{\sigma_A}{2} - \tau_A,\; \beta = \tau_A ,
```

calibrated on the fully reversed uniaxial ($\rho = 1$) and torsional ($\rho = 0$) plain curves at
$N_A$ cycles. Susmel (2008) writes the same laws with the letters swapped ($k = \alpha\rho +
\beta$, $\tau_\mathrm{Ref} = a\rho + b$). The mean stress sensitivity index comes from a third
limit at $R_{CP} > -1$ (Susmel & Taylor 2008, Eq. 10):

```math
m = \frac{\tau_a^*}{\sigma_{n,m}^*}\left(2\,\frac{\tau_0 - \tau_a^*}{2\tau_0 - \sigma_0}
- \frac{\sigma_{n,a}^*}{\tau_a^*}\right).
```

Above the limit ratio (Susmel 2008, Eq. 7; Susmel & Taylor 2008, Eq. 11; Lazzarin & Susmel 2003,
Eq. 8) the ratio is held at the limit, for both curves (Susmel & Taylor 2008, Fig. 2b and
Fig. 7):

```math
\rho_\mathrm{lim} = \frac{\tau_A}{2\tau_A - \sigma_A}, \qquad
\rho_\mathrm{eff} > \rho_\mathrm{lim} \Rightarrow \rho_\mathrm{eff} = \rho_\mathrm{lim} .
```

The life and the critical distance are (Susmel & Taylor 2008, Eqs. 12, 3 and 13):

```math
N_f = N_A\left[\frac{\tau_{A,\mathrm{Ref}}(\rho_\mathrm{eff})}{\tau_a}\right]^{k_\tau(\rho_\mathrm{eff})},
\qquad L_M = A N_f^{B}, \qquad \frac{A\,N_{f,e}^{B}}{2} - r = 0 .
```

Fig. 7 of Susmel & Taylor (2008) scans the focus path from the root outwards and stops at the
first $r$ where $L_M(N_f(r))/2 = r$. At the fatigue limit the condition is $\tau_a \le
\tau_{A,\mathrm{Ref}}(\rho)$ at $r = L/2$ (Susmel & Taylor 2003, Eq. 5; Susmel 2008, Eq. 6), with
the stress error $E = (\tau_a - a\rho_\mathrm{eff} - b)/b$, $b = \tau_0$ (Susmel 2008, Eq. 12).
Lazzarin & Susmel (2003), Eqs. (9)-(10), define the life error index $E_N = N_f/N_{f,e} - 1$ if
$N_f > N_{f,e}$, $1 - N_{f,e}/N_f$ otherwise.

## Repository implementation

- `MWCMConstants` holds $\sigma_A$, $\tau_A$, $k_\tau(1)$, $k_\tau(0)$, $N_A$ and $m$ (`m_MWCM`), and
  derives $a$, $b$, $\alpha$, $\beta$ (`a_MWCM` ... `beta_MWCM`) and $\rho_\mathrm{lim}$. The suffix
  keeps the bare symbols free for the concepts they already name ([notation](../../notation.md),
  rule 2).
- Equations: `effective_ratio` (Eq. 4), `limit_ratio` (Eq. 11), `reference_shear` and
  `inverse_slope` (Eqs. 6-9 with the cap), `mean_stress_sensitivity` (Eq. 10), `life` (Eq. 12),
  `stress_error` and `life_error_index`.
- Stress state: `harmonic_tensors` superposes unit load cases $F_i(t) = F_{i,m} + F_{i,a}\sin(\omega
  t - \delta_i)$ into `S_mean`, `S_sin`, `S_cos`. `tensors_at` interpolates the unit-case tensors
  along the focus path.
- Critical plane: `critical_plane` returns $\tau_a$, $\sigma_{n,m}$, $\sigma_{n,a}$ and the normal,
  with `plane_rule="band"` (default, see below) or `"strict"` (the papers' rule). `assess`
  evaluates one history, `assess_at` the point at a given distance (high cycle: $L/2$), and
  `predict_life` solves Eq. (13).
- Calibration: `calibrate_length_curve` gives $A$ and $B$ of $L_M = A N_f^B$ from the user's FE
  profile of the calibration notch and the plain and notched fully reversed uniaxial curves.

**Repository choices**

- **Plane search.** The repository search of the plain MWCM: 522-plane grid, seeds, refinement and
  `mcc` shear amplitude ([shear amplitude](../../shear-amplitude.md)). For the single-harmonic
  histories of this module the `mcc` amplitude equals the maximum-chord amplitude of Susmel (2008,
  p. 302). Among the planes tied on $\tau_a$ (`TIE_RTOL`) the one of largest $\sigma_{n,\max}$ is
  kept, as Susmel (2008, p. 296) prescribes, then the larger damage. This is `plane_rule="strict"`.
- **Near-tied planes (`plane_rule="band"`, default).** This is a repository departure from the
  papers; see *Near-tied critical planes* below.
- **Cap.** The cap at $\rho_\mathrm{lim}$ applies to $k_\tau$ and $\tau_{A,\mathrm{Ref}}$
  (`cap=True`). `cap=False` gives the uncapped laws of Susmel & Taylor (2003), which applied no
  cap (their Table 4 reaches $\rho = 4.79$).
- **Material scope.** $\rho_\mathrm{lim}$ needs $2\tau_A > \sigma_A$; otherwise
  `MaterialScopeError`.
- **Clipping of m.** Eq. (10) can give $m$ outside [0, 1]. Susmel (2008, p. 300) states that $m$
  ranges between 0 and 1, and his Table 1 prints 1.00 where Eq. (10) gives 1.18 (St35) and 1.03
  (34Cr4 (2)), so $m$ is clipped (`clip=False` returns Eq. 10 as computed).
- **Interpolation and root finding.** Tensors are interpolated linearly between the profile
  samples. The life follows Fig. 7: a scan of the samples from the root for the first sign change
  of $A N_f(r)^B/2 - r$, refined by bisection on $r$ (`tol`, default $10^{-6}$ mm).
- **Calibration.** $L_M(N_f)$ and the MWCM are calibrated on fully reversed curves only (Susmel &
  Taylor 2008, p. 1055); mean stresses act through $m$. $A$ and $B$ are always calibrated on the
  user's own FE and curves (`calibrate_length_curve`); the published En3B values serve only to
  check the formula. The two calibration lives are not printed in the paper: the default is
  $10^4$ and $N_A$, the ends of the medium-cycle range it addresses.
- **Error index.** The default stress error is $(\tau_a - \tau_{A,\mathrm{Ref}})/
  \tau_{A,\mathrm{Ref}}$, the error of Susmel & Taylor (2003), Table 4. It measures the overstress
  relative to the strength that the criterion assigns to the assessed $\rho_\mathrm{eff}$, and we
  judge it more physical than the normalisation by the constant $\tau_0$ of Susmel (2008), Eq. (12),
  which under-states the relative error where $\tau_{A,\mathrm{Ref}}$ is small (large
  $\rho_\mathrm{eff}$). Both are published definitions, not ours; `assess` returns both (`E`,
  `E_tau_0`).
- **Units.** Lengths in mm, stresses in MPa.

**Near-tied critical planes**

The MWCM selects the plane of maximum $\tau_a$. Two physically different planes can carry
almost the same $\tau_a$ but very different $\rho_\mathrm{eff}$. On the 4 mm En3B notch under
90° out-of-phase loading, the 45° plane between the axial and radial directions has
$\rho_\mathrm{eff} \approx 1.0$, and the transverse plane has $\rho_\mathrm{eff} \approx 2.0$
(2.5 at $R = 0$), with a $\tau_a$ only 0.4 % smaller. The strict maximum then depends on details
of the FE that are below its accuracy ($K_t$ within 3 %), and the life changes by a factor of 20.

The question was examined on every test of Tables 1-3 and every limit of Table 5. All planes
with $\tau_a \ge 0.95\,\tau_{a,\max}$ were sampled (about 1000 to 4000 per test), and for each
$\sigma_{n,\max}$, $\sigma_{n,m}$, $\sigma_{n,a}$, $\rho_\mathrm{eff}$ and the life of Eq. (12) were
computed:

- **No plane in the band is closed.** No plane in the band had $\sigma_{n,\max} < 0$ over the
  cycle. None had a large $\rho_\mathrm{eff}$ from a vanishing $\tau_a$ either: in the band
  $\tau_a \ge 0.95\,\tau_{a,\max}$ by construction.
- **The most damaging plane of the band sits on its edge.** Its $\tau_a$ was 0.95 to 0.97 times
  the maximum: a plane on the slope of the maximum, where $\rho_\mathrm{eff}$ rises as $\tau_a$
  falls. Taking it would cut the in-phase lives by factors of 4 to 90 (median 0.24 for the sharp
  notch, 0.02-0.03 for the others), and the result would follow the band edge, not the mechanics.
  Such planes are not physical candidates: Stage I initiation, the basis of the MWCM, occurs where
  the shear amplitude is locally maximal.
- **Separate maxima are genuine competitors.** A separate local maximum within the band, like the
  transverse plane above, is a distinct mechanism, which a linear-elastic $\tau_a$ cannot rank
  against the strict maximum.

The default rule therefore assesses the most damaging plane among:

- the strict plane;
- the separate local maxima of $\tau_a$ with $\tau_a \ge 0.95\,\tau_{a,\max}$ and
  $\sigma_{n,\max} \ge 0$, by shortest life of Eq. (12), or largest
  $\tau_a/\tau_{A,\mathrm{Ref}}$ when no slopes are given.

Maxima within 0.2 % of the maximum (the resolution of the plane sampling) count as the maximum
itself, a point, a conjugate pair or a ridge, and follow the strict rule. A plane whose normal
stress stays compressive over the whole cycle is not admitted, because in the MWCM damage model
the normal stress acts by opening the micro/meso-crack (Susmel 2008, Fig. 5). Under proportional
loading there is a single maximum, and the band rule equals the strict rule. `band_ratio` sets
the band, and `plane_rule="strict"` restores the papers' rule.

## Material constants and inputs

| Symbol | Python name | Unit | Source | Required |
| --- | --- | --- | --- | --- |
| $\sigma_A$, $\tau_A$ | `sigma_A`, `tau_A` | MPa | fully reversed plain uniaxial and torsional curves at $N_A$ | always |
| $k_\tau(1)$, $k_\tau(0)$ | `k_tau_1`, `k_tau_0` | – | inverse slopes of the same curves | finite life |
| $N_A$ | `N_A` | cycles | reference life ($10^6$ for En3B) | always |
| $m$ | `m_MWCM` | – | Eq. (10) on a limit at $R_{CP} > -1$; 1 if not available | mean stresses |
| $A$, $B$ | `A`, `B` | mm, – | `calibrate_length_curve` on the user's FE and curves (PM, Fig. 1) | finite life |
| $L$ | `L` | mm | $(\Delta K_{th}/\Delta\sigma_0)^2/\pi$ at $R=-1$ | high cycle |
| $r$, unit tensors | `r`, `unit_tensors` | mm, MPa/unit load | linear-elastic FE along the focus path | always |
| loads | `mean`, `amplitude`, `phase_shift` | unit load, degrees | load history | always |

## Calibration

1. **Authors.**
   - The MWCM is calibrated on the fully reversed plain uniaxial and torsional curves: $a$, $b$,
     $\alpha$, $\beta$, $\rho_\mathrm{lim}$.
   - $m$ comes from a plain limit at $R_{CP} > -1$ (for En3B the $R = 0$ axial curve); without
     one, $m = 1$.
   - $L_M(N_f)$ comes from the plain and the sharpest-notch fully reversed uniaxial curves (PM
     argument, Fig. 1).
   - For En3B: $B = -0.565$, $A = 118.9$ mm, $m = 0.22$, $\rho_\mathrm{lim} = 1.407$, $N_A =
     10^6$ (Table 6).
2. **Repository.**
   - $A$ and $B$ are calibrated on the user's data with `calibrate_length_curve`: the FE profile
     of the calibration notch and the plain and notched fully reversed uniaxial curves, at
     $10^4$ cycles and $N_A$ by default. On the repository En3B FE, with the Table 4 curves, this
     gives $A = 103.9$ mm and $B = -0.5633$; the published 118.9 mm and $-0.565$ come from the
     authors' FE.
   - Every repository prediction uses the calibrated values, and the published values serve only
     the paper-reproduction tests.
   - The MWCM constants come from `MWCMConstants` and $m$ from `mean_stress_sensitivity`, so the
     whole method can be recalibrated on other data.
3. **Records.**
   - Constants used in the tests: `tests/data/papers/susmel_taylor_2008_constants.csv` and
     `susmel_2008_table1.csv`.
   - En3B bisector tensors: `tests/data/notch/en3b08_bisector_tensors.csv`, written by
     `tools/fe_notched/extract_bisector_tensors.py` with the sha256 of each listing.

## Worked example

En3B (Susmel & Taylor 2008, Tables 4 and 6): the constants, $m$ from the plain $R = 0$ limit, and
the life of an illustrative notch under 90° out-of-phase tension and torsion.

```python
import numpy as np
from multifat.notch import mwcm_tcd as mt

# En3B, Susmel & Taylor (2008) Tables 4 and 6 (N_A = 1e6)
c = mt.MWCMConstants(
    sigma_A=345.9, tau_A=268.3, k_tau_1=19.7, k_tau_0=18.7, N_A=1e6, m_MWCM=0.22
)
print(f"a = {c.a_MWCM:.1f}, b = {c.b_MWCM:.1f}, alpha = {c.alpha_MWCM:.2f}, "
      f"beta = {c.beta_MWCM:.1f}, rho_lim = {c.rho_lim:.3f}")

# m from the plain R = 0 axial limit (Eq. 10): printed 0.22
S = np.diag([303.3, 0.0, 0.0])
q = mt.critical_plane(S_mean=S, S_sin=S, S_cos=np.zeros((3, 3)))
m = mt.mean_stress_sensitivity(q.tau_a, q.sigma_n_m, q.sigma_n_a, c.sigma_A, c.tau_A)
print(f"m = {m:.3f}")

# A notch: unit axial (1) and unit torsion (2) tensors decaying from the root (illustrative)
r = np.linspace(0.0, 2.0, 81)
g = 1.0 + 2.0 * np.exp(-r / 0.2)
unit_axial = np.einsum("i,jk->ijk", g, np.diag([0.0, 1.0, 0.3]))
unit_torsion = np.einsum("i,jk->ijk", 0.5 * (1 + g), [[0, 0, 0], [0, 0, 1], [0, 1, 0]])
U = np.stack([unit_axial, unit_torsion], axis=1)

# 90 deg out-of-phase tension and torsion, R = -1, 150 and 87 MPa nominal
out = mt.predict_life(r, U, [0, 0], [150.0, 87.0], [0, 90], c, A=118.9, B=-0.565)
print(f"r = L_M/2 = {out['r']:.4f} mm, tau_a = {out['tau_a']:.1f} MPa, "
      f"rho_eff = {out['rho_eff']:.3f}, N_f,e = {out['N_f_e']:.3g}")
assert abs(out["r"] - 0.5 * 118.9 * out["N_f_e"] ** -0.565) < 1e-5  # Eq. (13)
```

Output:

```text
a = 1.0, b = 18.7, alpha = -95.35, beta = 268.3, rho_lim = 1.407
m = 0.223
r = L_M/2 = 0.0584 mm, tau_a = 187.2 MPa, rho_eff = 1.000, N_f,e = 2.1e+05
```

Table 6 prints $\alpha = -95.3$ for $172.95 - 268.3 = -95.35$.

## Comparison capabilities and outputs

The module returns numbers only: plane quantities, $\rho_\mathrm{eff}$, $\tau_{A,\mathrm{Ref}}$,
$k_\tau$, lives and errors. It is not part of `multifat-run`, the comparison or the README
ranking, because no notched dataset is imported yet. Integration waits for the notched-data
format.

## Verification and limitations

- **Paper reproduction** (`tests/methods/test_mwcm_tcd.py`). These match to the printed precision:
  - Susmel & Taylor (2003), Table 4: $\rho$, $\tau_{A,\mathrm{Ref}}$ and the error of all 12
    rows. The error is $(\tau_a - \tau_{A,\mathrm{Ref}})/\tau_{A,\mathrm{Ref}}$; the paper does not
    print it, but this definition reproduces every row. The uniaxial equivalence of Eq. (7) holds.
  - Susmel & Taylor (2008), Table 6 (En3B): $a$, $b$, $\alpha$, $\beta$ and $\rho_\mathrm{lim}$
    follow from Table 4. $m = 0.22$ comes from the plain $R = 0$ limit through the plane search
    and Eq. (10). $\rho_\mathrm{lim}$ of all four materials follows from $\alpha$ and $\beta$.
  - Susmel (2008), Table 1: $a$, $b$ and $\rho_\mathrm{lim}$ of all 11 materials. $m$ of 6 of 8
    materials comes from the marked calibration test, through the plane search, Eq. (10) and the
    clip.
  - Lazzarin & Susmel (2003): $\rho_\mathrm{lim} = 3.73$ for von Mises' ratio (p. 1175).
- **Closed forms.** The method recovers the plain uniaxial and torsional curves. A torsional mean
  stress has no effect. $\tau_{A,\mathrm{Ref}}(\rho_\mathrm{lim}) = \tau_A/2$. The returned
  $N_{f,e}$ satisfies Eq. (13).
- **Strict `xfail`s, open with the maintainer:**
  - **Susmel (2008), Table 1, $m$ of two materials.** 42CrMo4 gives 0.297 (printed 0.35) and
    25CrMo4 (2) gives 0.775 (printed 0.43).
  - **Susmel (2008), Eq. (4).** The equation is printed with $-\tau_A$ instead of $+\tau_A$, a
    misprint of the sign.
- **FE consistency** (repository FE of the En3B bars, `tools/fe_notched`, mesh level 2; not a
  paper reproduction):
  - **Stress concentration factors.** $K_{ta}$ and $K_{tt}$ of the three notches agree with
    Tables 4-5 within 3 %. Table 1 prints $K_{tt} = 2.0$ for the sharp notch, Tables 4-5 print 2.1.
  - **$L_M$ at $N_A$.** $L_M(10^6)/2 = 0.024$ mm meets the PM condition of Fig. 1 within 2.1 %.
  - **$L_M$ at $10^4$ (strict `xfail`).** $L_M(10^4)/2 = 0.327$ mm needs $\sigma_1 = 1.161$; the
    profile gives 1.090 ($-6.2$ %). Calibrating at $10^4$ and $10^6$ on the repository profile
    gives $B = -0.563$ (paper $-0.565$) and $A = 104$ mm (paper 118.9 mm). The calibration lives
    are not printed.
  - **Fig. 10b.** The 12 endurance limits of Table 5 were assessed at the calibrated
    $L_M(N_A)/2 = 0.0217$ mm. Susmel & Taylor (2008) do not print their error definition.
    - With the $\tau_0$ normalisation of Susmel (2008), Eq. (12), all 12 lie within $\pm 20$ % under
      both plane rules.
    - With the default error, relative to $\tau_{A,\mathrm{Ref}}$, 4 of the 12 lie outside
      (+26.6, +26.3, +31.1 and +30.6 %, all conservative). They are strict `xfail`s.
    - The band rule moves the two 4 mm out-of-phase limits from $-27.1$ and $-17.8$ % to $-7.0$
      and $-8.1$ %, and gives the $\rho_\mathrm{eff}$ of Fig. 10b (2.0 and 2.5). The strict rule
      gives 1.01 (strict `xfail`).
    - The sharp-notch torsional limit is at +16.4 %.
- **Lives of Tables 1-3** (`tools/fe_notched/mwcm_tcd_lives.py`, 91 failures). The run uses the
  Table 4 and 6 constants, $A$ and $B$ calibrated on the repository FE, and the repository FE. The
  paper shows these lives only in Fig. 10a. Median $N_{f,e}/N_f$, with P10-P90 in brackets:

  | Notch, phase | Band rule (default) | Strict rule |
  | --- | --- | --- |
  | $r_n = 0.2$ mm, in phase | 0.61 (0.18-2.0) | 0.61 (0.18-2.0) |
  | $r_n = 0.2$ mm, 90° | 0.45 (0.18-1.3) | 0.45 (0.18-1.3) |
  | $r_n = 1.25$ mm, in phase | 0.21 (0.16-0.59) | 0.21 (0.16-0.59) |
  | $r_n = 1.25$ mm, 90° | 0.22 (0.08-0.81) | 0.22 (0.08-0.88) |
  | $r_n = 4$ mm, in phase | 0.41 (0.15-1.4) | 0.41 (0.15-1.4) |
  | $r_n = 4$ mm, 90° | 1.5 (0.56-4.5) | 23 (4.2-31) |

  - The band rule changes 18 of the 101 tests: the 16 blunt out-of-phase tests, run-outs included,
    and two at 1.25 mm.
  - Within a factor of 2, 3, 5 and 10: 31, 49, 67 and 86 of 91 with the band rule, against 26,
    40, 57 and 78 with the strict rule.
  - Non-conservative predictions: 23 of 91 with the band rule, 29 with the strict rule.
- **Scope.**
  - Linear elasticity.
  - Single-harmonic, synchronous loads (constant amplitude, one frequency, any phase).
  - The PM only: no LM or AM variant.
  - Medium-cycle lives, $10^4$-$10^6$ cycles in the source.
  - Variable amplitude (Susmel & Tovo 2011) is not implemented.

## References

- Susmel L., Taylor D. (2003), Two methods for predicting the multiaxial fatigue limits of sharp
  notches, Fatigue Fract Engng Mater Struct 26:821-833.
- Lazzarin P., Susmel L. (2003), A stress-based method to predict lifetime under multiaxial fatigue
  loadings, Fatigue Fract Engng Mater Struct 26:1171-1187.
- Susmel L. (2008), Multiaxial fatigue limits and material sensitivity to non-zero mean stresses
  normal to the critical planes, Fatigue Fract Engng Mater Struct 31:295-309.
- Susmel L., Taylor D. (2008), The Modified Wöhler Curve Method applied along with the Theory of
  Critical Distances to estimate finite life of notched components subjected to complex multiaxial
  loading paths, Fatigue Fract Engng Mater Struct 31:1047-1064.
- Susmel L., Lazzarin P. (2002), A bi-parametric Wöhler curve for high cycle multiaxial fatigue
  assessment, Fatigue Fract Engng Mater Struct 25:63-78.
