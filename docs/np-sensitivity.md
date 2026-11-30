# Material sensitivity to non-proportional loading

Does a 90° out-of-phase axial-torsion load damage a material more than the in-phase load with the
same equivalent amplitude? The answer depends on the material, and it is the question that
non-proportional criteria are built to answer. This page measures it directly on the repository
data, without any multiaxial criterion. Code: `src/multifat/eval/np_sensitivity.py`; results:
`examples/np_sensitivity.py` (CSV in `examples/data/np_sensitivity/`); tests:
`tests/test_np_sensitivity.py`.

## Definition

For combined axial (or bending) and torsional loading with amplitude ratio
$\lambda=\tau_a/\sigma_a$, the same mean stresses and a phase shift $\delta$ between the two
channels,

$$
\eta_{NP}(\delta)=\frac{\sigma_{vM,a}(\delta)}{\sigma_{vM,a}(0)}\quad\text{at equal life},\qquad
\sigma_{vM,a}=\sqrt{\sigma_a^2+3\tau_a^2}.
$$

- **S-N series:** a Basquin curve $\sigma_{vM,a}=A\,N^b$ is fitted to the failures of each path,
  and $\eta_{NP}$ is the ratio of the two curves at $N_{ref}=10^6$ cycles.
- **Fatigue-limit datasets:** $\eta_{NP}$ is the ratio of the limits.

At equal $\lambda$ the ratio does not depend on the equivalent stress chosen (von Mises, Tresca or
Gough give the same value), so $\eta_{NP}$ is a property of the data, not of a criterion.

- $\eta_{NP}<1$: the out-of-phase path is **more damaging** than the in-phase path at the same
  equivalent amplitude.
- $\eta_{NP}>1$: it is **less damaging**.
- Von Mises with amplitudes implies $\eta_{NP}=1$ for every material.

## Rules

Decisions of the maintainer (30 November 2026): von Mises amplitude at equal life, $N_{ref}=10^6$.

- **Only within one dataset.** Paths are compared only within one dataset (one batch, specimen
  type and laboratory). A pair needs the same mean state and $\lambda$ within 3 %.
  - The mean state is $\sigma_m/\sigma_a$ and $|\tau_m|/\tau_a$ for an S-N series, which is usually
    run at a fixed load ratio.
  - For a fatigue limit it is $\sigma_m$ and $|\tau_m|$ in MPa, together with the reference life of
    the limit.
- **S-N curves:** each curve must meet the identifiability rule of the master curves (≥ 5 failures,
  ≥ 1 decade of life, slope distinct from 0). $N_{ref}$ must lie within the lives of both paths;
  nothing is extrapolated. The 95 % interval is a percentile bootstrap (2000 resamples, the tests of
  each path resampled independently).
- **Fatigue limits:** the limits of one path are averaged, with no interval. If the limits of one
  path differ by more than 10 %, the pair is not compared, because the dataset then mixes series.
- **Scope:** only axial-torsion paths without radial stress. The phase is folded to 0–90°: $\delta$
  and $180°-\delta$ are mirror images ($\tau\to-\tau$) for an isotropic material.
- **Skipped pairs:** every skipped pair is listed in the CSV with its reason.

## Results

27 comparisons on 7 datasets (`docs/images/np_sensitivity.png`):

![eta_NP against the phase shift](images/np_sensitivity.png)

| Dataset | Kind | $\lambda$ | $\delta$ | $\eta_{NP}$ |
|---|---|---|---|---|
| 42CrMo4_FABEST (QT steel) | S-N, 18 + 21 failures | 0.58 | 90° | 1.00 (0.89–1.07) |
| Al7075_T6 | S-N, 11 + 12 failures | 0.58 | 90° | 1.12 (1.08–1.18) |
| Al7075_T6, $R=0.1$ | S-N, 5 + 6 failures | 1.00 | 90° | 1.03 (0.97–1.34) |
| 34Cr4 (1.5e6 cycles) | limits | 0.25–2.0 | 60°, 90° | 1.00–1.06, rising with $\lambda$ |
| 30NCD16 ($\sigma_m$ = 300 and 600 MPa) | limits | 0.25–1.75 | 45°–90° | 0.92–1.05, rising with $\lambda$ |
| 982FA (Nishihara & Kawamoto) | limits | 0.21–1.21 | 30°–90° | 1.02–1.09, rising with $\delta$ and $\lambda$ |
| S65A (hard steel, Bomas et al. 2010) | limits | 0.5, 1.0 | 90° | 0.83, 0.95 |
| Ti6Al4V_Delahay | limits | 0.58 | 90° | 1.29 (one pair) |

What the data show:

- In high-cycle fatigue under load control, the 90° out-of-phase path is **not generally more
  damaging** at equal von Mises amplitude. For the low-alloy steels 42CrMo4 (quenched and
  tempered), 34Cr4 and 30NCD16, $\eta_{NP}$ lies between 0.92 and 1.06, close to von Mises.
- The aluminium alloy, the titanium alloy and 982FA are **less** sensitive to the out-of-phase path
  than von Mises assumes ($\eta_{NP}$ 1.02–1.29; the Al7075_T6 interval at $R=0.1$ includes 1).
- Only the hard steel S65A ($\eta_{NP}=0.83$ at $\lambda=0.5$, 0.95 at $\lambda=1$) and 30NCD16
  at a small shear share ($\eta_{NP}=0.92$ at $\lambda=0.25$, 90°) are clearly **more** damaged
  ($\eta_{NP}\le0.95$).
- In 34Cr4, 30NCD16 and 982FA $\eta_{NP}$ increases with the share of torsion $\lambda$.
- The low-cycle literature reports the opposite. Itoh et al. (1995) found lives reduced up to ten
  times under strain-controlled out-of-phase loading of 304 stainless steel, and attributed it to
  additional cyclic hardening. That mechanism needs cyclic plasticity, which the elastic,
  load-controlled tests here do not have.
- The only austenitic dataset (AISI316L) has out-of-phase tests only, so it cannot be compared.

These are observations on seven datasets, not a law. Most limit pairs are single tests, with no
interval. The ranking of materials by $\eta_{NP}$ is studied against material properties in the
next step (ductility, $R_m/R_{p0.2}$, $\tau_{-1}/\sigma_{-1}$).

## Does a material property predict the sensitivity?

The low-cycle literature ranks materials by their **additional cyclic hardening** under
non-proportional strain control. Borodii & Shukaev (2007),
[doi:10.1016/j.ijfatigue.2006.06.014](https://doi.org/10.1016/j.ijfatigue.2006.06.014), relate it
to the static hardening $\beta$:

$$
\beta=\frac{\sigma_u}{\sigma_y}-1\quad(4),\qquad \lg|\alpha| = 0.705\,\beta-1.22\quad(5).
$$

Their categories are:

| $\beta$ | Category | Additional hardening $\alpha$ |
|---|---|---|
| below 0.2 | insensitive | up to about 10 % |
| 0.2–1 | medium | up to about 35 % |
| above 1 | highly sensitive | more than 35 % |

`eval/np_sensitivity.py` provides Eqs. (4) and (5); `tests/methods/test_borodii_shukaev.py`
reproduces the $\beta$ column of their Table 3 (23 materials; 800H prints 1.52 against
$530/200-1=1.65$, a strict xfail). Eq. (5) is a low-cycle fit, and the paper itself notes that at
elastic, high-cycle amplitudes the additional hardening "hardly reveals itself" (p. 1187), so here
$\beta$ and $\alpha$ only rank the materials.

![eta_NP at 90 deg against the static hardening](images/np_sensitivity_materials.png)

On the seven datasets with a 90° comparison, neither $\beta$ nor $\tau_{-1}/\sigma_{-1}$ orders the
materials by $\eta_{NP}$:

| Dataset | Class | $\beta$ | $\tau_{-1}/\sigma_{-1}$ | $\eta_{NP}(90°)$, median (range) |
|---|---|---|---|---|
| S65A | hard steel | 0.06 | 0.64 | 0.89 (0.83–0.95) |
| 42CrMo4_FABEST | low-alloy steel | 0.07 | 0.71 | 1.00 |
| Ti6Al4V_Delahay | Ti alloy | 0.11 | 0.63 | 1.29 |
| Al7075_T6 | Al alloy | 0.12 | 0.70 | 1.08 (1.03–1.12) |
| 30NCD16 | low-alloy steel | 0.14 | 0.63 | 1.02 (0.92–1.05) |
| 34Cr4 | low-alloy steel | 0.24 | 0.66 | 1.01 (1.00–1.06) |
| 982FA | steel | 0.70 | 0.63 | 1.05 (1.02–1.09) |

- Spearman rank correlation of the median with $\beta$ is 0.39, and with
  $\tau_{-1}/\sigma_{-1}$ it is −0.32. With seven materials neither is distinguishable from no
  relation.
- The two materials made more sensitive by the out-of-phase path (S65A, 30NCD16 at
  $\lambda=0.25$) are among the least hardening ones.
- The most hardening one (982FA, medium category) is the least sensitive among the steels.
- Within one material, $\eta_{NP}$ varies with $\lambda$ as much as it varies between materials.

In high-cycle fatigue, then, the susceptibility to additional cyclic hardening is not the property
that decides whether a non-proportional path is more damaging. This is consistent with Borodii &
Shukaev's own remark on elastic amplitudes. Austenitic steels, the materials with the largest
additional hardening, are missing from the comparison (AISI316L has no in-phase partner), so the
statement holds for steels with $\beta<1$, an aluminium and a titanium alloy.

## Skipped pairs and data notes

- **42CrMo4_Reis:** its lives end at $6\times10^5$ cycles, so $N_{ref}=10^6$ would be an
  extrapolation.
- **Al7075_T651_Wang:** under 1 decade of life per path.
- **AISI316L, CX18 and part of 30NCD16, 34Cr4 and S65A:** no in-phase partner.
- **30NCD16 at zero mean:** not compared. Its rows 12–16 hold the XC18 values of the CX18 dataset
  (310/179 MPa against 710/450 MPa), so the limits of one path differ by about 100 % (issue #24,
  `Experimental_Data/PROVENANCE.md`). The same rows also disagree with CX18 on the phase
  (0°/45°/90° against 60°/90°/90°).
- **GJS600 and the multiaxial tests of Ti6Al4V_Meneghetti:** not in the plain-specimen benchmark,
  so not imported.

## Path measures of a single history

Two measures of the degree of non-proportionality of one strain history are in
`history/np_factor.py` ([load histories](load-histories.md)):

- the factor $f_{NP}$ of Itoh et al. (1995);
- the rotation factor $F$ of Kanazawa, Miller & Brown (1979),
  [doi:10.1111/j.1460-2695.1979.tb01357.x](https://doi.org/10.1111/j.1460-2695.1979.tb01357.x).
  $F$ is the shear strain range at 45° to the plane of maximum shear strain range over that
  maximum, with the closed form of Eq. (10) for sinusoidal axial-torsion straining.

Both describe the path, not the material; $\eta_{NP}$ describes the material on a given path. The
factor of Savchuk et al. (2026), doi:10.3390/materproc2026033006, is cited but not implemented:
its paper gives only the limiting values and figures.
