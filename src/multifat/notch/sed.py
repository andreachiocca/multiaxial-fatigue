"""Averaged strain energy density (SED), Lazzarin & Zambardi (2001) and Lazzarin & Berto (2005).

Lazzarin P., Zambardi R. (2001), A finite-volume-energy based approach to predict the static and
fatigue behavior of components with sharp V-shaped notches, Int J Fract 112:275-298, Eqs. (1),
(2a)-(2b), (8)-(11), (13)-(16), (25), (28)-(35) and Appendix Eq. (A3). Lazzarin P., Berto F.
(2005), Some expressions for the strain energy in a finite volume surrounding the root of blunt
V-notches, Int J Fract 135:161-185, Eqs. (1)-(4), (14)-(33), Table 1. Berto F., Lazzarin P.
(2009), A review of the volume-based strain energy density approach applied to V-notches and
welded structures, Theor Appl Fract Mech 52:183-194, Eqs. (5)-(6), (16)-(17), Tables 2-5. Berto F.,
Lazzarin P., Yates J.R. (2011), Multiaxial fatigue of V-notched steel specimens: a non-conventional
application of the local energy method, Fatigue Fract Engng Mater Struct 34:921-943, Eqs. (4)-(7),
(14)-(15).

The elastic strain energy density is averaged over a control volume around the notch tip; the
notch fails (static) or the fatigue curve is read (fatigue) at a critical value of the average::

    W = 1/(2E) {s11^2 + s22^2 + s33^2 - 2 nu (s11 s22 + s11 s33 + s22 s33)
                + 2 (1 + nu)(s12^2 + s13^2 + s23^2)}                       LZ (1)
    sharp V-notch, circular sector of radius R_0 (plane strain or plane stress):
    W_bar = e_1 K_1^2 / (E R_0^(2(1-lambda_1))) + e_2 K_2^2 / (E R_0^(2(1-lambda_2)))
          + e_3 K_3^2 / (E R_3^(2(1-lambda_3)))                             LZ (10), BL (16), BLY (14)
    e_1 = I_1 / (4 lambda_1 gamma),  e_2 = I_2 / (4 lambda_2 gamma),  gamma = pi - alpha   LZ (11)
    I_i = int_{-gamma}^{+gamma} [stt^2 + srr^2 + szz^2 - 2 nu (stt srr + stt szz + srr szz)
                                  + 2 (1 + nu) srt^2] dtheta                 LZ (8a)-(8b)
    R_0 = (sqrt(2 e_1) K_1A / sigma_A)^(1/(1-lambda_1))                     BL (17), BLY (15a)
    R_3 = (sqrt(e_3/(1 + nu)) K_3A / tau_A)^(1/(1-lambda_3))                BLY (15b)
    R_0 = (1 + nu)(5 - 8 nu)/(4 pi) (K_Ic / sigma_t)^2   (crack, plane strain)   LB (14)
    blunt V-notch, crescent of width R_0 on the bisector, centred at r_0 behind the tip:
    r_0 = rho (pi - 2 alpha)/(2 pi - 2 alpha),   outer radius R_2 = R_0 + r_0      LB (1), Fig. 3
    W_bar = F(2 alpha) H(2 alpha, R_0/rho) sigma_max^2 / E                  LB (29)
    F(2 alpha) = ((q - 1)/q)^(2(1-lambda_1)) (sqrt(2 pi)/(1 + omega_1))^2   LB (30)
    H = I_1 rho^(2(1-lambda_1)) / (2 Omega),  I_1 = (I_lambda + I_mu + I_lambdamu)/(2 pi)  LB (21)-(28)
    deviatoric variant (sharp, mode I): W_d = (1 + nu)/(6 E lambda_1 gamma) K_1^2 R^(2(lambda_1-1)) I_d1
                                                                           LZ (31)-(32)
    fatigue: c_W Delta W_bar against N; c_W = 1 (R = 0), 0.5 (R = -1)       BLY p. 938

``K_1``, ``K_2`` and ``K_3`` are the notch stress intensity factors of Gross and Mendelson,
``K_1 = sqrt(2 pi) lim r^(1-lambda_1) s_tt(r, 0)``, ``K_3 = sqrt(2 pi) lim r^(1-lambda_3)
t_tz(r, 0)`` (LZ Eq. 22, BLY Eqs. 4-5), in MPa mm^(1-lambda); lengths are in mm, stresses in MPa
and energies in MPa = N mm/mm^3.

The numerical average integrates over the exact control volume: the nodal stresses of a
linear-elastic FE analysis are interpolated onto Gauss points of the exact sector or crescent,
``W_bar = sum(W(S(p)) w_p) / sum(w_p)`` (``average_sed_nodal``). The element-centroid average
``sum(W_e V_e) / sum(V_e)`` (``control_volume_mask``, ``average_sed``) is kept as a diagnostic.

Repository choices:
    ``e_3 = (1 + nu)/(2 pi lambda_3)`` with ``lambda_3 = pi/(2 gamma)`` is derived here from the
    mode III Williams field (``t_tz, t_rz = K_3/sqrt(2 pi) r^(lambda_3-1) (cos, sin)(lambda_3
    theta)``, whose squared amplitude does not depend on theta); the papers print e_3 only as
    numbers (BL Table 5, BLY p. 938), which this expression reproduces. LZ Eq. (2b) prints the
    sine coefficients of the mode II field as ``(-1 + lambda_2)`` and ``(-3 - lambda_2)``; that
    field is not Williams' (for the crack it gives I_2 = 6.70 against the tabulated 2.145), so
    the Williams coefficients ``-(1 + lambda_2)`` and ``-(3 - lambda_2)`` are used, which
    reproduce every I_2 and I_d2 of LZ Table 1. The Williams eigenvalues and ``chi_1`` (LZ Eq. A3)
    are computed; ``chi_2 = -sin((1 - lambda_2) gamma)/sin((1 + lambda_2) gamma)`` follows from the
    traction-free flank, since LZ does not print it. The integrals I_1, I_2, I_d1 and I_d2 are
    evaluated by Gauss-Legendre quadrature; LZ tabulated them with eigenvalues rounded to four
    decimals (up to 0.8 % apart at 170 deg). The blunt-notch
    parameters mu_1, chi_b1, chi_c1, chi_d1 and omega_1 of Filippi et al. (2002) are not given in
    closed form in the sources held, so the blunt expressions accept only the eight notch angles
    of LB Table 1 and use its printed values; H is integrated numerically (LB Eqs. 18, 21-23,
    27, 31-33), not read from LB Table 3, which the tests use as reproduction targets. The
    control volume is the set of material points within ``R_0 + r_0`` of the point at ``r_0``
    behind the tip on the bisector (for rho = 0, the sector of radius R_0): the crescent of LB
    Fig. 3 and Eqs. (31)-(33), with ``q = (2 pi - 2 alpha)/pi``, whose inner boundary is the
    notch edge. A circumferential notch in a round bar takes the crescent revolved about the bar
    axis (Pappus weights; nodes of one meridional half-plane), a plate the crescent extruded
    through its full thickness by default (node layers combined by the trapezoidal rule); the
    papers define the plane case only. The nodal stress components are interpolated linearly
    (Delaunay in the section plane; nearest node outside the convex hull), and Eq. (1) is applied
    to the interpolated stresses. The element-centroid average is not a route for free meshes:
    without clipping, the selected volume differs from the exact one (up to 25 % on the
    repository meshes). ``sed_blunt`` warns when R_0/rho exceeds the flank threshold, where the
    integral of the printed equations departs from LB Table 3. The fatigue
    weight c_W is given by BLY only for R = 0 and R = -1 (from Lazzarin et al. 2004, not held):
    other load ratios raise ``LoadingScopeError``. Delta W_bar from ranges is phase-insensitive;
    BLY plot out-of-phase data on a separate band (Fig. 16), kept here as a separate band.
"""

from __future__ import annotations

import math
import warnings
from typing import Sequence

import numpy as np

from multifat.models.errors import LoadingScopeError

PLANES = ("strain", "stress")

#: Lazzarin & Berto (2005) Table 1, p. 166 (Filippi et al. 2002): 2 alpha (deg) ->
#: (q, lambda_1, mu_1, chi_b1, chi_c1, chi_d1, omega_1, F(2 alpha)).
FILIPPI_TABLE: dict[float, tuple[float, ...]] = {
    0.0: (2.0000, 0.5, -0.5, 1.0, 4.0, 0.0, 1.0, 0.7850),
    30.0: (1.8333, 0.5014, -0.4561, 1.0707, 3.7907, 0.0632, 1.034, 0.6917),
    45.0: (1.7500, 0.5050, -0.4319, 1.1656, 3.5721, 0.0828, 1.014, 0.6692),
    60.0: (1.6667, 0.5122, -0.4057, 1.3123, 3.2832, 0.0960, 0.970, 0.6620),
    90.0: (1.5000, 0.5448, -0.3449, 1.8414, 2.5057, 0.1046, 0.810, 0.7049),
    120.0: (1.3334, 0.6157, -0.2678, 3.0027, 1.5150, 0.0871, 0.570, 0.8779),
    135.0: (1.2500, 0.6736, -0.2198, 4.1530, 0.9933, 0.0673, 0.432, 1.0717),
    150.0: (1.1667, 0.7520, -0.1624, 6.3617, 0.5137, 0.0413, 0.288, 1.4417),
}

#: Scatter bands of Berto, Lazzarin & Yates (2011), Figs. 14-17 (labels printed in the figures):
#: name -> (c_W Delta W_bar at N_A = 2e6 in N mm/mm^3, inverse slope k, T_W, T_sigma, figure).
#: Fig. 14 is plotted as Delta W (R = -1 only), Figs. 15-17 as c_W Delta W.
BANDS_BLY2011: dict[str, tuple[float, float, float, float, str]] = {
    "in_phase_R-1_sharp": (1.14, 3.12, 2.24, 1.50, "Fig. 14"),
    "in_phase_sharp": (0.55, 3.05, 2.25, 1.50, "Fig. 15"),
    "out_of_phase_sharp": (0.40, 3.82, 1.39, 1.18, "Fig. 16"),
    "in_phase_blunt": (0.49, 3.0, 2.24, 1.53, "Fig. 17"),
}

_GL_X, _GL_W = np.polynomial.legendre.leggauss(96)


def _gamma(two_alpha: float) -> float:
    if not 0.0 <= two_alpha < 180.0:
        raise ValueError("two_alpha must lie in [0, 180) degrees")
    return math.pi - math.radians(two_alpha) / 2.0


def _quad(f, a: float, b: float) -> float:
    x = 0.5 * (b - a) * _GL_X + 0.5 * (b + a)
    return float(0.5 * (b - a) * np.sum(_GL_W * f(x)))


def _first_root(f, lo: float, hi: float, step: float = 1e-3) -> float:
    grid = np.arange(lo, hi + step, step)
    vals = f(grid)
    sign = np.nonzero(np.sign(vals[:-1]) * np.sign(vals[1:]) <= 0)[0]
    if sign.size == 0:
        raise ValueError("no eigenvalue in the search interval")
    a, b = float(grid[sign[0]]), float(grid[sign[0] + 1])
    fa = float(f(np.array([a]))[0])
    if fa == 0.0:
        return a
    for _ in range(200):
        m = 0.5 * (a + b)
        fm = float(f(np.array([m]))[0])
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
        if b - a < 1e-14:
            break
    return 0.5 * (a + b)


def lambda_1(two_alpha: float) -> float:
    """Williams' mode I eigenvalue, root of ``sin(2 lambda gamma) + lambda sin(2 gamma) = 0``."""
    g = _gamma(two_alpha)
    if two_alpha == 0.0:
        return 0.5
    return _first_root(lambda x: np.sin(2 * x * g) + x * np.sin(2 * g), 0.5, 1.0)


def lambda_2(two_alpha: float) -> float:
    """Williams' mode II eigenvalue, root of ``sin(2 lambda gamma) - lambda sin(2 gamma) = 0``.

    The rigid-rotation root ``lambda = 1`` is divided out before the search.
    """
    g = _gamma(two_alpha)
    if two_alpha == 0.0:
        return 0.5

    def h(x):
        x = np.asarray(x, dtype=float)
        near = np.abs(x - 1.0) < 1e-9
        safe = np.where(near, 2.0, x)
        out = (np.sin(2 * safe * g) - safe * np.sin(2 * g)) / (safe - 1.0)
        return np.where(near, 2 * g * np.cos(2 * g) - np.sin(2 * g), out)

    return _first_root(h, 0.5 + 1e-9, 3.0)


def lambda_3(two_alpha: float) -> float:
    """Mode III eigenvalue ``lambda_3 = pi / (2 gamma)``."""
    return math.pi / (2.0 * _gamma(two_alpha))


def _mode_1(theta: np.ndarray, lam: float, g: float):
    chi = -math.sin((1 - lam) * g) / math.sin((1 + lam) * g)  # LZ Eq. (A3)
    den = math.sqrt(2 * math.pi) * ((1 + lam) + chi * (1 - lam))
    c1, c2 = np.cos((1 - lam) * theta), np.cos((1 + lam) * theta)
    s1, s2 = np.sin((1 - lam) * theta), np.sin((1 + lam) * theta)
    stt = ((1 + lam) * c1 + chi * (1 - lam) * c2) / den
    srr = ((3 - lam) * c1 - chi * (1 - lam) * c2) / den
    srt = ((1 - lam) * s1 + chi * (1 - lam) * s2) / den
    return stt, srr, srt


def _mode_2(theta: np.ndarray, lam: float, g: float):
    # LZ Eq. (2b) with the Williams coefficients -(1 + lambda_2) and -(3 - lambda_2) of the
    # sine terms (printed as (-1 + lambda_2) and (-3 - lambda_2): see the module docstring)
    sb = math.sin((1 + lam) * g)
    if abs(sb) > 1e-8:  # s_tt(gamma) = 0
        chi = -math.sin((1 - lam) * g) / sb
    else:  # s_rt(gamma) = 0
        chi = -(1 - lam) * math.cos((1 - lam) * g) / ((1 + lam) * math.cos((1 + lam) * g))
    den = math.sqrt(2 * math.pi) * ((1 - lam) + chi * (1 + lam))
    c1, c2 = np.cos((1 - lam) * theta), np.cos((1 + lam) * theta)
    s1, s2 = np.sin((1 - lam) * theta), np.sin((1 + lam) * theta)
    stt = (-(1 + lam) * s1 - chi * (1 + lam) * s2) / den
    srr = (-(3 - lam) * s1 + chi * (1 + lam) * s2) / den
    srt = ((1 - lam) * c1 + chi * (1 + lam) * c2) / den
    return stt, srr, srt


def _szz(stt, srr, nu: float, plane: str):
    if plane not in PLANES:
        raise ValueError(f"plane must be one of {PLANES}")
    return nu * (stt + srr) if plane == "strain" else 0.0 * stt


def _beltrami(stt, srr, szz, srt, nu: float):
    return (
        stt**2
        + srr**2
        + szz**2
        - 2 * nu * (stt * srr + stt * szz + srr * szz)
        + 2 * (1 + nu) * srt**2
    )


def _integral(two_alpha: float, nu: float, plane: str, kind: str, lam: float | None = None):
    """Angular integral of LZ Eqs. (8a)-(8b) (``kind`` "1", "2") or (31) ("d1", "d2")."""
    g = _gamma(two_alpha)
    mode = _mode_1 if kind in ("1", "d1") else _mode_2
    if lam is None:
        lam = lambda_1(two_alpha) if mode is _mode_1 else lambda_2(two_alpha)

    def f(t):
        stt, srr, srt = mode(t, lam, g)
        szz = _szz(stt, srr, nu, plane)
        if kind.startswith("d"):
            return stt**2 + srr**2 + szz**2 - (stt * srr + stt * szz + srr * szz) + 3 * srt**2
        return _beltrami(stt, srr, szz, srt, nu)

    return _quad(f, -g, g)


def I_1(two_alpha: float, nu: float, plane: str = "strain") -> float:
    """Integral I_1 of the mode I angular stresses, LZ Eq. (8a) (LB Eq. 9, BL Table 2)."""
    return _integral(two_alpha, nu, plane, "1")


def I_2(two_alpha: float, nu: float, plane: str = "strain") -> float:
    """Integral I_2 of the mode II angular stresses, LZ Eq. (8b)."""
    return _integral(two_alpha, nu, plane, "2")


def I_d1(two_alpha: float, nu: float) -> float:
    """Deviatoric integral I_d1 of mode I under plane strain, LZ Eq. (31)."""
    return _integral(two_alpha, nu, "strain", "d1")


def I_d2(two_alpha: float, nu: float) -> float:
    """Deviatoric integral I_d2 of mode II under plane strain (LZ Table 1; Eq. 31 for mode II)."""
    return _integral(two_alpha, nu, "strain", "d2")


def e_1(two_alpha: float, nu: float, plane: str = "strain") -> float:
    """``e_1 = I_1 / (4 lambda_1 gamma)``, LZ Eq. (11)."""
    return I_1(two_alpha, nu, plane) / (4 * lambda_1(two_alpha) * _gamma(two_alpha))


def e_2(two_alpha: float, nu: float, plane: str = "strain") -> float:
    """``e_2 = I_2 / (4 lambda_2 gamma)``, LZ Eq. (11)."""
    return I_2(two_alpha, nu, plane) / (4 * lambda_2(two_alpha) * _gamma(two_alpha))


def e_3(two_alpha: float, nu: float) -> float:
    """``e_3 = (1 + nu) / (2 pi lambda_3)`` of the mode III sector (repository derivation)."""
    return (1 + nu) / (2 * math.pi * lambda_3(two_alpha))


def sed_sharp(
    two_alpha: float,
    E: float,
    nu: float,
    R_0: float,
    K_1: float = 0.0,
    K_2: float = 0.0,
    K_3: float = 0.0,
    R_3: float | None = None,
    plane: str = "strain",
) -> float:
    """Return W_bar of a sharp V-notch from its NSIFs, LZ Eq. (10) with BLY Eq. (14).

    Parameters
    ----------
    two_alpha : float
        Notch opening angle, degrees.
    E, nu : float
        Young's modulus (MPa) and Poisson's ratio.
    R_0 : float
        Control radius of the mode I and II terms, mm.
    K_1, K_2, K_3 : float
        Notch stress intensity factors, MPa mm^(1-lambda_i) (ranges give Delta W_bar).
    R_3 : float, optional
        Control radius of the mode III term (BLY R_3C); ``R_0`` when omitted.
    plane : {"strain", "stress"}
        In-plane condition of the mode I and II terms (the mode III term does not depend on it).

    Returns
    -------
    float
        Averaged strain energy density, MPa.
    """
    if R_0 <= 0 or E <= 0:
        raise ValueError("R_0 and E must be positive")
    R_3 = R_0 if R_3 is None else R_3
    W = e_1(two_alpha, nu, plane) * K_1**2 / R_0 ** (2 * (1 - lambda_1(two_alpha)))
    if K_2:
        W += e_2(two_alpha, nu, plane) * K_2**2 / R_0 ** (2 * (1 - lambda_2(two_alpha)))
    if K_3:
        W += e_3(two_alpha, nu) * K_3**2 / R_3 ** (2 * (1 - lambda_3(two_alpha)))
    return W / E


def sed_deviatoric_sharp(two_alpha: float, E: float, nu: float, R_0: float, K_1: float) -> float:
    """Deviatoric W_d1 of a sharp V-notch in mode I under plane strain, LZ Eq. (32)."""
    lam, g = lambda_1(two_alpha), _gamma(two_alpha)
    return (1 + nu) / (6 * E * lam * g) * K_1**2 * R_0 ** (2 * (lam - 1)) * I_d1(two_alpha, nu)


def control_radius(K_1A: float, sigma_A: float, two_alpha: float, nu: float) -> float:
    """``R_0 = (sqrt(2 e_1) K_1A / sigma_A)^(1/(1-lambda_1))``, BL Eq. (17), BLY Eq. (15a).

    With ``K_1A = K_Ic`` and ``sigma_A = sigma_t`` this is LZ Eq. (16) and LB Eq. (13) with
    ``W_c = sigma_t^2/(2E)``; with the fatigue strengths at the same life and load ratio (ranges
    or amplitudes alike) it is LZ Eq. (25). Plane strain.
    """
    if K_1A <= 0 or sigma_A <= 0:
        raise ValueError("K_1A and sigma_A must be positive")
    lam = lambda_1(two_alpha)
    return (math.sqrt(2 * e_1(two_alpha, nu)) * K_1A / sigma_A) ** (1 / (1 - lam))


def control_radius_W_c(K_1A: float, W_c: float, E: float, two_alpha: float, nu: float) -> float:
    """``R_0 = (I_1 K_1A^2 / (4 lambda_1 gamma E W_c))^(1/(2(1-lambda_1)))``, LB Eq. (13)."""
    lam = lambda_1(two_alpha)
    return (e_1(two_alpha, nu) * K_1A**2 / (E * W_c)) ** (1 / (2 * (1 - lam)))


def control_radius_crack(K_Ic: float, sigma_t: float, nu: float) -> float:
    """``R_0 = (1 + nu)(5 - 8 nu)/(4 pi) (K_Ic/sigma_t)^2``, LB Eq. (14), BL Eq. (5)."""
    return (1 + nu) * (5 - 8 * nu) / (4 * math.pi) * (K_Ic / sigma_t) ** 2


def control_radius_3(K_3A: float, tau_A: float, two_alpha: float, nu: float) -> float:
    """``R_3C = (sqrt(e_3/(1 + nu)) K_3A / tau_A)^(1/(1-lambda_3))``, BLY Eq. (15b)."""
    if K_3A <= 0 or tau_A <= 0:
        raise ValueError("K_3A and tau_A must be positive")
    lam = lambda_3(two_alpha)
    return (math.sqrt(e_3(two_alpha, nu) / (1 + nu)) * K_3A / tau_A) ** (1 / (1 - lam))


def control_radius_deviatoric(K_Ic: float, sigma_R: float, nu: float) -> float:
    """Control radius of the deviatoric criterion, ``(K_Ic/(sqrt(pi/I_d1(pi)) sigma_R))^2``, LZ (35)."""
    return (K_Ic / (math.sqrt(math.pi / I_d1(0.0, nu)) * sigma_R)) ** 2


def r_0(rho: float, two_alpha: float) -> float:
    """``r_0 = rho (pi - 2 alpha)/(2 pi - 2 alpha)``, LB p. 165 (BL Fig. 2)."""
    a2 = math.radians(two_alpha)
    return rho * (math.pi - a2) / (2 * math.pi - a2)


def filippi_parameters(two_alpha: float) -> dict[str, float]:
    """Return the LB Table 1 row of ``two_alpha`` (degrees): q, lambda_1, mu_1, chi's, omega_1, F."""
    key = float(two_alpha)
    if key not in FILIPPI_TABLE:
        raise ValueError(
            f"two_alpha = {two_alpha} deg is not a row of Lazzarin & Berto (2005) Table 1 "
            f"({sorted(FILIPPI_TABLE)}); the blunt-notch parameters are only tabulated there"
        )
    names = ("q", "lambda_1", "mu_1", "chi_b1", "chi_c1", "chi_d1", "omega_1", "F")
    return dict(zip(names, FILIPPI_TABLE[key]))


def F_2alpha(two_alpha: float) -> float:
    """``F(2 alpha) = ((q-1)/q)^(2(1-lambda_1)) (sqrt(2 pi)/(1 + omega_1))^2``, LB Eq. (30)."""
    p = filippi_parameters(two_alpha)
    q, lam, om = p["q"], p["lambda_1"], p["omega_1"]
    return ((q - 1) / q) ** (2 * (1 - lam)) * 2 * math.pi / (1 + om) ** 2


def _blunt_angular(theta: np.ndarray, p: dict[str, float], nu: float):
    q, lam, mu = p["q"], p["lambda_1"], p["mu_1"]
    cb, cc, cd = p["chi_b1"], p["chi_c1"], p["chi_d1"]
    d = 1 + lam + cb * (1 - lam)
    a1, a2 = np.cos((1 - lam) * theta), np.cos((1 + lam) * theta)
    b1, b2 = np.sin((1 - lam) * theta), np.sin((1 + lam) * theta)
    f = (
        ((1 + lam) * a1 + cb * (1 - lam) * a2) / d,
        ((3 - lam) * a1 - cb * (1 - lam) * a2) / d,
        ((1 - lam) * b1 + cb * (1 - lam) * b2) / d,
    )
    k = q / (4 * (q - 1) * d)
    m1, m2 = np.cos((1 - mu) * theta), np.cos((1 + mu) * theta)
    n1, n2 = np.sin((1 - mu) * theta), np.sin((1 + mu) * theta)
    gf = (
        k * (cd * (1 + mu) * m1 + cc * m2),
        k * (cd * (3 - mu) * m1 - cc * m2),
        k * (cd * (1 - mu) * n1 + cc * n2),
    )
    fzz, gzz = nu * (f[0] + f[1]), nu * (gf[0] + gf[1])  # LB Eq. (4), plane strain
    F_l = _beltrami(f[0], f[1], fzz, f[2], nu)
    G_m = _beltrami(gf[0], gf[1], gzz, gf[2], nu)
    M_lm = (
        f[0] * gf[0]
        + f[1] * gf[1]
        + fzz * gzz
        - nu * (f[0] * gf[1] + gf[0] * f[1] + f[0] * gzz + gf[0] * fzz + f[1] * gzz + gf[1] * fzz)
        + 2 * (1 + nu) * f[2] * gf[2]
    )  # LB Eq. (18)
    return F_l, G_m, M_lm


def _R_1(theta: np.ndarray, rho: float, q: float, alpha: float) -> np.ndarray:
    """Inner boundary of the crescent: root arc (LB Eq. 31) then flank (Eq. 32)."""
    tan_star = q * math.cos(alpha) / (q * math.sin(alpha) - 1)
    t_star = math.atan(tan_star) if tan_star >= 0 else math.pi - math.atan(-tan_star)  # LB (33)
    arc = lambda t: rho / q * (np.sqrt(np.cos(t) ** 2 + q**2 - 1) - np.cos(t))  # noqa: E731
    theta = np.abs(np.asarray(theta, dtype=float))
    R_star = float(arc(np.array(t_star)))
    flank = R_star * (math.sin(t_star) + math.tan(alpha) * math.cos(t_star))
    with np.errstate(divide="ignore"):
        line = flank / (np.sin(theta) + math.tan(alpha) * np.cos(theta))
    return np.where(theta <= t_star, arc(theta), line), t_star


def _crescent_angles(rho: float, q: float, alpha: float, R2: float) -> tuple[float, float]:
    """Return theta* (arc to flank, LB Eq. 33) and the angle where R_1 reaches R_2."""
    _, t_star = _R_1(np.array([0.0]), rho, q, alpha)
    lo, hi = 0.0, math.pi - alpha - 1e-12  # R_1 grows monotonically from r_0 to infinity
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _R_1(np.array([mid]), rho, q, alpha)[0][0] < R2:
            lo = mid
        else:
            hi = mid
    return t_star, 0.5 * (lo + hi)


def control_area(
    rho: float, two_alpha: float, R_0: float, root_radius: float | None = None
) -> float:
    """Exact area of the control volume section, or its volume revolved about a bar axis.

    The section is the sector ``R_0^2 gamma`` (rho = 0, LZ Eq. 9) or the crescent Omega of LB
    Eq. (27); ``q = (2 pi - 2 alpha)/pi`` (Neuber) fixes the root arc. With ``root_radius`` the
    section is revolved about an axis at that distance from the notch tip (Pappus), the volume
    of a circumferential notch in a round bar. Used to check the element selection.
    """
    if R_0 <= 0 or rho < 0:
        raise ValueError("R_0 must be positive and rho non-negative")
    alpha = math.radians(two_alpha) / 2
    r0 = r_0(rho, two_alpha)
    R2 = R_0 + r0
    if rho == 0:
        g = _gamma(two_alpha)
        R1 = lambda t: 0.0 * t  # noqa: E731
        t_bar, cuts = g, [0.0, g]
    else:
        q = (2 * math.pi - 2 * alpha) / math.pi
        t_star, t_bar = _crescent_angles(rho, q, alpha, R2)
        R1 = lambda t: _R_1(t, rho, q, alpha)[0]  # noqa: E731
        cuts = [0.0, min(t_star, t_bar)] + ([t_bar] if t_bar > t_star else [])

    def f(t):
        r1 = R1(t)
        area = 0.5 * (R2**2 - r1**2)
        depth = (R2**3 - r1**3) / 3 * np.cos(t) - r0 * area  # first moment of s = r cos t - r0
        return np.stack([area, depth])

    tot = np.zeros(2)
    for a, b in zip(cuts[:-1], cuts[1:]):
        x = 0.5 * (b - a) * _GL_X + 0.5 * (b + a)
        tot += 0.5 * (b - a) * np.sum(_GL_W * f(x), axis=1)
    area, moment = 2 * tot
    if root_radius is None:
        return float(area)
    return float(2 * math.pi * (root_radius * area - moment))


def _section_quadrature(rho: float, two_alpha: float, R_0: float, n_theta: int, n_r: int):
    """Gauss points ``(theta, r, w)`` of the exact sector or crescent (polar, origin at r_0)."""
    alpha = math.radians(two_alpha) / 2
    r0 = r_0(rho, two_alpha)
    R2 = R_0 + r0
    if rho == 0:
        g = _gamma(two_alpha)
        R1 = lambda t: 0.0 * t  # noqa: E731
        cuts = [0.0, g]
    else:
        q = (2 * math.pi - 2 * alpha) / math.pi
        t_star, t_bar = _crescent_angles(rho, q, alpha, R2)
        R1 = lambda t: _R_1(t, rho, q, alpha)[0]  # noqa: E731
        cuts = [0.0, min(t_star, t_bar)] + ([t_bar] if t_bar > t_star else [])
    xt, wt = np.polynomial.legendre.leggauss(n_theta)
    xr, wr = np.polynomial.legendre.leggauss(n_r)
    th, rr, ww = [], [], []
    for a, b in zip(cuts[:-1], cuts[1:]):
        t = 0.5 * (b - a) * xt + 0.5 * (b + a)
        r1 = R1(t)
        r = 0.5 * np.outer(R2 - r1, xr) + 0.5 * (R2 + r1)[:, None]
        w = 0.25 * (b - a) * np.outer(wt * (R2 - r1), wr) * r  # r dr dtheta
        th.append(np.repeat(t, n_r))
        rr.append(r.ravel())
        ww.append(w.ravel())
    th, rr, ww = np.concatenate(th), np.concatenate(rr), np.concatenate(ww)
    return np.concatenate([th, -th]), np.concatenate([rr, rr]), np.concatenate([ww, ww])


def control_volume_points(
    rho: float,
    two_alpha: float,
    R_0: float,
    root_radius: float | None = None,
    n_theta: int = 48,
    n_r: int = 24,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Integration points ``(s, t, weight)`` of the exact control volume.

    Gauss-Legendre points in polar coordinates about the point ``r_0`` behind the tip, between the
    notch edge (root arc, LB Eq. 31, and flanks, Eq. 32, with ``q = (2 pi - 2 alpha)/pi``) and the
    circle ``R_0 + r_0``; for rho = 0 the sector of radius R_0. ``s`` is the depth along the
    bisector from the tip, ``t`` the transverse coordinate. The weights are areas, or volumes of
    the section revolved about an axis at ``root_radius`` from the tip (round bars).
    """
    if R_0 <= 0 or rho < 0:
        raise ValueError("R_0 must be positive and rho non-negative")
    th, r, w = _section_quadrature(rho, two_alpha, R_0, n_theta, n_r)
    s = r * np.cos(th) - r_0(rho, two_alpha)
    t = r * np.sin(th)
    if root_radius is not None:
        w = w * 2 * math.pi * (root_radius - s)
    return s, t, w


def _interpolate(s_nodes, t_nodes, values, s, t):
    from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

    pts = np.column_stack([s_nodes, t_nodes])
    out = LinearNDInterpolator(pts, values)(s, t)
    bad = np.isnan(out).any(axis=1)
    if bad.any():  # points outside the convex hull of the nodes (on a curved edge)
        out[bad] = NearestNDInterpolator(pts, values)(s[bad], t[bad])
    return out


def average_sed_nodal(
    s: np.ndarray,
    t: np.ndarray,
    S: np.ndarray,
    E: float,
    nu: float,
    rho: float,
    two_alpha: float,
    R_0: float,
    root_radius: float | None = None,
    layer: np.ndarray | None = None,
    n_theta: int = 48,
    n_r: int = 24,
) -> float:
    """Return W_bar over the exact control volume from nodal FE stresses.

    The nodal stress components ``S (n, 6)`` at section coordinates ``(s, t)`` are interpolated
    linearly (Delaunay) onto the points of :func:`control_volume_points`; Eq. (1) of the
    interpolated stresses is averaged with the exact area or volume weights.

    Parameters
    ----------
    s, t : array_like
        Section coordinates of the nodes (``section_axisymmetric`` or ``section_planar``).
    S : array_like
        Nodal stresses ``(n, 6)``, xx, yy, zz, xy, yz, xz, any Cartesian frame.
    E, nu : float
        Elastic constants.
    rho, two_alpha, R_0 : float
        Notch root radius (mm), opening angle (deg) and control radius (mm).
    root_radius : float, optional
        Round bar: distance of the notch tip from the axis; the section is revolved (Pappus
        weights). The nodes should lie in one meridional half-plane.
    layer : array_like, optional
        Plate: thickness coordinate of every node. Each distinct layer is averaged in its plane
        and the layers are combined by the trapezoidal rule over the thickness they span (a
        symmetric half-thickness gives the full-thickness average).

    Returns
    -------
    float
        Averaged strain energy density, in the unit of ``S^2 / E``.
    """
    s, t = np.asarray(s, float), np.asarray(t, float)
    S = np.asarray(S, float)
    sp, tp, wp = control_volume_points(rho, two_alpha, R_0, root_radius, n_theta, n_r)

    def plane(mask):
        Si = _interpolate(s[mask], t[mask], S[mask], sp, tp)
        return float(np.sum(strain_energy_density(Si, E, nu) * wp) / np.sum(wp))

    if layer is None:
        return plane(np.ones(s.size, bool))
    layer = np.asarray(layer, float)
    z = np.unique(np.round(layer, 9))
    if z.size < 2:
        raise ValueError("a plate needs at least two node layers through the thickness")
    Wz = np.array([plane(np.abs(layer - zi) < 1e-6) for zi in z])
    return float(np.trapezoid(Wz, z) / (z[-1] - z[0]))


def flank_threshold(two_alpha: float) -> float:
    """R_0/rho beyond which the crescent reaches the rectilinear flanks (LB Eqs. 31-33)."""
    p = filippi_parameters(two_alpha)
    alpha = math.radians(two_alpha) / 2
    _, t_star = _R_1(np.array([0.0]), 1.0, p["q"], alpha)
    R_star = float(_R_1(np.array([t_star]), 1.0, p["q"], alpha)[0][0])
    return R_star - r_0(1.0, two_alpha)


def H_blunt(two_alpha: float, R_0_rho: float, nu: float) -> float:
    """Function H(2 alpha, R_0/rho) of LB Eq. (28), integrated over the crescent (rho = 1).

    Parameters
    ----------
    two_alpha : float
        Notch opening angle, degrees (a row of LB Table 1).
    R_0_rho : float
        Control radius over notch root radius, R_0/rho.
    nu : float
        Poisson's ratio (plane strain).

    Returns
    -------
    float
        H, non-dimensional.
    """
    if R_0_rho <= 0:
        raise ValueError("R_0/rho must be positive")
    p = filippi_parameters(two_alpha)
    q, lam, mu = p["q"], p["lambda_1"], p["mu_1"]
    alpha = math.radians(two_alpha) / 2
    rho = 1.0
    r0 = r_0(rho, two_alpha)
    R2 = R_0_rho * rho + r0
    t_star, t_bar = _crescent_angles(rho, q, alpha, R2)

    def integrand(t):
        R1 = _R_1(t, rho, q, alpha)[0]
        F_l, G_m, M_lm = _blunt_angular(t, p, nu)
        i_l = (R2 ** (2 * lam) - R1 ** (2 * lam)) / (2 * lam) * F_l
        i_m = r0 ** (2 * (lam - mu)) * (R2 ** (2 * mu) - R1 ** (2 * mu)) / (2 * mu) * G_m
        if abs(lam + mu) < 1e-12:
            i_lm = 2 * r0 ** (lam - mu) * np.log(R2 / R1) * M_lm  # LB Eq. (22)
        else:
            i_lm = 2 * r0 ** (lam - mu) * (R2 ** (lam + mu) - R1 ** (lam + mu)) / (lam + mu) * M_lm
        return np.stack([i_l + i_m + i_lm, 0.5 * (R2**2 - R1**2)])

    def quad2(a, b):
        x = 0.5 * (b - a) * _GL_X + 0.5 * (b + a)
        return 0.5 * (b - a) * np.sum(_GL_W * integrand(x), axis=1)

    parts = [quad2(0.0, min(t_star, t_bar))]
    if t_bar > t_star:
        parts.append(quad2(t_star, t_bar))
    tot = 2 * np.sum(parts, axis=0)  # the integrand is even in theta
    I1 = tot[0] / (2 * math.pi)  # LB Eq. (23)
    Omega = tot[1]  # LB Eq. (27)
    return float(I1 * rho ** (2 * (1 - lam)) / (2 * Omega))


def sed_blunt(
    sigma_max: float, E: float, nu: float, rho: float, R_0: float, two_alpha: float
) -> float:
    """``W_bar = F(2 alpha) H(2 alpha, R_0/rho) sigma_max^2 / E``, LB Eq. (29), plane strain mode I.

    Warns when R_0/rho exceeds :func:`flank_threshold`: there the integral of the printed
    equations departs from LB Table 3 (by up to 12 %, unexplained).
    """
    if R_0 / rho > flank_threshold(two_alpha):
        warnings.warn(
            f"R_0/rho = {R_0 / rho:.3g} > {flank_threshold(two_alpha):.3g}: the crescent reaches "
            "the notch flanks, where H departs from Lazzarin & Berto (2005) Table 3",
            stacklevel=2,
        )
    return F_2alpha(two_alpha) * H_blunt(two_alpha, R_0 / rho, nu) * sigma_max**2 / E


def strain_energy_density(S: np.ndarray, E: float, nu: float) -> np.ndarray:
    """Elastic SED of stress components ``(..., 6)`` ordered xx, yy, zz, xy, yz, xz, LZ Eq. (1)."""
    S = np.asarray(S, dtype=float)
    if S.shape[-1] != 6:
        raise ValueError("S must end with the six components xx, yy, zz, xy, yz, xz")
    xx, yy, zz, xy, yz, xz = np.moveaxis(S, -1, 0)
    return (
        xx**2
        + yy**2
        + zz**2
        - 2 * nu * (xx * yy + xx * zz + yy * zz)
        + 2 * (1 + nu) * (xy**2 + yz**2 + xz**2)
    ) / (2 * E)


def section_axisymmetric(
    xyz: np.ndarray,
    root_radius: float,
    axis_point: Sequence[float] = (0.0, 0.0, 0.0),
    axis: Sequence[float] = (0.0, 1.0, 0.0),
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(s, t)`` of points for a circumferential notch in a round bar.

    ``s = root_radius - (distance from the axis)`` is the depth below the notch root along the
    bisector (towards the axis); ``t`` is the axial coordinate from the root plane through
    ``axis_point``. The crescent revolved about the axis is then a disc in ``(s, t)``.
    """
    xyz = np.asarray(xyz, dtype=float)
    a = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    d = xyz - np.asarray(axis_point, dtype=float)
    t = d @ a
    radial = np.linalg.norm(d - np.outer(t, a), axis=1)
    return root_radius - radial, t


def section_planar(
    xyz: np.ndarray, tip: Sequence[float], bisector: Sequence[float], transverse: Sequence[float]
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(s, t)`` of points for a plate: depth along the bisector and in-plane offset.

    ``bisector`` points from the notch tip into the material and ``transverse`` is the in-plane
    direction normal to it; the thickness coordinate is discarded (prismatic volume).
    """
    xyz = np.asarray(xyz, dtype=float)
    b = np.asarray(bisector, dtype=float) / np.linalg.norm(bisector)
    n = np.asarray(transverse, dtype=float) / np.linalg.norm(transverse)
    if abs(b @ n) > 1e-9:
        raise ValueError("bisector and transverse must be orthogonal")
    d = xyz - np.asarray(tip, dtype=float)
    return d @ b, d @ n


def control_volume_mask(
    s: np.ndarray, t: np.ndarray, rho: float, two_alpha: float, R_0: float
) -> np.ndarray:
    """Points of the control volume: within ``R_0 + r_0`` of the point ``r_0`` behind the tip.

    ``(s, t)`` are section coordinates from the notch tip (``s`` along the bisector into the
    material); the points are assumed to lie in the material. Diagnostic for FE element
    centroids: without clipping the selected volume depends on the mesh. For rho = 0
    the volume is the circular sector of radius R_0 (LZ Fig. 2), otherwise the crescent of LB
    Fig. 3.
    """
    if R_0 <= 0 or rho < 0:
        raise ValueError("R_0 must be positive and rho non-negative")
    r0 = r_0(rho, two_alpha)
    s, t = np.asarray(s, dtype=float), np.asarray(t, dtype=float)
    return (s + r0) ** 2 + t**2 <= (R_0 + r0) ** 2


def average_sed(
    W: np.ndarray, volume: np.ndarray, mask: np.ndarray, min_elements: int = 1
) -> float:
    """``W_bar = sum(W_e V_e) / sum(V_e)`` over the elements selected by ``mask``."""
    W, volume, mask = np.asarray(W, float), np.asarray(volume, float), np.asarray(mask, bool)
    n = int(mask.sum())
    if n < min_elements:
        raise ValueError(f"the control volume holds {n} element centroids (< {min_elements})")
    return float(np.sum(W[mask] * volume[mask]) / np.sum(volume[mask]))


def c_W(R: float) -> float:
    """Load-ratio weight of BLY p. 938: 1.0 for R = 0 and 0.5 for R = -1."""
    if R == 0:
        return 1.0
    if R == -1:
        return 0.5
    raise LoadingScopeError(
        f"c_W is given only for R = 0 and R = -1 (Berto et al. 2011, p. 938); R = {R}"
    )


def life(Delta_W: float, Delta_W_A: float, k: float, N_A: float = 2e6) -> float:
    """Return ``N = N_A (Delta_W_A / Delta_W)^k`` on a SED scatter band (mean curve)."""
    if Delta_W <= 0 or Delta_W_A <= 0 or k <= 0:
        raise ValueError("Delta_W, Delta_W_A and k must be positive")
    return N_A * (Delta_W_A / Delta_W) ** k
