"""Theory of Critical Distances (TCD), Taylor (1999) and Susmel & Taylor (2007), Point and Line Methods.

Taylor D. (1999), Geometrical effects in fatigue: a unifying theoretical model, Int J Fatigue
21:413-420, Eqs. (12)-(13). Susmel L., Taylor D. (2007), A novel formulation of the theory of
critical distances to estimate lifetime of notched components in the medium-cycle fatigue regime,
Fatigue Fract Engng Mater Struct 30:567-581, Eqs. (1)-(2), (4)-(8), (13).

The effective stress is read on the linear-elastic maximum principal stress ``sigma_1(r)`` along
the notch bisector (``theta = 0``), ``r`` measured from the notch root::

    L   = (1/pi) (K_th / sigma_0)^2                         (4)   high-cycle characteristic length
    L_S = (1/pi) (K_Ic / sigma_ref)^2                       (5)   static characteristic length
    PM: sigma_eff = sigma_1(r = L/2)                        (1)   D_PM = L/2
    LM: sigma_eff = 1/(2L) int_0^{2L} sigma_1(r) dr         (2)   D_LM = 2L
    L_M(N_f) = A N_f^B                                      (6)   A > 0, B < 0
    sigma_S = (1 - R)/2 sigma_UTS                           (7)
    N_f = N_A (sigma_A / sigma_eff)^k                       (13)  plain Woehler curve

In the high-cycle regime ``sigma_eff`` is compared with ``sigma_0``; in the medium-cycle regime
the life is the ``N_f`` at which Eq. (13), evaluated with ``sigma_eff`` from ``L_M(N_f)``,
returns ``N_f`` itself (Susmel & Taylor 2007, Fig. 4). ``L_M(N_f)`` is calibrated either from the
static and fatigue-limit lengths at ``N_S`` and ``N_0`` (strategy 1, Eqs. 8-9) or, with the PM
argument, from a plain and a notched calibration curve at two lives (strategy 2, Fig. 3), or from
two notched curves where their stress-distance curves cross (``two_notch_length``; Fig. 2 and
the two-notch calibration used when plain specimens fail from defects).

Repository choices:
    The life equation of Fig. 4 is solved by bisection on ``ln N_f``, not by the published
    fixed-point iteration. The residual ``ln N_f - ln N_A - k ln(sigma_A / sigma_eff)`` increases
    monotonically with ``N_f`` when ``B < 0`` and ``sigma_1`` decreases away from the root, so the
    root is unique and equals the fixed point whenever the iteration converges. The stress
    profile is a sampled curve: ``sigma_1`` is interpolated linearly between samples and the LM
    integral uses the trapezoidal rule. The Area Method (Eq. 3) needs the two-dimensional field
    and is not implemented. Lengths are in mm, ``K_th`` and ``K_Ic`` in MPa m^0.5.
"""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

METHODS = ("PM", "LM")


def characteristic_length(K_th: float, sigma_0: float) -> float:
    """Return ``L = (1/pi)(K_th/sigma_0)^2`` in mm (Susmel & Taylor 2007, Eq. 4).

    Parameters
    ----------
    K_th : float
        Threshold stress intensity factor, MPa m^0.5, as range or amplitude like ``sigma_0``.
    sigma_0 : float
        Plain fatigue limit, MPa, at the same load ratio and in the same convention as ``K_th``.

    Returns
    -------
    float
        Characteristic length, mm.
    """
    if K_th <= 0 or sigma_0 <= 0:
        raise ValueError("K_th and sigma_0 must be positive")
    return 1000.0 / math.pi * (K_th / sigma_0) ** 2


def static_length(K_Ic: float, sigma_ref: float) -> float:
    """Return ``L_S = (1/pi)(K_Ic/sigma_ref)^2`` in mm (Susmel & Taylor 2007, Eq. 5)."""
    return characteristic_length(K_Ic, sigma_ref)


def _profile(r: Sequence[float], sigma_1: Sequence[float]) -> tuple[np.ndarray, np.ndarray]:
    r_arr = np.asarray(r, dtype=float)
    s_arr = np.asarray(sigma_1, dtype=float)
    if r_arr.ndim != 1 or r_arr.shape != s_arr.shape or r_arr.size < 2:
        raise ValueError("r and sigma_1 must be one-dimensional and of equal length (>= 2)")
    if abs(r_arr[0]) > 1e-12 or np.any(np.diff(r_arr) <= 0):
        raise ValueError("r must start at the notch root (0) and increase strictly")
    if not np.all(np.isfinite(s_arr)):
        raise ValueError("sigma_1 must be finite")
    return r_arr, s_arr


def critical_distance(L: float, method: str) -> float:
    """Return the critical distance of the method: ``L/2`` (PM) or ``2L`` (LM)."""
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}")
    return L / 2 if method == "PM" else 2 * L


def effective_stress(r: Sequence[float], sigma_1: Sequence[float], L: float, method: str) -> float:
    """Return ``sigma_eff`` of the Point or Line Method (Susmel & Taylor 2007, Eqs. 1-2).

    Parameters
    ----------
    r : sequence of float
        Distances from the notch root along the bisector, mm, starting at 0.
    sigma_1 : sequence of float
        Linear-elastic maximum principal stress at ``r`` (per unit or absolute load), MPa.
    L : float
        Characteristic length, mm.
    method : {"PM", "LM"}
        Point Method or Line Method.

    Returns
    -------
    float
        Effective stress, in the unit of ``sigma_1``.
    """
    r_arr, s_arr = _profile(r, sigma_1)
    D = critical_distance(L, method)
    if not 0 < D <= r_arr[-1]:
        raise ValueError(f"critical distance {D:g} mm lies outside the profile (0, {r_arr[-1]:g}]")
    if method == "PM":
        return float(np.interp(D, r_arr, s_arr))
    inside = r_arr < D
    rr = np.append(r_arr[inside], D)
    ss = np.append(s_arr[inside], np.interp(D, r_arr, s_arr))
    return float(np.sum(0.5 * (ss[1:] + ss[:-1]) * np.diff(rr)) / D)


def woehler_life(sigma_a: float, sigma_A: float, k: float, N_A: float = 2e6) -> float:
    """Return ``N_f = N_A (sigma_A / sigma_a)^k`` (Susmel & Taylor 2007, Eq. 13)."""
    if sigma_a <= 0:
        raise ValueError("sigma_a must be positive")
    return N_A * (sigma_A / sigma_a) ** k


def woehler_amplitude(N_f: float, sigma_A: float, k: float, N_A: float = 2e6) -> float:
    """Return the amplitude of the Woehler curve at ``N_f``, the inverse of :func:`woehler_life`."""
    return sigma_A * (N_A / N_f) ** (1.0 / k)


def length_curve(N_1: float, L_1: float, N_2: float, L_2: float) -> tuple[float, float]:
    """Return ``(A, B)`` of ``L_M = A N_f^B`` through two points (Susmel & Taylor 2007, Eq. 6)."""
    if N_1 == N_2 or min(N_1, N_2, L_1, L_2) <= 0:
        raise ValueError("two distinct positive lives and positive lengths are required")
    B = math.log(L_2 / L_1) / math.log(N_2 / N_1)
    return L_1 / N_1**B, B


def static_fatigue_length_curve(
    K_Ic: float,
    su: float,
    K_th: float,
    sigma_0: float,
    sigma_A: float,
    k: float,
    R: float,
    N_A: float = 2e6,
) -> dict[str, float]:
    """Calibrate ``L_M(N_f)`` from static and fatigue-limit lengths (strategy 1, Eqs. 7-9).

    ``N_S`` is the life of the plain curve at ``sigma_S = (1-R)/2 su`` and ``N_0`` the life at
    ``sigma_0``; ``L_M(N_S) = L_S`` with ``sigma_ref = su`` and ``L_M(N_0) = L``.

    Returns
    -------
    dict
        ``sigma_S``, ``N_S``, ``N_0``, ``L_S``, ``L``, ``A`` and ``B``.
    """
    sigma_S = (1 - R) / 2 * su
    N_S = woehler_life(sigma_S, sigma_A, k, N_A)
    N_0 = woehler_life(sigma_0, sigma_A, k, N_A)
    L_S = static_length(K_Ic, su)
    L = characteristic_length(K_th, sigma_0)
    A, B = length_curve(N_S, L_S, N_0, L)
    return dict(sigma_S=sigma_S, N_S=N_S, N_0=N_0, L_S=L_S, L=L, A=A, B=B)


def pm_length(r: Sequence[float], sigma_1: Sequence[float], sigma_ratio: float) -> float:
    """Return ``L = 2 r*`` where the unit profile first falls to ``sigma_ratio`` (PM argument).

    ``sigma_ratio`` is the plain amplitude divided by the nominal notched amplitude at the same
    life (Susmel & Taylor 2007, Fig. 3b); ``sigma_1`` is the profile per unit nominal stress.
    """
    r_arr, s_arr = _profile(r, sigma_1)
    if s_arr[0] < sigma_ratio:
        raise ValueError(
            "the peak stress is below the plain-to-notched ratio: no critical distance"
        )
    below = np.nonzero(s_arr <= sigma_ratio)[0]
    if below.size == 0:
        raise ValueError("the profile never falls to the plain-to-notched ratio")
    j = int(below[0])
    if s_arr[j] == sigma_ratio or j == 0:
        return 2 * float(r_arr[j])
    t = (s_arr[j - 1] - sigma_ratio) / (s_arr[j - 1] - s_arr[j])
    return 2 * float(r_arr[j - 1] + t * (r_arr[j] - r_arr[j - 1]))


def two_curve_length_curve(
    r: Sequence[float],
    sigma_1: Sequence[float],
    plain: tuple[float, float],
    notched: tuple[float, float],
    N_cal: tuple[float, float] = (1e4, 2e6),
    N_A: float = 2e6,
) -> dict[str, float]:
    """Calibrate ``L_M(N_f)`` from a plain and a notched curve with the PM argument (strategy 2).

    Parameters
    ----------
    r, sigma_1 : sequence of float
        Bisector profile of the calibration notch per unit nominal stress.
    plain, notched : tuple of float
        ``(sigma_A, k)`` of the plain and of the notched curve (nominal stress of the profile).
    N_cal : tuple of float
        The two calibration lives (Susmel & Taylor 2007 use 1e4 and 2e6).
    N_A : float
        Reference life of ``sigma_A``.

    Returns
    -------
    dict
        ``L_1``, ``L_2`` at the two lives, ``A`` and ``B``.
    """
    lengths = []
    for N in N_cal:
        amp_ratio = woehler_amplitude(N, plain[0], plain[1], N_A) / woehler_amplitude(
            N, notched[0], notched[1], N_A
        )
        lengths.append(pm_length(r, sigma_1, amp_ratio))
    A, B = length_curve(N_cal[0], lengths[0], N_cal[1], lengths[1])
    return dict(L_1=lengths[0], L_2=lengths[1], A=A, B=B)


def two_notch_length(
    r_1: Sequence[float],
    sigma_1_1: Sequence[float],
    S_1: float,
    r_2: Sequence[float],
    sigma_1_2: Sequence[float],
    S_2: float,
) -> tuple[float, float]:
    """Return ``(L, sigma_ref)`` where the stress-distance curves of two notches cross (PM argument).

    At one life the two notches carry the nominal amplitudes ``S_1`` and ``S_2``; their
    linear-elastic profiles ``S_i sigma_1_i(r)`` cross at ``r* = L/2``, where both equal the
    reference strength ``sigma_ref`` of the material at that life (Susmel & Taylor 2007, Fig. 2,
    PM argument; the two-notch calibration used for materials whose plain specimens fail from
    defects). Notch 1 must be the sharper: its profile starts higher and falls below notch 2.

    Returns
    -------
    tuple of float
        ``L = 2 r*`` (mm) and ``sigma_ref`` (MPa).
    """
    ra, sa = _profile(r_1, sigma_1_1)
    rb, sb = _profile(r_2, sigma_1_2)
    grid = np.union1d(ra, rb)
    grid = grid[grid <= min(ra[-1], rb[-1])]
    diff = S_1 * np.interp(grid, ra, sa) - S_2 * np.interp(grid, rb, sb)
    if diff[0] <= 0:
        raise ValueError("notch 1 does not carry the higher peak stress: no crossing")
    below = np.nonzero(diff <= 0)[0]
    if below.size == 0:
        raise ValueError("the two stress-distance curves do not cross within the profiles")
    j = int(below[0])
    t = diff[j - 1] / (diff[j - 1] - diff[j])
    r_star = float(grid[j - 1] + t * (grid[j] - grid[j - 1]))
    return 2 * r_star, float(S_1 * np.interp(r_star, ra, sa))


def predict_life(
    r: Sequence[float],
    sigma_1: Sequence[float],
    sigma_nom: float,
    A: float,
    B: float,
    sigma_A: float,
    k: float,
    method: str,
    N_A: float = 2e6,
    N_bounds: tuple[float, float] = (1e3, 1e8),
) -> float:
    """Return the life of a notched component, Susmel & Taylor (2007) Fig. 4.

    Parameters
    ----------
    r, sigma_1 : sequence of float
        Bisector profile per unit nominal stress.
    sigma_nom : float
        Nominal stress amplitude of the component, in the unit of the profile normalisation.
    A, B : float
        Constants of ``L_M = A N_f^B``.
    sigma_A, k : float
        Plain Woehler curve, Eq. (13).
    method : {"PM", "LM"}
        Point or Line Method.
    N_A : float
        Reference life of ``sigma_A``.
    N_bounds : tuple of float
        Search interval of the life; a root outside it raises ``ValueError``.

    Returns
    -------
    float
        Estimated number of cycles to failure.
    """
    if B >= 0 or A <= 0:
        raise ValueError("L_M(N_f) = A N_f^B needs A > 0 and B < 0")

    def residual(log_n: float) -> float:
        L = A * math.exp(B * log_n)
        s_eff = sigma_nom * effective_stress(r, sigma_1, L, method)
        return log_n - math.log(woehler_life(s_eff, sigma_A, k, N_A))

    lo, hi = math.log(N_bounds[0]), math.log(N_bounds[1])
    f_lo, f_hi = residual(lo), residual(hi)
    if f_lo > 0 or f_hi < 0:
        raise ValueError("the life lies outside N_bounds")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if residual(mid) > 0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-10:
            break
    return math.exp(0.5 * (lo + hi))
