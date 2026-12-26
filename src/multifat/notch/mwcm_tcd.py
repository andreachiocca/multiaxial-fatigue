"""Modified Woehler Curve Method applied with the Theory of Critical Distances (MWCM + PM), Susmel & Taylor.

Susmel L., Taylor D. (2003), Two methods for predicting the multiaxial fatigue limits of sharp
notches, Fatigue Fract Engng Mater Struct 26:821-833, Eqs. (4)-(7). Lazzarin P., Susmel L.
(2003), A stress-based method to predict lifetime under multiaxial fatigue loadings, Fatigue
Fract Engng Mater Struct 26:1171-1187, Eqs. (4)-(10). Susmel L. (2008), Multiaxial fatigue limits
and material sensitivity to non-zero mean stresses normal to the critical planes, Fatigue Fract
Engng Mater Struct 31:295-309, Eqs. (6), (7), (9)-(12). Susmel L., Taylor D. (2008), The Modified
Woehler Curve Method applied along with the Theory of Critical Distances to estimate finite life of
notched components subjected to complex multiaxial loading paths, Fatigue Fract Engng Mater
Struct 31:1047-1064, Eqs. (3)-(13), Figs. 6-7.

The stress state is the linear-elastic tensor history at a point of the focus path (the notch
bisector), built by superposing unit load cases. On the plane of maximum shear stress amplitude
(ties: the plane of largest sigma_n,max, Susmel 2008, p. 296)::

    rho_eff = (m sigma_n,m + sigma_n,a) / tau_a                  (2008b, Eq. 4; 2008a, Eq. 10)
    R_CP = sigma_n,min / sigma_n,max                             (2008b, Eq. 5)
    k_tau(rho_eff) = a rho_eff + b                               (2008b, Eq. 6)
    tau_A,Ref(rho_eff) = alpha rho_eff + beta                    (2008b, Eq. 7)
    a = k_tau(1) - k_tau(0),  b = k_tau(0)                       (2008b, Eq. 8)
    alpha = sigma_A/2 - tau_A,  beta = tau_A                     (2008b, Eq. 9)
    m = tau*_a/sigma*_n,m [2 (tau_0 - tau*_a)/(2 tau_0 - sigma_0) - sigma*_n,a/tau*_a]   (Eq. 10)
    rho_lim = tau_A / (2 tau_A - sigma_A);  rho_eff := rho_lim if rho_eff > rho_lim     (Eq. 11)
    N_f = N_A [tau_A,Ref(rho_eff) / tau_a]^k_tau(rho_eff)        (2008b, Eq. 12)
    L_M = A N_f^B;  failure where L_M(N_f)/2 = r                 (2008b, Eqs. 3, 13)
    high cycle: tau_a <= tau_A,Ref(rho) at r = L/2               (2003a, Eq. 5; 2008a, Eq. 6)
    E = (tau_a - tau_A,Ref) / tau_A,Ref                          (2003a, Table 4)
    E = (tau_a - tau_A,Ref) / b,  b = tau_0                      (2008a, Eq. 12)
    E_N = N_f/N_f,e - 1 (N_f > N_f,e),  1 - N_f,e/N_f (N_f < N_f,e)  (2003b, Eqs. 9-10)

Here 2003a is Susmel & Taylor (2003), 2003b Lazzarin & Susmel (2003), 2008a Susmel (2008) and
2008b Susmel & Taylor (2008). Susmel (2008a) writes the same laws with the letters swapped
(``k = alpha rho + beta``, ``tau_Ref = a rho + b``); this module follows 2008b. With ``m = 1``
and no mean normal stress the ratio is the ``rho = sigma_n,max / tau_a`` of 2003a.

Repository choices:
    The critical plane is searched with the repository plane search of the plain MWCM
    (``models/cp_methods/mwcm.py``: 522-plane grid, seeds, refinement, ``mcc`` shear amplitude,
    ``TIE_RTOL``); among the planes tied on ``tau_a`` the one of largest ``sigma_n,max`` is
    taken (Susmel 2008a, p. 296), then the larger damage (``plane_rule="strict"``, the papers'
    rule). For the single-harmonic histories this module accepts, the ``mcc`` amplitude equals
    the maximum-chord amplitude of Susmel (2008a, p. 302).

    Near-tied planes (default ``plane_rule="band"``, a departure from the papers): the other
    local maxima of ``tau_a`` over the plane orientations whose ``tau_a`` is within
    ``band_ratio = 0.95`` of the maximum (but below the top level, ``(1 - 2e-3)`` times it, the
    resolution of the plane sampling) compete with the strict plane, and the most damaging
    (shortest life of Eq. 12) is assessed. Reasons: (i) the MWCM assumes Stage I initiation on
    the plane of maximum shear amplitude, so the candidates are planes where ``tau_a`` is
    locally maximal; a plane on the slope of a maximum is not a separate mechanism, and taking
    the most damaging plane of the whole band would always land on the band edge, making the
    answer depend on the band itself (on the En3B notches it would cut the in-phase lives by a
    factor 4-90); (ii) two separate maxima within a few per cent cannot be ranked by a
    linear-elastic ``tau_a`` whose FE uncertainty is of that order (the En3B ``K_t`` agree with
    the published ones within 3 %), while their ``rho_eff`` can differ by a factor of two (4 mm
    notch, 90 deg out of phase: 1.0 and 2.0); (iii) a candidate whose normal stress stays
    compressive over the whole cycle (``sigma_n,max < 0``) is not admitted, since in the MWCM
    damage model the normal stress acts by opening the micro/meso-crack (Susmel 2008a, Fig. 5).
    Under proportional loading there is one maximum (a point, a conjugate pair or a ridge) and
    the band rule equals the strict rule.

    The cap at ``rho_lim`` applies to both ``k_tau`` and ``tau_A,Ref`` (2008b, Fig. 2b and
    Fig. 7) and is optional (``cap=False`` gives the uncapped laws of 2003a, which applied no
    cap). ``rho_lim`` needs ``2 tau_A > sigma_A``; otherwise ``MaterialScopeError``. Eq. (10)
    can return ``m`` outside [0, 1]; Susmel (2008a, p. 300) states that ``m`` ranges between 0
    and 1 and his Table 1 prints 1.00 where Eq. (10) gives more, so ``m`` is clipped to [0, 1]
    unless ``clip=False``. ``L_M = A N_f^B`` is calibrated on the user's FE and curves by
    ``calibrate_length_curve`` (the PM argument of Fig. 1, default lives ``1e4`` and ``N_A``,
    which the paper does not print). The default stress error is relative to ``tau_A,Ref``
    (2003a, Table 4), judged more physical than the ``tau_0`` normalisation of 2008a, Eq. (12),
    which ``stress_error`` also offers. The tensors at a distance ``r`` are linearly
    interpolated between the samples of the bisector profile. The life of Eq. (13) is found as
    in Fig. 7: the profile samples are scanned from the root outwards for the first sign change
    of ``A N_f(r)^B / 2 - r``, which is then refined by bisection on ``r``. Life equations use
    the fully reversed calibration only (2008b, p. 1055). Lengths are in mm and stresses in MPa.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

import numpy as np

from multifat.eval import plane_search
from multifat.eval.evaluator import BestCP, evaluate_planes, prepare_planes
from multifat.models.cp_methods.mwcm import mwcm_reference_shear
from multifat.models.errors import MaterialScopeError
from multifat.planes.sampling import build_R_list

_GRID: np.ndarray | None = None


@dataclass(frozen=True)
class MWCMConstants:
    """Fully reversed calibration of the MWCM, Susmel & Taylor (2008b), Table 6.

    Parameters
    ----------
    sigma_A, tau_A : float
        Uniaxial and torsional endurance limits (amplitudes) at ``N_A`` cycles, MPa.
    k_tau_1, k_tau_0 : float
        Negative inverse slopes of the fully reversed uniaxial (``rho_eff = 1``) and torsional
        (``rho_eff = 0``) curves.
    N_A : float
        Reference number of cycles of ``sigma_A`` and ``tau_A``.
    m_MWCM : float
        Mean stress sensitivity index ``m`` (Eq. 10); 1 when no R_CP > -1 limit is available.

    Notes
    -----
    ``m``, ``a``, ``b``, ``alpha`` and ``beta`` carry the suffix ``_MWCM``: the bare symbols
    name other concepts in the package (docs/notation.md, rule 2).
    """

    sigma_A: float
    tau_A: float
    k_tau_1: float = math.inf
    k_tau_0: float = math.inf
    N_A: float = 2e6
    m_MWCM: float = 1.0

    @property
    def a_MWCM(self) -> float:
        """Eq. (8): ``a = k_tau(1) - k_tau(0)``."""
        return self.k_tau_1 - self.k_tau_0

    @property
    def b_MWCM(self) -> float:
        """Eq. (8): ``b = k_tau(0)``."""
        return self.k_tau_0

    @property
    def alpha_MWCM(self) -> float:
        """Eq. (9): ``alpha = sigma_A/2 - tau_A``."""
        return 0.5 * self.sigma_A - self.tau_A

    @property
    def beta_MWCM(self) -> float:
        """Eq. (9): ``beta = tau_A``."""
        return self.tau_A

    @property
    def rho_lim(self) -> float:
        """Eq. (11)."""
        return limit_ratio(self.sigma_A, self.tau_A)


@dataclass(frozen=True)
class PlaneQuantities:
    """Stress quantities on the critical plane of one single-harmonic history (MPa)."""

    tau_a: float
    sigma_n_m: float
    sigma_n_a: float
    n: tuple[float, float, float]

    @property
    def sigma_n_max(self) -> float:
        """Maximum normal stress on the plane."""
        return self.sigma_n_m + self.sigma_n_a

    @property
    def R_CP(self) -> float:
        """Critical-plane load ratio ``sigma_n,min / sigma_n,max`` (Eq. 5)."""
        return (self.sigma_n_m - self.sigma_n_a) / self.sigma_n_max


def limit_ratio(sigma_A: float, tau_A: float) -> float:
    """Return ``rho_lim = tau_A / (2 tau_A - sigma_A)`` (Susmel & Taylor 2008b, Eq. 11).

    Raises
    ------
    MaterialScopeError
        If ``2 tau_A <= sigma_A``: the reference shear does not decrease with ``rho`` and no
        limit exists.
    """
    if sigma_A <= 0 or tau_A <= 0:
        raise ValueError("sigma_A and tau_A must be positive")
    if 2 * tau_A <= sigma_A:
        raise MaterialScopeError(f"rho_lim needs 2 tau_A > sigma_A (tau_A={tau_A}, {sigma_A=})")
    return tau_A / (2 * tau_A - sigma_A)


def effective_ratio(tau_a: float, sigma_n_m: float, sigma_n_a: float, m_MWCM: float = 1.0) -> float:
    """Return ``rho_eff = (m sigma_n,m + sigma_n,a) / tau_a`` (Eq. 4), before any cap."""
    if tau_a <= 0:
        raise ValueError("tau_a must be positive: rho_eff is undefined without shear amplitude")
    return (m_MWCM * sigma_n_m + sigma_n_a) / tau_a


def _capped(rho_eff, sigma_A: float, tau_A: float, cap: bool):
    rho = np.asarray(rho_eff, dtype=float)
    return np.minimum(rho, limit_ratio(sigma_A, tau_A)) if cap else rho


def reference_shear(rho_eff, sigma_A: float, tau_A: float, cap: bool = True):
    """Return ``tau_A,Ref(rho_eff) = (sigma_A/2 - tau_A) rho_eff + tau_A`` (Eqs. 7, 9, 11)."""
    return mwcm_reference_shear(_capped(rho_eff, sigma_A, tau_A, cap), sigma_A, tau_A)


def inverse_slope(rho_eff, constants: MWCMConstants, cap: bool = True):
    """Return ``k_tau(rho_eff) = a rho_eff + b`` (Eqs. 6, 8, 11)."""
    rho = _capped(rho_eff, constants.sigma_A, constants.tau_A, cap)
    return constants.a_MWCM * rho + constants.b_MWCM


def mean_stress_sensitivity(
    tau_a: float,
    sigma_n_m: float,
    sigma_n_a: float,
    sigma_0: float,
    tau_0: float,
    clip: bool = True,
) -> float:
    """Return the mean stress sensitivity index ``m`` (Susmel & Taylor 2008b, Eq. 10).

    Parameters
    ----------
    tau_a, sigma_n_m, sigma_n_a : float
        Critical-plane quantities of a fatigue limit determined under ``R_CP > -1``, MPa.
    sigma_0, tau_0 : float
        Fully reversed uniaxial and torsional limits at the same life, MPa.
    clip : bool
        Clip to [0, 1] (Susmel 2008a, p. 300 and Table 1).
    """
    if sigma_n_m <= 0:
        raise ValueError("m needs a calibration limit with a tensile mean normal stress")
    m = tau_a / sigma_n_m * (2 * (tau_0 - tau_a) / (2 * tau_0 - sigma_0) - sigma_n_a / tau_a)
    return min(max(m, 0.0), 1.0) if clip else m


def life(tau_a: float, rho_eff: float, constants: MWCMConstants, cap: bool = True) -> float:
    """Return ``N_f = N_A [tau_A,Ref(rho_eff)/tau_a]^k_tau(rho_eff)`` (Eq. 12)."""
    tau_ref = float(reference_shear(rho_eff, constants.sigma_A, constants.tau_A, cap))
    k_tau = float(inverse_slope(rho_eff, constants, cap))
    if tau_a <= 0:
        return math.inf
    if tau_ref <= 0 or k_tau <= 0:
        raise ValueError(f"no modified Woehler curve: tau_A,Ref={tau_ref:g}, k_tau={k_tau:g}")
    return constants.N_A * (tau_ref / tau_a) ** k_tau


def stress_error(tau_a: float, tau_A_Ref: float, tau_0: float | None = None) -> float:
    """Return the error in stress, ``(tau_a - tau_A,Ref) / tau_A,Ref`` (default) or ``/ tau_0``.

    Neither index is a repository invention. The default divides by ``tau_A,Ref``, the local
    strength of the modified Woehler curve at the assessed ``rho_eff``: it is the overstress
    relative to the strength the criterion assigns to that stress state, the error printed in
    Table 4 of Susmel & Taylor (2003a) (their equation is not printed; this definition reproduces
    every row). With ``tau_0`` it is Susmel (2008a), Eq. (12), ``(tau_a - a rho_eff - b) / b`` with
    ``b = tau_0``: the same stress difference relative to the torsional limit, a constant that
    under-states the relative error where ``tau_A,Ref`` is small (large ``rho_eff``). The default
    is the repository's choice as the more physical of the two.
    """
    return (tau_a - tau_A_Ref) / (tau_A_Ref if tau_0 is None else tau_0)


def life_error_index(N_f: float, N_f_e: float) -> float:
    """Return the life error index ``E_N`` of Lazzarin & Susmel (2003b), Eqs. (9)-(10)."""
    return N_f / N_f_e - 1 if N_f > N_f_e else 1 - N_f_e / N_f


def calibrate_length_curve(
    r: Sequence[float],
    unit_tensors: np.ndarray,
    plain: tuple[float, float],
    notched: tuple[float, float],
    N_A: float,
    N_cal: tuple[float, float] | None = None,
) -> dict[str, float]:
    """Calibrate ``L_M = A N_f^B`` on the user's FE and fatigue curves (2008b, Fig. 1, Eq. 3).

    The PM argument of Susmel & Taylor (2008b), Fig. 1: at each calibration life the distance
    ``L_M/2`` from the root is where the linear-elastic maximum principal stress of the
    calibration notch (per unit nominal stress) equals the ratio of the plain to the notched
    fully reversed uniaxial amplitudes at that life; ``tcd.two_curve_length_curve`` does the
    computation.

    Parameters
    ----------
    r : sequence of float
        Distances from the root of the calibration notch along its bisector, mm.
    unit_tensors : array (len(r), 3, 3) or (len(r), n_loads, 3, 3)
        Stress tensors of the unit uniaxial load (the first load if several), MPa per MPa of the
        nominal stress of ``notched``.
    plain, notched : tuple of float
        ``(sigma_A, k)`` of the plain and of the notched fully reversed uniaxial curves at ``N_A``.
    N_A : float
        Reference life of both curves.
    N_cal : tuple of float, optional
        The two calibration lives. Default ``(1e4, N_A)``: Susmel & Taylor (2008b) do not print
        theirs; the ends of the medium-cycle range they address (``1e4``-``1e6``, with
        ``N_A = 1e6``) are the repository default (on the repository En3B FE they give
        ``B = -0.563`` against the published ``-0.565``).

    Returns
    -------
    dict
        ``L_1``, ``L_2`` (``L_M`` at the two lives), ``A`` and ``B``.
    """
    from multifat.notch import tcd

    U = np.asarray(unit_tensors, dtype=float)
    if U.ndim == 4:
        U = U[:, 0]
    sigma_1 = np.linalg.eigvalsh(U)[:, -1]
    lives = (1e4, N_A) if N_cal is None else N_cal
    return tcd.two_curve_length_curve(r, sigma_1, plain, notched, N_cal=lives, N_A=N_A)


def harmonic_tensors(
    unit_tensors: np.ndarray,
    mean: Sequence[float],
    amplitude: Sequence[float],
    phase_shift: Sequence[float] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Superpose unit load cases into ``S_mean``, ``S_sin``, ``S_cos``.

    Load ``i`` is ``F_i(t) = mean_i + amplitude_i sin(w t - delta_i)``, with ``delta_i =
    phase_shift[i]`` in degrees (the out-of-phase angle of Susmel & Taylor 2008b); the stress is ``sum_i F_i(t) U_i`` with
    ``U_i = unit_tensors[..., i, :, :]``.
    """
    U = np.asarray(unit_tensors, dtype=float)
    mean = np.asarray(mean, dtype=float)
    amp = np.asarray(amplitude, dtype=float)
    d = np.radians(
        np.zeros_like(amp) if phase_shift is None else np.asarray(phase_shift, dtype=float)
    )
    if U.shape[-2:] != (3, 3) or U.shape[-3] != mean.size or mean.shape != amp.shape:
        raise ValueError("unit_tensors must be (..., n_loads, 3, 3) with one mean/amplitude each")
    S_mean = np.einsum("i,...ijk->...jk", mean, U)
    S_sin = np.einsum("i,...ijk->...jk", amp * np.cos(d), U)
    S_cos = np.einsum("i,...ijk->...jk", -amp * np.sin(d), U)
    return S_mean, S_sin, S_cos


class _CriticalPlane:
    """Plane-level MWCM quantities for the repository plane search (``eval/plane_search``)."""

    name = "MWCM_TCD"
    np_shear_rule = "mcc"
    ext_variant = False

    def evaluate_on_planes(self, *, S0r, E0r, S1r, E1r, params, tau_max=None, strain_ranges=None):
        tau_a = 0.5 * np.hypot(S0r[:, 0, 2] - S1r[:, 0, 2], S0r[:, 1, 2] - S1r[:, 1, 2])
        sigma_n_m = 0.5 * (S0r[:, 2, 2] + S1r[:, 2, 2])
        sigma_n_a = 0.5 * np.abs(S0r[:, 2, 2] - S1r[:, 2, 2])
        with np.errstate(divide="ignore", invalid="ignore"):
            rho = (params["m"] * sigma_n_m + sigma_n_a) / tau_a
            tau_ref = reference_shear(rho, params["sigma_A"], params["tau_A"], params["cap"])
            damage = np.where(tau_ref > 0, tau_a / np.where(tau_ref > 0, tau_ref, 1.0), np.inf)
        damage = np.where(tau_a > 0, damage, 0.0)
        return damage, 2 * tau_a

    def tie_key_on_planes(self, *, S0r, S1r):
        return np.maximum(S0r[:, 2, 2], S1r[:, 2, 2])


PLANE_RULES = ("band", "strict")
BAND_RATIO = 0.95
_TOP_RTOL = 2e-3
_DENSE: tuple[np.ndarray, list[np.ndarray]] | None = None


def _dense_hemisphere(n: int = 5000, radius_deg: float = 4.0):
    """Fibonacci hemisphere normals and, for each, its neighbours within ``radius_deg``.

    ``n`` and ``-n`` denote the same plane, so neighbourhoods use ``|n_i . n_j|``.
    """
    global _DENSE
    if _DENSE is None:
        i = np.arange(n) + 0.5
        phi = np.arccos(1.0 - i / n)
        theta = np.pi * (1.0 + 5.0**0.5) * i
        normals = np.column_stack(
            [np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]
        )
        cos_r = np.cos(np.radians(radius_deg))
        neighbours = []
        for k in range(0, n, 500):
            near = np.abs(normals[k : k + 500] @ normals.T) >= cos_r
            neighbours += [np.flatnonzero(row) for row in near]
        _DENSE = (normals, neighbours)
    return _DENSE


def _severity(tau_a, sigma_n_m, sigma_n_a, c: MWCMConstants, cap: bool):
    """``ln(N_A / N_f)`` of Eq. (12) when the slopes are finite, else ``ln(tau_a/tau_A,Ref)``."""
    tau_a = np.asarray(tau_a, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        rho = (c.m_MWCM * np.asarray(sigma_n_m) + np.asarray(sigma_n_a)) / tau_a
        tau_ref = reference_shear(rho, c.sigma_A, c.tau_A, cap and 2 * c.tau_A > c.sigma_A)
        log_sev = np.log(tau_a / np.where(tau_ref > 0, tau_ref, np.nan))
        if math.isfinite(c.k_tau_1) and math.isfinite(c.k_tau_0):
            rho_c = _capped(rho, c.sigma_A, c.tau_A, cap and 2 * c.tau_A > c.sigma_A)
            log_sev = (c.a_MWCM * rho_c + c.b_MWCM) * log_sev
    return np.where(tau_ref > 0, log_sev, np.inf)


def critical_plane(
    S_mean: np.ndarray,
    S_sin: np.ndarray,
    S_cos: np.ndarray,
    constants: MWCMConstants | None = None,
    cap: bool = True,
    plane_rule: str = "band",
    band_ratio: float = BAND_RATIO,
) -> PlaneQuantities:
    """Return the quantities on the critical plane of one single-harmonic history.

    The history is ``S(t) = S_mean + S_sin sin(w t) + S_cos cos(w t)``.

    ``plane_rule = "strict"`` is the rule of the papers: the plane of maximum ``tau_a``, ties
    resolved by the largest ``sigma_n,max`` (Susmel 2008a, p. 296) and then by the larger
    ``tau_a / tau_A,Ref``.

    ``plane_rule = "band"`` (default, a repository choice, see the module docstring) also
    considers the other *local maxima* of ``tau_a`` over the plane orientations whose ``tau_a``
    is at least ``band_ratio`` times the maximum and whose normal stress opens the plane at
    some time of the cycle (``sigma_n,max >= 0``), and returns the most damaging of these
    planes and the strict one (shortest life of Eq. 12, or largest ``tau_a / tau_A,Ref`` when
    the slopes are not given). Planes on the slope of a maximum are not candidates.
    ``constants`` sets the damage used by both rules.
    """
    if plane_rule not in PLANE_RULES:
        raise ValueError(f"plane_rule must be one of {PLANE_RULES}")
    if not 0 < band_ratio <= 1:
        raise ValueError("band_ratio must lie in (0, 1]")
    global _GRID
    if _GRID is None:
        _GRID = build_R_list()
    c = constants or MWCMConstants(sigma_A=1.0, tau_A=1.0)
    params = dict(m=c.m_MWCM, sigma_A=c.sigma_A, tau_A=c.tau_A, cap=cap and 2 * c.tau_A > c.sigma_A)
    S_mean, S_sin, S_cos = (np.asarray(x, dtype=float) for x in (S_mean, S_sin, S_cos))
    Z = np.zeros((3, 3))
    tensors = dict(S0=S_mean + S_sin, S1=S_mean - S_sin, E0=Z, E1=Z, S_sin=S_sin, S_cos=S_cos)
    tensors.update(E_sin=None, E_cos=None)
    method = _CriticalPlane()

    def prepare(R_list, **kw):
        return prepare_planes(R_list=R_list, **kw)

    def quantities(normals):
        planes = prepare(plane_search.frames_from_normals(normals), **tensors, shear_rule="mcc")
        tau_a = 0.5 * np.hypot(
            planes.S0r[:, 0, 2] - planes.S1r[:, 0, 2], planes.S0r[:, 1, 2] - planes.S1r[:, 1, 2]
        )
        sigma_n_m = 0.5 * (planes.S0r[:, 2, 2] + planes.S1r[:, 2, 2])
        sigma_n_a = 0.5 * np.abs(planes.S0r[:, 2, 2] - planes.S1r[:, 2, 2])
        return planes, tau_a, sigma_n_m, sigma_n_a

    grid = prepare(_GRID, **tensors, shear_rule="mcc")
    case = dict(tensors, shear_rule="mcc")
    best, normals = plane_search.refined_best(
        method, params, case, grid, _GRID, prepare, evaluate_planes, BestCP, return_normals=True
    )
    unit = normals / np.linalg.norm(normals, axis=1, keepdims=True)
    planes = prepare(plane_search.frames_from_normals(unit), **tensors, shear_rule="mcc")
    damage, metric = evaluate_planes(method, planes, params)
    tol = plane_search.TIE_RTOL
    tied = metric >= metric.max() * (1 - tol) - 1e-14
    key = method.tie_key_on_planes(S0r=planes.S0r, S1r=planes.S1r)
    top = key[tied].max()
    tied &= key >= top - tol * abs(top) - 1e-14
    j = int(np.flatnonzero(tied)[np.argmax(damage[tied])])
    S0r, S1r = planes.S0r[j], planes.S1r[j]
    out = PlaneQuantities(
        tau_a=0.5 * float(metric[j]),
        sigma_n_m=0.5 * float(S0r[2, 2] + S1r[2, 2]),
        sigma_n_a=0.5 * abs(float(S0r[2, 2] - S1r[2, 2])),
        n=tuple(float(v) for v in unit[j]),
    )
    if plane_rule == "strict" or band_ratio == 1 or out.tau_a <= 0:
        return out
    # Repository choice (not in the papers): secondary local maxima of tau_a within the band.
    # A Stage I crack forms where the shear amplitude is locally maximal; a plane on the slope
    # of the same maximum is not a separate mechanism, and taking it would make the answer
    # depend on the band edge (it always sits there). A separate local maximum whose tau_a is
    # within the band is a competing mechanism that the linear-elastic tau_a, with its FE
    # uncertainty of a few per cent, cannot rank against the strict maximum: the more
    # damaging of the two is assessed. Planes whose normal stress keeps the micro-crack closed
    # over the whole cycle (sigma_n,max < 0) are not admitted (Susmel 2008a, Fig. 5: the normal
    # stress acts by opening the micro/meso-crack).
    dense, neighbours = _dense_hemisphere()
    _, tau_d, _, _ = quantities(dense)
    # Local maxima at the top level, within _TOP_RTOL of the maximum (the resolution of the
    # dense sampling), belong to the maximum itself (a point, a conjugate pair or a ridge such as
    # the 45 deg cone of uniaxial loading) and are left to the strict rule.
    top_level = (1 - _TOP_RTOL) * out.tau_a
    peaks = [
        i
        for i in range(len(dense))
        if band_ratio * out.tau_a <= tau_d[i] < top_level and tau_d[i] >= tau_d[neighbours[i]].max()
    ]
    if not peaks:
        return out

    def evaluate_normals(normals):
        return evaluate_planes(method, prepare(plane_search.frames_from_normals(normals),
                                               **tensors, shear_rule="mcc"), params)  # fmt: skip

    *_, refined = plane_search._refine_metric(evaluate_normals, dense[peaks])
    refined = refined / np.linalg.norm(refined, axis=1, keepdims=True)
    _, tau_r, snm_r, sna_r = quantities(refined)
    keep = (tau_r >= band_ratio * out.tau_a) & (tau_r < top_level) & (snm_r + sna_r >= 0)
    if not keep.any():
        return out
    sev = _severity(tau_r[keep], snm_r[keep], sna_r[keep], c, cap)
    k = int(np.argmax(sev))
    if sev[k] <= float(_severity(out.tau_a, out.sigma_n_m, out.sigma_n_a, c, cap)):
        return out
    return PlaneQuantities(
        tau_a=float(tau_r[keep][k]),
        sigma_n_m=float(snm_r[keep][k]),
        sigma_n_a=float(sna_r[keep][k]),
        n=tuple(float(v) for v in refined[keep][k]),
    )


def assess(
    S_mean: np.ndarray,
    S_sin: np.ndarray,
    S_cos: np.ndarray,
    constants: MWCMConstants,
    cap: bool = True,
    plane_rule: str = "band",
    band_ratio: float = BAND_RATIO,
) -> dict[str, float]:
    """Return the MWCM quantities and life of one history (Eqs. 4-12).

    Returns
    -------
    dict
        ``tau_a``, ``sigma_n_m``, ``sigma_n_a``, ``rho_eff`` (Eq. 4, uncapped), ``rho`` (used,
        capped when ``cap``), ``tau_A_Ref``, ``k_tau``, ``N_f`` (Eq. 12), ``E`` (stress error
        relative to ``tau_A,Ref``, Susmel & Taylor 2003a Table 4) and ``E_tau_0`` (relative to
        ``tau_A``, Susmel 2008a Eq. 12); see :func:`stress_error`.
    """
    q = critical_plane(S_mean, S_sin, S_cos, constants, cap, plane_rule, band_ratio)
    if q.tau_a <= 0:
        raise ValueError("no shear amplitude on any plane: rho_eff is undefined")
    rho_eff = effective_ratio(q.tau_a, q.sigma_n_m, q.sigma_n_a, constants.m_MWCM)
    rho = float(_capped(rho_eff, constants.sigma_A, constants.tau_A, cap))
    tau_ref = float(reference_shear(rho, constants.sigma_A, constants.tau_A, cap=False))
    k_tau = float(inverse_slope(rho, constants, cap=False))
    N_f = (
        life(q.tau_a, rho, constants, cap=False)
        if math.isfinite(k_tau) and tau_ref > 0 and k_tau > 0
        else math.nan
    )
    return dict(
        tau_a=q.tau_a,
        sigma_n_m=q.sigma_n_m,
        sigma_n_a=q.sigma_n_a,
        rho_eff=rho_eff,
        rho=rho,
        tau_A_Ref=tau_ref,
        k_tau=k_tau,
        N_f=N_f,
        E=stress_error(q.tau_a, tau_ref),
        E_tau_0=stress_error(q.tau_a, tau_ref, constants.tau_A),
    )


def _profile(r: Sequence[float], unit_tensors: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    r_arr = np.asarray(r, dtype=float)
    U = np.asarray(unit_tensors, dtype=float)
    if r_arr.ndim != 1 or r_arr.size < 2 or U.shape[0] != r_arr.size or U.shape[-2:] != (3, 3):
        raise ValueError("r must be 1-D (>= 2 samples) and unit_tensors (len(r), n_loads, 3, 3)")
    if abs(r_arr[0]) > 1e-12 or np.any(np.diff(r_arr) <= 0):
        raise ValueError("r must start at the notch root (0) and increase strictly")
    return r_arr, U


def tensors_at(r: Sequence[float], unit_tensors: np.ndarray, distance: float) -> np.ndarray:
    """Return the unit-case tensors at ``distance`` from the root, linearly interpolated."""
    r_arr, U = _profile(r, unit_tensors)
    if not 0 <= distance <= r_arr[-1]:
        raise ValueError(f"distance {distance:g} mm lies outside the profile [0, {r_arr[-1]:g}]")
    j = min(int(np.searchsorted(r_arr, distance, side="right")) - 1, r_arr.size - 2)
    t = (distance - r_arr[j]) / (r_arr[j + 1] - r_arr[j])
    return (1 - t) * U[j] + t * U[j + 1]


def assess_at(
    r: Sequence[float],
    unit_tensors: np.ndarray,
    distance: float,
    mean: Sequence[float],
    amplitude: Sequence[float],
    phase_shift: Sequence[float] | None,
    constants: MWCMConstants,
    cap: bool = True,
    plane_rule: str = "band",
    band_ratio: float = BAND_RATIO,
) -> dict[str, float]:
    """MWCM of the history at ``distance`` from the root (high cycle: ``distance = L/2``)."""
    U = tensors_at(r, unit_tensors, distance)
    return assess(
        *harmonic_tensors(U, mean, amplitude, phase_shift), constants, cap, plane_rule, band_ratio
    )


def predict_life(
    r: Sequence[float],
    unit_tensors: np.ndarray,
    mean: Sequence[float],
    amplitude: Sequence[float],
    phase_shift: Sequence[float] | None,
    constants: MWCMConstants,
    A: float,
    B: float,
    cap: bool = True,
    plane_rule: str = "band",
    band_ratio: float = BAND_RATIO,
    tol: float = 1e-6,
) -> dict[str, float]:
    """Return the estimated life ``N_f,e`` of Susmel & Taylor (2008b), Eq. (13) and Fig. 7.

    Parameters
    ----------
    r : sequence of float
        Distances from the notch root along the focus path, mm, starting at 0.
    unit_tensors : array (len(r), n_loads, 3, 3)
        Linear-elastic stress tensor of each unit load case at ``r``, MPa per unit load.
    mean, amplitude, phase_shift : sequences of float
        Load ``i`` is ``mean_i + amplitude_i sin(w t - delta_i)``, ``delta_i`` in degrees.
    constants : MWCMConstants
        Fully reversed calibration and ``m``.
    A, B : float
        ``L_M = A N_f^B`` (mm, -), Eq. (3).
    cap : bool
        Impose ``rho_eff = rho_lim`` above the limit (Fig. 7).
    tol : float
        Bisection tolerance on ``r``, mm.

    Returns
    -------
    dict
        The quantities of :func:`assess` at the critical distance, plus ``r`` (``L_M/2``) and
        ``N_f_e``.
    """
    if A <= 0 or B >= 0:
        raise ValueError("L_M(N_f) = A N_f^B needs A > 0 and B < 0")
    if not (math.isfinite(constants.k_tau_1) and math.isfinite(constants.k_tau_0)):
        raise ValueError("finite life needs the inverse slopes k_tau_1 and k_tau_0")
    r_arr, U = _profile(r, unit_tensors)

    def at(distance: float) -> dict[str, float]:
        S = harmonic_tensors(tensors_at(r_arr, U, distance), mean, amplitude, phase_shift)
        return assess(*S, constants, cap, plane_rule, band_ratio)

    def residual(out: dict[str, float], distance: float) -> float:
        n = out["N_f"]
        return -distance if math.isinf(n) else 0.5 * A * n**B - distance

    if residual(at(r_arr[0]), r_arr[0]) <= 0:
        raise ValueError("L_M/2 at the root life is not positive")
    for j in range(1, r_arr.size):
        if residual(at(r_arr[j]), r_arr[j]) <= 0:
            lo, hi = r_arr[j - 1], r_arr[j]
            while hi - lo > tol:
                mid = 0.5 * (lo + hi)
                out = at(mid)
                if residual(out, mid) > 0:
                    lo = mid
                else:
                    hi = mid
            distance = 0.5 * (lo + hi)
            out = at(distance)
            return dict(out, r=distance, N_f_e=out["N_f"])
    raise ValueError("L_M/2 never meets the focus path within the profile")
