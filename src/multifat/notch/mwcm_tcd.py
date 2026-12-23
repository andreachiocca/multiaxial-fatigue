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
    taken (Susmel 2008a, p. 296), then the larger damage. For the single-harmonic histories this
    module accepts, the ``mcc`` amplitude equals the maximum-chord amplitude of Susmel (2008a,
    p. 302). The cap at ``rho_lim`` applies to both ``k_tau`` and ``tau_A,Ref`` (2008b, Fig. 2b
    and Fig. 7) and is optional (``cap=False`` gives the uncapped laws of 2003a, which applied
    no cap). ``rho_lim`` needs ``2 tau_A > sigma_A``; otherwise ``MaterialScopeError``. Eq. (10)
    can return ``m`` outside [0, 1]; Susmel (2008a, p. 300) states that ``m`` ranges between 0
    and 1 and his Table 1 prints 1.00 where Eq. (10) gives more, so ``m`` is clipped to [0, 1]
    unless ``clip=False``. The tensors at a distance ``r`` are linearly interpolated between the
    samples of the bisector profile. The life of Eq. (13) is found as in Fig. 7: the profile
    samples are scanned from the root outwards for the first sign change of
    ``A N_f(r)^B / 2 - r``, which is then refined by bisection on ``r``. Life equations use
    the published fully reversed calibration only (2008b, p. 1055). Lengths are in mm and
    stresses in MPa.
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
    """Return the error in stress, ``(tau_a - tau_A,Ref) / tau_0``.

    With ``tau_0`` this is Susmel (2008a), Eq. (12), where ``b = tau_0``; without it the divisor
    is ``tau_A,Ref``, the error printed in Table 4 of Susmel & Taylor (2003a).
    """
    return (tau_a - tau_A_Ref) / (tau_A_Ref if tau_0 is None else tau_0)


def life_error_index(N_f: float, N_f_e: float) -> float:
    """Return the life error index ``E_N`` of Lazzarin & Susmel (2003b), Eqs. (9)-(10)."""
    return N_f / N_f_e - 1 if N_f > N_f_e else 1 - N_f_e / N_f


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


def critical_plane(
    S_mean: np.ndarray,
    S_sin: np.ndarray,
    S_cos: np.ndarray,
    constants: MWCMConstants | None = None,
    cap: bool = True,
) -> PlaneQuantities:
    """Return the quantities on the plane of maximum ``tau_a`` (ties: largest ``sigma_n,max``).

    The history is ``S(t) = S_mean + S_sin sin(w t) + S_cos cos(w t)``. ``constants`` only
    orders planes still tied on both ``tau_a`` and ``sigma_n,max`` (by the larger
    ``tau_a / tau_A,Ref``).
    """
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
    return PlaneQuantities(
        tau_a=0.5 * float(metric[j]),
        sigma_n_m=0.5 * float(S0r[2, 2] + S1r[2, 2]),
        sigma_n_a=0.5 * abs(float(S0r[2, 2] - S1r[2, 2])),
        n=tuple(float(v) for v in unit[j]),
    )


def assess(
    S_mean: np.ndarray,
    S_sin: np.ndarray,
    S_cos: np.ndarray,
    constants: MWCMConstants,
    cap: bool = True,
) -> dict[str, float]:
    """Return the MWCM quantities and life of one history (Eqs. 4-12).

    Returns
    -------
    dict
        ``tau_a``, ``sigma_n_m``, ``sigma_n_a``, ``rho_eff`` (Eq. 4, uncapped), ``rho`` (used,
        capped when ``cap``), ``tau_A_Ref``, ``k_tau``, ``N_f`` (Eq. 12) and ``E`` (stress
        error of Susmel 2008a, Eq. 12).
    """
    q = critical_plane(S_mean, S_sin, S_cos, constants, cap)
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
        E=stress_error(q.tau_a, tau_ref, constants.tau_A),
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
) -> dict[str, float]:
    """MWCM of the history at ``distance`` from the root (high cycle: ``distance = L/2``)."""
    U = tensors_at(r, unit_tensors, distance)
    return assess(*harmonic_tensors(U, mean, amplitude, phase_shift), constants, cap)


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
        return assess(*S, constants, cap)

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
