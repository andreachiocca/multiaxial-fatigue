"""Effective Critical Plane (ECP), Chiocca & Frendo (2024), with the iterative search of Chiocca et al. (2025).

Chiocca A., Frendo F. (2024), Fatigue assessment of structural components through the Effective
Critical Plane factor, Int J Fatigue 189:108565, Eqs. (1)-(8). Chiocca A., Pedranz M., Zanini F.,
Carmignato S., Fontanari V., Benedetti M., Frendo F. (2025), Application of the Effective critical
plane approach for the fatigue assessment of ductile cast iron under multiaxial and
non-proportional loading conditions, Int J Fatigue 192:108716, Eqs. (3)-(7), (12)-(13), Section
2.2. Chiocca A., Frendo F. (2026), Fatigue assessment of welded joints subjected to multiaxial
loading conditions through the Effective Critical Plane approach, Fatigue Fract Eng Mater Struct,
Eqs. (3)-(7).

The stress and strain tensors of a linear-elastic FE model are averaged over a sphere of radius
``r_c`` (the control radius, a material parameter) centred on the critical node ``x_j``; the
Fatemi-Socie or Smith-Watson-Topper critical-plane factor is then evaluated on the averaged
tensors::

    j = arg max_i CP_i                                              (3)   critical node (2024)
    ||x_i - x_j|| <= r_c                                            (4)   node i in the sphere
    sigma_bar = sum_i sigma_i IND(||x_i - x_j|| <= r_c) / N         (5)   N nodes in the sphere
    eps_bar   = sum_i eps_i   IND(||x_i - x_j|| <= r_c) / N         (6)
    FS~  = (Delta gamma~_max / 2) F + k Delta gamma~_max sigma~_n F^2 / (2 sigma_y)   (7)
    SWT~ = (Delta eps~_max / 2) sigma~_n F^2                        (8)
    S(r_c) = std(log N_f,exp - log N_f,pred(r_c))                   (FFEMS 2026, 6)
    r_c* = arg min_{r_c} S(r_c)                                     (FFEMS 2026, 7)
    SWT_j <= max_k SWT~_k(r_c),  FS_j <= max_k FS~_k(r_c),  k = i..j    (2025, 12)-(13)

``Delta gamma~_max``, ``Delta eps~_max`` and ``sigma~_n`` are read from the averaged tensors under
unit load; ``F`` scales the unit load. FFEMS 2026 (p. 3, after Eq. 3): the arithmetic mean holds
for a uniform mesh around the notch, "otherwise, element volumes must be used as weights, and the
refined region must cover at least a sphere of radius r_c". The design curve is the power law
``ECP = A N_f^b`` fitted on the calibration tests at ``r_c*``, and a life is read from it.
Equations (12)-(13) stop the search over nodes of decreasing local factor once the next local
factor does not exceed the largest ECP found so far.

Repository choices:
    The critical-plane factors are the repository plane methods ``FatemiSocie`` and ``SWT``
    (``multifat.models.cp_methods``) run by the refined plane search of ``multifat.eval``: FS
    selects the plane of largest shear-strain amplitude, SWT the plane of largest normal-strain
    range, and both clip the largest normal stress at zero (the papers do not clip). FS is the
    repository form ``gamma_a (1 + k sigma_n / sigma_y)`` with ``gamma_a`` the engineering shear
    strain amplitude (Fatemi & Socie 1988, Eq. 8); the published ECP values of the authors are
    consistent with half of it, a constant factor that changes ``A`` but neither ``r_c*`` nor any
    life; the scale and ``k`` used by the authors are open with the maintainer. Constant
    amplitude loading is ``F_k(t) = F_m,k + F_a,k sin(omega t - phi_k)`` on each unit case ``k``;
    on every plane the shear path is then an ellipse, and its minimum circumscribed circle (the
    rule of the 2024 and 2025 papers) has the major axis as diameter, which is the repository
    ``longest_chord`` range. The Maximum Path Half Perimeter used by the 2024 paper for the 90 deg
    out-of-phase tests is not implemented. The averaged strain is the Hooke strain of the averaged
    stress, exact for one isotropic linear-elastic material (the mean is linear). The volume
    weighted mean averages element-average tensors whose centroids lie in the sphere; it needs
    elements much smaller than ``r_c`` in every direction. Both means refuse a sphere with fewer
    than ``min_count`` points (``UnderResolvedSphereError``); a count above it does not prove
    that the mesh is uniform, and an arithmetic mean on a graded mesh is biased towards the
    finer region. Two-dimensional axisymmetric models (2025 paper) pass their meridional nodes
    with ``z = 0`` (``x`` radius, ``y`` axis, torsion in the ``S_yz`` slot): the sphere then cuts
    the plane in the circle of radius ``r_c`` of the papers. The design
    curve regresses ``ln ECP`` on ``ln N_f`` and returns ``N_f = (ECP / A)^(1/b)``: the papers do
    not state the regression direction, and this one reproduces the published Zenodo lives to
    1e-14 (IJF 108565). ``S`` is the sample standard deviation (``n - 1``) of the natural-log
    life residuals (FFEMS 2026 writes log10; the arg min is the same) and the scatter index is
    ``T_ECP = exp(2 z S |b|)``, the ECP ratio between the P10 and P90 curves, with z the 90 %
    standard normal quantile (the authors' script rounds z to 1.282). ``r_c*`` is the grid value
    of least ``S``; ties go to the smaller radius. Tied local maxima of the critical-node search
    go to the lowest node index. The life-dependent control radius of the authors' script is not
    in the papers and is not implemented. Lengths are in mm, stresses in MPa.

    Findley (``criterion="FIN"``) is a repository extension: the papers apply FS and SWT and
    state that the approach "can be easily adapted to other critical plane formulations"
    (Chiocca et al. 2025, Section 2). The averaged stress tensors enter the repository Findley
    plane method (``models/cp_methods/fin.py``: ``tau_a + k_FI sigma_n,max`` on the plane of
    largest value, signed ``sigma_n,max``) with the minimum-circumscribed-circle shear amplitude
    (``longest_chord``) of the ECP papers instead of the ``rss`` default of the plain FIN model;
    the two agree under proportional loading. ``r_c`` and ``k_FI`` are calibrated together, by
    the same scatter minimisation as ``r_c``.

    CAIM (``criterion="CAIM"``) is a second repository extension: the averaged stress tensors
    enter the repository CAIM model (``models/integral_methods/caim.py``, Boehme, Papuga & Lange
    2026), whose coefficients follow from the plain limits ``Sigm1``, ``Taum1``, ``Sig0`` and
    ``Tau0`` as that criterion prescribes; no constant is fitted with ``r_c``. CAIM has no life
    law in the repository, so its index ``sigma_eq / Sigm1`` takes the design curve
    ``ECP = A N_f^b`` of the other factors. Its material scope (``Sigm1 >= Taum1``, decision
    d125) applies unchanged.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Sequence

import numpy as np

CRITERIA = ("FS", "SWT", "FIN", "CAIM")
Z_P90 = 1.2815515655446004  # standard normal quantile of 0.90: P10 and P90 bands


@dataclass(frozen=True)
class DesignCurve:
    """Power law ``ECP = A N_f^b`` with the life scatter of its calibration tests.

    Attributes
    ----------
    A, b : float
        Coefficient and exponent (``b < 0``).
    S : float
        Sample standard deviation of ``ln N_f,exp - ln N_f,pred``.
    T_ECP : float
        Scatter index ``exp(2 z S |b|)``: ratio of the P10 and P90 curves in ECP.
    n : int
        Number of tests.
    """

    A: float
    b: float
    S: float
    T_ECP: float
    n: int

    def life(self, ECP) -> np.ndarray:
        """Return ``N_f = (ECP / A)^(1/b)`` on the P50 curve."""
        return (np.asarray(ECP, dtype=float) / self.A) ** (1.0 / self.b)

    def ecp_at(self, N_f) -> np.ndarray:
        """Return ``ECP = A N_f^b`` (P50 curve)."""
        return self.A * np.asarray(N_f, dtype=float) ** self.b


@dataclass(frozen=True)
class Calibration:
    """Control-radius calibration: the scatter curve ``S(r_c)``, its minimum and the design curve."""

    r_c: float
    index: int
    r_c_grid: np.ndarray
    S_curve: np.ndarray
    curve: DesignCurve


def _tensors(S_hist) -> np.ndarray:
    T = np.asarray(S_hist, dtype=float)
    if T.ndim < 3 or T.shape[-2:] != (3, 3):
        raise ValueError(f"tensors must have shape (..., 3, 3); got {T.shape}")
    if not np.all(np.isfinite(T)):
        raise ValueError("tensors must be finite")
    return T


def in_sphere(x_i, x_j, r_c: float) -> np.ndarray:
    """Eq. (4): mask of the points ``x_i`` with ``||x_i - x_j|| <= r_c``."""
    pts = np.asarray(x_i, dtype=float)
    centre = np.asarray(x_j, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 3 or centre.shape != (3,):
        raise ValueError("x_i must have shape (M, 3) and x_j shape (3,)")
    if not r_c >= 0:
        raise ValueError(f"r_c must be >= 0, got {r_c}")
    return np.linalg.norm(pts - centre, axis=1) <= r_c * (1.0 + 1e-12) + 1e-12


class UnderResolvedSphereError(ValueError):
    """The averaging sphere holds fewer FE points than requested: the mean would not be a volume average."""


def sphere_count(x_i, x_j, r_c: float) -> int:
    """Number of points ``x_i`` inside the sphere of Eq. (4); check it before trusting a mean."""
    return int(in_sphere(x_i, x_j, r_c).sum())


def _check_count(mask: np.ndarray, r_c: float, min_count: int, what: str) -> None:
    count = int(mask.sum())
    if count < max(1, int(min_count)):
        raise UnderResolvedSphereError(
            f"{count} {what} within r_c = {r_c:g} mm of x_j (min_count = {min_count}): the mesh "
            "does not resolve the averaging sphere (FFEMS 2026: the refined region must cover it)"
        )


def nodal_average(x_i, S_hist, x_j, r_c: float, min_count: int = 1) -> np.ndarray:
    """Eqs. (5)-(6): arithmetic mean of the nodal tensors in the sphere (uniform mesh).

    Parameters
    ----------
    x_i : array (M, 3)
        Node coordinates, mm.
    S_hist : array (M, K, 3, 3) or (M, 3, 3)
        Nodal tensors, one per unit load case ``k``.
    x_j : array (3,)
        Centre of the sphere (the critical node), mm.
    r_c : float
        Control radius, mm; ``r_c = 0`` returns the tensors of the nodes at ``x_j``.
    min_count : int
        Fewest nodes accepted in the sphere; fewer raise ``UnderResolvedSphereError``.

    Returns
    -------
    ndarray (K, 3, 3) or (3, 3)
        Averaged tensors.
    """
    T = _tensors(S_hist)
    mask = in_sphere(x_i, x_j, r_c)
    if T.shape[0] != mask.shape[0]:
        raise ValueError("S_hist and x_i must have the same number of nodes")
    _check_count(mask, r_c, min_count, "nodes")
    return T[mask].mean(axis=0)


def volume_average(x_i, volume, S_hist, x_j, r_c: float, min_count: int = 1) -> np.ndarray:
    """Volume-weighted mean of element tensors whose centroids lie in the sphere (FFEMS 2026, p. 3).

    Parameters
    ----------
    x_i : array (M, 3)
        Element centroids, mm.
    volume : array (M,)
        Element volumes, mm^3.
    S_hist : array (M, K, 3, 3) or (M, 3, 3)
        Element-average tensors.
    x_j : array (3,)
        Centre of the sphere, mm.
    r_c : float
        Control radius, mm.
    min_count : int
        Fewest element centroids accepted in the sphere; fewer raise ``UnderResolvedSphereError``.

    Returns
    -------
    ndarray (K, 3, 3) or (3, 3)
        ``sum V_i sigma_i / sum V_i`` over the elements in the sphere.
    """
    T = _tensors(S_hist)
    V = np.asarray(volume, dtype=float)
    mask = in_sphere(x_i, x_j, r_c)
    if T.shape[0] != mask.shape[0] or V.shape != mask.shape:
        raise ValueError("S_hist, volume and x_i must have the same number of elements")
    if np.any(V <= 0) or not np.all(np.isfinite(V)):
        raise ValueError("element volumes must be positive and finite")
    _check_count(mask, r_c, min_count, "element centroids")
    w = V[mask] / V[mask].sum()
    return np.tensordot(w, T[mask], axes=(0, 0))


def hooke_strain(S, E: float, nu: float) -> np.ndarray:
    """Isotropic Hooke strain ``((1 + nu) S - nu tr(S) I) / E`` (tensor shear components)."""
    if not E > 0:
        raise ValueError(f"E must be positive, got {E}")
    if not -1.0 < nu < 0.5:
        raise ValueError(f"nu must lie in (-1, 0.5), got {nu}")
    S = np.asarray(S, dtype=float)
    trace = np.trace(S, axis1=-2, axis2=-1)[..., None, None]
    return ((1.0 + nu) * S - nu * trace * np.eye(3)) / E


def harmonic_tensors(S_unit, F_a, F_m=None, phi=None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Superpose unit cases into the harmonic tensors of ``F_m,k + F_a,k sin(omega t - phi_k)``.

    Parameters
    ----------
    S_unit : array (K, 3, 3)
        Tensors of the unit load cases.
    F_a, F_m : sequence of K floats
        Amplitude and mean of each load, in units of the unit case (``F_m`` defaults to zero).
    phi : sequence of K floats, optional
        Phase lag of each load, degrees (default zero: in phase).

    Returns
    -------
    S_mean, S_sin, S_cos : ndarray (3, 3)
        ``S(t) = S_mean + S_sin sin(omega t) + S_cos cos(omega t)``.
    """
    T = _tensors(S_unit)
    if T.ndim != 3:
        raise ValueError(f"S_unit must have shape (K, 3, 3); got {T.shape}")
    K = T.shape[0]
    a = np.broadcast_to(np.asarray(F_a, dtype=float), (K,))
    m = np.zeros(K) if F_m is None else np.broadcast_to(np.asarray(F_m, dtype=float), (K,))
    p = np.zeros(K) if phi is None else np.radians(np.broadcast_to(np.asarray(phi, float), (K,)))
    # sin(wt - p) = sin(wt) cos(p) - cos(wt) sin(p)
    S_mean = np.tensordot(m, T, axes=(0, 0))
    S_sin = np.tensordot(a * np.cos(p), T, axes=(0, 0))
    S_cos = np.tensordot(-a * np.sin(p), T, axes=(0, 0))
    return S_mean, S_sin, S_cos


def _plane_method(criterion: str):
    from multifat.models.cp_methods.fin import Findley
    from multifat.models.cp_methods.fs import FatemiSocie
    from multifat.models.cp_methods.swt import SWT

    class _FindleyMCC(Findley):
        """Findley with the minimum-circumscribed-circle shear amplitude of the ECP papers."""

        np_shear_rule = "longest_chord"

    if criterion == "FS":
        return FatemiSocie()
    if criterion == "SWT":
        return SWT()
    if criterion == "FIN":
        return _FindleyMCC()
    raise ValueError(f"criterion must be one of {CRITERIA}, got {criterion!r}")


_R_LIST: dict[tuple[int, int], np.ndarray] = {}


def _planes() -> np.ndarray:
    from multifat.planes.sampling import build_R_list

    key = (20, 40)
    if key not in _R_LIST:
        _R_LIST[key] = build_R_list()
    return _R_LIST[key]


def cp_factor(
    S_unit,
    F_a,
    criterion: str,
    E: float,
    nu: float,
    F_m=None,
    phi=None,
    k_FS: float | None = None,
    Sy: float | None = None,
    refine: bool = True,
    k_FI: float | None = None,
    Sigm1: float | None = None,
    Taum1: float | None = None,
    Sig0: float | None = None,
    Tau0: float | None = None,
    Su: float | None = None,
) -> float:
    """Critical-plane factor FS (Eq. 1) or SWT (Eq. 2) of the loaded tensors ``S_unit``.

    Applied to averaged tensors it is the ECP factor of Eqs. (7)-(8).

    Parameters
    ----------
    S_unit : array (K, 3, 3)
        Stress tensors of the unit load cases (local or averaged), MPa per unit load.
    F_a, F_m, phi : sequences of K floats
        Load amplitudes, means and phase lags (degrees), see ``harmonic_tensors``.
    criterion : {"FS", "SWT", "FIN", "CAIM"}
        Fatemi-Socie (shear-strain amplitude, ``k_FS`` and ``Sy`` required), Smith-Watson-Topper,
        Findley (repository extension, ``k_FI`` required) or CAIM (repository extension, plain
        fatigue limits required).
    E, nu : float
        Elastic constants for the Hooke strains, MPa and -.
    k_FS, Sy : float, optional
        Fatemi-Socie constant ``k`` and yield strength ``sigma_y``, MPa.
    refine : bool
        Refined plane search (default) or the 522-plane grid only.
    k_FI : float, optional
        Findley constant ``k`` (``FIN``).
    Sigm1, Taum1, Sig0, Tau0, Su : float, optional
        Plain fatigue limits of CAIM (``Sigm1``, ``Taum1`` required; ``Sig0`` and ``Tau0``
        estimated from ``Su`` by Boehme et al. 2026, Eqs. 1-2, when absent), MPa.

    Returns
    -------
    float
        ``(Delta gamma_max / 2)(1 + k sigma_n / sigma_y)``, ``(Delta eps_max / 2) sigma_n`` or
        ``tau_a + k sigma_n,max`` (MPa), or the CAIM index ``sigma_eq / Sigm1``.
    """
    from multifat.eval.evaluator import best_cp_for_case

    if criterion == "CAIM":
        from multifat.models.integral_methods.caim import CAIM

        limits = dict(Sigm1=Sigm1, Taum1=Taum1, Sig0=Sig0, Tau0=Tau0, Su=Su)
        if Sigm1 is None or Taum1 is None:
            raise ValueError("CAIM needs Sigm1 and Taum1")
        S_mean, S_sin, S_cos = harmonic_tensors(S_unit, F_a, F_m, phi)
        zero = np.zeros((3, 3))
        result = CAIM().evaluate_case(
            S0=S_mean + S_sin, E0=zero, S1=S_mean - S_sin, E1=zero,
            params={k: float(v) for k, v in limits.items() if v is not None},
            harmonics=dict(S_mean=S_mean, S_sin=S_sin, S_cos=S_cos),
        )  # fmt: skip
        return float(result.values[""])
    method = _plane_method(criterion)
    params: dict[str, float] = {"E": float(E), "nu": float(nu)}
    if criterion == "FS":
        if k_FS is None or Sy is None:
            raise ValueError("FS needs k_FS and Sy")
        params.update(k_FS=float(k_FS), Sy=float(Sy))
    if criterion == "FIN":
        if k_FI is None:
            raise ValueError("FIN needs k_FI")
        params.update(k_FI=float(k_FI))
    S_mean, S_sin, S_cos = harmonic_tensors(S_unit, F_a, F_m, phi)
    E_mean, E_sin, E_cos = (hooke_strain(T, E, nu) for T in (S_mean, S_sin, S_cos))
    best = best_cp_for_case(
        S0=S_mean,
        E0=E_mean,
        S1=S_mean,
        E1=E_mean,
        R_list=_planes(),
        method=method,
        params=params,
        S_sin=S_sin,
        S_cos=S_cos,
        E_sin=E_sin,
        E_cos=E_cos,
        refine=refine,
    )
    return float(best.by_metric)


def local_cp_factors(S_hist, F_a, criterion: str, E: float, nu: float, **kwargs) -> np.ndarray:
    """Local critical-plane factor ``CP_i`` of every node (the quantity maximised by Eq. 3).

    ``S_hist`` has shape ``(M, K, 3, 3)``; the other arguments are those of ``cp_factor``.
    """
    T = _tensors(S_hist)
    if T.ndim != 4:
        raise ValueError(f"S_hist must have shape (M, K, 3, 3); got {T.shape}")
    return np.array([cp_factor(T[i], F_a, criterion, E, nu, **kwargs) for i in range(T.shape[0])])


def critical_node(S_hist, F_a, criterion: str, E: float, nu: float, **kwargs) -> int:
    """Eq. (3): index ``j`` of the node with the largest local factor (lowest index on a tie)."""
    return int(np.argmax(local_cp_factors(S_hist, F_a, criterion, E, nu, **kwargs)))


def ecp_factor(
    x_i,
    S_hist,
    x_j,
    r_c: float,
    F_a,
    criterion: str,
    E: float,
    nu: float,
    volume=None,
    min_count: int = 1,
    **kwargs,
) -> float:
    """Eqs. (5)-(8): ECP factor of the sphere of radius ``r_c`` centred on ``x_j``.

    With ``volume`` the tensors are element averages at the centroids ``x_i`` and the mean is
    volume weighted (FFEMS 2026); otherwise they are nodal and the mean is arithmetic.
    Fewer than ``min_count`` points in the sphere raise ``UnderResolvedSphereError``. The
    remaining keyword arguments are those of ``cp_factor``.
    """
    if volume is None:
        S_bar = nodal_average(x_i, S_hist, x_j, r_c, min_count)
    else:
        S_bar = volume_average(x_i, volume, S_hist, x_j, r_c, min_count)
    if S_bar.ndim == 2:
        S_bar = S_bar[None]
    return cp_factor(S_bar, F_a, criterion, E, nu, **kwargs)


@dataclass(frozen=True)
class SearchResult:
    """Iterative ECP search: the node of largest ECP, its value and the nodes visited."""

    node: int
    ECP: float
    visited: tuple[int, ...]
    local: np.ndarray


def max_ecp_search(
    x_i, S_hist, r_c: float, F_a, criterion: str, E: float, nu: float, min_count: int = 1, **kwargs
) -> SearchResult:
    """Iterative search of the largest ECP over nodes of decreasing local factor (2025, Eqs. 12-13).

    Nodes are visited in decreasing order of their local factor ``CP_i``; the ECP of each is
    computed and the largest kept; the search stops at the first node ``j`` whose local factor
    satisfies ``CP_j <= max_k ECP_k``.
    """
    T = _tensors(S_hist)
    pts = np.asarray(x_i, dtype=float)
    local = local_cp_factors(T, F_a, criterion, E, nu, **kwargs)
    order = np.argsort(-local, kind="stable")
    best_node, best = int(order[0]), -math.inf
    visited = []
    for j in order:
        if visited and local[j] <= best:
            break
        value = ecp_factor(
            pts, T, pts[j], r_c, F_a, criterion, E, nu, min_count=min_count, **kwargs
        )
        visited.append(int(j))
        if value > best:
            best_node, best = int(j), value
    return SearchResult(best_node, float(best), tuple(visited), local)


def fit_design_curve(ECP, N_f, z: float = Z_P90) -> DesignCurve:
    """Power law ``ECP = A N_f^b`` by least squares of ``ln ECP`` on ``ln N_f``, with its scatter.

    Parameters
    ----------
    ECP : sequence of float
        ECP factors of the tests (positive).
    N_f : sequence of float
        Experimental lives, cycles.
    z : float
        Standard normal quantile of the survival bands (default: P10 and P90).

    Returns
    -------
    DesignCurve
        ``A``, ``b``, the life scatter ``S`` and ``T_ECP = exp(2 z S |b|)``.
    """
    y = np.asarray(ECP, dtype=float)
    N = np.asarray(N_f, dtype=float)
    if y.shape != N.shape or y.ndim != 1 or y.size < 3:
        raise ValueError("ECP and N_f must be one-dimensional, of equal length (>= 3)")
    if np.any(y <= 0) or np.any(N <= 0):
        raise ValueError("ECP and N_f must be positive")
    X = np.column_stack([np.ones_like(N), np.log(N)])
    (lnA, b), *_ = np.linalg.lstsq(X, np.log(y), rcond=None)
    if not b < 0:
        raise ValueError(f"fitted exponent b = {b:g} is not negative")
    A = math.exp(lnA)
    residual = np.log(N) - np.log((y / A) ** (1.0 / b))
    S = float(np.std(residual, ddof=1))
    return DesignCurve(A=A, b=float(b), S=S, T_ECP=math.exp(2.0 * z * S * abs(b)), n=int(y.size))


def scatter_curve(ECP, N_f) -> np.ndarray:
    """FFEMS 2026 Eq. (6): ``S(r_c)`` for an ``(n_rc, n_tests)`` matrix of ECP factors."""
    M = np.asarray(ECP, dtype=float)
    if M.ndim != 2:
        raise ValueError("ECP must have shape (n_rc, n_tests)")
    return np.array([fit_design_curve(row, N_f).S for row in M])


def calibrate_control_radius(r_c_grid: Sequence[float], ECP, N_f) -> Calibration:
    """FFEMS 2026 Eq. (7): ``r_c* = arg min S(r_c)`` over a grid, with the design curve at ``r_c*``.

    Parameters
    ----------
    r_c_grid : sequence of float
        Trial control radii, mm, increasing.
    ECP : array (n_rc, n_tests)
        ECP factor of every calibration test at every trial radius (tests of at least two
        notch geometries).
    N_f : sequence of float
        Experimental lives of the tests.

    Returns
    -------
    Calibration
        ``r_c*``, its grid index, the scatter curve and the design curve at ``r_c*``.
    """
    grid = np.asarray(r_c_grid, dtype=float)
    M = np.asarray(ECP, dtype=float)
    if grid.ndim != 1 or M.shape[0] != grid.size:
        raise ValueError("ECP must have one row per trial radius")
    if np.any(np.diff(grid) <= 0):
        raise ValueError("r_c_grid must increase strictly")
    S = scatter_curve(M, N_f)
    i = int(np.argmin(S))
    return Calibration(float(grid[i]), i, grid, S, fit_design_curve(M[i], N_f))


@dataclass(frozen=True)
class JointCalibration:
    """Joint calibration of ``r_c`` and a criterion constant: the scatter surface and its minimum."""

    r_c: float
    constant: float
    index: tuple[int, int]
    r_c_grid: np.ndarray
    constant_grid: np.ndarray
    S_surface: np.ndarray
    curve: DesignCurve

    @property
    def on_bound(self) -> tuple[bool, bool]:
        """Whether the minimum lies on the first or last value of the ``r_c`` and constant grids."""
        i, j = self.index
        return (j in (0, self.r_c_grid.size - 1), i in (0, self.constant_grid.size - 1))


def calibrate_radius_and_constant(
    r_c_grid: Sequence[float], constant_grid: Sequence[float], ECP, N_f
) -> JointCalibration:
    """``(k*, r_c*) = arg min S(k, r_c)`` over a grid, with the design curve at the minimum.

    The extension of FFEMS 2026 Eq. (7) to a criterion constant (``k_FS`` of FS, ``k_FI`` of
    Findley) that, like ``r_c``, changes the ECP of every calibration test: the pair is chosen
    by the same objective, the life scatter ``S`` of the design curve fitted on the calibration
    tests of at least two notch geometries.

    Parameters
    ----------
    r_c_grid, constant_grid : sequence of float
        Trial control radii (mm) and constants, each increasing.
    ECP : array (n_constant, n_rc, n_tests)
        ECP factor of every calibration test at every grid point.
    N_f : sequence of float
        Experimental lives of the tests.

    Returns
    -------
    JointCalibration
        The pair, its grid indices ``(i_constant, j_rc)``, the scatter surface (``inf`` where the
        fitted design curve does not decrease) and the design curve.
    """
    rg = np.asarray(r_c_grid, dtype=float)
    kg = np.asarray(constant_grid, dtype=float)
    M = np.asarray(ECP, dtype=float)
    if M.ndim != 3 or M.shape[:2] != (kg.size, rg.size):
        raise ValueError("ECP must have shape (n_constant, n_rc, n_tests)")
    if np.any(np.diff(rg) <= 0) or np.any(np.diff(kg) <= 0):
        raise ValueError("the grids must increase strictly")

    def scatter(row):
        try:
            S = fit_design_curve(row, N_f).S
        except ValueError:  # no decreasing design curve at this pair: not admissible
            return math.inf
        return S if math.isfinite(S) else math.inf  # a flat curve: lives overflow

    S = np.array([[scatter(M[i, j]) for j in range(rg.size)] for i in range(kg.size)])
    if not np.isfinite(S).any():
        raise ValueError("no grid point gives a decreasing design curve")
    i, j = np.unravel_index(int(np.argmin(S)), S.shape)
    return JointCalibration(
        float(rg[j]), float(kg[i]), (int(i), int(j)), rg, kg, S, fit_design_curve(M[i, j], N_f)
    )
