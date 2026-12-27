"""Effective Critical Plane (Chiocca & Frendo): paper reproduction, closed forms, FE consistency.

Three kinds of evidence are kept apart:

- paper reproduction: the published Zenodo data of IJF 108565 (En3B) and IJF 108716 (GJS)
  give, for every test, the ECP factor at the calibrated control radius and the expected life.
  The design-curve fit, the life law and the scatter index of the module must return the
  published lives and the scatter of Table 4 from those ECP values alone (no FE involved);
- closed forms: uniform fields, the r_c -> 0 limit, uniaxial and torsional values, the load
  scaling of Eqs. (7)-(8), the iterative search and the calibration on constructed data;
- FE consistency: the repository V-notch and 8 mm hole models (tools/fe_notched) against the
  unit-load ECP factors implied by the published ECP values and nominal stresses. These depend
  on our FE, not on the authors'.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from multifat.notch import ecp

from _paper import load_table

DATA = Path(__file__).resolve().parents[1] / "data"

EN3B = load_table("chiocca_frendo_2024_ecp_zenodo")
GJS = load_table("chiocca_2025_ecp_gjs_zenodo")
TABLE4 = load_table("chiocca_frendo_2024_table4").set_index("dataset")
TABLE_A5 = load_table("chiocca_frendo_2024_tableA5")
EN3B_CAL = ("Axial_V_notch_R_-1", "Axial_Hole_8_R_-1")
GJS_CAL = ("ASS_SHARP_R-1", "ASS_BLUNT_R-1")
E_EN3B, NU_EN3B, K_EN3B, SY_EN3B = 200000.0, 0.3, 0.4, 606.2  # IJF 108565, Table 1


def _curve(table, criterion, datasets):
    rows = table[(table.criterion == criterion) & table.dataset.isin(datasets)]
    return ecp.fit_design_curve(rows.ECP.to_numpy(), rows.N_f.to_numpy())


# ---------------------------------------------------------------- paper reproduction, IJF 108565


@pytest.mark.parametrize("criterion", ["FS", "SWT"])
def test_2024_design_curve_returns_published_lives(criterion):
    """Fit on V notch + 8 mm hole (R = -1); every published N_fe follows from its ECP value."""
    curve = _curve(EN3B, criterion, EN3B_CAL)
    rows = EN3B[EN3B.criterion == criterion]
    assert len(rows) == 159
    np.testing.assert_allclose(curve.life(rows.ECP.to_numpy()), rows.N_fe.to_numpy(), rtol=1e-9)


def test_2024_calibration_scatter_fs():
    """Table 4, calibration dataset (R = -1), FS at r_c = 0.20 mm: T_ECP = 1.202."""
    assert _curve(EN3B, "FS", EN3B_CAL).T_ECP == pytest.approx(
        TABLE4.loc["calibration", "T_FS"], abs=1e-3
    )


@pytest.mark.xfail(
    strict=True,
    reason="Table 4 prints T_ECP = 1.318 for the SWT calibration set; the Zenodo SWT values, which "
    "reproduce their own expected lives to 1e-14, give 1.3255 (1.3256 with z = 1.282). Unexplained: "
    "possibly computed at another r_c grid point; open with the maintainer.",
)
def test_2024_calibration_scatter_swt():
    assert _curve(EN3B, "SWT", EN3B_CAL).T_ECP == pytest.approx(
        TABLE4.loc["calibration", "T_SWT"], abs=1e-3
    )


SINGLE = [d for d in TABLE4.index if d not in ("calibration", "prevision")]


@pytest.mark.parametrize("criterion", ["FS", "SWT"])
@pytest.mark.parametrize("dataset", SINGLE)
def test_2024_table4_single_dataset_scatter(dataset, criterion):
    """Table 4, single datasets: each set fitted on its own.

    The recomputed values differ from the printed three decimals by at most one unit of the last
    digit, in either direction (1.39196 is printed 1.391, 1.10052 is printed 1.101), so the
    tolerance is one unit of the last printed digit.
    """
    rows = EN3B[(EN3B.criterion == criterion) & (EN3B.dataset == dataset)]
    T = ecp.fit_design_curve(rows.ECP.to_numpy(), rows.N_f.to_numpy()).T_ECP
    assert T == pytest.approx(TABLE4.loc[dataset, f"T_{criterion}"], abs=1.0e-3 + 1e-12)


@pytest.mark.xfail(
    strict=True,
    reason="Table 4 'Prevision dataset' (1.773 FS, 4.549 SWT): pooling every non-calibration Zenodo "
    "set gives 1.767 and 4.517; no subset of whole datasets or life threshold tried reproduces both. "
    "The composition of the printed pool is not stated.",
)
@pytest.mark.parametrize("criterion", ["FS", "SWT"])
def test_2024_table4_prevision_scatter(criterion):
    rows = EN3B[(EN3B.criterion == criterion) & ~EN3B.dataset.isin(EN3B_CAL)]
    T = ecp.fit_design_curve(rows.ECP.to_numpy(), rows.N_f.to_numpy()).T_ECP
    assert T == pytest.approx(TABLE4.loc["prevision", f"T_{criterion}"], abs=1e-3)


# ---------------------------------------------------------------- paper reproduction, IJF 108716


def _half_unit_3sd(v):
    """Half a unit of the third significant digit, relative to the value."""
    v = np.abs(np.asarray(v, dtype=float))
    return 0.5 * 10 ** (np.floor(np.log10(v)) - 2) / v


@pytest.mark.parametrize("criterion", ["FS", "SWT"])
def test_2025_design_curve_returns_published_lives(criterion):
    """GJS: fit on the sharp and blunt axial sets (R = -1); every N_fe follows from its ECP.

    Zenodo prints N_f and ECP to three significant digits. The tolerance on ln N_fe is the
    rounding of the row's ECP divided by |b|, plus the largest rounding of the calibration ECP
    (over |b|) and N_f, which bounds the shift of the fitted curve.
    """
    curve = _curve(GJS, criterion, GJS_CAL)
    cal = GJS[(GJS.criterion == criterion) & GJS.dataset.isin(GJS_CAL)]
    rows = GJS[GJS.criterion == criterion]
    shift = np.max(_half_unit_3sd(cal.ECP)) / abs(curve.b) + np.max(_half_unit_3sd(cal.N_f))
    tol = _half_unit_3sd(rows.ECP) / abs(curve.b) + shift
    err = np.abs(np.log(curve.life(rows.ECP.to_numpy()) / rows.N_fe.to_numpy()))
    assert np.all(err <= tol)


@pytest.mark.parametrize("criterion, printed", [("FS", 1.17), ("SWT", 1.25)])
def test_2025_calibration_scatter(criterion, printed):
    """Section 4.1 and Fig. 4: T_ECP = 1:1.17 (FS) and 1:1.25 (SWT), two decimals.

    Recomputed: 1.1771 and 1.2461. One is truncated, the other rounded, so the tolerance is one
    unit of the last printed digit.
    """
    assert _curve(GJS, criterion, GJS_CAL).T_ECP == pytest.approx(printed, abs=0.01 + 1e-12)


# ------------------------------------------------------- paper reproduction, FFEMS 2026, Table 6


def _half_unit_printed(text):
    """Half a unit of the last printed digit of a decimal string, absolute."""
    digits = text.split("e")[0]
    decimals = len(digits.split(".")[1]) if "." in digits else 0
    exponent = int(text.split("e")[1]) if "e" in text else 0
    return 0.5 * 10.0 ** (exponent - decimals)


@pytest.mark.parametrize(
    "A, b, ecp_2e6",
    [
        ("0.01392", "-0.1938", "8.37e-4"),
        ("0.00934", "-0.1582", "9.41e-4"),
        ("64.8", "-0.368", "3.11e-1"),
        ("14.72", "-0.271", "2.89e-1"),
    ],
)
def test_2026_table6_design_curves(A, b, ecp_2e6):
    """FFEMS 2026 Table 6: ECP(2e6) = A (2e6)^b; the life law inverts it.

    Tolerance: the printed rounding of A (relative), of b (times ln 2e6) and of ECP(2e6).
    """
    curve = ecp.DesignCurve(A=float(A), b=float(b), S=0.0, T_ECP=1.0, n=0)
    rel = (
        _half_unit_printed(A) / float(A)
        + _half_unit_printed(b) * math.log(2e6)
        + _half_unit_printed(ecp_2e6) / float(ecp_2e6)
    )
    assert float(curve.ecp_at(2e6)) == pytest.approx(float(ecp_2e6), rel=rel)
    assert float(curve.life(curve.ecp_at(2e6))) == pytest.approx(2e6, rel=1e-12)


# ---------------------------------------------------------------- closed forms


def _lattice(spacing=0.02, half=0.3):
    g = np.arange(-half, half + 1e-9, spacing)
    X, Y, Z = np.meshgrid(g, g, g, indexing="ij")
    return np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])


def _uniaxial(sigma):
    T = np.zeros((3, 3))
    T[0, 0] = sigma
    return T


def _torsion(tau):
    T = np.zeros((3, 3))
    T[0, 1] = T[1, 0] = tau
    return T


FS_KW = dict(k_FS=K_EN3B, Sy=SY_EN3B)


@pytest.mark.parametrize("criterion", ["FS", "SWT"])
@pytest.mark.parametrize("r_c", [0.0, 0.05, 0.13, 0.3])
def test_uniform_field_ecp_equals_local(criterion, r_c):
    """A uniform field: the ECP equals the local factor for any r_c, nodal or volume weighted."""
    x = _lattice(0.05)
    T = np.broadcast_to(np.stack([_uniaxial(1.0), _torsion(0.6)]), (len(x), 2, 3, 3))
    kw = FS_KW if criterion == "FS" else {}
    load = dict(F_a=[150.0, 100.0], phi=[0.0, 90.0])
    local = ecp.cp_factor(T[0], criterion=criterion, E=E_EN3B, nu=NU_EN3B, **load, **kw)
    nodal = ecp.ecp_factor(
        x, T, np.zeros(3), r_c, criterion=criterion, E=E_EN3B, nu=NU_EN3B, **load, **kw
    )
    vol = ecp.ecp_factor(
        x,
        T,
        np.zeros(3),
        r_c,
        criterion=criterion,
        E=E_EN3B,
        nu=NU_EN3B,
        volume=np.ones(len(x)),
        **load,
        **kw,
    )
    assert nodal == pytest.approx(local, rel=1e-12)
    assert vol == pytest.approx(local, rel=1e-12)


def test_rc_zero_is_the_local_value_of_the_centre_node():
    """r_c -> 0: the sphere holds the centre node only, so the ECP is its local factor."""
    rng = np.random.default_rng(1)
    x = rng.uniform(-1, 1, (40, 3))
    A = rng.normal(size=(40, 1, 3, 3))
    T = 0.5 * (A + np.swapaxes(A, -1, -2))
    value = ecp.ecp_factor(x, T, x[7], 0.0, [100.0], "SWT", E_EN3B, NU_EN3B)
    assert value == pytest.approx(ecp.cp_factor(T[7], [100.0], "SWT", E_EN3B, NU_EN3B), rel=1e-12)


def test_uniaxial_closed_forms():
    """R = -1 tension: SWT = sigma_a^2 / E; FS = (1 + nu) sigma_a / E (1 + k sigma_a / (2 sigma_y))."""
    s = 200.0
    T = _uniaxial(1.0)[None]
    swt = ecp.cp_factor(T, [s], "SWT", E_EN3B, NU_EN3B)
    fs = ecp.cp_factor(T, [s], "FS", E_EN3B, NU_EN3B, **FS_KW)
    assert swt == pytest.approx(s**2 / E_EN3B, rel=1e-9)
    gamma_a = (1 + NU_EN3B) * s / E_EN3B
    assert fs == pytest.approx(gamma_a * (1 + K_EN3B * (s / 2) / SY_EN3B), rel=1e-9)


def test_torsion_closed_forms():
    """R = -1 torsion: SWT = (1 + nu) tau_a^2 / E; FS = 2 (1 + nu) tau_a / E (sigma_n = 0)."""
    tau = 150.0
    T = _torsion(1.0)[None]
    assert ecp.cp_factor(T, [tau], "SWT", E_EN3B, NU_EN3B) == pytest.approx(
        (1 + NU_EN3B) * tau**2 / E_EN3B, rel=1e-9
    )
    assert ecp.cp_factor(T, [tau], "FS", E_EN3B, NU_EN3B, **FS_KW) == pytest.approx(
        2 * (1 + NU_EN3B) * tau / E_EN3B, rel=1e-9
    )


def test_load_scaling_eqs_7_8():
    """Eq. (7): FS~ = a F + b F^2; Eq. (8): SWT~ = c F^2, from the averaged unit-load tensors."""
    rng = np.random.default_rng(3)
    A = rng.normal(size=(1, 3, 3))
    T = 0.5 * (A + np.swapaxes(A, -1, -2))
    F = np.array([1.0, 2.0, 3.0])
    fs = np.array([ecp.cp_factor(T, [f], "FS", E_EN3B, NU_EN3B, **FS_KW) for f in F])
    swt = np.array([ecp.cp_factor(T, [f], "SWT", E_EN3B, NU_EN3B) for f in F])
    a, b = np.linalg.lstsq(np.column_stack([F, F**2]), fs, rcond=None)[0]
    np.testing.assert_allclose(a * F + b * F**2, fs, rtol=1e-9)
    np.testing.assert_allclose(swt / F**2, swt[0], rtol=1e-9)


def test_nodal_average_is_eq_5():
    """Eq. (5): the arithmetic mean of the nodes with ||x_i - x_j|| <= r_c."""
    x = np.array([[0, 0, 0], [0.1, 0, 0], [0, 0.2, 0], [0.3, 0, 0]], dtype=float)
    T = np.stack([_uniaxial(v) for v in (4.0, 2.0, 1.0, 9.0)])
    assert ecp.nodal_average(x, T, x[0], 0.2)[0, 0] == pytest.approx((4 + 2 + 1) / 3)
    assert ecp.sphere_count(x, x[0], 0.2) == 3


def test_volume_average_weights():
    """FFEMS 2026: element tensors weighted by their volumes."""
    x = np.array([[0, 0, 0], [0.1, 0, 0], [0.5, 0, 0]], dtype=float)
    T = np.stack([_uniaxial(v) for v in (4.0, 1.0, 9.0)])
    out = ecp.volume_average(x, [1.0, 3.0, 5.0], T, x[0], 0.2)
    assert out[0, 0] == pytest.approx((4 * 1 + 1 * 3) / 4)


def test_under_resolved_sphere_is_refused():
    """A sphere with fewer points than min_count raises instead of averaging nothing."""
    x = np.array([[0, 0, 0], [0.5, 0, 0]], dtype=float)
    T = np.stack([_uniaxial(1.0), _uniaxial(2.0)])
    with pytest.raises(ecp.UnderResolvedSphereError):
        ecp.volume_average(x + [0.3, 0, 0], [1.0, 1.0], T, x[0], 0.2)
    with pytest.raises(ecp.UnderResolvedSphereError):
        ecp.nodal_average(x, T, x[0], 0.2, min_count=5)


def test_iterative_search_eqs_12_13():
    """2025, Section 2.2: an isolated local peak loses to a node inside a broad high region.

    Node 0 carries the largest local factor but sits alone; nodes 10-14 are slightly lower but
    surrounded by equally loaded nodes, so the largest ECP is centred among them and the search
    stops when the next local factor drops below that ECP.
    """
    x = np.zeros((20, 3))
    x[:, 0] = np.arange(20) * 0.1
    amp = np.full(20, 0.2)
    amp[0] = 1.2
    amp[10:15] = 1.0
    T = np.stack([_uniaxial(a) for a in amp])[:, None]
    res = ecp.max_ecp_search(x, T, 0.21, [100.0], "SWT", E_EN3B, NU_EN3B)
    assert res.node == 12
    assert res.visited[0] == 0
    assert res.ECP == pytest.approx(100.0**2 / E_EN3B, rel=1e-9)
    assert 15 not in res.visited  # local 0.2^2 <= stored ECP: stopped
    assert ecp.critical_node(T, [100.0], "SWT", E_EN3B, NU_EN3B) == 0


def test_calibration_recovers_a_constructed_radius():
    """Eq. (7): two geometries whose ECP collapse on one power law only at r_c = 0.15 mm."""
    grid = np.round(np.arange(0.05, 0.301, 0.01), 10)
    N = np.array([1e5, 3e5, 1e6, 3e6])
    true = 0.02 * N**-0.2
    geo_a = true[None, :] * (1 + 2.0 * (grid[:, None] - 0.15))
    geo_b = true[None, :] * (1 - 3.0 * (grid[:, None] - 0.15))
    cal = ecp.calibrate_control_radius(grid, np.hstack([geo_a, geo_b]), np.concatenate([N, N]))
    assert cal.r_c == pytest.approx(0.15)
    assert cal.curve.A == pytest.approx(0.02, rel=1e-9)
    assert cal.curve.b == pytest.approx(-0.2, rel=1e-9)
    assert cal.S_curve[cal.index] == pytest.approx(0.0, abs=1e-9)


# ---------------------------------------------------------------- FE consistency (our FE)


def _sphere(case):
    with open(DATA / "notch" / "en3b07_ecp_sphere.csv", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(line for line in fh if not line.startswith("#"))]
    rows = [r for r in rows if r["case"] == case and r["step"] == "1"]
    x = np.array([[float(r[k]) for k in ("x", "y", "z")] for r in rows])
    s = np.array(
        [[float(r[k]) for k in ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")] for r in rows]
    )
    T = np.zeros((len(rows), 1, 3, 3))
    for c, (i, j) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2))):
        T[:, 0, i, j] = T[:, 0, j, i] = s[:, c]
    return x, T


def _published_unit_values(dataset):
    """Unit-load factors implied by Zenodo ECP values and Table A.5 stresses (R = -1).

    FS~ = a sigma_a + c sigma_a^2 (Eq. 7) by least squares; SWT~ / sigma_a^2 averaged (Eq. 8).
    """
    loads = TABLE_A5[TABLE_A5.dataset == dataset]
    out = {}
    for criterion in ("FS", "SWT"):
        rows = EN3B[(EN3B.criterion == criterion) & (EN3B.dataset == dataset)]
        s = np.array([loads.sigma_a[(loads.N_f - n).abs() < 1.0].iloc[0] for n in rows.N_f.round()])
        y = rows.ECP.to_numpy()
        if criterion == "FS":
            out["FS"] = np.linalg.lstsq(np.column_stack([s, s**2]), y, rcond=None)[0]
        else:
            out["SWT"] = float(np.mean(y / s**2))
    return out


def test_fe_v_notch_local_factor_and_resolution():
    """Repository V-notch model (L2): the centre node carries the largest local SWT; documented counts.

    The mesh is fine in the plane (169 nodes within 0.2 mm) but has nodes every 0.375 mm through
    the thickness: the sphere holds only nodes of the mid-thickness plane.
    """
    x, T = _sphere("EN3B07_V")
    j = ecp.critical_node(T, [1.0], "SWT", E_EN3B, NU_EN3B, refine=False)
    assert np.allclose(x[j], [4.0, 0.0, 3.0])
    inside = ecp.in_sphere(x, x[j], 0.2)
    assert inside.sum() == 169
    assert np.allclose(x[inside, 2], 3.0)


@pytest.mark.xfail(
    strict=True,
    reason="FE consistency, V notch, nodal mean of the repository model (graded in-plane mesh, "
    "0.375 mm through the thickness) against the authors' uniform 0.02 mm 3D mesh: our unit-load "
    "SWT~(0.25) is 2.1x and FS~(0.20) linear term 2.6x the values implied by the published ECP. "
    "The arithmetic mean on a graded mesh is biased towards the root (FFEMS 2026 note on Eq. 3), "
    "FS may also differ by the factor 1/2 discussed in the module docstring.",
)
def test_fe_consistency_v_notch():
    x, T = _sphere("EN3B07_V")
    pub = _published_unit_values("Axial_V_notch_R_-1")
    swt = ecp.ecp_factor(x, T, np.array([4.0, 0, 3.0]), 0.25, [1.0], "SWT", E_EN3B, NU_EN3B)
    fs_lin = ecp.ecp_factor(
        x, T, np.array([4.0, 0, 3.0]), 0.20, [1.0], "FS", E_EN3B, NU_EN3B, k_FS=0.0, Sy=SY_EN3B
    )
    assert swt == pytest.approx(pub["SWT"], rel=0.05)
    assert fs_lin == pytest.approx(pub["FS"][0], rel=0.05)


def test_fe_hole_8_is_under_resolved():
    """Repository 8 mm hole model (L2): a single node within r_c = 0.20 mm, refused at min_count = 10."""
    x, T = _sphere("EN3B07_H80")
    centre = x[np.argmax(T[:, 0, 1, 1])]
    assert ecp.sphere_count(x, centre, 0.2) == 1
    with pytest.raises(ecp.UnderResolvedSphereError):
        ecp.ecp_factor(x, T, centre, 0.2, [1.0], "SWT", E_EN3B, NU_EN3B, min_count=10)


def test_published_unit_values_are_self_consistent():
    """The En3B Zenodo ECP values follow Eqs. (7)-(8) in the Table A.5 stresses within the 0.1 MPa rounding."""
    for dataset in ("Axial_V_notch_R_-1", "Axial_Hole_8_R_-1"):
        pub = _published_unit_values(dataset)
        loads = TABLE_A5[TABLE_A5.dataset == dataset]
        rows = EN3B[(EN3B.criterion == "SWT") & (EN3B.dataset == dataset)]
        s = np.array([loads.sigma_a[(loads.N_f - n).abs() < 1.0].iloc[0] for n in rows.N_f.round()])
        rel = 2 * 0.05 / s  # SWT ~ sigma^2: twice the relative rounding of sigma_a
        assert np.all(np.abs(rows.ECP.to_numpy() / (pub["SWT"] * s**2) - 1) <= 2 * rel)
        assert math.isfinite(pub["FS"][0]) and pub["FS"][0] > 0


# ------------------------------- authors' calibration inputs (andreachiocca/ecp, relicensed MIT)


def _author_fs_matrix(grid):
    """FS~ of every calibration test versus r_c from the authors' unit-load polynomials (Eq. 7)."""
    poly = load_table("../ecp/chiocca_2024_fs_calibration_polynomials")
    tests = load_table("../ecp/chiocca_2024_fs_calibration_tests")
    coeffs = ["c6", "c5", "c4", "c3", "c2", "c1", "c0"]
    cols, N = [], []
    for geometry in ("Axial_Hole_8_R_-1", "Axial_V_notch_R_-1"):
        rows = poly[poly.geometry == geometry].set_index("quantity")
        dgam = np.polyval(rows.loc["dgam", coeffs].to_numpy(float), grid)
        sn = np.polyval(rows.loc["sn", coeffs].to_numpy(float), grid)
        for F, n in tests.loc[tests.geometry == geometry, ["F", "N_f"]].to_numpy():
            cols.append(0.5 * (F * dgam + F**2 * (K_EN3B / SY_EN3B) * dgam * sn))
            N.append(n)
    return np.array(cols).T, np.array(N)


GRID_2024 = np.linspace(0.0, 0.5, 500)  # trial radii of the authors' script


def test_author_polynomials_reproduce_published_fs_values():
    """At the grid radius nearest 0.20 mm the authors' inputs give the published Zenodo FS~."""
    i = int(np.argmin(np.abs(GRID_2024 - 0.2)))
    M, N = _author_fs_matrix(GRID_2024)
    pub = EN3B[(EN3B.criterion == "FS") & EN3B.dataset.isin(EN3B_CAL)]
    for n, value in zip(N, M[i]):
        row = pub[(pub.N_f - n).abs() < 1e-3]
        assert value == pytest.approx(float(row.ECP.iloc[0]), rel=1e-9)


@pytest.mark.xfail(
    strict=True,
    reason="IJF 108565 reports r_c(FS) = 0.20 mm (Fig. 6c, R = -1, V notch + 8 mm hole). The authors' "
    "calibration polynomials (andreachiocca/ecp 9d51152), which reproduce the published FS~ at "
    "r_c = 0.2004 mm, give S(r_c) minimal at r_c = 0.2194 mm (S = 0.2576 against 0.3133 at 0.2004). "
    "Open with the maintainer: polynomials of a later version than the paper?",
)
def test_author_polynomials_rc_search():
    M, N = _author_fs_matrix(GRID_2024)
    cal = ecp.calibrate_control_radius(GRID_2024, M, N)
    assert cal.r_c == pytest.approx(0.20, abs=0.005)


# ---------------------------------------------- 2D axisymmetric models (circle in the meridional plane)


def _meridional_lattice(h=0.005, root=7.0, half=0.4):
    """Uniform nodes of the material side x <= root of a meridional plane (z = 0)."""
    xs = np.arange(root - 2 * half, root + 1e-9, h)
    ys = np.arange(-half, half + 1e-9, h)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    return np.column_stack([X.ravel(), Y.ravel(), np.zeros(X.size)])


def test_axisymmetric_circle_average_of_a_linear_field():
    """2D model: x radius, y axis, z = 0; the sphere cuts the plane in a circle of radius r_c.

    Axial unit case sigma_yy = 5 - 2 (7 - x), torsion unit case tau_y-theta (slot S_yz) = 3 - (7 - x).
    At the root on the free edge the circle is a half disc whose centroid lies 4 r_c / (3 pi)
    inside the material, so the mean of a linear field is its value there (uniform lattice,
    discretisation shifts the node centroid by less than h / 2, so the tolerance is the slope
    times h / 2).
    """
    x = _meridional_lattice()
    depth = 7.0 - x[:, 0]
    T = np.zeros((len(x), 2, 3, 3))
    T[:, 0, 1, 1] = 5.0 - 2.0 * depth
    T[:, 1, 1, 2] = T[:, 1, 2, 1] = 3.0 - depth
    root, r_c = np.array([7.0, 0.0, 0.0]), 0.12
    S_bar = ecp.nodal_average(x, T, root, r_c)
    d = 4 * r_c / (3 * math.pi)
    assert S_bar[0, 1, 1] == pytest.approx(5.0 - 2.0 * d, abs=2.0 * 0.005 / 2)
    assert S_bar[1, 1, 2] == pytest.approx(3.0 - d, abs=1.0 * 0.005 / 2)
    inside = ecp.in_sphere(x, root, r_c)
    np.testing.assert_allclose(S_bar, T[inside].mean(axis=0), rtol=1e-12)
    # ECP of 90 deg out-of-phase axial + torsion equals the factor of the averaged unit cases
    load = dict(F_a=[100.0, 60.0], phi=[0.0, 90.0])
    value = ecp.ecp_factor(x, T, root, r_c, criterion="SWT", E=174000.0, nu=0.27, **load)
    assert value == pytest.approx(
        ecp.cp_factor(S_bar, criterion="SWT", E=174000.0, nu=0.27, **load), rel=1e-12
    )
    assert value < ecp.cp_factor(T[np.argmin(depth)], criterion="SWT", E=174000.0, nu=0.27, **load)


# ------------------------------------------------- ECP-Findley (repository extension) and joint fit

FI_KW = dict(k_FI=0.3)


@pytest.mark.parametrize("r_c", [0.0, 0.05, 0.3])
def test_findley_uniform_field_ecp_equals_local(r_c):
    """A uniform field: the ECP-Findley equals the local Findley value for any r_c."""
    x = _lattice(0.05)
    T = np.broadcast_to(np.stack([_uniaxial(1.0), _torsion(0.6)]), (len(x), 2, 3, 3))
    load = dict(F_a=[150.0, 100.0], phi=[0.0, 90.0])
    local = ecp.cp_factor(T[0], criterion="FIN", E=E_EN3B, nu=NU_EN3B, **load, **FI_KW)
    value = ecp.ecp_factor(
        x, T, np.zeros(3), r_c, criterion="FIN", E=E_EN3B, nu=NU_EN3B, **load, **FI_KW
    )
    assert value == pytest.approx(local, rel=1e-12)


def test_findley_rc_zero_is_the_local_value_of_the_centre_node():
    rng = np.random.default_rng(3)
    x = rng.uniform(-1, 1, (40, 3))
    A = rng.normal(size=(40, 1, 3, 3))
    T = 0.5 * (A + np.swapaxes(A, -1, -2))
    value = ecp.ecp_factor(x, T, x[5], 0.0, [100.0], "FIN", E_EN3B, NU_EN3B, **FI_KW)
    local = ecp.cp_factor(T[5], [100.0], "FIN", E_EN3B, NU_EN3B, **FI_KW)
    assert value == pytest.approx(local, rel=1e-12)


def test_findley_equals_the_fin_plane_method_on_the_averaged_tensor():
    """In-phase loading: ECP-Findley on averaged tensors = the repository FIN model on them."""
    from multifat.eval.evaluator import best_cp_for_case
    from multifat.models.cp_methods.fin import Findley
    from multifat.planes.sampling import build_R_list

    rng = np.random.default_rng(5)
    x = rng.uniform(-0.2, 0.2, (30, 3))
    A = rng.normal(size=(30, 2, 3, 3))
    T = 0.5 * (A + np.swapaxes(A, -1, -2))
    F = [120.0, 80.0]
    value = ecp.ecp_factor(x, T, np.zeros(3), 0.25, F, "FIN", E_EN3B, NU_EN3B, **FI_KW)
    S_bar = ecp.nodal_average(x, T, np.zeros(3), 0.25)
    S_a = np.tensordot(F, S_bar, axes=(0, 0))
    zero = np.zeros((3, 3))
    best = best_cp_for_case(
        S0=S_a, E0=zero, S1=-S_a, E1=zero, R_list=build_R_list(), method=Findley(),
        params=FI_KW, S_sin=S_a, S_cos=zero,
    )  # fmt: skip
    assert value == pytest.approx(best.by_metric, rel=1e-9)


def test_findley_closed_forms():
    """R = -1: torsion tau_a; tension (sqrt(1 + k^2) + k) sigma_a / 2 on the Findley plane."""
    k, s, tau = FI_KW["k_FI"], 200.0, 150.0
    assert ecp.cp_factor(_torsion(1.0)[None], [tau], "FIN", E_EN3B, NU_EN3B, **FI_KW) == (
        pytest.approx(tau * math.sqrt(1 + k**2), rel=1e-6)
    )
    assert ecp.cp_factor(_uniaxial(1.0)[None], [s], "FIN", E_EN3B, NU_EN3B, **FI_KW) == (
        pytest.approx(s / 2 * (math.sqrt(1 + k**2) + k), rel=1e-6)
    )


def test_joint_calibration_recovers_a_constructed_pair():
    """S(k, r_c) built with one exact pair: the joint search returns it, inside both grids."""
    rng = np.random.default_rng(2)
    N = np.exp(rng.uniform(np.log(1e4), np.log(1e6), 12))
    r_grid, k_grid = np.linspace(0.05, 0.3, 6), np.linspace(0.0, 1.0, 5)
    exact = 0.02 * N**-0.2
    M = np.empty((5, 6, 12))
    for i, k in enumerate(k_grid):
        for j, r in enumerate(r_grid):
            noise = 0.1 * (abs(k - 0.5) + abs(r - 0.15)) * rng.normal(size=12)
            M[i, j] = exact * np.exp(noise)
    cal = ecp.calibrate_radius_and_constant(r_grid, k_grid, M, N)
    assert (cal.constant, cal.r_c) == pytest.approx((0.5, 0.15))
    assert cal.on_bound == (False, False)
    assert cal.curve.S == pytest.approx(0.0, abs=1e-12)


# ------------------------------------------------- ECP-CAIM (repository extension)

CAIM_KW = dict(Sigm1=345.9, Taum1=268.3, Su=676.0)  # En3B 2008 plain limits (Table 4) and Su


@pytest.mark.parametrize("r_c", [0.0, 0.05, 0.3])
def test_caim_uniform_field_ecp_equals_local(r_c):
    x = _lattice(0.05)
    T = np.broadcast_to(np.stack([_uniaxial(1.0), _torsion(0.6)]), (len(x), 2, 3, 3))
    load = dict(F_a=[150.0, 100.0], F_m=[50.0, 0.0], phi=[0.0, 90.0])
    local = ecp.cp_factor(T[0], criterion="CAIM", E=E_EN3B, nu=NU_EN3B, **load, **CAIM_KW)
    value = ecp.ecp_factor(
        x, T, np.zeros(3), r_c, criterion="CAIM", E=E_EN3B, nu=NU_EN3B, **load, **CAIM_KW
    )
    assert value == pytest.approx(local, rel=1e-12)


def test_caim_rc_zero_is_the_local_value_of_the_centre_node():
    rng = np.random.default_rng(4)
    x = rng.uniform(-1, 1, (40, 3))
    A = rng.normal(size=(40, 1, 3, 3))
    T = 0.5 * (A + np.swapaxes(A, -1, -2))
    value = ecp.ecp_factor(x, T, x[9], 0.0, [100.0], "CAIM", E_EN3B, NU_EN3B, **CAIM_KW)
    local = ecp.cp_factor(T[9], [100.0], "CAIM", E_EN3B, NU_EN3B, **CAIM_KW)
    assert value == pytest.approx(local, rel=1e-12)


def test_caim_reproduces_its_limits_and_scope():
    """Index 1 at the reversed axial and torsion limits; Sigm1 < Taum1 is out of scope (d125)."""
    from multifat.models.errors import MaterialScopeError

    f, t = CAIM_KW["Sigm1"], CAIM_KW["Taum1"]
    axial = ecp.cp_factor(_uniaxial(1.0)[None], [f], "CAIM", E_EN3B, NU_EN3B, **CAIM_KW)
    torsion = ecp.cp_factor(_torsion(1.0)[None], [t], "CAIM", E_EN3B, NU_EN3B, **CAIM_KW)
    assert axial == pytest.approx(1.0, rel=2e-3)
    assert torsion == pytest.approx(1.0, rel=2e-3)
    with pytest.raises(MaterialScopeError):
        ecp.cp_factor(_uniaxial(1.0)[None], [100.0], "CAIM", E_EN3B, NU_EN3B,
                      Sigm1=164.3, Taum1=170.9, Su=485.0)  # fmt: skip
