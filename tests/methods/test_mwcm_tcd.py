"""MWCM + TCD (Susmel & Taylor): paper reproduction and FE-consistency checks.

Two kinds of evidence are kept apart:

- paper reproduction: numbers that follow from the printed tables and equations alone
  (Susmel & Taylor 2003 Table 4; Susmel & Taylor 2008 Tables 4 and 6; Susmel 2008 Table 1;
  Lazzarin & Susmel 2003 p.1175) must match to their printed precision;
- FE consistency: quantities that depend on the authors' linear-elastic stress fields, which are
  not published, are compared with the repository FE of the same En3B bars (tools/fe_notched,
  jobs EN3B08_R020/R125/R400 at mesh level 2, committed as
  ``tests/data/notch/en3b08_bisector_tensors.csv``).
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from multifat.models.errors import MaterialScopeError
from multifat.notch import mwcm_tcd as mt
from multifat.notch import tcd
from _paper import load_table

DATA = Path(__file__).resolve().parents[1] / "data"
Z = np.zeros((3, 3))
SQRT3 = math.sqrt(3.0)


def _surface(sx, sy, txy):
    return np.array([[sx, txy, 0.0], [txy, sy, 0.0], [0.0, 0.0, 0.0]])


def _within(value, lo, hi):
    return min(lo, hi) - 1e-9 <= value <= max(lo, hi) + 1e-9


# ---------------------------------------------------------------- Susmel & Taylor (2003a), Table 4

T4_2003 = load_table("susmel_taylor_2003_table4")


@pytest.mark.parametrize(
    "i", range(len(T4_2003)), ids=lambda i: f"{T4_2003.series[i]}_rn{T4_2003.rn[i]}"
)
def test_2003_table4_rho_reference_shear_and_error(i):
    """rho (Eq. 4), tau_A,Ref (Eq. 5) and the error of Table 4 within the printed rounding."""
    row = T4_2003.iloc[i]
    s, t = row.sigma_n_max, row.tau_a
    # rho from sigma_n,max and tau_a printed to 0.1 MPa
    lo, hi = (s - 0.05) / (t + 0.05), (s + 0.05) / (t - 0.05)
    assert _within(row.rho, lo - 5e-4, hi + 5e-4)
    rho = mt.effective_ratio(t, 0.0, s, m_MWCM=1.0)
    assert _within(rho, lo, hi)
    # tau_A,Ref from the printed rho (no cap in 2003a)
    tau_ref = float(mt.reference_shear(row.rho, 273.0, 171.0, cap=False))
    assert tau_ref == pytest.approx(row.tau_A_Ref, abs=0.05 + 34.5 * 5e-4)
    # error from the printed tau_a and tau_A,Ref
    e = [
        100 * mt.stress_error(t + dt, row.tau_A_Ref + dr)
        for dt in (-0.05, 0.05)
        for dr in (-0.05, 0.05)
    ]
    assert _within(row.error, min(e) - 0.05, max(e) + 0.05)


def test_2003_uniaxial_equivalence_eq7():
    """Eq. (7): a uniaxial stress sigma_theta = sigma_0 is exactly at the MWCM limit (rho = 1)."""
    q = mt.critical_plane(Z, _surface(273.0, 0.0, 0.0), Z)
    rho = mt.effective_ratio(q.tau_a, q.sigma_n_m, q.sigma_n_a)
    assert (q.tau_a, rho) == pytest.approx((136.5, 1.0))
    assert q.tau_a == pytest.approx(float(mt.reference_shear(rho, 273.0, 171.0)))


# ------------------------------------------------- Susmel & Taylor (2008b), Tables 4 and 6, Eqs. 8-11

C2008 = load_table("susmel_taylor_2008_constants")
T4 = {(r.key, r.R, r.load): r for r in C2008[C2008.table == "table4"].itertuples()}
T6 = {r.key: r for r in C2008[C2008.table == "table6"].itertuples()}
EN3B = mt.MWCMConstants(
    sigma_A=T4["plain", -1, "axial"].amplitude_A,
    tau_A=T4["plain", -1, "torsion"].amplitude_A,
    k_tau_1=T4["plain", -1, "axial"].k,
    k_tau_0=T4["plain", -1, "torsion"].k,
    N_A=T6["En3B"].N_A,
    m_MWCM=T6["En3B"].m,
)


def test_2008_table6_en3b_constants_from_table4():
    """a, b (Eq. 8), alpha, beta (Eq. 9), rho_lim (Eq. 11) of En3B from the Table 4 curves."""
    t6 = T6["En3B"]
    assert (EN3B.a_MWCM, EN3B.b_MWCM, EN3B.beta_MWCM) == pytest.approx(
        (t6.a, t6.b, t6.beta), abs=1e-9
    )
    assert EN3B.alpha_MWCM == pytest.approx(t6.alpha, abs=0.05 + 1e-9)  # -95.35 printed -95.3
    assert EN3B.rho_lim == pytest.approx(t6.rho_lim, abs=5e-4)


def test_2008_table6_m_en3b_from_the_plain_R0_curve():
    """Eq. (10) on the plain R = 0 axial limit of Table 4 (303.3 MPa) gives m = 0.22."""
    s = T4["plain", 0, "axial"].amplitude_A
    q = mt.critical_plane(_surface(s, 0, 0), _surface(s, 0, 0), Z)
    assert (q.tau_a, q.sigma_n_m, q.sigma_n_a) == pytest.approx((s / 2, s / 2, s / 2))
    m = mt.mean_stress_sensitivity(q.tau_a, q.sigma_n_m, q.sigma_n_a, EN3B.sigma_A, EN3B.tau_A)
    assert round(m, 2) == T6["En3B"].m


@pytest.mark.parametrize("material", ["En3B", "LCS31", "SAE1045", "C40"])
def test_2008_table6_rho_lim_follows_from_alpha_beta(material):
    """Eq. (11) with sigma_A = 2 (alpha + beta) and tau_A = beta, within the printed rounding."""
    t6 = T6[material]
    bounds = [
        mt.limit_ratio(2 * (t6.alpha + da + t6.beta + db), t6.beta + db)
        for da in (-0.05, 0.05)
        for db in (-0.05, 0.05)
    ]
    assert _within(t6.rho_lim, min(bounds) - 5e-4, max(bounds) + 5e-4)


def test_2008_reference_shear_at_rho_lim_is_half_tau_A():
    """Closed form: tau_A,Ref(rho_lim) = tau_A / 2; above rho_lim both laws stay constant (Fig. 2b)."""
    lim = EN3B.rho_lim
    assert float(mt.reference_shear(lim, EN3B.sigma_A, EN3B.tau_A)) == pytest.approx(EN3B.tau_A / 2)
    for rho in (lim + 0.3, 5.0):
        assert float(mt.reference_shear(rho, EN3B.sigma_A, EN3B.tau_A)) == pytest.approx(
            EN3B.tau_A / 2
        )
        assert float(mt.inverse_slope(rho, EN3B)) == pytest.approx(EN3B.a_MWCM * lim + EN3B.b_MWCM)
    assert float(mt.reference_shear(5.0, EN3B.sigma_A, EN3B.tau_A, cap=False)) < 0


# --------------------------------------------------------------------- Susmel (2008a), Table 1

T1 = load_table("susmel_2008_table1")


@pytest.mark.parametrize("material", list(T1.material))
def test_2008a_table1_a_b_rho_lim(material):
    """a, b (Eq. 11) and rho_lim (Eq. 7) from sigma_0 and tau_0, to the printed precision."""
    row = T1[T1.material == material].iloc[0]
    c = mt.MWCMConstants(sigma_A=row.sigma_0, tau_A=row.tau_0)
    assert c.alpha_MWCM == pytest.approx(row.a, abs=0.05 + 1e-9)
    assert c.beta_MWCM == pytest.approx(row.b, abs=1e-9)
    assert c.rho_lim == pytest.approx(row.rho_lim, abs=5e-3 + 1e-9)


M_XFAIL = {
    "42CrMo4": (
        "Eq. (10) on the marked Table 4 test (280/280, 134 MPa) gives m = 0.297 on the plane of "
        "maximum tau_a (ties: largest sigma_n,max, p.296), printed 0.35; the other plane of the "
        "pair gives a larger value. Unexplained: open with the maintainer."
    ),
    "25CrMo4_2": (
        "Eq. (10) on the marked Table 5 test (sigma_x 261/340, sigma_y 261/170) gives m = 0.775 "
        "on the cone of maximum tau_a at its largest sigma_n,max (170 MPa), printed 0.43. "
        "Unexplained: open with the maintainer."
    ),
}


@pytest.mark.parametrize(
    "material",
    [
        (
            pytest.param(m, marks=pytest.mark.xfail(strict=True, reason=M_XFAIL[m]))
            if m in M_XFAIL
            else m
        )
        for m in T1.dropna(subset=["m"]).material
    ],
)
def test_2008a_table1_m_from_the_marked_test(material):
    """m of Table 1 from the marked calibration test, repository plane search + Eq. (10).

    St35 and 34Cr4 (2) give m > 1 (1.18 and 1.03); Table 1 prints 1.00 (m clipped to [0, 1]).
    """
    row = T1[T1.material == material].iloc[0]
    S_mean = _surface(row.sx_m, row.sy_m, row.txy_m)
    S_sin = _surface(row.sx_a, row.sy_a, row.txy_a)
    q = mt.critical_plane(S_mean, S_sin, Z)
    m = mt.mean_stress_sensitivity(q.tau_a, q.sigma_n_m, q.sigma_n_a, row.sigma_0, row.tau_0)
    assert m == pytest.approx(row.m, abs=5e-3 + 1e-9)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Susmel (2008a) Eq. (4) prints tau_Ref = (sigma_A/2 - tau_A) rho - tau_A; Eq. (6), "
        "Eq. (11) (b = tau_0) and Fig. 1b need + tau_A. Misprint of the sign."
    ),
)
def test_2008a_eq4_as_printed_gives_the_torsional_limit():
    sigma_A, tau_A = 583.6, 370.6
    as_printed = (sigma_A / 2 - tau_A) * 0.0 - tau_A
    assert as_printed == pytest.approx(tau_A)


def test_2008a_error_index_eq12_is_relative_to_tau_0():
    """Eq. (12): E = (tau_a - a rho_eff - b) / b with b = tau_0."""
    c = mt.MWCMConstants(sigma_A=583.6, tau_A=370.6)
    rho, tau_a = 0.5, 350.0
    expected = (tau_a - c.alpha_MWCM * rho - c.beta_MWCM) / c.beta_MWCM
    tau_ref = float(mt.reference_shear(rho, c.sigma_A, c.tau_A))
    assert mt.stress_error(tau_a, tau_ref, c.tau_A) == pytest.approx(expected)


# ------------------------------------------------------------ Lazzarin & Susmel (2003b), p.1175


def test_2003b_rho_lim_von_mises_is_3_73():
    """'For a material obeying von Mises' criterion, rho_lim would be 3.73' (Eq. 8, p.1175)."""
    assert round(mt.limit_ratio(1.0, 1.0 / SQRT3), 2) == 3.73


def test_2003b_life_error_index_eqs_9_10():
    assert mt.life_error_index(2e5, 1e5) == pytest.approx(1.0)
    assert mt.life_error_index(1e5, 2e5) == pytest.approx(-1.0)
    assert mt.life_error_index(1e5, 1e5) == 0.0


# ------------------------------------------------------------- closed forms and physical checks


def test_plain_uniaxial_and_torsional_curves_are_recovered():
    """rho_eff = 1 under R = -1 tension, 0 under torsion; Eq. (12) returns the two curves."""
    for amp in (EN3B.sigma_A, 450.0):
        out = mt.assess(Z, _surface(amp, 0, 0), Z, EN3B)
        assert out["rho_eff"] == pytest.approx(1.0)
        expected = EN3B.N_A * (EN3B.sigma_A / amp) ** EN3B.k_tau_1
        assert out["N_f"] == pytest.approx(expected, rel=1e-9)
    for amp in (EN3B.tau_A, 320.0):
        out = mt.assess(Z, _surface(0, 0, amp), Z, EN3B)
        assert out["rho_eff"] == pytest.approx(0.0, abs=1e-12)
        expected = EN3B.N_A * (EN3B.tau_A / amp) ** EN3B.k_tau_0
        assert out["N_f"] == pytest.approx(expected, rel=1e-9)


def test_mean_shear_has_no_effect_and_m_scales_the_normal_mean():
    """Torsional mean stress: sigma_n,m = 0 on the critical planes (Susmel 2008a, Fig. 4a)."""
    a = mt.assess(Z, _surface(0, 0, 250.0), Z, EN3B)
    b = mt.assess(_surface(0, 0, 200.0), _surface(0, 0, 250.0), Z, EN3B)
    assert b["N_f"] == pytest.approx(a["N_f"], rel=1e-9)
    no_sens = mt.MWCMConstants(
        EN3B.sigma_A, EN3B.tau_A, EN3B.k_tau_1, EN3B.k_tau_0, EN3B.N_A, m_MWCM=0.0
    )
    r0 = mt.assess(_surface(300.0, 0, 0), _surface(300.0, 0, 0), Z, no_sens)
    r1 = mt.assess(Z, _surface(300.0, 0, 0), Z, no_sens)
    assert r0["N_f"] == pytest.approx(r1["N_f"], rel=1e-9)
    assert mt.assess(_surface(300.0, 0, 0), _surface(300.0, 0, 0), Z, EN3B)["N_f"] < r1["N_f"]


def test_out_of_phase_shear_amplitude_is_the_major_semi_axis():
    """90 deg tension-torsion with sigma_a = tau_a: tau_a = sigma_a on the transverse plane."""
    q = mt.critical_plane(Z, _surface(200.0, 0, 0), _surface(0, 0, 200.0))
    # planes normal to the axis carry tau_xy = 200 and sigma_n,a = 200 (major axis 200 > 100)
    assert (q.tau_a, q.sigma_n_a) == pytest.approx((200.0, 200.0))
    S_mean, S_sin, S_cos = mt.harmonic_tensors(
        np.stack([_surface(1, 0, 0), _surface(0, 0, 1)]), [0, 0], [200.0, 200.0], [0, 90]
    )
    assert np.allclose(S_sin, _surface(200, 0, 0)) and np.allclose(S_cos, _surface(0, 0, -200))


def test_material_scope_of_rho_lim():
    with pytest.raises(MaterialScopeError):
        mt.limit_ratio(400.0, 200.0)


def test_m_is_clipped_to_the_unit_interval():
    assert mt.mean_stress_sensitivity(77.0, 84.5, 77.0, 206.0, 123.0) == 1.0
    assert mt.mean_stress_sensitivity(77.0, 84.5, 77.0, 206.0, 123.0, clip=False) > 1.0


def test_predict_life_satisfies_eq13_and_a_flat_profile_is_the_plain_life():
    """L_M(N_f,e)/2 = r at the returned point; Kt = 1 returns Eq. (12) whatever A and B."""
    r = np.array([0.0, 5.0])
    U = np.stack([np.stack([_surface(1, 0, 0), _surface(0, 0, 1)])] * 2)
    out = mt.predict_life(r, U, [0, 0], [400.0, 0.0], None, EN3B, 118.9, -0.565)
    assert out["N_f_e"] == pytest.approx(EN3B.N_A * (EN3B.sigma_A / 400.0) ** 19.7, rel=1e-9)
    assert out["r"] == pytest.approx(0.5 * 118.9 * out["N_f_e"] ** -0.565, abs=2e-6)


# ------------------------------------------------- FE consistency (repository FE, not the paper)


def _fe(case: str) -> tuple[np.ndarray, np.ndarray]:
    """(r, unit tensors (len(r), 2, 3, 3)): unit axial (step 1) and unit torsion (step 2)."""
    with open(DATA / "notch" / "en3b08_bisector_tensors.csv", encoding="utf-8") as fh:
        rows = [x for x in csv.DictReader(line for line in fh if not line.startswith("#"))]
    steps = []
    for step in ("1", "2"):
        sel = [x for x in rows if x["case"] == case and x["step"] == step]
        T = [
            [
                [float(x["S_xx"]), float(x["S_xy"]), float(x["S_xz"])],
                [float(x["S_xy"]), float(x["S_yy"]), float(x["S_yz"])],
                [float(x["S_xz"]), float(x["S_yz"]), float(x["S_zz"])],
            ]
            for x in sel
        ]
        steps.append(np.array(T))
        r = np.array([float(x["r"]) for x in sel])
    return r, np.stack(steps, axis=1)


CASES = {0.2: "EN3B08_R020", 1.25: "EN3B08_R125", 4.0: "EN3B08_R400"}
KT = {0.2: (3.8, 2.1), 1.25: (1.8, 1.3), 4.0: (1.3, 1.1)}  # Table 5 (Table 1 prints Ktt = 2.0)
L_NA = T6["En3B"].A * T6["En3B"].N_A ** T6["En3B"].B  # L_M(N_A) = 0.0484 mm


@pytest.mark.parametrize("rn", list(CASES))
def test_fe_net_stress_concentration_factors_within_3_percent(rn):
    """FE consistency: K_ta (sigma_1 at the root) and K_tt (max shear) of Tables 4-5 within 3 %."""
    r, U = _fe(CASES[rn])
    kta = np.linalg.eigvalsh(U[0, 0])[-1]
    w = np.linalg.eigvalsh(U[0, 1])
    ktt = 0.5 * (w[-1] - w[0])
    assert (kta, ktt) == pytest.approx(KT[rn], rel=0.03)


def _implied(N: float) -> tuple[float, float]:
    """(plain-to-notched amplitude ratio at N, sigma_1 of the sharp-notch profile at L_M(N)/2)."""
    plain, notch = T4["plain", -1, "axial"], T4["sharp", -1, "axial"]
    ratio = tcd.woehler_amplitude(N, plain.amplitude_A, plain.k, 1e6) / tcd.woehler_amplitude(
        N, notch.amplitude_A, notch.k, 1e6
    )
    r, U = _fe("EN3B08_R020")
    s1 = np.linalg.eigvalsh(U[:, 0])[:, -1]
    return ratio, tcd.effective_stress(r, s1, T6["En3B"].A * N ** T6["En3B"].B, "PM")


def test_fe_length_curve_at_N_A():
    """FE consistency: Table 6 L_M(1e6)/2 = 0.024 mm meets the Fig. 1 condition within 3 %.

    The calibration lives are not printed; with the repository profile the two-curve calibration
    at 1e4 and 1e6 gives B = -0.563 (Table 6: -0.565) and A = 104 (118.9).
    """
    ratio, s1 = _implied(1e6)
    assert s1 == pytest.approx(ratio, rel=0.03)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Table 6 L_M(1e4) = 0.653 mm implies sigma_1(0.327 mm) = 1.161 on the sharp notch; the "
        "repository profile gives 1.090 (-6.2 %; mesh level 1: 1.076), while K_ta agrees within "
        "0.5 % and the 1e6 point within 2.1 %. Unexplained: the authors' profile or their "
        "calibration lives differ (open with the maintainer)."
    ),
)
def test_fe_length_curve_at_1e4():
    ratio, s1 = _implied(1e4)
    assert s1 == pytest.approx(ratio, rel=0.03)


T5 = load_table("susmel_taylor_2008_table5")


@pytest.mark.parametrize(
    "i", range(len(T5)), ids=lambda i: f"rn{T5.rn[i]}_R{T5.R[i]}_d{T5.delta[i]}"
)
def test_fe_fig10b_endurance_limits_within_20_percent(i):
    """FE consistency: Fig. 10b, every Table 5 limit within E = +-20 % at L_M(N_A)/2.

    E is Eq. (12) of Susmel (2008a), relative to tau_A; Susmel & Taylor (2008b) do not print
    their error definition.
    """
    row = T5.iloc[i]
    r, U = _fe(CASES[row.rn])
    amp = [row.sigma_A, row.sigma_A / row["lambda"]]
    mean = amp if row.R == 0 else [0.0, 0.0]
    out = mt.assess_at(r, U, L_NA / 2, mean, amp, [0.0, row.delta], EN3B)
    assert abs(out["E"]) <= 0.20


def test_fe_sharp_torsion_limit_within_20_percent():
    """FE consistency: the sharp-notch torsional limit of Table 4 (170 MPa) at L_M(N_A)/2."""
    r, U = _fe("EN3B08_R020")
    out = mt.assess_at(r, U, L_NA / 2, [0, 0], [0, 170.0], None, EN3B)
    assert out["rho_eff"] == pytest.approx(0.0, abs=1e-9)
    assert abs(out["E"]) <= 0.20


def _plane_values(S_sin, S_cos, n):
    n = np.asarray(n, float) / np.linalg.norm(n)
    vs, vc = S_sin @ n, S_cos @ n
    sn = np.hypot(n @ vs, n @ vc)
    M = np.column_stack([vs - (n @ vs) * n, vc - (n @ vc) * n])
    return math.sqrt(max(np.linalg.eigvalsh(M @ M.T))), sn


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Fig. 10b plots the 4 mm out-of-phase R = -1 limit at rho_eff = 2.0 (marker read from "
        "the figure). With the repository FE the plane of maximum tau_a at L_M(N_A)/2 is the "
        "45 deg plane (rho_eff = 1.01); the transverse plane, whose rho_eff is 2.0, carries a "
        "tau_a only 0.4 % smaller. The near tie makes the selection depend on the FE: open with "
        "the maintainer."
    ),
)
def test_fe_fig10b_blunt_out_of_phase_plane():
    r, U = _fe("EN3B08_R400")
    amp = [199.7, 199.7 / SQRT3]
    _, S_sin, S_cos = mt.harmonic_tensors(mt.tensors_at(r, U, L_NA / 2), [0, 0], amp, [0, 90])
    tau_t, sn_t = _plane_values(S_sin, S_cos, [0.0, 1.0, 0.0])  # transverse plane (axis y)
    assert sn_t / tau_t == pytest.approx(2.0, abs=0.1)
    out = mt.assess(Z, S_sin, S_cos, EN3B)
    assert out["tau_a"] == pytest.approx(tau_t, rel=0.005)  # passes: the near tie (0.4 %)
    assert out["rho_eff"] == pytest.approx(2.0, abs=0.1)  # fails: 1.01


@pytest.mark.parametrize("code", ["TSN5", "r03_iP_2", "r03_ofP_2", "r125_iP_1", "r4_iP_4"])
def test_fe_life_satisfies_eq13(code):
    """FE consistency of the life solver on Tables 1-3: L_M(N_f,e)/2 equals the returned r."""
    df = load_table("susmel_taylor_2008_en3b_tests")
    row = df[(df.code == code) & (df.delta == df[df.code == code].delta.iloc[0])].iloc[0]
    r, U = _fe(CASES[row.rn])
    amp = [row.sigma_x_a, row.tau_xy_a]
    mean = amp if row.R == 0 else [0.0, 0.0]
    out = mt.predict_life(r, U, mean, amp, [0.0, row.delta], EN3B, T6["En3B"].A, T6["En3B"].B)
    assert out["r"] == pytest.approx(0.5 * T6["En3B"].A * out["N_f_e"] ** T6["En3B"].B, rel=1e-3)
    assert 1e3 < out["N_f_e"] < 1e8
