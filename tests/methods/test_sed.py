"""Averaged strain energy density: paper reproduction, closed-form checks and FE consistency.

Three kinds of evidence are kept apart:

- paper reproduction: numbers that follow from the equations and the printed constants of
  Lazzarin & Zambardi (2001), Lazzarin & Berto (2005), Berto & Lazzarin (2009) and Berto, Lazzarin
  & Yates (2011) must match the printed values to their printed precision;
- closed-form checks: the numerical average (element selection and volume weighting) applied to a
  sampled analytical field must return the closed-form average; a uniform field must return
  sigma^2/(2E) for any control volume;
- FE consistency: nodal stresses of the repository FE models (tools/fe_notched,
  tests/data/notch/sed_nodes.csv) integrated over the exact control volume are compared with an
  independent blind integration, a clipped Cartesian grid, between mesh levels and with the
  blunt-notch closed form. No published geometry is among the repository FE jobs, so none of
  these is a paper reproduction.
"""

from __future__ import annotations

import csv
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from multifat.models.errors import LoadingScopeError
from multifat.notch import sed

DATA = Path(__file__).resolve().parents[1] / "data"
ROOT = Path(__file__).resolve().parents[2]
SQRT_M = math.sqrt(1000.0)  # MPa m^0.5 -> MPa mm^0.5


def _rows(name: str) -> list[dict[str, str]]:
    with open(DATA / "papers" / f"{name}.csv", encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def _table(name: str, table: str) -> list[dict[str, str]]:
    return [r for r in _rows(name) if r["table"] == table]


def _values(name: str, table: str) -> dict[tuple[str, str], float]:
    return {(r["case"], r["quantity"]): float(r["value"]) for r in _table(name, table)}


LZ1 = _rows("lazzarin_zambardi_2001_table1")
LZX = "lazzarin_zambardi_2001_examples"
LB = "lazzarin_berto_2005_blunt"
BL = "berto_lazzarin_2009_tables"
BLY = "berto_lazzarin_yates_2011"


def _half_unit(text: str) -> float:
    """Half a unit of the last printed digit of a table entry."""
    decimals = len(text.split(".")[1]) if "." in text else 0
    return 0.5 * 10.0**-decimals


# --- Lazzarin & Zambardi (2001), Table 1 -------------------------------------------------------


@pytest.mark.parametrize("row", LZ1, ids=lambda r: r["two_alpha"])
def test_lz2001_table1_eigenvalues(row):
    """Williams' eigenvalues, rounded or truncated to the four printed decimals.

    At 30 deg lambda_1 = 0.501453 is printed 0.5014 in all three papers (truncated).
    """
    a = float(row["two_alpha"])
    assert float(Fraction(row["gamma_pi"])) * math.pi == pytest.approx(sed._gamma(a), abs=1e-12)
    for name, fn in (("lambda_1", sed.lambda_1), ("lambda_2", sed.lambda_2)):
        x = fn(a)
        assert float(row[name]) in (round(x, 4), math.floor(x * 1e4) / 1e4), name


@pytest.mark.parametrize("row", LZ1, ids=lambda r: r["two_alpha"])
def test_lz2001_table1_integrals_with_the_printed_eigenvalues(row):
    """Eqs. (8a), (8b), (31) with the four-decimal lambda of the table match every printed digit.

    The table was computed with the rounded eigenvalues: with the exact ones the mode I integrals
    differ by up to 0.8 % at 2alpha = 170 deg, where chi_1 is nearly singular (next test).
    """
    a, l1, l2 = float(row["two_alpha"]), float(row["lambda_1"]), float(row["lambda_2"])
    got = {
        "I1_stress": sed._integral(a, 0.3, "stress", "1", l1),
        "I2_stress": sed._integral(a, 0.3, "stress", "2", l2),
        "I1_strain": sed._integral(a, 0.3, "strain", "1", l1),
        "I2_strain": sed._integral(a, 0.3, "strain", "2", l2),
        "Id1": sed._integral(a, 0.3, "strain", "d1", l1),
        "Id2": sed._integral(a, 0.3, "strain", "d2", l2),
    }
    for name, value in got.items():
        assert abs(value - float(row[name])) <= _half_unit(row[name]) + 1e-9, name


@pytest.mark.parametrize("row", LZ1[:-1], ids=lambda r: r["two_alpha"])
def test_lz2001_table1_integrals_with_exact_eigenvalues(row):
    """With the exact eigenvalues the public integrals agree within 0.1 % up to 160 deg."""
    a = float(row["two_alpha"])
    assert sed.I_1(a, 0.3, "stress") == pytest.approx(float(row["I1_stress"]), rel=1e-3)
    assert sed.I_1(a, 0.3) == pytest.approx(float(row["I1_strain"]), rel=1e-3)
    assert sed.I_2(a, 0.3) == pytest.approx(float(row["I2_strain"]), rel=1e-3)
    assert sed.I_d1(a, 0.3) == pytest.approx(float(row["Id1"]), rel=1e-3)
    assert sed.I_d2(a, 0.3) == pytest.approx(float(row["Id2"]), rel=1e-3)


def test_crack_closed_forms():
    """Crack, plane strain: e_1 = (1+nu)(5-8nu)/(8 pi); plane stress e_1 = (5-3nu)/(8 pi)."""
    for nu in (0.1, 0.3, 0.4):
        assert sed.e_1(0, nu) == pytest.approx((1 + nu) * (5 - 8 * nu) / (8 * math.pi), rel=1e-10)
        assert sed.e_1(0, nu, "stress") == pytest.approx((5 - 3 * nu) / (8 * math.pi), rel=1e-10)
    # LB Eq. (14) is LB Eq. (13) with 2alpha = 0 and W_c = sigma_t^2/(2E)
    assert sed.control_radius_crack(31.6, 136.0, 0.4) == pytest.approx(
        sed.control_radius(31.6, 136.0, 0, 0.4), rel=1e-10
    )


def test_lz2001_mode2_as_printed_is_not_the_williams_field():
    """LZ Eq. (2b) prints (-1 + lambda_2) and (-3 - lambda_2); Williams has -(1 + lambda_2), -(3 - lambda_2).

    For the crack the printed coefficients give sigma_tt : sigma_rr ratios unlike the mode II crack
    field and an integral I2 far from Table 1 (2.145); the corrected ones reproduce Table 1 above.
    """
    lam, g, nu = 0.5, math.pi, 0.3
    chi = (lam - 1) * math.sin((1 - lam) * g) / ((1 + lam) * math.sin((1 + lam) * g))
    den = math.sqrt(2 * math.pi) * ((1 - lam) + chi * (1 + lam))

    def printed(t):
        s1, s2 = np.sin((1 - lam) * t), np.sin((1 + lam) * t)
        stt = ((-1 + lam) * s1 - chi * (1 + lam) * s2) / den
        srr = ((-3 - lam) * s1 + chi * (1 + lam) * s2) / den
        srt = ((1 - lam) * np.cos((1 - lam) * t) + chi * (1 + lam) * np.cos((1 + lam) * t)) / den
        return sed._beltrami(stt, srr, nu * (stt + srr), srt, nu)

    assert abs(sed._quad(printed, -g, g) - 2.1450) > 1.0
    assert sed.I_2(0, nu) == pytest.approx(2.1450, abs=5e-5)


# --- Lazzarin & Berto (2005) and Berto & Lazzarin (2009): sharp notches ------------------------


#: lambda_1 as printed: LZ Table 1, plus 75 and 105 deg from the lambda_1 column of LB Table 2.
LAMBDA_1_PRINTED = {float(r["two_alpha"]): float(r["lambda_1"]) for r in LZ1} | {
    75.0: 0.5247,
    105.0: 0.5739,
}


@pytest.mark.parametrize(
    "row", _table(LB, "T2") + _table(BL, "T2"), ids=lambda r: f"{r['two_alpha']}-{r['nu']}"
)
def test_I1_tables(row):
    """LB Table 2 and BL Table 2: I_1 against nu, with the printed four-decimal lambda_1."""
    a, nu = float(row["two_alpha"]), float(row["nu"])
    value = sed._integral(a, nu, "strain", "1", LAMBDA_1_PRINTED[a])
    assert abs(value - float(row["value"])) <= _half_unit(row["value"]) + 1e-9


T5 = {
    (r["table"][3:], float(r["two_alpha"])): (float(r["value"]), r["value"])
    for r in _rows(BL)
    if r["table"].startswith("T5_")
}


@pytest.mark.parametrize("a", sorted({k[1] for k in T5}))
def test_bl2009_table5_e_coefficients(a):
    """BL Table 5 (nu = 0.3): e_1, e_2 from LZ Eq. (11), e_3 = (1+nu)/(2 pi lambda_3).

    Tolerance: half a printed unit plus the effect of the printed four-decimal eigenvalue.
    """
    g = sed._gamma(a)
    l1, l2, l3 = (T5["lambda_1", a][0], T5["lambda_2", a][0], T5["lambda_3", a][0])
    assert abs(sed.lambda_3(a) - l3) <= 5e-5 + 1e-12
    e1 = sed._integral(a, 0.3, "strain", "1", l1) / (4 * l1 * g)
    e2 = sed._integral(a, 0.3, "strain", "2", l2) / (4 * l2 * g)
    for got, key, lam in ((e1, "e1", l1), (e2, "e2", l2)):
        value, text = T5[key, a]
        assert abs(got - value) <= _half_unit(text) + got * 5e-5 / lam, key
    value, text = T5["e3", a]
    exact = sed.e_3(a, 0.3)
    assert abs(exact - value) <= _half_unit(text) + exact * 5e-5 / l3


def test_bl2009_eq17_welded_joint_radii():
    """BL Eq. (17): R_0 = 0.28 mm (2alpha = 135 deg, Delta K_1A = 211, Delta sigma_A = 155) and
    0.36 mm for a root crack with e_1 = 0.133 and Delta K = 180 MPa mm^0.5 (BL p. 190)."""
    R0 = (math.sqrt(2 * 0.11721) * 211 / 155) ** (1 / (1 - 0.6736))
    assert round(R0, 2) == 0.28
    assert round(sed.control_radius(211, 155, 135, 0.3), 2) == 0.28
    assert round((math.sqrt(2 * 0.133) * 180 / 155) ** 2, 2) == 0.36


def test_lb2005_pmma_room_temperature():
    """LB p. 179: sigma_t = 136 MPa and R_c = 0.011 mm from W_c = 3.08 MJ/m^3, E = 3000, nu = 0.4,
    K_Ic = 1 MPa m^0.5 (Eq. 14)."""
    sigma_t = math.sqrt(2 * 3000 * 3.08)
    assert round(sigma_t) == 136
    assert round(sed.control_radius_crack(1.0 * SQRT_M, sigma_t, 0.4), 3) == 0.011


@pytest.mark.xfail(
    strict=True,
    reason=(
        "LB p. 180: W_c = 1.60 MJ/m^3 (E = 5290, sigma_t = 130) is reproduced, but Eq. (13) or "
        "(14) with K_Ic = 1.8 MPa m^0.5 and nu = 0.4 gives R_c = 0.0385 mm, not the printed "
        "0.035 mm (K_Ic = 1.72 would give it). Unexplained."
    ),
)
def test_lb2005_pmma_minus60():
    assert 130**2 / (2 * 5290) == pytest.approx(1.60, abs=0.005)
    assert round(sed.control_radius_crack(1.8 * SQRT_M, 130.0, 0.4), 3) == 0.035


# --- Lazzarin & Zambardi (2001): worked numbers ------------------------------------------------


def test_lz2001_table4_static_radii():
    """LZ Eq. (16) and (35): total and deviatoric critical radii of Seweryn's PMMA and Duraluminium.

    The paper does not print E: the W columns are not reproduced, but their deviatoric to total
    ratio 2(1+nu)/3 (Eq. 28 over sigma_R^2/(2E)) is.
    """
    v = _values(LZX, "T4")
    p = _values(LZX, "props")
    for mat in ("PMMA_Seweryn", "Dural_Seweryn"):
        K = p[mat, "K_IC_MPa_m05"] * SQRT_M
        sR = p[mat, "sigma_R"]
        assert sed.control_radius(K, sR, 0, 0.3) == pytest.approx(v[mat, "R_total"], abs=5e-4)
        R_dev = sed.control_radius_deviatoric(K, sR, 0.3)
        assert R_dev == pytest.approx(v[mat, "R_dev"], abs=5e-4)
    for mat in ("PMMA_Seweryn", "PMMA_Carpinteri", "Dural_Seweryn"):
        ratio = v[mat, "W1_dev"] / v[mat, "W1_total"]
        assert ratio == pytest.approx(2 * 1.3 / 3, abs=5e-4 / v[mat, "W1_total"] * 2)


def test_lz2001_deviatoric_crack_energy():
    """LZ Eqs. (32) and (35): at R = R_dev the deviatoric average equals (1+nu) sigma_R^2/(3E)."""
    K, sR, E, nu = 58.9, 104.9, 3000.0, 0.3
    R = sed.control_radius_deviatoric(K, sR, nu)
    W_d = sed.sed_deviatoric_sharp(0, E, nu, R, K)
    assert W_d == pytest.approx((1 + nu) * sR**2 / (3 * E), rel=1e-10)


def test_lz2001_eq26_welded_radius():
    v = _values(LZX, "Eq26")
    R = (v["welded", "Delta_K1NC"] / (v["welded", "f1"] * v["welded", "Delta_sigma_A"])) ** (
        1 / (1 - v["welded", "lambda_1"])
    )
    assert round(R, 3) == v["welded", "R"]
    f1 = 1 / math.sqrt(2 * sed.e_1(135, 0.3))  # f1 = sqrt(2 lambda_1 gamma / I_1), LZ Eq. (14)
    assert round(f1, 3) == v["welded", "f1"]


T3 = {}
for _r in _table(LZX, "T3"):
    T3.setdefault(_r["case"], {})[_r["quantity"]] = (float(_r["value"]), _r["value"])


@pytest.mark.parametrize("case", sorted(T3, key=int))
def test_lz2001_table3_mode1_energy(case):
    """LZ Table 3: Delta W1 = e_1 Delta K1^2 / (E R^(2(1-lambda_1))), 2alpha = 135 deg.

    E = 206000 MPa and R = 0.265 mm (Eq. 26) are assumptions: the paper does not print them for
    Table 3. Tolerance: half a printed unit plus the effect of R printed to three decimals.
    """
    K1 = T3[case]["Delta_K1"][0]
    value, text = T3[case]["Delta_W1"]
    W1 = sed.sed_sharp(135, 206000.0, 0.3, 0.265, K_1=K1)
    lam = sed.lambda_1(135)
    assert abs(W1 - value) <= _half_unit(text) + W1 * 2 * (1 - lam) * 0.0005 / 0.265


@pytest.mark.xfail(
    strict=True,
    reason=(
        "LZ Table 3 Delta W2 is about 8 % above e_2 Delta K2^2 R^(2(lambda_2-1))/E with the "
        "R = 0.265 mm and E = 206000 MPa that reproduce Delta W1 (e.g. series 6: 0.00092 against "
        "0.00100); plane stress or R = 0.28 mm explain only 3 % each. Unexplained."
    ),
)
def test_lz2001_table3_mode2_energy():
    for case, q in T3.items():
        K2 = q["Delta_K2"][0]
        value, text = q["Delta_W2"]
        W2 = sed.sed_sharp(135, 206000.0, 0.3, 0.265, K_2=K2)
        assert abs(W2 - value) <= _half_unit(text) * 1.01, case


# --- Lazzarin & Berto (2005): blunt notches -----------------------------------------------------


def _F_params():
    out = []
    for r in _table(LB, "T1"):
        marks = []
        if r["two_alpha"] == "90":
            marks.append(
                pytest.mark.xfail(
                    strict=True,
                    reason=(
                        "Eq. (30) from the printed q = 1.5, lambda_1 = 0.5448, omega_1 = 0.810 "
                        "gives F = 0.7054, printed 0.7049 (0.7039 with Williams' 0.5445); beyond "
                        "the rounding of omega_1. Same row as the H offset at 90 deg. Unexplained."
                    ),
                )
            )
        out.append(pytest.param(r, marks=marks, id=r["two_alpha"]))
    return out


@pytest.mark.parametrize("row", _F_params())
def test_lb2005_table1_F(row):
    """LB Eq. (30) from the printed q, lambda_1, omega_1; omega_1 has three decimals (+-0.05 %)."""
    a = float(row["two_alpha"])
    p = sed.filippi_parameters(a)
    tol = 2 * 0.0005 / (1 + p["omega_1"]) * float(row["value"]) + _half_unit(row["value"])
    assert abs(sed.F_2alpha(a) - float(row["value"])) <= tol


def test_lb2005_table1_omega_is_the_tip_stress():
    """sigma_tt(r_0, 0) = sigma_max requires 1 + omega_1 = f_tt(0) + g_tt(0) (LB Eqs. 15-16)."""
    for a in sed.FILIPPI_TABLE:
        p = sed.filippi_parameters(a)
        q, lam, mu = p["q"], p["lambda_1"], p["mu_1"]
        d = 1 + lam + p["chi_b1"] * (1 - lam)
        g0 = q / (4 * (q - 1) * d) * (p["chi_d1"] * (1 + mu) + p["chi_c1"])
        assert 1 + g0 == pytest.approx(1 + p["omega_1"], abs=2e-3)


def _flank_reached(a: float, x: float) -> bool:
    p = sed.filippi_parameters(a)
    alpha = math.radians(a) / 2
    _, t_star = sed._R_1(np.array([0.0]), 1.0, p["q"], alpha)
    R_star = sed._R_1(np.array([t_star]), 1.0, p["q"], alpha)[0][0]
    return x > R_star - sed.r_0(1.0, a)


def _H_params():
    out = []
    for name in (BL, LB):
        for r in _table(name, "T3") + _table(name, "T4"):
            a, nu, x = float(r["two_alpha"]), float(r["nu"]), float(r["x"])
            marks = []
            u_passes = a == 0.0 and nu >= 0.35  # U flank rows: -0.1 %, within tolerance
            if _flank_reached(a, x) and not u_passes:
                marks.append(
                    pytest.mark.xfail(
                        strict=True,
                        reason=(
                            "crescent reaching the rectilinear flanks (LB Eq. 32): the printed H "
                            "is lower than the integral of Eqs. (18), (21)-(23), (27) over the "
                            "printed boundary, by 0.1 % (U) to 12 % (2alpha = 120 deg, "
                            "R0/rho = 1). Variants of the flank boundary do not reproduce it. "
                            "Unexplained (Table 3 'coefficients determined numerically')."
                        ),
                    )
                )
            elif a in (90.0, 120.0, 135.0):
                marks.append(
                    pytest.mark.xfail(
                        strict=True,
                        reason=(
                            "constant offset at this angle for every R0/rho and nu before the "
                            "flank (-0.41 % at 90 deg, +0.08 % at 120 deg, -0.12 % at 135 deg), "
                            "larger than the 0.05 % that the rounding of LB Table 1 explains; "
                            "Table 1 prints lambda_1 = 0.5448 at 90 deg (Williams: 0.5445). "
                            "Unexplained."
                        ),
                    )
                )
            out.append(
                pytest.param(a, nu, x, r["value"], marks=marks, id=f"{name[:2]}-{a}-{nu}-{x}")
            )
    return out


@pytest.mark.parametrize("a, nu, x, text", _H_params())
def test_blunt_H_tables(a, nu, x, text):
    """LB Table 3, BL Tables 3-4: H integrated over the crescent from the Filippi field.

    Tolerance: half a printed unit plus 0.05 % for the rounding of the LB Table 1 parameters.
    """
    H = sed.H_blunt(a, x, nu)
    assert abs(H - float(text)) <= _half_unit(text) + 5e-4 * float(text)


def test_blunt_H_tends_to_the_tip_energy():
    """R_0 -> 0: W_bar -> W at the root, sigma_max^2 (1 - nu^2)/(2E) under plane strain."""
    for a in (0.0, 30.0, 60.0):
        H0 = sed.H_blunt(a, 1e-6, 0.3)
        assert sed.F_2alpha(a) * H0 == pytest.approx((1 - 0.3**2) / 2, rel=2e-3)


def test_sed_blunt_warns_beyond_the_flank():
    """Beyond the flank threshold the integral departs from LB Table 3: a warning, not silence."""
    assert sed.flank_threshold(0) == pytest.approx((math.sqrt(5) - 1) / 2, rel=1e-9)
    with pytest.warns(UserWarning, match="flanks"):
        sed.sed_blunt(100.0, 2e5, 0.3, 1.0, 0.7, 60)


def test_r0_values_lb2005():
    """LB p. 165: r_0 = rho/2 (U), 0.333 rho (pi/2), 0.200 rho (3 pi/4), 0 (pi)."""
    assert sed.r_0(1.0, 0) == pytest.approx(0.5)
    assert round(sed.r_0(1.0, 90), 3) == 0.333
    assert round(sed.r_0(1.0, 135), 3) == 0.200


# --- Berto, Lazzarin & Yates (2011) -------------------------------------------------------------

V = _values(BLY, "p938")
T4 = _values(BLY, "T4")
T5B = _values(BLY, "T5")
EQ6 = _values(BLY, "Eq6")
EQ7 = _values(BLY, "Eq7")


def test_bly2011_eigenvalues_and_e():
    """p. 938: lambda_1 = 0.5445, lambda_3 = 0.6667, e_1 = 0.1462, e_3 = 0.3103 (nu = 0.3)."""
    assert round(sed.lambda_1(90), 4) == V["notch", "lambda_1"]
    assert round(sed.lambda_3(90), 4) == V["notch", "lambda_3"]
    assert round(sed.e_1(90, 0.3), 4) == V["notch", "e1"]
    assert round((1 + 0.3) / (2 * math.pi * V["notch", "lambda_3"]), 4) == V["notch", "e3"]


def test_bly2011_eq7_nsif_coefficients():
    """Eqs. (6)-(7): K1 = k1 p^0.455 sigma, K3 = k3 p^0.333 tau with the printed exponents."""
    p = EQ6["notch", "p"]
    k1p = EQ6["notch", "k1"] * p**0.455
    k3p = EQ6["notch", "k3"] * p**0.333
    assert abs(k1p - EQ7["notch", "K1_per_sigma"]) <= 0.0005 * p**0.455 + 0.0005
    assert abs(k3p - EQ7["notch", "K3_per_tau"]) <= 0.0005 * p**0.333 + 0.0005


@pytest.mark.parametrize("series", ["E", "F", "G", "H", "I", "L", "M"])
def test_bly2011_table5_from_table4(series):
    """Table 5 = 2 x (k p^(1-lambda)) x Table 4 (ranges from amplitudes), lambda_1 = 0.5445.

    Torsion (E) uses k3 p^(1/3); the multiaxial series use the mode I NSIF of sigma_a.
    Tolerance: rounding of k (three decimals) and of the tables.
    """
    p = EQ6["notch", "p"]
    if series == "E":
        coef, k, e = EQ6["notch", "k3"] * p ** (1 / 3), EQ6["notch", "k3"], 1 / 3
        key = "tau_A"
    else:
        coef, k, e = EQ6["notch", "k1"] * p ** (1 - 0.5445), EQ6["notch", "k1"], 1 - 0.5445
        key = "sigma_A"
    for N in ("1e6", "2e6"):
        amp = T4[series, f"{key}_{N}"]
        rng = T5B[series, f"K_A_{N}"]
        tol = 2 * amp * 0.0005 * p**e + 2 * coef * 0.005 + 0.5
        assert abs(2 * coef * amp - rng) <= tol, (series, N, rng / (2 * amp), k)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Table 5 series D (pure tension) implies K1/sigma = 2.229 (806.78/361.94, 700.6/314.28), "
        "against 2.223 of Eq. (7a) and 2.2244 = k1 p^(1-0.5445) of the multiaxial rows. "
        "Unexplained (0.2 % to 0.3 %)."
    ),
)
def test_bly2011_table5_tension_series_D():
    p = EQ6["notch", "p"]
    coef = EQ6["notch", "k1"] * p ** (1 - 0.5445)
    for N in ("1e6", "2e6"):
        amp, rng = T4["D", f"sigma_A_{N}"], T5B["D", f"K_A_{N}"]
        assert abs(2 * coef * amp - rng) <= 2 * amp * 0.0005 * p**0.4555 + 2 * coef * 0.005 + 0.5


def test_bly2011_eq15a_R1C():
    """Eq. (15a): R_1C = 0.327 mm from Delta K_1A = 700, Delta sigma_1A = 630, e_1 = 0.1462."""
    R1 = (
        math.sqrt(2 * V["notch", "e1"]) * V["notch", "Delta_K1A"] / V["notch", "Delta_sigma1A"]
    ) ** (1 / (1 - V["notch", "lambda_1"]))
    assert round(R1, 3) == V["notch", "R1C"]
    R = sed.control_radius(V["notch", "Delta_K1A"], V["notch", "Delta_sigma1A"], 90, 0.3)
    assert round(R, 3) == V["notch", "R1C"]


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Eq. (15b) with the printed e_3 = 0.3103, nu = 0.3, Delta K_3A = 1217, Delta tau_3A = 530 "
        "and lambda_3 = 0.6667 gives R_3C = 1.412 mm, not the printed 1.426 mm (+1.0 %); "
        "Delta K_3A = 1222 would give it. Unexplained."
    ),
)
def test_bly2011_eq15b_R3C():
    R3 = sed.control_radius_3(V["notch", "Delta_K3A"], V["notch", "Delta_tau3A"], 90, 0.3)
    assert round(R3, 3) == V["notch", "R3C"]


def test_bly2011_control_radii_make_notched_equal_plain_energy():
    """By Eqs. (14)-(15) the notched Delta W at N_A equals the plain one in each mode."""
    E, nu = 206000.0, 0.3
    R1 = sed.control_radius(700.0, 630.0, 90, nu)
    R3 = sed.control_radius_3(1217.0, 530.0, 90, nu)
    assert sed.sed_sharp(90, E, nu, R1, K_1=700.0) == pytest.approx(630.0**2 / (2 * E))
    assert sed.sed_sharp(90, E, nu, R1, K_3=1217.0, R_3=R3) == pytest.approx(
        (1 + nu) * 530.0**2 / E
    )


def test_bly2011_fe_tension_value():
    """p. 938: the paper's FE gives W = 0.323 at sigma_nom = 181 MPa, R_1C = 0.325 mm.

    The closed form Eq. (14) with K1 = 2.223 sigma gives 0.320 (-0.9 %): the asymptotic sector
    expression and the authors' FE agree within 1 %.
    """
    W = sed.sed_sharp(90, 206000.0, 0.3, 0.325, K_1=2.223 * 181.0)
    assert W == pytest.approx(_values(BLY, "p938")["fe_tension", "W"], rel=0.01)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "p. 938: the paper's FE gives W = 0.286 at tau_nom = 274 MPa with R_3C = 1.425 mm; the "
        "closed form Eq. (14) with K3 = 2.072 tau gives 0.383 (+34 %). At 1.4 mm (notch depth 4, "
        "net radius 6 mm) the asymptotic field is unlikely to hold; an inconsistency between the "
        "paper's own closed form and FE, not of this implementation."
    ),
)
def test_bly2011_fe_torsion_value():
    W = sed.sed_sharp(90, 206000.0, 0.3, 1.425, K_3=2.072 * 274.0)
    assert W == pytest.approx(_values(BLY, "p938")["fe_torsion", "W"], rel=0.01)


T6 = {}
for _r in _table(BLY, "T6"):
    T6.setdefault(float(_r["case"]), {})[_r["quantity"]] = (float(_r["value"]), _r["value"])


def _yu(c_np: float, d: float) -> float:
    """Yu, Tanaka & Akiniwa (1998), quoted as BLY Eq. (16): K in MPa m^0.5, lengths in m."""
    x = c_np - d
    return 771 * math.sqrt(x) - 8495 * x


@pytest.mark.parametrize("R3", sorted(T6))
def test_bly2011_table6_K(R3):
    """Eq. (16): printed K within one unit of the last digit (some are rounded, some truncated:
    8.8565 is printed 8.85)."""
    for tag, d in (("d18", 18e-6), ("d0", 0.0)):
        assert abs(_yu(R3 * 1e-3, d) - T6[R3][f"K3_{tag}"][0]) <= 0.01 + 1e-9


def _table6_params():
    out = []
    for R3 in sorted(T6):
        for tag in ("d18", "d0"):
            marks = []
            if R3 == 0.9 and tag == "d18":
                marks.append(
                    pytest.mark.xfail(
                        strict=True,
                        reason=(
                            "Table 6, c_np = 0.9 mm, d = 18 um: the printed K = 15.40 MPa m^0.5 "
                            "gives W3 = 0.529, printed 0.523; every other row agrees. Misprint."
                        ),
                    )
                )
            out.append(pytest.param(R3, tag, marks=marks, id=f"{R3}-{tag}"))
    return out


@pytest.mark.parametrize("R3, tag", _table6_params())
def test_bly2011_table6_W3(R3, tag):
    """Table 6: W3 = e_3 K3^2/(E R3^(2(1-lambda_3))), crack, e_3 = 0.4138, E = 206000 MPa.

    Tolerance: half a printed unit plus the effect of one unit in the last digit of K (the
    printed K are rounded or truncated, previous test).
    """
    K, Ktext = T6[R3][f"K3_{tag}"]
    value, text = T6[R3][f"W3_{tag}"]
    W = sed.sed_sharp(0, 206000.0, 0.3, R3, K_3=K * SQRT_M)
    assert sed.e_3(0, 0.3) == pytest.approx(0.4138, abs=5e-5)
    assert abs(W - value) <= _half_unit(text) + W * 4 * _half_unit(Ktext) / K


@pytest.mark.parametrize(
    "band",
    [
        pytest.param(
            b,
            marks=(
                [
                    pytest.mark.xfail(
                        strict=True,
                        reason="Fig. 17 prints T_W = 2.24 and T_sigma = 1.53; sqrt(2.24) = 1.50.",
                    )
                ]
                if b == "in_phase_blunt"
                else []
            ),
        )
        for b in sed.BANDS_BLY2011
    ],
)
def test_bly2011_band_scatter_indices(band):
    """T_sigma = sqrt(T_W) between the 10 % and 90 % curves (Figs. 14-17)."""
    _, _, T_W, T_sigma, _ = sed.BANDS_BLY2011[band]
    assert math.sqrt(T_W) == pytest.approx(T_sigma, abs=0.005)


def test_c_W_and_scope():
    """c_W = 1 (R = 0), 0.5 (R = -1); other ratios are outside the source (LoadingScopeError)."""
    assert sed.c_W(0) == 1.0 and sed.c_W(-1) == 0.5
    with pytest.raises(LoadingScopeError):
        sed.c_W(0.1)


def test_life_on_a_band():
    """N = N_A at Delta W_A; slope k of the energy band."""
    W_A, k, *_ = sed.BANDS_BLY2011["in_phase_sharp"]
    assert sed.life(W_A, W_A, k) == pytest.approx(2e6)
    assert sed.life(2 * W_A, W_A, k) == pytest.approx(2e6 / 2**k)


# --- closed-form checks of the numerical average -------------------------------------------------


def test_uniform_field_any_volume():
    """A uniform uniaxial stress gives sigma^2/(2E), pure shear (1+nu) tau^2/E, for any volume."""
    rng = np.random.default_rng(1)
    xyz = rng.uniform(-1, 1, size=(500, 3))
    vol = rng.uniform(0.1, 1.0, size=500)
    S = np.zeros((500, 6))
    S[:, 1] = 200.0
    E, nu = 206000.0, 0.3
    W = sed.strain_energy_density(S, E, nu)
    s, t = sed.section_planar(xyz, (0, 0, 0), (1, 0, 0), (0, 1, 0))
    for rho, a, R0 in ((0.0, 90, 0.5), (0.3, 60, 0.2), (1.0, 0, 0.7)):
        m = sed.control_volume_mask(s, t, rho, a, R0)
        assert sed.average_sed(W, vol, m) == pytest.approx(200.0**2 / (2 * E), rel=1e-12)
    S = np.zeros((500, 6))
    S[:, 3] = 100.0
    W = sed.strain_energy_density(S, E, nu)
    assert sed.average_sed(W, vol, np.ones(500, bool)) == pytest.approx((1 + nu) * 1e4 / E)


def _polar_cells(r_edges, t_edges):
    r = 0.5 * (r_edges[1:] + r_edges[:-1])
    t = 0.5 * (t_edges[1:] + t_edges[:-1])
    R, T = np.meshgrid(r, t, indexing="ij")
    A = np.outer(np.diff(r_edges**2) / 2, np.diff(t_edges))
    return R.ravel(), T.ravel(), A.ravel()


def _cartesian(stt, srr, srt, szz, T):
    """Polar (r, theta) components to xx, yy, zz, xy, yz, xz (x along the bisector)."""
    c, s = np.cos(T), np.sin(T)
    xx = srr * c**2 + stt * s**2 - 2 * srt * s * c
    yy = srr * s**2 + stt * c**2 + 2 * srt * s * c
    xy = (srr - stt) * s * c + srt * (c**2 - s**2)
    z = np.zeros_like(xx)
    return np.column_stack([xx, yy, szz, xy, z, z])


@pytest.mark.parametrize("a", [0.0, 60.0, 135.0])
def test_numerical_average_of_the_williams_sector(a):
    """Cells of a sampled mode I + II + III field in a sector conforming to R_0 reproduce Eq. (10)."""
    E, nu, R0, K1, K2, K3 = 206000.0, 0.3, 0.3, 100.0, 40.0, 70.0
    g = sed._gamma(a)
    R, T, A = _polar_cells(np.linspace(0, 2 * R0, 1601), np.linspace(-g, g, 1201))
    l1, l2, l3 = sed.lambda_1(a), sed.lambda_2(a), sed.lambda_3(a)
    f1 = sed._mode_1(T, l1, g)
    f2 = sed._mode_2(T, l2, g)
    stt = K1 * R ** (l1 - 1) * f1[0] + K2 * R ** (l2 - 1) * f2[0]
    srr = K1 * R ** (l1 - 1) * f1[1] + K2 * R ** (l2 - 1) * f2[1]
    srt = K1 * R ** (l1 - 1) * f1[2] + K2 * R ** (l2 - 1) * f2[2]
    S = _cartesian(stt, srr, srt, nu * (stt + srr), T)
    amp = K3 / math.sqrt(2 * math.pi) * R ** (l3 - 1)
    t_tz, t_rz = amp * np.cos(l3 * T), amp * np.sin(l3 * T)
    S[:, 4] = t_rz * np.sin(T) + t_tz * np.cos(T)  # yz
    S[:, 5] = t_rz * np.cos(T) - t_tz * np.sin(T)  # xz
    W = sed.strain_energy_density(S, E, nu)
    m = sed.control_volume_mask(R * np.cos(T), R * np.sin(T), 0.0, a, R0)
    expected = sed.sed_sharp(a, E, nu, R0, K_1=K1, K_2=K2, K_3=K3)
    assert sed.average_sed(W, A, m) == pytest.approx(expected, rel=2e-3)


@pytest.mark.parametrize("a, x", [(0.0, 0.3), (60.0, 0.1), (135.0, 0.5)])
def test_numerical_average_of_the_filippi_crescent(a, x):
    """Cells of the sampled Filippi field inside the crescent reproduce F H sigma_max^2/E."""
    E, nu, rho, smax = 3000.0, 0.35, 1.0, 50.0
    p = sed.filippi_parameters(a)
    q, lam, mu, om = p["q"], p["lambda_1"], p["mu_1"], p["omega_1"]
    alpha = math.radians(a) / 2
    r0 = sed.r_0(rho, a)
    R2 = x * rho + r0
    _, t_bar = sed._crescent_angles(rho, q, alpha, R2)
    t_edges = np.linspace(-t_bar, t_bar, 1601)
    tc = 0.5 * (t_edges[1:] + t_edges[:-1])
    R1 = sed._R_1(tc, rho, q, alpha)[0]
    u = np.linspace(0, 1, 801)
    cells = []
    for j, t0 in enumerate(tc):  # conforming cells between R1 and R2 at each theta
        r_e = R1[j] + (R2 - R1[j]) * u
        rr = 0.5 * (r_e[1:] + r_e[:-1])
        cells.append(
            (rr, np.full_like(rr, t0), np.diff(r_e**2) / 2 * (t_edges[j + 1] - t_edges[j]))
        )
    R = np.concatenate([c[0] for c in cells])
    T = np.concatenate([c[1] for c in cells])
    A = np.concatenate([c[2] for c in cells])
    d = 1 + lam + p["chi_b1"] * (1 - lam)
    k = q / (4 * (q - 1) * d)
    f = (
        ((1 + lam) * np.cos((1 - lam) * T) + p["chi_b1"] * (1 - lam) * np.cos((1 + lam) * T)) / d,
        ((3 - lam) * np.cos((1 - lam) * T) - p["chi_b1"] * (1 - lam) * np.cos((1 + lam) * T)) / d,
        ((1 - lam) * np.sin((1 - lam) * T) + p["chi_b1"] * (1 - lam) * np.sin((1 + lam) * T)) / d,
    )
    gg = (
        k * (p["chi_d1"] * (1 + mu) * np.cos((1 - mu) * T) + p["chi_c1"] * np.cos((1 + mu) * T)),
        k * (p["chi_d1"] * (3 - mu) * np.cos((1 - mu) * T) - p["chi_c1"] * np.cos((1 + mu) * T)),
        k * (p["chi_d1"] * (1 - mu) * np.sin((1 - mu) * T) + p["chi_c1"] * np.sin((1 + mu) * T)),
    )
    pre = smax / (1 + om) * (R / r0) ** (lam - 1)
    decay = (R / r0) ** (mu - lam)
    comp = [pre * (fi + decay * gi) for fi, gi in zip(f, gg)]  # LB Eq. (16)
    S = _cartesian(comp[0], comp[1], comp[2], nu * (comp[0] + comp[1]), T)
    W = sed.strain_energy_density(S, E, nu)
    s_, t_ = R * np.cos(T) - r0, R * np.sin(T)
    m = sed.control_volume_mask(s_, t_, rho, a, x * rho * (1 - 1e-9))
    assert m.mean() > 0.999
    if x > sed.flank_threshold(a):
        with pytest.warns(UserWarning, match="flanks"):
            expected = sed.sed_blunt(smax, E, nu, rho, x * rho, a)
    else:
        expected = sed.sed_blunt(smax, E, nu, rho, x * rho, a)
    assert sed.average_sed(W, A, m) == pytest.approx(expected, rel=2e-3)
    if a in (0.0, 135.0):  # Table 1 prints these q exactly; control_area takes (2 pi - 2 alpha)/pi
        assert A.sum() == pytest.approx(sed.control_area(rho, a, x * rho), rel=1e-6)


def test_control_area_sector_and_revolution():
    """Sector area R_0^2 gamma (LZ Eq. 9); Pappus volume of a thin crescent ~ 2 pi R_root Omega."""
    assert sed.control_area(0.0, 90, 0.5) == pytest.approx(0.25 * sed._gamma(90))
    area = sed.control_area(0.5, 60, 0.01)
    assert sed.control_area(0.5, 60, 0.01, root_radius=1e3) == pytest.approx(
        2 * math.pi * 1e3 * area, rel=1e-5
    )


# --- FE consistency (repository FE models; not a paper reproduction) ----------------------------
#
# Nodal stresses of tools/fe_notched jobs near the notch (tests/data/notch/sed_nodes.csv, written
# by tools/fe_notched/extract_sed_nodes.py) are integrated over the exact control volume.


def _cases() -> dict[str, dict[str, str]]:
    with open(ROOT / "tools" / "fe_notched" / "cases.csv", encoding="utf-8") as fh:
        return {
            r["case"]: r for r in csv.DictReader(line for line in fh if not line.startswith("#"))
        }


def _kt() -> dict[str, dict[str, str]]:
    with open(ROOT / "tools" / "fe_notched" / "kt_summary_2026-12-23.csv", encoding="utf-8") as fh:
        return {r["case"]: r for r in csv.DictReader(fh)}


def _nodes():
    with open(DATA / "notch" / "sed_nodes.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    out = {}
    for r in rows:
        out.setdefault((r["case"], r["level"], int(r["step"])), []).append(r)
    return out


NODES = _nodes()
CASES = _cases()
COMPONENTS = ("S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz")


def _fe(case: str, level: str, step: int = 1):
    rows = NODES[case, level, step]
    s = np.array([float(r["s"]) for r in rows])
    t = np.array([float(r["t"]) for r in rows])
    w = np.array([float(r["w"]) if r["w"] else np.nan for r in rows])
    S = np.array([[float(r[k]) for k in COMPONENTS] for r in rows])
    return s, t, w, S


def _fe_average(case: str, level: str, R0: float, step: int = 1, mid_plane: bool = False):
    g = CASES[case]
    E, nu, rho, a = (float(g[k]) for k in ("EMOD", "PNU", "RHO", "OMEGA"))
    s, t, w, S = _fe(case, level, step)
    if g["macro"] == "notched_bar":
        root = float(g["DN"]) / 2
        return sed.average_sed_nodal(s, t, S, E, nu, rho, a, R0, root_radius=root)
    if mid_plane:
        m = np.abs(w - float(g["TH"]) / 2) < 1e-6
        return sed.average_sed_nodal(s[m], t[m], S[m], E, nu, rho, a, R0)
    return sed.average_sed_nodal(s, t, S, E, nu, rho, a, R0, layer=w)


#: Independent blind integration of the same FE results (EN3B07_V, whole 6 mm thickness and
#: mid-plane, unit net stress), reported to the maintainer on 23 December 2026:
#: (level, R_0) -> W_bar in MPa.
BLIND_EN3B07_V = {
    ("L1", 0.1): 1.046e-4,
    ("L2", 0.1): 1.059e-4,
    ("L1", 0.28): 3.959e-5,
    ("L2", 0.28): 3.944e-5,
    ("L1", 0.5): 2.261e-5,
    ("L2", 0.5): 2.310e-5,
}
BLIND_EN3B07_V_MID_L1 = {0.1: 1.107e-4, 0.28: 4.159e-5, 0.5: 2.364e-5}


@pytest.mark.parametrize("level, R0", sorted(BLIND_EN3B07_V))
def test_fe_plate_matches_the_independent_blind_integration(level, R0):
    """EN3B07_V (60 deg, rho = 0.12 mm): exact-crescent average within 1 % of a blind check."""
    assert _fe_average("EN3B07_V", level, R0) == pytest.approx(BLIND_EN3B07_V[level, R0], rel=0.01)
    if level == "L1":
        mid = _fe_average("EN3B07_V", "L1", R0, mid_plane=True)
        assert mid == pytest.approx(BLIND_EN3B07_V_MID_L1[R0], rel=0.01)


def _cartesian_grid_average(case: str, level: str, R0: float, h: float) -> float:
    """Independent integration: uniform Cartesian grid clipped to material and crescent."""
    from scipy.interpolate import griddata

    g = CASES[case]
    E, nu, rho, a = (float(g[k]) for k in ("EMOD", "PNU", "RHO", "OMEGA"))
    alpha = math.radians(a) / 2
    r0 = sed.r_0(rho, a)
    s, t, w, S = _fe(case, level)
    x = np.arange(-(R0 + 2 * r0) + h / 2, R0 + h, h)
    y = np.arange(-(R0 + r0) + h / 2, R0 + r0, h)
    X, Y = (v.ravel() for v in np.meshgrid(x, y))
    # material: outside the root circle (centre rho behind the tip) and outside the V wedge
    c = rho  # centre of the root arc at s = -rho
    in_circle = (X + c) ** 2 + Y**2 < rho**2
    # flank lines tangent to the arc: material where the normal distance to the bisector exceeds
    # the flank offset, for points behind the tangent points
    s_t = -rho + rho * math.sin(alpha)  # s of the tangent points
    flank_t = rho * math.cos(alpha) + (s_t - X) * math.tan(alpha)
    in_wedge = (X < s_t) & (np.abs(Y) < flank_t)
    inside = (np.hypot(X + r0, Y) <= R0 + r0) & ~in_circle & ~in_wedge
    X, Y = X[inside], Y[inside]
    layers = np.unique(w)
    Wz = []
    for z in layers:
        m = w == z
        Si = np.column_stack(
            [griddata((s[m], t[m]), S[m, k], (X, Y), method="linear") for k in range(6)]
        )
        Wz.append(np.nanmean(sed.strain_energy_density(Si, E, nu)))
    return float(np.trapezoid(Wz, layers) / (layers[-1] - layers[0]))


@pytest.mark.parametrize("R0", [0.1, 0.28, 0.5])
def test_fe_plate_polar_gauss_matches_a_cartesian_grid(R0):
    """The Gauss quadrature of the crescent and an independent clipped Cartesian grid agree."""
    W = _fe_average("EN3B07_V", "L2", R0)
    W_grid = _cartesian_grid_average("EN3B07_V", "L2", R0, h=R0 / 100)
    assert W == pytest.approx(W_grid, rel=0.01)


def _plate_levels():
    out = []
    for R0 in (0.1, 0.28, 0.5):
        marks = []
        if R0 == 0.5:
            marks.append(
                pytest.mark.xfail(
                    strict=True,
                    reason=(
                        "EN3B07_V, R_0 = 0.5 mm (R_0/rho = 4.2): mesh levels 1 and 2 differ by "
                        "2.2 % (2.260e-5 against 2.310e-5 MPa; the blind check: 2.261e-5, 2.310e-5), "
                        "just above the 2 % acceptance of tools/fe_notched."
                    ),
                )
            )
        out.append(pytest.param(R0, marks=marks, id=str(R0)))
    return out


@pytest.mark.parametrize("R0", _plate_levels())
def test_fe_plate_mesh_levels_agree_within_2_percent(R0):
    W1, W2 = _fe_average("EN3B07_V", "L1", R0), _fe_average("EN3B07_V", "L2", R0)
    assert W1 == pytest.approx(W2, rel=0.02)


def test_fe_plate_mid_plane_above_the_thickness_average():
    """The free faces relieve the constraint: the mid-plane SED exceeds the through-thickness one."""
    for R0 in (0.1, 0.28, 0.5):
        assert _fe_average("EN3B07_V", "L2", R0, mid_plane=True) > _fe_average("EN3B07_V", "L2", R0)


@pytest.mark.parametrize("case", ["EN3B08_R125", "FAB051_V05"])
def test_fe_uniform_field_on_the_bar_nodes(case):
    g = CASES[case]
    s, t, w, S = _fe(case, "L2")
    U = np.tile([0, 150.0, 0, 0, 0, 0], (len(s), 1))
    W = sed.average_sed_nodal(
        s,
        t,
        U,
        float(g["EMOD"]),
        float(g["PNU"]),
        float(g["RHO"]),
        float(g["OMEGA"]),
        0.3,
        root_radius=float(g["DN"]) / 2,
    )
    assert W == pytest.approx(150.0**2 / (2 * float(g["EMOD"])), rel=1e-12)


@pytest.mark.parametrize("case", ["EN3B08_R125", "FAB051_V05"])
def test_fe_axial_and_torsion_energies_add(case):
    """The SED of axial + torsion is the sum of the two (no coupling: BLY Eq. 14 sums modes I, III)."""
    g = CASES[case]
    E, nu = float(g["EMOD"]), float(g["PNU"])
    Sa, St = _fe(case, "L2", 1)[3], _fe(case, "L2", 2)[3]
    Wa, Wt = sed.strain_energy_density(Sa, E, nu), sed.strain_energy_density(St, E, nu)
    Wat = sed.strain_energy_density(Sa + St, E, nu)
    assert np.allclose(Wat, Wa + Wt, rtol=1e-4, atol=1e-6 * float(np.max(Wa + Wt)))


def _bar_params():
    out = []
    for case in ("EN3B08_R125", "FAB051_V05"):
        for step in (1, 2):
            for R0 in (0.1, 0.3):
                marks = []
                if (case, step, R0) == ("FAB051_V05", 1, 0.1):
                    marks.append(
                        pytest.mark.xfail(
                            strict=True,
                            reason=(
                                "FAB051_V05 axial, R_0 = 0.1 mm: levels 1 and 2 differ by 2.1 % "
                                "(1.736e-5 against 1.700e-5); the meridional nodes of the "
                                "revolved 3D mesh are coarse at the root (about 160 per plane)."
                            ),
                        )
                    )
                out.append(pytest.param(case, step, R0, marks=marks, id=f"{case}-{step}-{R0}"))
    return out


@pytest.mark.parametrize("case, step, R0", _bar_params())
def test_fe_bar_mesh_levels_agree_within_2_percent(case, step, R0):
    """Round bars, meridional nodes of the revolved 3D meshes, exact revolved crescent."""
    W1 = _fe_average(case, "L1", R0, step)
    W2 = _fe_average(case, "L2", R0, step)
    assert W1 == pytest.approx(W2, rel=0.02)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Round bars (axisymmetric) against LB Eq. (29) (plane strain, sigma_max = FE Kt): "
        "EN3B08_R125 1.03 and 1.02, FAB051_V05 1.06 and 1.00 for R_0 = 0.1 and 0.3 mm. The "
        "plane-strain closed form does not describe the hoop constraint of a round bar; no "
        "tolerance is defined for that model difference. Not a paper reproduction."
    ),
)
def test_fe_bar_blunt_closed_form_within_2_percent():
    kt = _kt()
    for case in ("EN3B08_R125", "FAB051_V05"):
        g = CASES[case]
        a, rho, E, nu = (float(g[k]) for k in ("OMEGA", "RHO", "EMOD", "PNU"))
        for R0 in (0.1, 0.3):
            Wcf = sed.sed_blunt(float(kt[case]["axial_L2"]), E, nu, rho, R0, a)
            assert _fe_average(case, "L2", R0) == pytest.approx(Wcf, rel=0.02), (case, R0)


def test_inputs_are_checked():
    with pytest.raises(ValueError):
        sed.filippi_parameters(100)
    with pytest.raises(ValueError):
        sed.sed_sharp(90, 206000, 0.3, 0.0, K_1=1.0)
    with pytest.raises(ValueError):
        sed.average_sed(np.ones(3), np.ones(3), np.zeros(3, bool))
    with pytest.raises(ValueError):
        sed.strain_energy_density(np.ones((2, 5)), 1.0, 0.3)
    with pytest.raises(ValueError):
        sed.lambda_1(180)
