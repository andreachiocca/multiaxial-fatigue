"""Theory of Critical Distances: Susmel & Taylor (2007) reproduction and FE consistency checks.

Two kinds of evidence are kept apart:

- paper reproduction: quantities that follow from the printed tables alone (Eqs. 4-5, 7-9, 13,
  14-16, 19-21) must match the printed values to their printed precision;
- FE consistency: Eqs. (17) and (22) depend on the authors' V-notch stress profile, which is not
  published. The repository profile (tools/fe_notched, 3D, mid-thickness) is compared with the
  stress that the published constants imply at the published critical distance.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from multifat.notch import tcd

DATA = Path(__file__).resolve().parents[1] / "data"


def _paper() -> dict[tuple[str, str], float]:
    with open(DATA / "papers" / "susmel_taylor_2007_en3b.csv", encoding="utf-8") as fh:
        rows = csv.DictReader(line for line in fh if not line.startswith("#"))
        return {(r["quantity"], r["R"]): float(r["value"]) for r in rows}


def _profile(case: str) -> tuple[np.ndarray, np.ndarray]:
    with open(DATA / "notch" / "en3b07_bisector.csv", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(line for line in fh if not line.startswith("#"))]
    r = np.array([float(x["r"]) for x in rows if x["case"] == case])
    s = np.array([float(x["sigma_1"]) for x in rows if x["case"] == case])
    return r, s


P = _paper()


def test_static_length_eq14():
    assert tcd.static_length(P["K_Ic", ""], P["su", ""]) == pytest.approx(P["L_S", ""], abs=0.005)


@pytest.mark.parametrize("R", ["-1", "0.1"])
def test_characteristic_length_table4_within_rounding_of_K_th(R):
    """Table 4 L lies between the lengths of K_th -/+ 0.05 (K_th is printed to one decimal)."""
    lo = tcd.characteristic_length(P["K_th", R] - 0.05, P["sigma_0", R])
    hi = tcd.characteristic_length(P["K_th", R] + 0.05, P["sigma_0", R])
    assert lo - 0.0005 <= P["L", R] <= hi


@pytest.mark.parametrize("R", ["-1", "0.1"])
def test_strategy1_lives_and_length_curve(R):
    """Eqs. (14)-(16) and (19)-(21): N_S, N_0 from the plain curve, A and B through L_S and L.

    The published A and B follow from the printed (rounded) N_S, N_0, L_S and L: with N_S = 35
    instead of 34.8, Eq. (16) gives B = -0.2585, printed -0.259.
    """
    sigma_S = (1 - float(R)) / 2 * P["su", ""]
    N_S = tcd.woehler_life(sigma_S, P["plain_sigma_A", R], P["plain_k", R])
    N_0 = tcd.woehler_life(P["sigma_0", R], P["plain_sigma_A", R], P["plain_k", R])
    assert round(N_S) == P["N_S", R]
    assert N_0 == pytest.approx(P["N_0", R], abs=1)
    if R == "0.1":
        assert sigma_S == pytest.approx(P["sigma_S", R], abs=0.05)
    A, B = tcd.length_curve(P["N_S", R], P["L_S", ""], P["N_0", R], P["L", R])
    assert B == pytest.approx(P["B_static", R], abs=0.0005)
    digits = 3 - int(math.floor(math.log10(P["A_static", R])))  # three significant figures
    assert round(A, digits - 1) == pytest.approx(P["A_static", R], rel=5e-3)


def test_strategy1_function_matches_eq16():
    out = tcd.static_fatigue_length_curve(
        P["K_Ic", ""], P["su", ""], 8.05, P["sigma_0", "-1"], 197.5, 9.34, -1.0
    )
    assert out["L"] == pytest.approx(0.485, abs=0.0005)
    assert out["N_S"] == pytest.approx(34.8, abs=0.05)
    assert (out["A"], out["B"]) == pytest.approx(
        tcd.length_curve(out["N_S"], out["L_S"], out["N_0"], out["L"])
    )


def test_eq17_fe_consistency_R_minus1():
    """The repository V-notch profile reproduces the stress implied by Eq. (17) within 0.5 %.

    At N = 1e4 and 2e6 the plain-to-notched amplitude ratio of Table 2 must equal sigma_1 at
    L_M(N)/2 of Eq. (17); the profile is the repository FE, not the authors'.
    """
    r, s = _profile("EN3B07_V")
    for N in (1e4, 2e6):
        ratio = tcd.woehler_amplitude(N, 197.5, 9.34) / tcd.woehler_amplitude(N, 48.0, 3.71)
        L_M = P["A_curves", "-1"] * N ** P["B_curves", "-1"]
        assert tcd.effective_stress(r, s, L_M, "PM") == pytest.approx(ratio, rel=5e-3)
    out = tcd.two_curve_length_curve(r, s, (197.5, 9.34), (48.0, 3.71))
    assert out["L_1"] == pytest.approx(P["A_curves", "-1"] * 1e4 ** P["B_curves", "-1"], rel=1e-2)
    assert out["L_2"] == pytest.approx(P["A_curves", "-1"] * 2e6 ** P["B_curves", "-1"], rel=1e-2)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Eq. (22) at N = 1e4 implies sigma_1 = 2.69 at r = 0.583 mm; the repository profile gives "
        "2.61 (-3.0 %), although the same profile reproduces Eq. (17) within 0.35 %. Rounding of "
        "A = 6.9 and B = -0.193 explains at most 0.5 % in stress. Not provably a misprint: kept "
        "as a strict xfail by the maintainer's decision (2026-12-27)."
    ),
)
def test_eq22_fe_consistency_R_01():
    r, s = _profile("EN3B07_V")
    for N in (1e4, 2e6):
        ratio = tcd.woehler_amplitude(N, 144.3, 5.61) / tcd.woehler_amplitude(N, 33.3, 3.73)
        L_M = P["A_curves", "0.1"] * N ** P["B_curves", "0.1"]
        assert tcd.effective_stress(r, s, L_M, "PM") == pytest.approx(ratio, rel=5e-3)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "Table 5, V notch, PM error -8.4 % is internally inconsistent with Eq. (17) of the same "
        "paper: Eq. (17) with Table 2 implies sigma_1(r = 0.236 mm) = 4.115 per unit gross stress, "
        "while Table 5 (L = 0.485 mm, sigma_0 = 51.7 MPa) implies sigma_1(r = 0.2425 mm) = 3.655, "
        "an 11 % drop over 6.5 micrometres where a notch profile drops about 0.4 %. Unless the two "
        "parts used different FE models (not stated), the V row is a likely error. The repository "
        "profile, which reproduces Eq. (17) within 0.35 %, gives +1.8 %."
    ),
)
def test_table5_v_notch_point_method_error():
    r, s = _profile("EN3B07_V")
    error = 100 * (tcd.effective_stress(r, s, 0.485, "PM") * 51.7 - 206.3) / 206.3
    assert error == pytest.approx(-8.4, abs=0.5)


def test_predict_life_is_the_fixed_point_of_fig4():
    """The bisection root satisfies N = N_A (sigma_A / sigma_eff(L_M(N)))^k (Fig. 4)."""
    r, s = _profile("EN3B07_U")
    for method in ("PM", "LM"):
        N = tcd.predict_life(r, s, 80.0, 67.4, -0.342, 197.5, 9.34, method)
        s_eff = 80.0 * tcd.effective_stress(r, s, 67.4 * N**-0.342, method)
        assert tcd.woehler_life(s_eff, 197.5, 9.34) == pytest.approx(N, rel=1e-8)


def test_plain_specimen_limit():
    """A flat profile (Kt = 1) gives sigma_eff = sigma_nom and the plain-curve life."""
    r, s = np.array([0.0, 10.0]), np.array([1.0, 1.0])
    assert tcd.effective_stress(r, s, 0.485, "LM") == pytest.approx(1.0)
    N = tcd.predict_life(r, s, 250.0, 67.4, -0.342, 197.5, 9.34, "PM")
    assert N == pytest.approx(tcd.woehler_life(250.0, 197.5, 9.34), rel=1e-8)


def test_line_method_of_a_linear_profile():
    """LM of sigma_1 = a - b r is a - b L (closed form)."""
    r = np.linspace(0, 5, 11)
    assert tcd.effective_stress(r, 4.0 - 0.5 * r, 1.2, "LM") == pytest.approx(4.0 - 0.5 * 1.2)


def test_inputs_are_checked():
    r, s = _profile("EN3B07_V")
    with pytest.raises(ValueError):
        tcd.effective_stress(r, s, 1.0, "AM")
    with pytest.raises(ValueError):
        tcd.effective_stress(r[1:], s[1:], 1.0, "PM")
    with pytest.raises(ValueError):
        tcd.effective_stress(r, s, 1e3, "LM")


def test_two_notch_length_finds_the_crossing_of_two_profiles():
    """Synthetic profiles S_i Kt_i / (1 + r/a_i): the crossing solves the equation in closed form."""
    r = np.linspace(0.0, 2.0, 2001)
    S1, K1, a1 = 100.0, 5.0, 0.1
    S2, K2, a2 = 150.0, 2.0, 1.0
    L, s_ref = tcd.two_notch_length(r, K1 / (1 + r / a1), S1, r, K2 / (1 + r / a2), S2)
    # S1 K1 / (1 + x/a1) = S2 K2 / (1 + x/a2)
    p, q = S1 * K1, S2 * K2
    x = (p - q) / (q / a1 - p / a2)
    assert L == pytest.approx(2 * x, rel=1e-6)
    assert s_ref == pytest.approx(p / (1 + x / a1), rel=1e-6)
    with pytest.raises(ValueError):
        tcd.two_notch_length(r, K2 / (1 + r / a2), S2, r, K1 / (1 + r / a1), S1)
