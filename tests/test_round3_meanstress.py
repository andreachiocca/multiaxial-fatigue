"""Round 3 (P1, post hoc): GP rule with a fitted mean-stress sensitivity and the IIW OP rule."""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.round3_meanstress import (  # noqa: E402
    OUT_DIR,
    calibration_points,
    check,
    fit_haigh_slope,
    fit_walker_gamma,
    gp_ratio,
    haigh_error,
    hypothesis_reading,
    iiw_cv,
    is_non_proportional,
    signed_vm_mean,
    su_error,
    walker_error,
)


def test_walker_error_is_walker_on_axial_tests_and_gp_without_mean():
    sa, sm, sref, gamma = 200.0, 150.0, 260.0, 0.6
    rho = gp_ratio(sa, 0.0, sref, 150.0)
    expected = math.log((sa + sm) ** (1 - gamma) * sa**gamma / sref)
    assert float(walker_error(rho, sm, sref, gamma)) == pytest.approx(expected)
    rho2 = gp_ratio(120.0, 80.0, sref, 150.0)
    assert float(walker_error(rho2, 0.0, sref, gamma)) == pytest.approx(math.log(float(rho2)))
    # gamma = 1: no mean-stress effect
    assert float(walker_error(rho, sm, sref, 1.0)) == pytest.approx(math.log(sa / sref))
    # sigma_max <= 0 is undefined
    assert np.isnan(walker_error(rho, -250.0, sref, gamma))


def test_gp_ratio_limits():
    assert float(gp_ratio(300.0, 0.0, 300.0, 180.0)) == pytest.approx(1.0)
    assert float(gp_ratio(0.0, 180.0, 300.0, 180.0)) == pytest.approx(1.0)
    assert float(gp_ratio(300.0 / math.sqrt(2), 180.0 / math.sqrt(2), 300.0, 180.0)) == pytest.approx(1.0)  # fmt: skip


def test_fits_recover_known_constants():
    rng = np.random.default_rng(1)
    sm = rng.uniform(-100.0, 300.0, 12)
    sref = np.full(12, 250.0)
    gamma = 0.55
    # Walker: sigma_a^gamma (sigma_a + sigma_m)^(1 - gamma) = sigma_ref, solved for sigma_a
    sa = np.array([_solve(lambda a, m=m: a**gamma * (a + m) ** (1 - gamma) - 250.0) for m in sm])
    assert fit_walker_gamma(sa, sm, sref) == pytest.approx(gamma, abs=1e-9)
    m_true = 0.3
    sa_h = sref - m_true * sm
    assert fit_haigh_slope(sa_h, sm, sref) == pytest.approx(m_true, abs=1e-4)
    assert float(haigh_error(sa_h[0] / 250.0, sm[0], 250.0, m_true)) == pytest.approx(0.0, abs=1e-12)  # fmt: skip


def _solve(f, lo=1.0, hi=1000.0):
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return 0.5 * (lo + hi)


def test_su_route_equals_goodman_axial_mean_on_axial_tests():
    rho = gp_ratio(200.0, 0.0, 250.0, 150.0)
    assert float(su_error(rho, 100.0, 500.0)) == pytest.approx(math.log(200.0 / 250.0 / 0.8))
    assert float(su_error(rho, -100.0, 500.0)) == pytest.approx(math.log(0.8))  # no benefit
    assert np.isnan(su_error(rho, 600.0, 500.0))


def test_signed_vm_mean_and_iiw_cv():
    assert float(signed_vm_mean(0.0, 10.0)) == pytest.approx(10.0 * math.sqrt(3.0))
    assert float(signed_vm_mean(-30.0, 0.0)) == pytest.approx(-30.0)
    npl = is_non_proportional([0.0, 45.0, 90.0, 180.0])
    assert npl.tolist() == [False, True, True, False]
    assert iiw_cv("steel", npl).tolist() == [1.0, 0.5, 0.5, 1.0]
    assert iiw_cv("aluminium alloy", npl).tolist() == [1.0] * 4


def _frame(rows):
    cols = ("Observation_id", "Class", "sigma_a", "tau_a", "sigma_m", "tau_m", "sigma_ref")
    return pd.DataFrame([dict(zip(cols, r)) for r in rows])


def test_calibration_points_and_targets_are_disjoint():
    t = _frame(
        [
            ("u1", "Umean", 200.0, 0.0, 150.0, 0.0, 250.0),  # axial mean: calibration
            ("u2", "Umean", 200.0, 0.0, 0.0, 80.0, 250.0),  # axial + static torsion: target
            ("t1", "Tmean", 0.0, 120.0, 0.0, 100.0, 250.0),  # target
            ("o1", "OPm", 100.0, 60.0, 100.0, 0.0, 250.0),  # target
            ("p1", "IP", 100.0, 60.0, 0.0, 0.0, 250.0),  # no mean: neither
        ]
    )
    info = dict(Assessment="fatigue_life", sig0=np.nan, sigm1=np.nan)
    cal, target = calibration_points(info, t)
    assert cal["Observation_id"].tolist() == ["u1"]
    assert t.loc[target, "Observation_id"].tolist() == ["u2", "t1", "o1"]
    # a limit dataset without axial mean-stress tests falls back on Sig0 (maximum stress)
    info = dict(Assessment="fatigue_limit", sig0=640.0, sigm1=410.0)
    cal, target = calibration_points(info, t[t["Observation_id"] != "u1"])
    assert cal[["sigma_a", "sigma_m", "sigma_ref"]].iloc[0].tolist() == [320.0, 320.0, 410.0]


def test_hypothesis_reading_rule():
    def rows(gp, lodo):
        return pd.DataFrame(
            [
                dict(Comparator="GP", lo_test=gp[0], hi_test=gp[1], hi_dataset=gp[1]),
                dict(Comparator="LODO", lo_test=lodo[0], hi_test=lodo[1], hi_dataset=lodo[1]),
            ]
        )

    assert hypothesis_reading(rows((-0.2, -0.1), (-0.01, 0.02)))["verdict"] == "supported"
    assert hypothesis_reading(rows((-0.2, -0.1), (0.01, 0.05)))["verdict"] == "partly supported"
    assert hypothesis_reading(rows((-0.2, 0.01), (-0.05, -0.01)))["verdict"] == "not supported"


def test_committed_outputs_are_consistent():
    ds = pd.read_csv(OUT_DIR / "ms_datasets.csv")
    eligible = set(ds.loc[ds["eligible"], "Material"])
    assert {"Al7075_T6", "Al7075_T651_Wang", "30NCD16", "34Cr4"} <= eligible
    assert "Al2024_T3_Gates" not in eligible
    tests = pd.read_csv(OUT_DIR / "ms_tests.csv")
    assert set(tests["Material"]) == eligible
    assert not tests["Class"].isin(["IP", "OP", "T"]).any()
    iiw = pd.read_csv(OUT_DIR / "iiw_tests.csv")
    alu = iiw["material_class"] == "aluminium alloy"
    assert np.allclose(iiw.loc[alu, "IIW"], iiw.loc[alu, "GP"])
    assert check() == []
