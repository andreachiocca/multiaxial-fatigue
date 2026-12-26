"""Round-3 design analyses of the accuracy ceiling (post hoc, P1): rules, statistics, outputs."""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.accuracy_ceiling import COHORT_DIR, lodo_selection  # noqa: E402
from examples.round3_design import (  # noqa: E402
    CAL_TYPES,
    OUT_DIR,
    Resampler,
    budget_shares,
    calibration_types,
    check,
    d1_reading,
    design_stat,
    lodo_within,
    mde,
    oracle_within,
)
from multifat.models.complexity import CALIBRATED_CONSTANTS, NATIVE_FITTED  # noqa: E402


def test_budget_shares_sum_to_one_and_pair_up():
    m = dict(VM=0.05, SIMPLE=0.02, LODO=0.03, OR=0.008, ORcv=0.01, REF=0.002, BATCH=0.006)
    s = budget_shares(m)
    total = s["phi_cal"] + s["phi_form"] + s["phi_sel"] + s["phi_res"] + s["phi_ref"]
    assert total == pytest.approx(1.0)
    assert s["phi_form"] < 0  # LODO worse than the simple rule
    assert s["phi_sel"] + s["phi_form"] == pytest.approx((m["SIMPLE"] - m["OR"]) / m["VM"])
    assert s["phi_sel_cv"] + s["phi_res_cv"] == pytest.approx(s["phi_sel"] + s["phi_res"])
    assert s["batch_line"] == pytest.approx(0.12)


def test_resampler_levels():
    material = np.array(["a"] * 3 + ["b"] * 2 + ["a"] * 2 + ["c"])
    klass = np.array(["IP"] * 5 + ["OP"] * 3)
    rs = Resampler(material, klass)
    rng = np.random.default_rng(1)
    idx = rs.test_level(rng)
    assert idx.size == material.size
    for m in "abc":
        assert (material[idx] == m).sum() == (material == m).sum()
    for _ in range(20):
        idx = rs.dataset_level(rng)
        # whole (class, dataset) cells are drawn, two per class here
        ip, op = idx[klass[idx] == "IP"], idx[klass[idx] == "OP"]
        assert {len(ip)} <= {4, 5, 6} and {len(op)} <= {2, 3, 4}
        for cell in (np.array([0, 1, 2]), np.array([3, 4]), np.array([5, 6]), np.array([7])):
            hits = np.isin(idx, cell).sum()
            assert hits % cell.size == 0


def test_mde_matches_large_sample_limit_and_needs_three_units():
    assert math.isnan(mde(1.0, 2))
    assert mde(1.0, 3) > mde(1.0, 6) > mde(1.0, 11)
    m = 400  # z-test limit: (1.96 + 0.8416) sd / sqrt(m)
    assert mde(1.0, m) == pytest.approx((1.959964 + 0.841621) / math.sqrt(m), rel=5e-3)


def test_design_stat_counts_life_factors_and_undefined_tests():
    a = dict(
        e=np.array([0.05, -0.05, 0.08, -0.2, np.nan]),
        k=np.array([10.0, 10.0, 10.0, 10.0, 10.0]),
    )
    s = design_stat(a, np.arange(5))
    # |k e| = 0.5, 0.5, 0.8, 2.0, inf against ln 2 = 0.69 and ln 3 = 1.10
    assert s["within_F2"] == pytest.approx(2 / 5)
    assert s["within_F3"] == pytest.approx(3 / 5)
    nc = np.array([0.0, 0.05, 0.0, 0.2, 0.0])
    assert s["SF95_load"] == pytest.approx(math.exp(np.quantile(nc, 0.95)))
    assert s["SF95_life"] == pytest.approx(math.exp(np.quantile(10 * nc, 0.95)))
    assert s["noncons_share"] == pytest.approx(2 / 5)


def test_classification_is_complete_and_consistent():
    ranking = pd.read_csv(COHORT_DIR / "ranking_all.csv")
    types = calibration_types(ranking)
    assert sorted(types["Method"]) == sorted(ranking["Method"])
    assert set(CAL_TYPES["FC"]) == set(CALIBRATED_CONSTANTS)
    assert set(CAL_TYPES["LD"]) <= set(NATIVE_FITTED)
    inputs = ranking.set_index("Method")["input_classes"].fillna("")
    for m in CAL_TYPES["FL"]:
        assert "torsional fatigue limit" in inputs[m], m
    for m in CAL_TYPES["FC"] + CAL_TYPES["FF"]:
        assert "torsional fatigue limit" not in inputs[m], m


def _cells():
    rows = []
    z = {"A": 0.1, "B": 0.0, "C": -0.5}
    for i, mat in enumerate("pqrst"):
        for meth in ("A", "B"):
            rows.append(dict(Method=meth, Material=mat, Assessment="fatigue_life", z=z[meth]))
        if i < 2:  # C scores two datasets only
            rows.append(dict(Method="C", Material=mat, Assessment="fatigue_life", z=z["C"]))
    cells = pd.DataFrame(rows)
    cells["rms"] = 0.1 + cells["z"]
    return cells


def test_lodo_within_reproduces_primary_and_drops_coverage_only_when_needed():
    cells = _cells()
    primary = lodo_selection(cells)
    full = lodo_within(cells, ["A", "B", "C"])
    assert {k: v[0] for k, v in full.items()} == primary
    assert not any(v[1] for v in full.values())
    only_c = lodo_within(cells, ["C"])
    assert only_c["p"] == ("C", True) and only_c["s"] == (None, False)
    assert oracle_within(cells, ["A", "B"])["p"] == "B"


def test_d1_reading_rule():
    ld = dict(d_LODO_T_GP=-0.01, LODO_T_GP_resolved=True)
    fx = dict(d_LODO_T_GP=0.04, LODO_T_GP_resolved=True)
    assert d1_reading(ld, fx) == "the calibration format explains the gap"
    ld = dict(d_LODO_T_GP=0.02, LODO_T_GP_resolved=False)
    assert d1_reading(ld, fx) == "inconclusive"
    ld = dict(d_LODO_T_GP=0.02, LODO_T_GP_resolved=True)
    assert d1_reading(ld, fx) == "no evidence that the format matters"


def test_committed_outputs_are_consistent():
    budget = pd.read_csv(OUT_DIR / "budget_round3_by_class.csv")
    shares = budget[["phi_cal", "phi_form", "phi_sel", "phi_res", "phi_ref"]].sum(axis=1)
    assert np.allclose(budget["sum_shares"], 1.0, atol=1e-5)
    assert np.allclose(shares, 1.0, atol=1e-3)  # shares printed to 6 digits, some above 10
    design = pd.read_csv(OUT_DIR / "d3_design_numbers.csv")
    assert (design["within_F3"] >= design["within_F2"]).all()
    assert (design["SF95_load"] >= 1.0).all()
    picks = pd.read_csv(OUT_DIR / "d1_type_picks.csv")
    assert set(picks.loc[picks["coverage_rule_dropped"], "cal_type"]) <= {"LD"}
    assert check() == []
