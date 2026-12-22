"""Error budget of the accuracy ceiling (d163): identity, signed increments, outputs."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.error_budget import (  # noqa: E402
    OUT_DIR,
    SHARES,
    budget_levels,
    check,
    largest_shares,
    stratified_indices,
)


def test_shares_sum_to_one_and_increments_are_the_ladder():
    rng = np.random.default_rng(3)
    vm, lodo, oracle = (rng.normal(0, s, 50) for s in (0.3, 0.2, 0.1))
    floor2 = np.full(50, 0.04**2)
    out = budget_levels(vm, lodo, oracle, floor2, 0.078**2)
    assert sum(out[s] for s in SHARES) == pytest.approx(1.0)
    assert out["d_P"] == pytest.approx(np.mean(vm**2) - np.mean(lodo**2))
    assert out["d_F"] == pytest.approx(0.04**2)
    assert out["d_B"] == pytest.approx(0.078**2 - 0.04**2)


def test_negative_increments_keep_their_sign():
    # LODO worse than the control, oracle below the batch scale: signed, not clipped
    vm = np.full(4, 0.10)
    lodo = np.full(4, 0.12)
    oracle = np.full(4, 0.05)
    out = budget_levels(vm, lodo, oracle, np.full(4, 0.03**2), 0.078**2)
    assert out["P"] < 0 and out["R"] < 0
    assert out["H"] > 1
    assert sum(out[s] for s in SHARES) == pytest.approx(1.0)


def test_stratified_draw_keeps_the_tests_per_material():
    strata = np.array(["a"] * 5 + ["b"] * 3 + ["c"] * 7)
    idx = stratified_indices(strata, np.random.default_rng(0))
    assert pd.Series(strata[idx]).value_counts().to_dict() == {"a": 5, "b": 3, "c": 7}


def test_largest_share_names_two_when_intervals_overlap():
    point = dict(P=0.5, H=0.3, R=0.1, B=0.05, F=0.05)
    lo = dict(P=0.4, H=0.2, R=0.0, B=0.04, F=0.04)
    hi = dict(P=0.6, H=0.35, R=0.2, B=0.06, F=0.06)
    assert largest_shares(point, lo, hi) == "P"
    hi["H"] = 0.45
    assert largest_shares(point, lo, hi) == "P+H"


def test_class_levels_match_the_ceiling_run():
    budget = pd.read_csv(OUT_DIR / "budget_by_class.csv").set_index("Class")
    ceiling = pd.read_csv(ROOT / "examples/data/accuracy_ceiling/ceiling_by_class.csv")
    life = ceiling[ceiling["Assessment"] == "fatigue_life"].set_index(["Class", "Estimator"])
    for cls in ("Umean", "Tmean", "IP", "OP", "IPm", "OPm"):
        for est, col in (("VM", "rms_VM"), ("LODO", "rms_LODO"), ("ORACLE", "rms_OR")):
            assert budget.loc[cls, col] == pytest.approx(life.loc[(cls, est), "rms"], abs=2e-6)
    shares = budget[list(SHARES)].sum(axis=1)
    assert np.allclose(shares, 1.0, atol=1e-5)


def test_committed_outputs_match_manifest():
    assert check() == []
