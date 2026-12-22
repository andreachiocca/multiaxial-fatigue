"""Cross-validated oracle of the error budget (amendment A1): splits, selection, outputs."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.error_budget import OUT_DIR  # noqa: E402
from examples.error_budget_cv_oracle import (  # noqa: E402
    check,
    cv_levels,
    out_of_fold,
    two_fold_halves,
)


def test_halves_are_balanced_within_each_class():
    classes = np.array(["IP"] * 7 + ["OP"] * 4 + ["Tmean"] * 1)
    half = two_fold_halves(classes, np.random.default_rng(0))
    for c, n in (("IP", 7), ("OP", 4)):
        k = int(half[classes == c].sum())
        assert abs(2 * k - n) <= 1


def test_out_of_fold_uses_the_other_half_only():
    # column 1 is best on half 0, column 0 is best on half 1
    errors = np.array([[0.5, 0.0], [0.5, 0.0], [0.0, 0.5], [0.0, 0.5]])
    half = np.array([0, 0, 1, 1])
    oof, picks = out_of_fold(errors, half)
    assert picks == [1, 0]
    # each half is scored by the column chosen on the other half: in-sample 0, out of fold 0.5
    assert oof.tolist() == [0.5, 0.5, 0.5, 0.5]


def test_a_uniformly_best_method_has_no_selection_noise():
    rng = np.random.default_rng(2)
    errors = np.column_stack([rng.normal(0, 0.05, 20), rng.normal(0, 0.3, 20)])
    oof, picks = out_of_fold(errors, two_fold_halves(np.array(["IP"] * 20), rng))
    assert picks == [0, 0]
    out = cv_levels(errors[:, 1], errors[:, 1], errors[:, 0], oof**2, np.zeros(20), 0.0)
    assert out["S"] == pytest.approx(0.0)
    assert out["H"] == pytest.approx(out["H_cv"] + out["S"])


def test_secondary_ladder_sums_to_one():
    rng = np.random.default_rng(4)
    vm, lodo, orc = (rng.normal(0, s, 30) for s in (0.3, 0.2, 0.1))
    q = rng.normal(0, 0.12, 30) ** 2
    out = cv_levels(vm, lodo, orc, q, np.full(30, 0.04**2), 0.078**2)
    total = out["P"] + out["H_cv"] + out["R_cv"] + out["B"] + out["F"]
    assert total == pytest.approx(1.0)


def test_committed_outputs_reproduce_the_primary_oracle_and_match_manifest():
    mats = pd.read_csv(OUT_DIR / "cv_oracle_by_material.csv")
    assert mats["oracle_reproduced"].all()
    budget = pd.read_csv(OUT_DIR / "budget_by_class.csv").set_index("Class")
    cv = pd.read_csv(OUT_DIR / "cv_oracle_by_class.csv").set_index("Class")
    assert np.allclose(cv["H"], budget.loc[cv.index, "H"], atol=1e-5)
    assert check() == []
