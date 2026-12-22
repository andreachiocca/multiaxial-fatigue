"""Error budget with a mean-stress rung (amendment A2): S1b control, ladder, outputs."""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.error_budget import OUT_DIR  # noqa: E402
from examples.error_budget_goodman import (  # noqa: E402
    S1B_SENSITIVITY_RMS,
    check,
    goodman_amplitude,
    goodman_levels,
)


def test_goodman_sines_corrects_only_a_tensile_axial_mean():
    su = 1000.0
    # no mean, a compressive mean, and a mean shear alone: plain von Mises amplitude
    assert goodman_amplitude(100.0, 50.0, 0.0, 0.0, su, mean="hydrostatic") == pytest.approx(
        math.sqrt(100.0**2 + 3 * 50.0**2)
    )
    assert goodman_amplitude(100.0, 0.0, -300.0, 0.0, su, mean="hydrostatic") == 100.0
    assert goodman_amplitude(0.0, 100.0, 0.0, 200.0, su, mean="hydrostatic") == pytest.approx(
        math.sqrt(3) * 100.0
    )
    # Goodman line on the axial mean
    assert goodman_amplitude(100.0, 0.0, 500.0, 0.0, su, mean="hydrostatic") == pytest.approx(200.0)
    # undefined at and beyond S_u
    assert math.isnan(goodman_amplitude(100.0, 0.0, su, 0.0, su, mean="hydrostatic"))


def test_ladders_sum_to_one_and_split_physics():
    rng = np.random.default_rng(3)
    vm, s1b, lodo, orc = (rng.normal(0, s, 40) for s in (0.3, 0.2, 0.15, 0.1))
    q = rng.normal(0, 0.12, 40) ** 2
    out = goodman_levels(vm, s1b, lodo, orc, q, np.full(40, 0.04**2), 0.078**2)
    assert out["M"] + out["P_prime"] == pytest.approx(out["P"])
    for h, r in (("H", "R"), ("H_cv", "R_cv")):
        total = out["M"] + out["P_prime"] + out[h] + out[r] + out["B"] + out["F"]
        assert total == pytest.approx(1.0)


def test_negative_shares_keep_their_sign():
    vm = np.full(5, 0.1)
    s1b = np.full(5, 0.2)  # the correction makes the control worse
    out = goodman_levels(vm, s1b, vm, vm, vm**2, np.zeros(5), 0.0)
    assert out["M"] == pytest.approx(-3.0)
    assert out["P_prime"] == pytest.approx(3.0)


def test_committed_outputs_reproduce_s1b_and_the_primary_budget():
    gm = pd.read_csv(OUT_DIR / "budget_goodman_by_class.csv").set_index("Class")
    budget = pd.read_csv(OUT_DIR / "budget_by_class.csv").set_index("Class")
    assert (gm["n_s1b_undefined"] == 0).all()
    for cls, ref in S1B_SENSITIVITY_RMS.items():
        assert float(f"{gm.at[cls, 'rms_S1b']:.6g}") == ref
    # same tests and same bootstrap draws as the primary budget
    for k in ("P", "H", "R"):
        for col in (k, f"{k}_lo", f"{k}_hi"):
            assert np.allclose(gm[col], budget.loc[gm.index, col], atol=1e-5)
    # zero-mean classes: the correction does nothing
    assert gm.loc[["IP", "OP"], "M"].abs().max() < 0.01
    assert check() == []
