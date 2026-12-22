"""Accuracy-ceiling benchmark (d163, goal 3): controls, leave-one-out floor, classes, outputs."""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.accuracy_ceiling import (  # noqa: E402
    axial_fit,
    check,
    equivalent_amplitudes,
    in_sample_residuals,
    loading_class,
    lodo_selection,
    loo_residuals,
)


def _comp(sa=0.0, ta=0.0, sm=0.0, tm=0.0, phase=0.0, radial=0.0):
    return dict(sigma_a=sa, tau_a=ta, sigma_m=sm, tau_m=tm, phase=phase, radial=radial)


def test_loading_classes():
    assert loading_class(None) == "polygon"
    assert loading_class(_comp(sa=300)) == "U"
    assert loading_class(_comp(sa=300, sm=100)) == "Umean"
    assert loading_class(_comp(ta=200)) == "T"
    assert loading_class(_comp(ta=200, sm=150)) == "Tmean"
    assert loading_class(_comp(sa=300, ta=150)) == "IP"
    assert loading_class(_comp(sa=300, ta=150, phase=90)) == "OP"
    assert loading_class(_comp(sa=300, ta=150, phase=90, tm=50)) == "OPm"
    assert loading_class(_comp(sa=300, radial=40)) == "other"


def test_equivalent_amplitudes_closed_forms():
    vm, tr = equivalent_amplitudes(_comp(ta=100))
    assert vm == pytest.approx(100 * math.sqrt(3)) and tr == pytest.approx(200)
    vm, tr = equivalent_amplitudes(_comp(sa=250))
    assert vm == tr == pytest.approx(250)


def test_floor_on_an_exact_power_law_is_zero_and_loo_exceeds_in_sample():
    N = np.logspace(4, 6.5, 8)
    exact = 900 * N**-0.1
    A, b = axial_fit(N, exact)
    assert (A, b) == pytest.approx((900, -0.1), rel=1e-9)
    assert np.abs(loo_residuals(N, exact)).max() < 1e-9
    noisy = exact * np.exp(np.random.default_rng(1).normal(0, 0.04, N.size))
    rms = lambda x: math.sqrt(np.mean(np.square(x)))  # noqa: E731
    assert rms(loo_residuals(N, noisy)) > rms(in_sample_residuals(N, noisy))


def test_lodo_never_sees_the_held_out_material():
    # method "B" is best on M1 only; "A" is best elsewhere -> LODO picks A for M1
    rows = []
    for mat, za, zb in (("M1", 0.2, -0.9), ("M2", -0.3, 0.3), ("M3", -0.2, 0.4)):
        rows += [
            dict(Assessment="fatigue_life", Material=mat, Method="A", z=za),
            dict(Assessment="fatigue_life", Material=mat, Method="B", z=zb),
        ]
    pick = lodo_selection(pd.DataFrame(rows))
    assert pick["M1"] == "A"


def test_committed_outputs_match_manifest():
    assert check() == []
