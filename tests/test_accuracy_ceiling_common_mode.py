"""Common-mode addendum to the accuracy ceiling (d163): statistics on synthetic data, outputs."""

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.accuracy_ceiling_common_mode import (  # noqa: E402
    centre_within,
    check,
    common_mode,
    core_statistics,
    fixed_life_panel,
    r_squared,
    top_half,
)


def _synthetic(n_tests=4000, n_methods=8, common_sd=0.10, own_sd=0.05, offsets=None, seed=3):
    rng = np.random.default_rng(seed)
    groups = np.repeat(np.arange(4), n_tests // 4)
    c = rng.normal(0.0, common_sd, n_tests)
    if offsets is not None:
        c = c + np.asarray(offsets)[groups]
    errors = c[:, None] + rng.normal(0.0, own_sd, (n_tests, n_methods))
    return errors, groups


def test_common_mode_leaves_the_target_out():
    errors = np.arange(12.0).reshape(4, 3)
    assert common_mode(errors, 0) == pytest.approx(errors[:, 1:].mean(axis=1))
    assert common_mode(errors) == pytest.approx(errors.mean(axis=1))


def test_r2_and_correlation_match_the_generating_model():
    common_sd, own_sd, m = 0.10, 0.05, 8
    errors, groups = _synthetic(common_sd=common_sd, own_sd=own_sd, n_methods=m)
    stats = core_statistics(errors, groups, best=0)
    var_c, var_e = common_sd**2, own_sd**2
    # pairwise correlation of e_i = c + eps_i
    assert stats["median_pearson_pooled"] == pytest.approx(var_c / (var_c + var_e), abs=0.02)
    # R^2 of e_0 on the mean of the other m - 1 methods
    cov = var_c
    var_mean = var_c + var_e / (m - 1)
    expected = cov**2 / ((var_c + var_e) * var_mean)
    assert stats["r2_best_pooled"] == pytest.approx(expected, abs=0.02)
    assert stats["r2_best_pc1"] == pytest.approx(expected, abs=0.02)


def test_within_material_removes_offsets():
    errors, groups = _synthetic(offsets=[-0.5, 0.0, 0.3, 0.8], common_sd=0.0, own_sd=0.05)
    stats = core_statistics(errors, groups, best=0)
    assert stats["median_pearson_pooled"] > 0.95  # offsets alone make pooled errors correlate
    assert abs(stats["median_pearson_within"]) < 0.05
    assert stats["r2_best_within"] < 0.01
    centred = centre_within(errors, groups)
    for g in np.unique(groups):
        assert np.abs(centred[groups == g].mean(axis=0)).max() < 1e-12


def test_r_squared_degenerate_and_exact():
    x = np.linspace(0, 1, 10)
    assert r_squared(2 * x + 1, x) == pytest.approx(1.0)
    assert np.isnan(r_squared(x, np.ones(10)))


def test_primary_panel_is_the_top_half_of_the_full_coverage_life_panel():
    full = fixed_life_panel()
    assert len(full) == 23 and full[0] == "MSWT"
    primary = top_half(full)
    assert len(primary) == 12 and primary[-1] == "PAPADOPOULOS"


def test_committed_outputs_match_manifest():
    assert check() == []
