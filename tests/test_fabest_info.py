"""FABEST information ladder (P1): reader, hierarchical grey box, statistics and outputs."""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.fabest_info import (  # noqa: E402
    GROUPS,
    LADDER,
    OUT_DIR,
    S_U,
    SOURCE,
    SOURCE_SHA256,
    _sha256,
    axial_population,
    check,
    cluster_boot,
    floor_errors,
    grey_box_predict,
    intercept_model,
    ladder_table,
    read_fabest,
    series_features,
    specimen_key,
    within_fit,
)


@pytest.fixture(scope="module")
def fb():
    if not SOURCE.is_file():
        pytest.skip("FABEST source not available")
    return read_fabest(SOURCE)


def test_specimen_keys_link_points_and_measurements():
    assert specimen_key("FAB045", "45-8") == specimen_key("FAB045", "8") == "FAB045:8"
    assert specimen_key("FAB046", "46-08") == "FAB046:8"
    assert specimen_key("FAB110", "24B") == specimen_key("FAB110", 24) == "FAB110:24"
    assert specimen_key("FAB002", "6 (crack)") == "FAB002:6"
    assert specimen_key("FAB021", "S4") == "FAB021:4"
    assert specimen_key("FAB060", "A37-02B") == "FAB060:2"


def _synthetic(seed=1, S=12, n=8, beta=0.08, b=-0.07, su=0.0, se=0.03):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=S)
    rows = []
    for s in range(S):
        lnN = rng.uniform(math.log(1e4), math.log(1e6), n)
        c = 6.5 + beta * x[s] + rng.normal(0, su) if su else 6.5 + beta * x[s]
        y = c + b * lnN + rng.normal(0, se, n)
        rows += [dict(series=f"S{s:02d}", y=yy, lnN=ll) for yy, ll in zip(y, lnN)]
    t = pd.DataFrame(rows)
    F = pd.DataFrame(dict(x=x), index=[f"S{s:02d}" for s in range(S)])
    return t, F


def test_within_fit_recovers_common_slope_and_intercepts():
    t, F = _synthetic(se=1e-9)
    wf = within_fit(t["y"].to_numpy(), t["lnN"].to_numpy(), t["series"].to_numpy())
    assert wf["b"] == pytest.approx(-0.07, abs=1e-6)
    expected = 6.5 + 0.08 * F["x"]
    np.testing.assert_allclose(wf["c"].loc[F.index], expected, atol=1e-6)


def test_intercept_model_learns_a_clear_signal_and_shrinks_with_a_tight_prior():
    t, F = _synthetic(se=0.02)
    wf = within_fit(t["y"].to_numpy(), t["lnN"].to_numpy(), t["series"].to_numpy())
    X = ((F["x"] - F["x"].mean()) / F["x"].std(ddof=0)).loc[wf["c"].index].to_numpy()[:, None]
    loose = intercept_model(wf["c"].to_numpy(), wf["n"].to_numpy(), wf["s2e"], X, tau=1.0)
    tight = intercept_model(wf["c"].to_numpy(), wf["n"].to_numpy(), wf["s2e"], X, tau=1e-4)
    slope_std = 0.08 * F["x"].std(ddof=0)
    assert loose["coef"][1] == pytest.approx(slope_std, rel=0.1)
    assert abs(tight["coef"][1]) < 0.01 * slope_std
    assert loose["su2"] >= 0.0


def test_grey_box_without_features_predicts_the_weighted_mean_intercept():
    t, F = _synthetic(su=0.05)
    train, test = t[t["series"] != "S00"], t[t["series"] == "S00"]
    pred, info = grey_box_predict(train, test, F, [])
    icpt = pred - info["wf"]["b"] * test["lnN"].to_numpy()
    assert np.ptp(icpt) < 1e-12
    c, n = info["wf"]["c"].to_numpy(), info["wf"]["n"].to_numpy()
    w = 1.0 / (info["im"]["su2"] + info["wf"]["s2e"] / n)
    assert icpt[0] == pytest.approx(np.sum(w * c) / np.sum(w))


def test_floor_is_the_leave_one_out_residual_within_a_series():
    t = pd.DataFrame(dict(series=["A"] * 3 + ["B"] * 3, lnN=[1.0, 2, 3, 1, 2, 3]))
    t["y"] = [1.0, 2.0, 4.0, 0.0, 0.0, 0.0]
    e = floor_errors(t)
    wf = within_fit(t["y"].to_numpy(), t["lnN"].to_numpy(), t["series"].to_numpy())
    u = t["y"].to_numpy() - wf["b"] * t["lnN"].to_numpy()
    assert e[0] == pytest.approx(u[0] - (u[1] + u[2]) / 2)


def test_cluster_bootstrap_and_ladder_table():
    rng = np.random.default_rng(0)
    clusters = np.repeat(np.arange(10), 5)
    cols = {name: rng.normal(0, 0.1, 50) for name, _ in LADDER}
    cols["L5"] = cols["L0"] * 0.5  # a clear gain
    cols["FLOOR"] = rng.normal(0, 0.02, 50)
    err = pd.DataFrame(cols)
    boot = cluster_boot(err, clusters)
    assert all(v.shape == (2000,) for v in boot.values())
    tab = ladder_table(err, clusters).set_index("model")
    assert tab.at["L5", "d_L0"] < 0 and bool(tab.at["L5", "L5_vs_L0_helps"])
    assert tab.at["L0", "between_explained"] == 0.0
    assert tab.at["FLOOR", "between_explained"] == pytest.approx(1.0)


def test_reader_counts_and_part_b_population(fb):
    assert _sha256(SOURCE) == SOURCE_SHA256
    assert len(fb.tests) == 662 and int(fb.tests["failure"].sum()) == 567
    assert fb.tests["series"].nunique() == 60
    avg = fb.tensile[fb.tensile["specimen"] == "averaged"]
    assert float(avg["Rm"].iloc[0]) == pytest.approx(S_U)
    t = axial_population(fb)
    assert len(t) == 340 and t["series"].nunique() == 38
    assert not t["comment"].str.contains("thread|mistake|xcluded", case=False).any()
    # Goodman amplitude: no correction for a compressive mean
    comp = t[t["mean1"] < 0]
    np.testing.assert_allclose(comp["sigma_ar"], comp["amp1"])
    F = series_features(fb, t)
    assert set(F.columns) >= {c for g in GROUPS.values() for c in g}
    assert F.at["FAB060", "Ra_source"] == "FAB047" and F.at["FAB070", "RS_source"] == "FAB045"


def test_committed_outputs_are_intact():
    if not (OUT_DIR / "manifest.json").is_file():
        pytest.skip("no committed run")
    assert check() == []
