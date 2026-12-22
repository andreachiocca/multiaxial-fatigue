"""Revision analyses B of the accuracy ceiling (post hoc, d163): ladders, statistics, outputs."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.revision_b import (  # noqa: E402
    OUT_DIR,
    a2_reading,
    base_shares,
    check,
    cm_stats,
    material_of,
    mean_levels,
    probe_shares,
    r2,
    rung_shares,
)


def _levels(seed=3, n=60):
    rng = np.random.default_rng(seed)
    cols = dict(
        VM=rng.normal(0, 0.3, n),
        S1a=rng.normal(0, 0.25, n),
        L2=rng.normal(0, 0.12, n),
        LODO=rng.normal(0, 0.2, n),
        PANEL_MEDIAN=rng.normal(0, 0.15, n),
        OR=rng.normal(0, 0.1, n),
    )
    sq = {k: v**2 for k, v in cols.items()}
    sq["ORcv"] = rng.normal(0, 0.11, n) ** 2
    sq["F"] = np.full(n, 0.05**2)
    sq["B"] = np.full(n, 0.078**2)
    return mean_levels(sq)


def test_ladders_sum_to_one():
    m = _levels()
    s = base_shares(m)
    for ladder in (
        ("P", "H", "R", "B", "F"),
        ("P", "H_cv", "R_cv", "B", "F"),
        ("P", "H", "R_F", "F"),
        ("P", "H_cv", "R_F_cv", "F"),
    ):
        assert sum(s[k] for k in ladder) == pytest.approx(1.0)
    assert s["R_F"] == pytest.approx(s["R"] + s["B"])
    g = rung_shares(m, "S1a")
    assert g["M"] + g["P_prime"] == pytest.approx(g["P"])
    p = probe_shares(m)
    assert p["T"] + p["C"] == pytest.approx(p["P"])
    assert p["T"] + p["G_L2"] + p["R_F"] + p["F"] == pytest.approx(1.0)


def test_rule_in_place_of_lodo_moves_only_p_and_h():
    m = _levels()
    a, b = base_shares(m, "LODO"), base_shares(m, "PANEL_MEDIAN")
    assert a["P"] + a["H"] == pytest.approx(b["P"] + b["H"])
    for k in ("R", "B", "F", "R_F"):
        assert a[k] == pytest.approx(b[k])


def test_a2_reading_rule():
    row = dict(P_prime=0.1, P_prime_lo=0.02, P_prime_hi=0.2, M=0.5, M_lo=0.3, M_hi=0.6)
    assert a2_reading(row) == "multiaxial physics beyond the correction"
    row.update(P_prime_lo=-0.02)
    assert a2_reading(row) == "physics share is a mean-stress correction"
    row.update(M_lo=-0.1)
    assert a2_reading(row) == "neither"


def test_r2_and_partial_r2_on_a_known_case():
    rng = np.random.default_rng(0)
    v = rng.normal(size=400)
    c = rng.normal(size=400)
    y = 2.0 * v + 0.1 * rng.normal(size=400)
    assert r2(y, v) == pytest.approx(np.corrcoef(y, v)[0, 1] ** 2)
    s = cm_stats(y, v, c, c)
    assert s["r2_best_on_vm"] > 0.99
    assert s["partial_r2_cm_given_vm"] < 0.02


def test_material_of_workbook_stems():
    assert material_of("8_AISI316L") == "AISI316L"
    assert material_of("21_34Cr4_Zenner1983") == "34Cr4_Zenner1983"
    assert material_of("Al7075_T6") == "Al7075_T6"


def test_committed_outputs_are_consistent():
    b1 = pd.read_csv(OUT_DIR / "b1_goodman_s1a_by_class.csv")
    s1a = b1[(b1["Rung"] == "S1a") & (b1["Set"] == "Tmean")].iloc[0]
    assert s1a["n_undefined_S1a"] == 8 and s1a["n"] == 59
    floor = pd.read_csv(OUT_DIR / "b2_floor_by_set.csv").set_index("Set")
    total = floor["P"] + floor["H"] + floor["R_F"] + floor["F"]
    assert np.allclose(total, 1.0, atol=1e-5)
    rules = pd.read_csv(OUT_DIR / "b2_rules_by_set.csv")
    assert set(rules["Rule"]) == {"LODO", "PANEL_MEDIAN", "MEDIAN_RANK", "FAMILY"}
    b5 = pd.read_csv(OUT_DIR / "b5_cross_batch_pairs.csv")
    assert len(b5) == 6 and b5["n_predictions"].sum() == 124
    flow = pd.read_csv(OUT_DIR / "b6_dataset_flow.csv")
    assert len(flow) == len(list((ROOT / "Experimental_Data").glob("*.xlsx")))
    assert check() == []
