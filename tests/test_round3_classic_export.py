"""Classic-figure export of P1 (round 3): GP-rule life, equivalent amplitude, committed outputs."""

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.round3_classic_export import (  # noqa: E402
    OUT_DIR,
    check,
    gp_equivalent_amplitude,
    gp_life,
    power_law_life,
)
from examples.value_of_information import quadratic_load_error  # noqa: E402

A, B, AT, BT = 1200.0, -0.09, 800.0, -0.07


def test_gp_life_reduces_to_the_axial_and_torsion_curves():
    n = 2.0e5
    assert gp_life(A * n**B, 0.0, A, B, AT, BT) == pytest.approx(n, rel=1e-9)
    assert gp_life(0.0, AT * n**BT, A, B, AT, BT) == pytest.approx(n, rel=1e-9)
    assert power_law_life(A * n**B, A, B) == pytest.approx(n, rel=1e-12)


def test_gp_life_is_the_root_of_the_ellipse():
    sa, ta = 300.0, 200.0
    n = gp_life(sa, ta, A, B, AT, BT)
    assert quadratic_load_error(sa, ta, A * n**B, AT * n**BT) == pytest.approx(0.0, abs=1e-10)


def test_gp_equivalent_amplitude_carries_the_gp_load_error():
    sa, ta, n = 280.0, 170.0, 1.0e5
    amp = gp_equivalent_amplitude(sa, ta, n, A, B, AT, BT)
    e = quadratic_load_error(sa, ta, A * n**B, AT * n**BT)
    assert math.log(amp / (A * n**B)) == pytest.approx(e)


def test_exported_pairs_cover_the_cohort_and_vm_is_the_converted_load_error():
    p = pd.read_csv(OUT_DIR / "classic_life_pairs.csv")
    assert len(p) == 339 and p["Material"].nunique() == 11
    assert (p["kind"] == "case").all()
    ln = np.log(p["N_exp"] / p["N_pred_VM"])
    assert np.allclose(ln, p["k_fit"] * p["e_VM"], atol=1e-4)
    zero = p["Class"].isin(["IP", "OP"])
    assert (p.loc[zero, "simple_rule"] == "GP").all()
    assert (p.loc[~zero, "simple_rule"] == "GM_AX").all()


def test_committed_outputs_match_manifest():
    assert check() == []
