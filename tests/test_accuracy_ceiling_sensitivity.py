"""Post hoc sensitivity analyses of the accuracy ceiling (d163): controls, selection, outputs."""

import math
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.accuracy_ceiling import lodo_selection  # noqa: E402
from examples.accuracy_ceiling_sensitivity import (  # noqa: E402
    check,
    family_selection,
    goodman_amplitude,
    lodo_variant,
    median_rank_selection,
)


def test_goodman_closed_forms():
    su = 1000.0
    # no mean: von Mises amplitude
    assert goodman_amplitude(300, 100, 0, 0, su) == pytest.approx(math.sqrt(300**2 + 3e4))
    # axial mean 200: amplitude / 0.8, both mean measures
    for mean in ("von_mises", "hydrostatic"):
        assert goodman_amplitude(300, 0, 200, 0, su, mean=mean) == pytest.approx(375.0)
    # mean shear 100: von Mises mean sqrt(3) * 100; hydrostatic mean 0
    assert goodman_amplitude(0, 150, 0, 100, su) == pytest.approx(
        150 * math.sqrt(3) / (1 - 100 * math.sqrt(3) / su)
    )
    assert goodman_amplitude(0, 150, 0, 100, su, mean="hydrostatic") == pytest.approx(
        150 * math.sqrt(3)
    )
    # compressive mean: no benefit; mean at Su: undefined
    assert goodman_amplitude(300, 0, -200, 0, su) == pytest.approx(300.0)
    assert math.isnan(goodman_amplitude(300, 0, 1000, 0, su))


def _cells():
    rows = []
    z = {"M1": (0.2, -0.9, 0.0), "M2": (-0.3, 0.3, 0.1), "M3": (-0.2, 0.4, 0.2)}
    rms = {"M1": (0.2, 0.1, 0.15), "M2": (0.1, 0.3, 0.2), "M3": (0.1, 0.4, 0.3)}
    for mat in z:
        for j, m in enumerate("ABC"):
            rows.append(
                dict(
                    Assessment="fatigue_life", Material=mat, Method=m, z=z[mat][j], rms=rms[mat][j]
                )
            )
    return pd.DataFrame(rows)


def test_lodo_variant_without_changes_is_the_primary_rule():
    cells = _cells()
    assert lodo_variant(cells) == lodo_selection(cells)


def test_leakage_variants():
    cells = _cells()
    # dropping the (A, M2) and (A, M3) evidence leaves C best for M1
    dropped = lodo_variant(cells, drop_cells=frozenset({("A", "M2"), ("A", "M3")}))
    assert dropped["M1"] == "C"
    # A cannot be scored on M2: next best elsewhere
    assert lodo_variant(cells, exclude=frozenset({("A", "M2")}))["M2"] != "A"


def test_median_rank_and_family():
    cells = _cells()
    assert median_rank_selection(cells)["M1"] == "A"
    fam = family_selection(cells, {"A": "X", "B": "Y", "C": "X"})
    assert fam["M1"] == ("X", ["A", "C"])


def test_committed_outputs_match_manifest():
    assert check() == []
