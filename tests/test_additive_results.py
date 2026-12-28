"""The additively manufactured dataset is evaluated on its own, never in the base ranking (d169)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from examples import build_additive_results as additive  # noqa: E402
from examples.build_load_error_ranking import build  # noqa: E402
from examples.homepage_data import RANKING_CSV, RANKING_MATERIALS, RANKING_ROUTE  # noqa: E402
from multifat.imp.production_route import routes_by_material  # noqa: E402


def _result(folder: Path, method: str, material: str, errors) -> None:
    n = len(errors)
    pd.DataFrame(
        dict(Method=[method] * (n + 1), Material=[material] * (n + 1), Flag=[0] + [1] * n,
             Error_load=[0.0, *errors])  # fmt: skip
    ).to_csv(folder / f"{method}_{material}.csv", index=False)


def test_route_filter_keeps_one_route(tmp_path):
    """The ranking code builds the additive table with its route filter, never both routes."""
    _result(tmp_path, "SWT", "18Ni300_LPBF_Karolczuk", [0.1, -0.2, 0.3])
    _result(tmp_path, "SWT", "42CrMo4_Santus", [0.05, 0.05, -0.05])
    base = build(tmp_path)
    am = build(tmp_path, route="additive")
    assert list(base["Material"]) == ["42CrMo4_Santus"]
    assert list(am["Material"]) == ["18Ni300_LPBF_Karolczuk"]
    assert am["Error_load_rms"].iloc[0] == pytest.approx(np.sqrt((0.01 + 0.04 + 0.09) / 3))


def test_additive_materials_are_additive_and_out_of_the_ranking():
    routes = routes_by_material()
    assert additive.MATERIALS and all(routes[m] == "additive" for m in additive.MATERIALS)
    assert not additive.route_problems()
    assert RANKING_ROUTE == "wrought"
    assert not set(additive.MATERIALS) & set(RANKING_MATERIALS)
    assert not set(additive.MATERIALS) & set(pd.read_csv(RANKING_CSV)["Material"])


def test_committed_additive_table_is_current_and_separate():
    table = pd.read_csv(additive.TABLE_CSV)
    assert set(table["Material"]) == set(additive.MATERIALS)
    assert (table["n"] >= 3).all() and np.isfinite(table["Error_load_rms"]).all()
    assert set(table["Assessment"]) == {"fatigue_life"}
    skipped = pd.read_csv(additive.SKIPPED_CSV)
    assert not set(skipped["Method"]) & set(table["Method"])
    assert not any(m.endswith("_ext") for m in [*table["Method"], *skipped["Method"]])
    assert additive.check() == []


def test_additive_page_is_labelled_and_linked():
    page = additive.DOC.read_text(encoding="utf-8")
    assert "**Additively manufactured, not part of the base ranking.**" in page
    assert "475 MPa" in page and "Sigm1 and Taum1 are empty" in page
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "docs/additive-results.md" in readme
