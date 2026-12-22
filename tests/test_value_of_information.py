"""Value-of-information levels (d163, goal 4): workbook copies and committed outputs."""

import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.value_of_information import (  # noqa: E402
    build_l1,
    build_l3,
    check,
    fabest_strength,
    is_pure_torsion,
)
from multifat.cli.run import build_params  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402
from multifat.report.subsets import observation_index  # noqa: E402

DATA = ROOT / "Experimental_Data"


def _block(path):
    return next(iter(load_material_workbook(path).values()))


def _ids(block):
    return {v["Observation_id"] for v in observation_index(block).values()}


def test_l1_copy_removes_all_pure_torsion_and_sets_the_von_mises_ratio(tmp_path):
    src = DATA / "6_42CrMo4_Santus.xlsx"
    info = build_l1(src, tmp_path / "6_42CrMo4_Santus_L1.xlsx")
    orig, copy = _block(src), _block(tmp_path / "6_42CrMo4_Santus_L1.xlsx")
    cases = list(copy["cases"].values()) + list(copy["runouts"].values())
    assert not any(is_pure_torsion(c) for c in cases)
    assert _ids(copy) <= _ids(orig)  # remaining tests keep their identity
    n_torsion = sum(
        is_pure_torsion(c) for c in [*orig["cases"].values(), *orig["runouts"].values()]
    )
    assert info["removed_rows"] == n_torsion == 24
    sigm1 = orig["material"]["Tensile_fatigue_limit_MPa"]
    assert build_params(copy["material"])["Taum1"] == pytest.approx(sigm1 / math.sqrt(3))


def test_l3_copy_takes_sig0_from_the_authors_strength_of_fab111(tmp_path):
    src = DATA / "19_42CrMo4_FABEST_bar.xlsx"
    info = build_l3(src, tmp_path / "19_42CrMo4_FABEST_bar_L3.xlsx")
    copy = _block(tmp_path / "19_42CrMo4_FABEST_bar_L3.xlsx")
    assert fabest_strength("FAB111") == pytest.approx(381.909, abs=1e-3)
    assert info["Sig0"] == pytest.approx(763.818, abs=1e-3)
    assert build_params(copy["material"])["Sig0"] == pytest.approx(info["Sig0"])
    specs = [
        str(c["meta"]["specimen_id"]) for c in [*copy["cases"].values(), *copy["runouts"].values()]
    ]
    assert not any(s.startswith("FAB111") for s in specs)
    assert info["removed_rows"] == 13


def test_committed_outputs_match_manifest():
    assert check() == []
