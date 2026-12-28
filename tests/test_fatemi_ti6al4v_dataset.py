"""Ti6Al4V_Fatemi: wrought Ti-6Al-4V tubes of Fatemi et al. (2017), Table 1.

Source: Int J Fatigue 100 (2017) 347-366, doi:10.1016/j.ijfatigue.2017.03.044, transcribed in
Experimental_Data/sources/Fatemi2017/ti6al4v_tables1_3.csv; tools/build_fatemi_ti6al4v.py
documents the scope and builds the workbook. The paper prints lives in reversals.
"""

import collections
import sys
from pathlib import Path

import openpyxl
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from build_fatemi_ti6al4v import (  # noqa: E402
    SOURCE,
    basquin_strengths,
    build,
    check,
    read_transcription,
)

from multifat.imp.classification import classify_dataset  # noqa: E402
from multifat.imp.experimental_data import (  # noqa: E402
    extract_pure_torsion,
    extract_uniaxial_tension,
    load_material_workbook,
)
from multifat.imp.production_route import route_of  # noqa: E402

DATA = ROOT / "Experimental_Data"
WORKBOOK = DATA / "43_Ti6Al4V_Fatemi.xlsx"
PROPS, TESTS = read_transcription()


def test_committed_workbook_is_the_build(tmp_path):
    info = build(SOURCE, tmp_path)
    assert check() == []
    assert info["Ti6Al4V_Fatemi"] == dict(Sigm1=602.7, Taum1=341.7, rows=27, runouts=1)


def test_table_counts_per_condition():
    counts = collections.Counter((t["condition"], t["loading"]) for t in TESTS)
    assert counts == {
        ("wrought", "Axial"): 7,
        ("wrought", "Torsion"): 11,
        ("wrought", "IP"): 5,
        ("wrought", "90OP"): 4,
        ("AM_as_built", "Axial"): 6,
        ("AM_as_built", "Torsion"): 11,
        ("AM_as_built", "IP"): 7,
        ("AM_machined", "Axial"): 4,
        ("AM_machined", "Torsion"): 7,
        ("AM_machined", "IP"): 5,
        ("AM_machined", "90OP"): 4,
    }
    assert sum(t["runout"] for t in TESTS) == 4


def test_lives_are_reversals_halved():
    """Every printed 2N_f is even; the captions of Figs. 9 and 15 quote N_f = 2N_f / 2."""
    assert all(t["reversals"] % 2 == 0 and t["N"] == t["reversals"] / 2 for t in TESTS)
    lives = {t["N"] for t in TESTS}
    assert {310, 103581, 48469, 14392, 18334, 123398} <= lives


def test_basquin_strengths_from_table3():
    assert basquin_strengths(PROPS["wrought"]) == (602.7, 341.7)
    assert PROPS["wrought"]["nu"] == 0.29


def test_workbook_imports_as_a_life_dataset():
    data = load_material_workbook(WORKBOOK)
    block = data["Ti6Al4V_Fatemi"]
    m = block["material"]
    assert (m["E_MPa"], m["nu"], m["material_class"]) == (108200.0, 0.29, "titanium alloy")
    assert (len(block["cases"]), len(block["runouts"])) == (26, 1)
    assert len(extract_uniaxial_tension(data)["Ti6Al4V_Fatemi"]["points"]) == 6
    assert len(extract_pure_torsion(data)["Ti6Al4V_Fatemi"]["points"]) == 11
    assert classify_dataset(block, "Ti6Al4V_Fatemi")["workflow"] == "fatigue_life"
    assert route_of("Ti6Al4V_Fatemi", DATA) == "wrought"


@pytest.mark.parametrize(
    "name, sa, ta, phase, n",
    [
        ("AXIAL_1", 749.0, 0.0, None, 310),
        ("TORSION_11", 0.0, 311.0, 0.0, 747199),
        ("IP_5", 459.0, 265.0, 0.0, 271655),
        ("OP90_4", 541.0, 312.0, 90.0, 99263),
    ],
)
def test_spot_values_use_the_surface_shear_stress(name, sa, ta, phase, n):
    wb = openpyxl.load_workbook(WORKBOOK, read_only=True, data_only=True)
    rows = [tuple(r) for r in wb["Dataset"].iter_rows(values_only=True)]
    head, by = rows[0], {r[3]: r for r in rows[1:]}
    r = by[name]
    assert r[head.index("Amplitute AXIAL stress  (MPa)")] == sa
    assert r[head.index("Amplitute SHEAR stress  (MPa)")] == ta
    assert r[head.index("Number of cycles to failure")] == n
    if phase is not None:
        assert r[head.index("Phase TORSIONAL load (°)")] == phase
