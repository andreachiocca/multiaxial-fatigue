"""Al7075_T651_ZhaoJiang_{plate,bar,tube}: Zhao & Jiang (2008), Tables 2-5, one workbook per batch.

Source: Int J Fatigue 30 (2008) 834-849, doi:10.1016/j.ijfatigue.2007.07.005, transcribed in
Experimental_Data/sources/ZhaoJiang2008/al7075_t651_tables2_5.csv; tools/build_zhao_jiang_al7075.py
documents the scope and builds the workbooks. Signs were read from the text layer's control
character and checked on the page images.
"""

import collections
import sys
from pathlib import Path

import openpyxl
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))

from build_zhao_jiang_al7075 import (  # noqa: E402
    SOURCE,
    WORKBOOKS,
    build,
    check,
    material_of,
    read_transcription,
)

from multifat.imp.classification import classify_dataset  # noqa: E402
from multifat.imp.experimental_data import load_material_workbook  # noqa: E402

DATA = ROOT / "Experimental_Data"
ROWS = read_transcription()


def _rows(path, sheet):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    return [tuple(r) for r in wb[sheet].iter_rows(values_only=True)]


def test_committed_workbooks_are_the_build(tmp_path):
    info = build(SOURCE, tmp_path)
    assert check() == []
    assert info["Al7075_T651_ZhaoJiang_plate"] == dict(rows=114, runouts=5)
    assert info["Al7075_T651_ZhaoJiang_bar"] == dict(rows=17, runouts=3)
    assert info["Al7075_T651_ZhaoJiang_tube"] == dict(rows=42, runouts=6)
    assert info["not imported"] == 28


def test_table_sizes_and_batches():
    """Tables 2 (17 + 48 + 47 rows), 3a (19), 3b (11 two-step specimens), 4 (26), 5 (22)."""
    counts = collections.Counter((r["table"], r["batch"]) for r in ROWS)
    assert counts == {
        ("2", "bar25"): 17,
        ("2", "plate_0deg"): 48,
        ("2", "plate_90deg"): 47,
        ("3a", "plate_0deg"): 11,
        ("3a", "plate_90deg"): 8,
        ("3b", "plate_90deg"): 14,
        ("3b", "bar25"): 8,
        ("4", "tube38"): 26,
        ("5", "tube38"): 22,
    }


def test_left_out_rows_are_the_two_step_and_two_frequency_tests():
    left_out = [r for r in ROWS if not r["imported"]]
    assert {r["table"] for r in left_out} == {"3b", "5"}
    assert sorted(r["spec"] for r in left_out if r["table"] == "5") == sorted(
        ["Tu09", "Tu07", "Tu08", "Tu13", "Tu14", "Tu12"]
    )
    assert all(r["path"] in "ef" for r in left_out if r["table"] == "5")
    assert all(r["f_axial"] != r["f_torsion"] for r in left_out if r["table"] == "5")


def test_signs_read_on_the_page_images():
    by = {(r["spec"], r["N"]): r for r in ROWS}
    assert by[("TorS43", 25)]["sigma_m"] == -0.2
    assert by[("0-16", 2055)]["sigma_m"] == 73.0
    assert by[("0-01", 11504)]["sigma_m"] == -54.4
    assert by[("0-29", 1079668)]["sigma_m"] == -0.1
    assert by[("90-17", 1212)]["sigma_m"] == 11.5
    assert by[("90-66", 865205)]["sigma_m"] == -0.8
    assert by[("Tu23", 52986)]["sigma_m"] == -200.0
    assert by[("Tu44_2", 14489)]["sigma_m"] == 391.6
    # Table 3a: every mean compressive
    assert all(r["sigma_m"] < 0 for r in ROWS if r["table"] == "3a")


def test_retested_specimens_keep_the_authors_labels():
    names = {r[3] for r in _rows(DATA / WORKBOOKS["bar"][0], "Dataset")[1:]}
    assert {"TorS45_1", "TorS45_2", "TorS39_1", "TorS39_2", "TorS34_1", "TorS34_2"} <= names
    plate = [r[3] for r in _rows(DATA / WORKBOOKS["plate"][0], "Dataset")[1:]]
    assert plate.count("0-55_left") == 1 and plate.count("0-55_right") == 1


@pytest.mark.parametrize("batch", list(WORKBOOKS))
def test_summary_holds_table1_and_no_fatigue_limit(batch):
    block = load_material_workbook(DATA / WORKBOOKS[batch][0])[material_of(batch)]
    m = block["material"]
    assert (m["E_MPa"], m["nu"]) == (71700.0, 0.306)
    assert m["Tensile_fatigue_limit_MPa"] is None and m["Torsional_fatigue_limit_MPa"] is None
    assert m["material_class"] == "aluminium alloy"


@pytest.mark.parametrize("batch", list(WORKBOOKS))
def test_no_batch_has_a_design_set(batch):
    """The strain-controlled 'fully reversed' tests carry their measured midlife means, so at
    most one uniaxial test per batch is R = -1 within the design tolerance: ambiguous."""
    material = material_of(batch)
    block = load_material_workbook(DATA / WORKBOOKS[batch][0])[material]
    assert classify_dataset(block, material)["workflow"] == "ambiguous"


def test_tube_paths_and_phases():
    rows = _rows(DATA / WORKBOOKS["tube"][0], "Dataset")
    head, body = rows[0], rows[1:]
    phase_t = head.index("Phase TORSIONAL load (°)")
    by_name = {r[3]: r for r in body}
    assert by_name["Tu21"][phase_t] == 90.0  # path d, circular
    assert by_name["Tu19"][phase_t] == 0.0  # path c, proportional
    assert len(body) == 26 + 16
