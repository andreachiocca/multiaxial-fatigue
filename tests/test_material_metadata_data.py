"""The metadata files of the datasets (d170): coverage, validity, agreement with today's records.

During the transition the route records (``production_routes.json`` and the notched
``summary.csv`` / ``geometry.csv``) stay the source; these tests require the metadata files to
agree with them, and the copies of the numeric inputs (E, nu, Su, Sy, material family) to equal
the imported values. Metadata never enters the imported block, so no fingerprint changes.
"""

import csv
import json
import shutil
from functools import lru_cache
from pathlib import Path

import pytest

from multifat.imp import metadata as md
from multifat.imp.experimental_data import load_material_workbook
from multifat.imp.notched import load_notched_dataset, notched_datasets
from multifat.imp.production_route import load_routes
from multifat.imp.schema import material_id, workbook_files
from multifat.report.subsets import dataset_fingerprint

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "Experimental_Data"
NOTCHED = DATA / "notched"
BASELINE = json.loads((ROOT / "tests/data/metadata_tier_a_baseline.json").read_text("utf-8"))
COMPLETENESS = json.loads((ROOT / "tests/data/metadata_completeness.json").read_text("utf-8"))
WORKBOOKS = [p.stem for p in workbook_files(DATA)]
NOTCHED_SETS = notched_datasets(NOTCHED)
MIRRORS = {"E": "E_MPa", "nu": "nu", "Su": "Tensile_strength_MPa", "Sy": "Yield_strength_MPa"}
NOTCHED_MIRRORS = {"E": "E", "nu": "nu", "sigma_UTS": "Su", "sigma_y": "Sy", "G": "G"}


def _path(name: str) -> Path:
    if name in WORKBOOKS:
        return md.workbook_metadata_path(DATA / f"{name}.xlsx")
    return md.notched_metadata_path(NOTCHED / name)


@lru_cache(maxsize=None)
def _doc(name: str) -> dict:
    return md.load_metadata(_path(name))


@lru_cache(maxsize=None)
def _block(stem: str) -> dict:
    ((_, block),) = load_material_workbook(DATA / f"{stem}.xlsx").items()
    return block


def _summary(name: str) -> dict:
    lines = (NOTCHED / name / "summary.csv").read_text("utf-8").splitlines()
    return {r["quantity"]: r for r in csv.DictReader(ln for ln in lines if not ln.startswith("#"))}


def test_one_metadata_file_per_dataset_and_no_orphan():
    files = {p.name for p in (DATA / md.METADATA_DIR).glob("*.json")}
    assert files == {f"{stem}{md.WORKBOOK_SUFFIX}" for stem in WORKBOOKS}
    for name in NOTCHED_SETS:
        assert md.notched_metadata_path(NOTCHED / name).is_file(), name
    assert set(BASELINE["datasets"]) <= set(WORKBOOKS) | set(NOTCHED_SETS)
    assert set(COMPLETENESS["datasets"]) <= set(WORKBOOKS) | set(NOTCHED_SETS)


@pytest.mark.parametrize("name", WORKBOOKS + NOTCHED_SETS)
def test_file_validates_and_identifies_its_dataset(name):
    doc = _doc(name)
    allowed = BASELINE["datasets"].get(name, [])
    assert md.validate(doc, allow_missing=allowed) == []
    assert doc["dataset"]["id"] == name
    if name in WORKBOOKS:
        assert doc["dataset"]["kind"] == "workbook"
        assert doc["dataset"]["material_id"] == material_id(name)
    else:
        assert doc["dataset"]["kind"] == "notched"
    assert md.dump_metadata(doc) == _path(name).read_text("utf-8"), "canonical layout"


@pytest.mark.parametrize("name", WORKBOOKS + NOTCHED_SETS)
def test_tier_a_baseline_only_shrinks_and_completeness_only_grows(name):
    doc = _doc(name)
    missing = set(md.missing_tier_a(doc))
    stale = set(BASELINE["datasets"].get(name, [])) - missing
    assert not stale, f"filled: remove from tests/data/metadata_tier_a_baseline.json: {stale}"
    addressed, _ = md.completeness(doc)
    assert addressed >= COMPLETENESS["datasets"].get(name, 0)


@pytest.mark.parametrize("stem", WORKBOOKS)
def test_workbook_route_agrees_with_production_routes(stem):
    entry = load_routes(DATA)["workbooks"][f"{stem}.xlsx"]
    (cond,) = _doc(stem)["conditions"]
    route = cond["production_route"]
    assert route["value"] == entry["route"]
    stated = entry["evidence"].startswith("stated")
    assert route["status"] == ("published" if stated else "derived"), entry["evidence"]


@pytest.mark.parametrize("stem", WORKBOOKS)
def test_workbook_copies_equal_the_imported_values(stem):
    material = _block(stem)["material"]
    (cond,) = _doc(stem)["conditions"]
    mono = cond.get("monotonic", {})
    for key, block_key in MIRRORS.items():
        imported = material.get(block_key)
        copy = md.value_of(mono.get(key))
        if imported is None:
            assert copy in (None, "not_reported"), key
        else:
            assert copy == pytest.approx(imported, rel=1e-12), key
    assert md.value_of(cond.get("material_family")) == material.get("material_class")


@pytest.mark.parametrize("name", NOTCHED_SETS)
def test_notched_routes_and_copies_agree_with_summary_and_geometry(name):
    doc = _doc(name)
    summary = _summary(name)
    ds = load_notched_dataset(NOTCHED / name, check_fe_cases=False)
    conds = {c["id"]: c for c in doc["conditions"]}
    types = {st["id"]: st for st in doc["specimen_types"]}
    assert set(types) == set(ds.geometry)
    routes = {md.condition_route(c) for c in conds.values()}
    declared = summary["production_route"]["value"]
    if declared == "mixed":
        assert len(routes) >= 2
        # the conditions partition the specimen types as the geometry columns do
        by_meta, by_geometry = {}, {}
        for st, row in ds.geometry.items():
            by_meta.setdefault(types[st]["condition"], set()).add(st)
            by_geometry.setdefault((row["production_route"], row["material"]), set()).add(st)
            assert md.condition_route(conds[types[st]["condition"]]) == row["production_route"]
        assert sorted(map(sorted, by_meta.values())) == sorted(map(sorted, by_geometry.values()))
    else:
        assert routes == {declared}
    for cond in conds.values():
        mono = cond.get("monotonic", {})
        for quantity, key in NOTCHED_MIRRORS.items():
            if quantity in summary:
                row = summary[quantity]
                assert md.value_of(mono[key]) == pytest.approx(float(row["value"]))
                assert mono[key]["status"] == row["status"], (quantity, key)
        # The schema (d170) holds the calibration basis in the cast block only; a wrought dataset
        # calibrated on notched specimens for lack of plain data (En8, d174) keeps it in
        # summary.csv until the schema gains a route-independent field.
        if "calibration_basis" in summary and md.condition_route(cond) == "cast":
            basis = cond["cast"]["calibration_basis"]
            assert md.value_of(basis) == summary["calibration_basis"]["value"]


def test_metadata_never_enters_the_imported_block(tmp_path):
    """Loading a workbook without its metadata folder gives the recorded fingerprint."""
    manifest = json.loads((DATA / "MANIFEST.json").read_text("utf-8"))
    stem = "30_18Ni300_LPBF_Karolczuk"
    copy = tmp_path / f"{stem}.xlsx"
    shutil.copy(DATA / f"{stem}.xlsx", copy)
    ((_, block),) = load_material_workbook(copy).items()
    assert dataset_fingerprint(block) == manifest[f"{stem}.xlsx"]["dataset_fingerprint"]
    names = set().union(*(md.vocab.SECTIONS[s].fields for s in ("conditions",)))
    leaked = {k for k in block["material"] if k in names and k not in ("E", "nu")}
    assert not leaked


def test_generated_schema_is_current():
    text = (ROOT / "docs/schemas/material-metadata-v1.schema.json").read_text("utf-8")
    assert json.loads(text) == md.json_schema()


def test_digitised_datasets_are_never_used_in_paper_reproductions():
    """d170: data read off figures may be evaluated, but never reproduce a paper's numbers."""
    import re

    digitised = md.digitised_datasets(DATA)
    assert "27_AISI316L_Braun" in digitised
    names = set(digitised) | {material_id(n) for n in digitised}
    files = sorted((ROOT / "tests/methods").glob("*.py"))
    files += sorted((ROOT / "tests/data/papers").glob("*"))
    for path in files:
        text = path.read_text("utf-8", errors="replace")
        for name in names:
            assert not re.search(rf"\b{re.escape(name)}\b", text), (path.name, name)


@pytest.mark.parametrize("name", NOTCHED_SETS)
def test_point_uncertainties_only_in_digitised_datasets(name):
    ds = load_notched_dataset(NOTCHED / name, check_fe_cases=False)
    header = (NOTCHED / name / "tests.csv").read_text("utf-8")
    if "u_stress_pct" in header or "u_log10_N" in header:
        assert md.is_digitised(_doc(name)), "per-point uncertainties need test_data.basis digitised"
    assert ds.tests is not None
