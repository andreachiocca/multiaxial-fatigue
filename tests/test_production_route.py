"""Production route of every dataset; one route per ranking, cohort and pooled statistic (d166)."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.homepage_data import RANKING_MATERIALS, RANKING_ROUTE, route_problems  # noqa: E402
from multifat.imp.production_route import (  # noqa: E402
    ROUTES,
    ProductionRouteError,
    load_routes,
    materials_of_route,
    route_of,
    single_route,
)
from multifat.imp.schema import material_id, workbook_files  # noqa: E402

DATA = ROOT / "Experimental_Data"


def test_every_workbook_and_notched_dataset_has_a_route():
    routes = load_routes(DATA)
    assert set(routes["workbooks"]) == {p.name for p in workbook_files(DATA)}
    notched = {p.name for p in (DATA / "notched").iterdir() if p.is_dir()}
    assert set(routes["notched"]) == notched
    for section in ("workbooks", "notched"):
        for name, entry in routes[section].items():
            assert entry["route"] in ROUTES, name
            assert entry["process"] and entry["evidence"], name
    for wb, entry in routes["workbooks"].items():
        assert entry["material"] == material_id(Path(wb).stem)
        assert entry["source"], wb


def test_additive_and_cast_datasets():
    assert route_of("18Ni300_LPBF_Karolczuk", DATA) == "additive"
    assert {route_of(m, DATA) for m in ("GGG60", "GJS600")} == {"cast"}
    notched = load_routes(DATA)["notched"]
    assert notched["AM316L_WangWangSusmel2021"]["route"] == "additive"
    assert notched["Steels_Braun2022_weldlike"]["route"] == "welded"


def test_ranking_holds_one_route():
    assert RANKING_ROUTE == "wrought"
    assert single_route(RANKING_MATERIALS, DATA) == RANKING_ROUTE
    assert route_problems(RANKING_MATERIALS) == []
    assert route_problems(["18Ni300_LPBF_Karolczuk"]) != []
    assert materials_of_route(RANKING_MATERIALS, "additive", DATA) == []


def test_mixed_routes_are_refused():
    with pytest.raises(ProductionRouteError, match="mix production routes"):
        single_route(["S355_Kluger", "18Ni300_LPBF_Karolczuk"], DATA)
    with pytest.raises(ProductionRouteError, match="no production route"):
        route_of("not_a_material", DATA)


def test_routes_file_is_valid_json_with_documented_routes():
    raw = json.loads((DATA / "production_routes.json").read_text(encoding="utf-8"))
    assert set(raw["routes"]) == set(ROUTES)
