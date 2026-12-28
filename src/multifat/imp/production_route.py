"""Production route of each dataset: wrought, cast, additive or welded (decision d166).

The maintainer's rule (28 December 2026): base material (wrought or cast), additively manufactured
material and welded joints (weld metal, heat-affected zone) have different properties and failure
drivers (defects, residual stresses, process parameters). They are never mixed in one calibration,
ranking, cohort or pooled statistic; each route is analysed and calibrated on its own.

One source of truth per data family:

- plain workbooks: ``Experimental_Data/production_routes.json`` (section ``workbooks``), with the
  product form, process notes (for additive material: process, post-treatment, surface state), the
  evidence and the source. It is repository metadata, not a workbook property, so it does not enter
  the dataset fingerprints;
- notched datasets: the ``production_route`` quantity of their ``summary.csv`` (decision d165,
  validated by ``multifat.imp.notched``), read by :func:`notched_route`. Until every summary
  declares it, the section ``notched`` of the JSON file is the transitional record, and
  ``tests/test_production_route.py`` requires the two to agree wherever both exist.

The value set is the one of the notched format: ``wrought``, ``cast``, ``additive``, ``welded``, and
``mixed`` for a notched dataset whose specimen types belong to several routes (each type then
carries its own route). Comparisons across materials select one route with
:func:`materials_of_route` and check a list with :func:`single_route`.
"""

from __future__ import annotations

import csv
import json
from functools import lru_cache
from pathlib import Path

from multifat.imp.schema import material_id

ROUTES = ("wrought", "cast", "additive", "welded")
BASE_ROUTES = ("wrought", "cast")
MIXED = "mixed"  # notched datasets only: specimen types of several routes (d165)
ROUTES_FILE = "production_routes.json"
_CHECKOUT_DATA = Path(__file__).resolve().parents[3] / "Experimental_Data"
DEFAULT_DATA_FOLDER = _CHECKOUT_DATA if _CHECKOUT_DATA.is_dir() else Path("Experimental_Data")


class ProductionRouteError(ValueError):
    """A dataset has no recorded production route, or a list mixes routes."""


@lru_cache(maxsize=None)
def _load(path: str) -> dict:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    for section, allowed in (("workbooks", ROUTES), ("notched", ROUTES + (MIXED,))):
        for name, entry in data.get(section, {}).items():
            if entry.get("route") not in allowed:
                raise ProductionRouteError(f"{name}: route {entry.get('route')!r} not in {allowed}")
    return data


def load_routes(data_folder: str | Path = DEFAULT_DATA_FOLDER) -> dict:
    """The routes file of ``data_folder`` (sections ``workbooks`` and ``notched``)."""
    return _load(str((Path(data_folder) / ROUTES_FILE).resolve()))


def routes_by_material(data_folder: str | Path = DEFAULT_DATA_FOLDER) -> dict[str, str]:
    """Route of each workbook, keyed by material ID (file stem without its ordering prefix)."""
    workbooks = load_routes(data_folder)["workbooks"]
    return {material_id(Path(wb).stem): e["route"] for wb, e in workbooks.items()}


def route_of(material: str, data_folder: str | Path = DEFAULT_DATA_FOLDER) -> str:
    """Route of the workbook whose material ID is ``material``."""
    routes = routes_by_material(data_folder)
    if material not in routes:
        raise ProductionRouteError(f"{material}: no production route in {ROUTES_FILE}")
    return routes[material]


def materials_of_route(
    materials, route: str, data_folder: str | Path = DEFAULT_DATA_FOLDER
) -> list[str]:
    """The entries of ``materials`` whose workbook has production route ``route``."""
    if route not in ROUTES:
        raise ProductionRouteError(f"route {route!r} not in {ROUTES}")
    return [m for m in materials if route_of(m, data_folder) == route]


def single_route(materials, data_folder: str | Path = DEFAULT_DATA_FOLDER) -> str:
    """The one route shared by ``materials``; raises when they mix routes."""
    found = {m: route_of(m, data_folder) for m in materials}
    routes = sorted(set(found.values()))
    if len(routes) != 1:
        mixed = {r: sorted(m for m, v in found.items() if v == r) for r in routes}
        raise ProductionRouteError(f"materials mix production routes: {mixed}")
    return routes[0]


def summary_route(dataset_dir: str | Path) -> str | None:
    """The ``production_route`` declared in a notched dataset's ``summary.csv``, if any."""
    path = Path(dataset_dir) / "summary.csv"
    if not path.is_file():
        return None
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    for row in csv.DictReader(lines):
        if row.get("quantity") == "production_route":
            return (row.get("value") or "").strip() or None
    return None


def notched_route(name: str, data_folder: str | Path = DEFAULT_DATA_FOLDER) -> str:
    """Route of a notched dataset: its ``summary.csv``, else the transitional JSON record."""
    declared = summary_route(Path(data_folder) / "notched" / name)
    if declared is not None:
        return declared
    entry = load_routes(data_folder).get("notched", {}).get(name)
    if entry is None:
        raise ProductionRouteError(f"{name}: no production route in summary.csv or {ROUTES_FILE}")
    return entry["route"]
