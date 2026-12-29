"""Write the skeleton metadata file of a plain workbook or a notched dataset (d170).

uv run python tools/generate_metadata_skeleton.py Experimental_Data/31_New.xlsx
uv run python tools/generate_metadata_skeleton.py Experimental_Data/notched/NewSet --stdout

The skeleton holds what the repository records already say, each value with its status and
source: the sources (Summary source rows, or the doi header of the notched CSVs), the material
family (Summary ``Material class``), the production route (``production_routes.json`` or the
notched ``summary.csv``), copies of E, nu, Su and Sy as imported (overlay applied), and one
specimen type per geometry row (notched) or one ``all rows`` type (workbook). Everything else
is curated by hand from the source: the free-text process notes are printed as a to-do list, and
the tier A fields still missing are listed by the validator. An existing metadata file is never
overwritten.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from multifat.imp import metadata as md  # noqa: E402
from multifat.imp.production_route import load_routes  # noqa: E402
from multifat.imp.schema import material_id  # noqa: E402

DATA = ROOT / "Experimental_Data"
_DOI = re.compile(r"10\.\d{4,9}/[^\s,;]+")
_MPA = {"E": "E_MPa", "nu": "nu", "Su": "Tensile_strength_MPa", "Sy": "Yield_strength_MPa"}
_SUMMARY_HEADS = {
    "E": "young",
    "nu": "poisson",
    "Su": "tensile strength",
    "Sy": "yield strength",
}
_NOTCHED_MIRRORS = {
    "E": ("E", "MPa"),
    "nu": ("nu", "-"),
    "sigma_UTS": ("Su", "MPa"),
    "sigma_y": ("Sy", "MPa"),
    "G": ("G", "MPa"),
    "elongation_A": ("elongation_A", "%"),
    "K_Ic": ("K_Ic", "MPa m^0.5"),
}
_NOTES = ("process", "build_orientation", "post_treatment", "surface_state", "weld_zone")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("dataset", nargs="+", help="workbook (.xlsx) or notched dataset folder")
    parser.add_argument("--stdout", action="store_true", help="print instead of writing")
    parser.add_argument("--data-folder", default=str(DATA), help="Experimental_Data folder")
    return parser


def _source_kind(text: str) -> str:
    low = text.lower()
    if "database" in low or "zenodo" in low:
        return "database"
    if "thesis" in low:
        return "thesis"
    if "forschungsheft" in low or "report" in low:
        return "report"
    return "paper"


def _value(value, unit, status, source, note=""):
    out = {"value": value}
    if unit is not None:
        out["unit"] = unit
    out["status"] = status
    if source:
        out["source"] = source
    if note:
        out["note"] = note
    return out


def _number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def _clean(x: float):
    return int(x) if float(x).is_integer() else x


def _route_value(entry: dict, source: str) -> dict:
    evidence = entry.get("evidence", "")
    if evidence == "stated in the source":
        return _value(entry["route"], None, "published", source)
    if evidence.startswith("stated"):
        return _value(
            entry["route"], None, "published", source, f"production_routes.json: {evidence}"
        )
    return _value(entry["route"], None, "derived", source, f"production_routes.json: {evidence}")


def _summary_rows(ws) -> list[dict]:
    """Source rows of a Summary sheet: between the header (``Young's modulus``) and ``Average``."""
    header = avg = None
    for row in ws.iter_rows(min_row=1, max_row=300):
        texts = [str(c.value).lower() for c in row if c.value is not None]
        if header is None and any("young" in t for t in texts):
            header = row[0].row
        elif header is not None and any(t.strip() == "average" for t in texts):
            avg = row[0].row
            break
    if header is None or avg is None:
        return []
    from multifat.imp.schema import is_nullish

    heads = [str(c.value).strip() if c.value is not None else "" for c in ws[header]]
    out = []
    for values in ws.iter_rows(min_row=header + 1, max_row=avg - 1, values_only=True):
        if any(not is_nullish(v) for v in values):
            out.append({h: v for h, v in zip(heads, values) if h})
    return out


def workbook_skeleton(workbook: Path, data_folder: Path) -> tuple[dict, list[str]]:
    """Skeleton of a plain workbook and its to-do list."""
    from openpyxl import load_workbook

    from multifat.imp.experimental_data import load_material_workbook
    from multifat.imp.overlays import apply_overlay_to_workbook
    from multifat.imp.schema import is_nullish

    ((mid, block),) = load_material_workbook(workbook).items()
    material = block["material"]
    wb = load_workbook(workbook, data_only=True)
    apply_overlay_to_workbook(wb, workbook)
    rows = _summary_rows(wb["Summary"])
    sources, by_row = [], []
    for i, row in enumerate(rows, start=1):
        ref = str(row.get("Article DOI / Reference") or "").strip()
        authors = str(row.get("Authors") or "").strip()
        year = row.get("Article year")
        citation = " ".join(f"{authors} ({year}). {ref}".split())
        entry = {"id": f"S{i}", "kind": _source_kind(ref), "citation": citation}
        doi = _DOI.search(ref)
        if doi:
            entry["doi"] = doi.group(0).rstrip(".")
        sources.append(entry)
        values = {}
        for key, head in _SUMMARY_HEADS.items():
            cell = next((v for h, v in row.items() if head in str(h).lower()), None)
            values[key] = None if is_nullish(cell) else _number(cell)
        by_row.append(values)
    todo = []
    cond = {"id": "C1"}
    if material.get("material_class"):
        cond["material_family"] = _value(
            material["material_class"], None, "decision", "", "d147: Summary Material class"
        )
    entry = load_routes(data_folder)["workbooks"].get(workbook.name)
    if entry:
        locator = f"S1: {entry['source']}" if sources else ""
        cond["production_route"] = _route_value(entry, locator)
        todo.append(f"split the process notes by hand: {entry['process']!r}")
    else:
        todo.append("no entry in production_routes.json: add the route")
    mono = {}
    for key, block_key in _MPA.items():
        value = material.get(block_key)
        if value is None:
            todo.append(
                f"monotonic.{key}: empty in the Summary (not_reported if the source is silent)"
            )
            continue
        unit = "-" if key == "nu" else "MPa"
        rows_with = [f"S{i}" for i, v in enumerate(by_row, start=1) if v.get(key) == value]
        if rows_with:
            mono[key] = _value(_clean(value), unit, "published", rows_with[0])
        else:
            given = [f"S{i}" for i, v in enumerate(by_row, start=1) if v.get(key) is not None]
            mono[key] = _value(
                _clean(value), unit, "derived", "; ".join(given) or "S1",
                "mean of the Summary source rows (importer Average row)",
            )  # fmt: skip
    if mono:
        cond["monotonic"] = mono
    doc = {
        "schema_version": 1,
        "dataset": {"id": workbook.stem, "kind": "workbook", "material_id": mid},
        "sources": sources
        or [{"id": "S1", "kind": "repository record", "citation": workbook.name}],
        "curation": {
            "created": date.today().isoformat(),
            "basis": "skeleton from the repository records (Summary, production_routes.json); "
            "statuses of the Summary values as the supplied Summary attributes them",
            "checked_against": [],
        },
        "conditions": [cond],
        "specimen_types": [{"id": "all", "condition": "C1", "geometry_ref": "all rows"}],
        "test_conditions": {},
    }
    assert material_id(workbook.stem) == mid
    return doc, todo


def _csv_rows(path: Path) -> tuple[list[str], list[dict]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    header = [ln.lstrip("#").strip() for ln in lines if ln.startswith("#")]
    body = [ln for ln in lines if not ln.startswith("#")]
    return header, list(csv.DictReader(body))


def notched_skeleton(folder: Path) -> tuple[dict, list[str]]:
    """Skeleton of a notched dataset and its to-do list."""
    header, rows = _csv_rows(folder / "summary.csv")
    summary = {r["quantity"]: r for r in rows}
    _, geometry = _csv_rows(folder / "geometry.csv")
    doi_line = next((h for h in header if "doi:" in h), header[0] if header else folder.name)
    source = {"id": "S1", "kind": "paper", "citation": doi_line}
    doi = _DOI.search(summary.get("reference", {}).get("value", "") or doi_line)
    if doi:
        source["doi"] = doi.group(0).rstrip(".")
        if "zenodo" in source["doi"] or "17632" in source["doi"]:
            source["kind"] = "deposit"

    def loc(row: dict) -> str:
        return f"S1: {row['source']}" if row.get("source") else "S1"

    def from_row(row: dict, unit=None, value=None):
        status = row["status"]
        value = row["value"] if value is None else value
        note = ""
        if status in ("derived", "assumed", "decision"):
            note = row.get("source", "")
        if status == "assumed":
            return _value(value, unit, status, "", note)
        return _value(value, unit, status, loc(row) if status != "decision" else "", note)

    todo = []
    declared = summary.get("production_route", {}).get("value", "")
    if declared == "mixed":
        groups = []
        for g in geometry:
            key = (g.get("production_route", ""), g.get("material", ""))
            if key not in groups:
                groups.append(key)
    else:
        groups = [(declared, summary.get("material", {}).get("value", ""))]
    conditions, cond_of = [], {}
    for i, (route, name) in enumerate(groups, start=1):
        cond = {"id": f"C{i}"}
        if declared == "mixed":
            row = summary["production_route"]
            cond["designation"] = {"name": _value(name, None, "published", loc(row))}
            cond["production_route"] = _value(route, None, row["status"], loc(row))
        else:
            if "material" in summary:
                cond["designation"] = {"name": from_row(summary["material"])}
            cond["production_route"] = from_row(summary["production_route"])
        mono = {}
        for q, (key, unit) in _NOTCHED_MIRRORS.items():
            if q in summary:
                mono[key] = from_row(summary[q], unit, _clean(float(summary[q]["value"])))
        if mono:
            cond["monotonic"] = mono
        if route == "cast" and "calibration_basis" in summary:
            cond["cast"] = {"calibration_basis": from_row(summary["calibration_basis"])}
        conditions.append(cond)
        cond_of[(route, name)] = cond["id"]
    for q in _NOTES:
        if q in summary:
            todo.append(f"split summary {q} by hand: {summary[q]['value']!r}")
    specimens = []
    for g in geometry:
        key = (
            (g.get("production_route", ""), g.get("material", ""))
            if declared == "mixed"
            else groups[0]
        )
        plain = g["specimen_type"].startswith("plain") or (
            g.get("kt_axial") == "1" and not g.get("notch_radius")
        )
        st = {
            "id": g["specimen_type"],
            "condition": cond_of[key],
            "kind": _value("plain" if plain else "notched", None, g["status"], loc(g)),
        }
        specimens.append(st)
        for q in _NOTES:
            if g.get(q):
                todo.append(f"{g['specimen_type']}: split geometry {q} by hand: {g[q]!r}")
    todo.append("set material_family (d147) of every condition")
    doc = {
        "schema_version": 1,
        "dataset": {"id": folder.name, "kind": "notched", "material_id": folder.name},
        "sources": [source],
        "curation": {
            "created": date.today().isoformat(),
            "basis": "skeleton from the repository records (summary.csv, geometry.csv)",
            "checked_against": [],
        },
        "conditions": conditions,
        "specimen_types": specimens,
        "test_conditions": {},
    }
    return doc, todo


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    data_folder = Path(args.data_folder)
    status = 0
    for name in args.dataset:
        path = Path(name)
        if path.suffix == ".xlsx":
            target = md.workbook_metadata_path(path, data_folder)
            doc, todo = workbook_skeleton(path, data_folder)
        elif (path / "summary.csv").is_file():
            target = md.notched_metadata_path(path)
            doc, todo = notched_skeleton(path)
        else:
            print(f"{name}: neither a workbook nor a notched dataset folder", file=sys.stderr)
            status = 1
            continue
        text = md.dump_metadata(doc)
        if args.stdout:
            print(text)
        elif target.exists():
            print(f"{target}: exists, not overwritten", file=sys.stderr)
            status = 1
            continue
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(text, encoding="utf-8")
            print(f"wrote {target}")
        for item in todo:
            print(f"  to do: {item}")
        for problem in md.validate(doc):
            print(f"  to do: {problem}")
    return status


if __name__ == "__main__":
    raise SystemExit(main())
