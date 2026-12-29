"""Reader of the notched-specimen datasets in ``Experimental_Data/notched/<dataset>/``.

A notched dataset is a folder of plain-text CSV files with ``#`` provenance header lines (format
in ``docs/notched-data-format.md``); it is separate from the plain-specimen workbooks, whose
importer schema (``imp/schema.py``) and dataset fingerprints it leaves untouched:

    summary.csv    quantity, value, unit, source, status        material constants
    geometry.csv   one row per specimen type, its FE case of tools/fe_notched and its Kt
    tests.csv      one row per test: nominal amplitudes and means per channel, N_f, run-out
    curves.csv     optional: published fitted curves where the per-test values are not printed

Every value row names its source (table, page, sheet or file); ``status`` tells a published value
from a derived or an assumed one, or a maintainer decision (``decision``). The optional summary
quantity ``calibration_basis`` (``plain_and_notched``, default, or ``notched_only``) tells the
evaluation which specimens may calibrate the notch methods. ``load_notched_dataset`` validates the files and raises
``NotchedDataError`` with every problem found.

Production route (maintainer, 28 December 2026, d165): base material (``wrought``, ``cast``),
additively manufactured material (``additive``) and welded material (``welded``: weld metal,
heat-affected zone, welded joint) have different properties and failure drivers (defects,
residual stresses, process parameters), so they are never mixed in a calibration or a statistic.
Every summary declares ``production_route``; a dataset holding several routes declares ``mixed``
and gives the route and the material of each specimen type in the optional geometry columns
(``MATERIAL_COLUMNS``). Additive material must state ``process``, ``build_orientation``,
``post_treatment`` and ``surface_state``; welded material ``weld_zone`` and ``process``.
Optional trailing ``tests.csv`` columns ``ci_site`` and ``sqrt_area_um`` record, per test,
the crack initiation site and the Murakami sqrt(area) of the initiating defect; ``u_stress_pct``
and ``u_log10_N`` the 1-sigma uncertainty of a digitised point (d170).
``require_one_material`` and ``require_one_route_family`` are the guards the evaluation calls before
it pools specimen types or results.

Repository choices:
    Stresses are nominal amplitudes and means in MPa on the section named by the geometry row
    (``nominal_section``), as the source defines them. ``phase_deg`` is the phase of the
    torsional channel relative to the axial one, positive when the torsion leads:
    ``tau(t) = tau_m + tau_a sin(w t + phase_deg)``. Means are written explicitly; for every
    loaded channel they must agree with ``R`` (``mean = amplitude (1 + R)/(1 - R)``). ``runout``
    is 1 for a test stopped without failure, and ``runout_basis`` says whether the source marks
    it or the flag follows a stated rule; a test whose status the source leaves open keeps
    ``runout = 0`` with a ``runout_basis`` starting with ``unclear`` and is left out of
    ``NotchedDataset.failures`` by default.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path

from multifat.imp.metadata_vocab import CI_SITES, TEST_COLUMNS_OPTIONAL

ROOT = Path(__file__).resolve().parents[3]
NOTCHED_DIR = ROOT / "Experimental_Data" / "notched"
FE_CASES = ROOT / "tools" / "fe_notched" / "cases.csv"

SUMMARY_COLUMNS = ("quantity", "value", "unit", "source", "status")
GEOMETRY_COLUMNS = (
    "specimen_type", "description", "fe_case", "fe_case_axi", "notch_radius", "opening_angle",
    "kt_axial", "kt_torsion", "kt_basis", "nominal_section", "source", "status", "note",
)  # fmt: skip
TEST_COLUMNS = (
    "test_id", "specimen_type", "load", "R", "sigma_a", "tau_a", "sigma_b_a", "sigma_m", "tau_m",
    "sigma_b_m", "phase_deg", "frequency_Hz", "N_f", "runout", "runout_basis", "source", "note",
)  # fmt: skip
CURVE_COLUMNS = (
    "specimen_type", "load", "R", "k", "amplitude_A", "N_A", "T", "n_data", "source", "note",
)  # fmt: skip
#: optional trailing geometry columns: per-series production route, material and process notes
#: (required where the summary declares ``production_route = mixed``)
MATERIAL_COLUMNS = (
    "production_route", "material", "process", "weld_zone", "build_orientation", "post_treatment",
    "surface_state",
)  # fmt: skip
STATUS = ("published", "derived", "assumed", "decision")
REQUIRED_SUMMARY = ("material", "reference", "E", "nu", "production_route")
#: production routes; never mixed in a calibration or a statistic (d165)
PRODUCTION_ROUTES = ("wrought", "cast", "additive", "welded")
#: route families of pooled statistics: one per route; wrought and cast base material are
#: calibrated and summarised apart, never in one row (maintainer, d165 and d169)
ROUTE_FAMILY = {"wrought": "wrought", "cast": "cast", "additive": "additive", "welded": "welded"}
#: process notes each route must state (summary quantity or geometry column)
REQUIRED_NOTES = {
    "additive": ("process", "build_orientation", "post_treatment", "surface_state"),
    "welded": ("weld_zone", "process"),
}
#: notes that only one route may carry
ROUTE_ONLY_NOTES = {"weld_zone": "welded", "build_orientation": "additive"}
WELD_ZONES = ("WM", "HAZ", "joint")  # weld metal, heat-affected zone, welded joint
CHANNELS = (("axial", "sigma_a", "sigma_m"), ("torsion", "tau_a", "tau_m"),
            ("bending", "sigma_b_a", "sigma_b_m"))  # fmt: skip


class NotchedDataError(ValueError):
    """A notched dataset that does not follow the format."""


class MaterialMixError(ValueError):
    """A calibration or a statistic that would pool different production routes or materials."""


@dataclass(frozen=True)
class NotchedTest:
    """One fatigue test on a notched (or plain reference) specimen."""

    test_id: str
    specimen_type: str
    R: float
    sigma_a: float
    tau_a: float
    sigma_b_a: float
    sigma_m: float
    tau_m: float
    sigma_b_m: float
    phase_deg: float
    N_f: float
    runout: bool
    load: str
    frequency_Hz: str = ""
    runout_basis: str = ""
    source: str = ""
    note: str = ""
    ci_site: str = ""  # optional column: crack initiation site (``CI_SITES``)
    sqrt_area_um: str = ""  # optional column: sqrt(area) of the initiating defect, um


@dataclass
class NotchedDataset:
    """A validated notched dataset: header lines, summary, geometry, tests and curves."""

    name: str
    path: Path
    header: dict[str, list[str]]
    summary: dict[str, dict[str, str]]
    geometry: dict[str, dict[str, str]]
    tests: list[NotchedTest]
    curves: list[dict[str, str]] = field(default_factory=list)

    def constant(self, quantity: str) -> float:
        """Return a numeric summary value."""
        return float(self.summary[quantity]["value"])

    def material_note(self, specimen_type: str, key: str) -> str:
        """Return a material quantity of one specimen type: its geometry column, else the summary."""
        value = self.geometry[specimen_type].get(key, "")
        if value:
            return value
        row = self.summary.get(key)
        return row["value"] if row else ""

    def production_route(self, specimen_type: str) -> str:
        """Return the production route (``PRODUCTION_ROUTES``) of one specimen type."""
        return self.material_note(specimen_type, "production_route")

    def material_key(self, specimen_type: str) -> tuple[str, str, str]:
        """Return ``(dataset, production_route, material)``: what one calibration may not mix."""
        return (
            self.name,
            self.production_route(specimen_type),
            self.material_note(specimen_type, "material"),
        )

    def failures(
        self, specimen_type: str | None = None, include_unclear: bool = False
    ) -> list[NotchedTest]:
        """Return the failed tests, of one specimen type if given.

        Tests whose ``runout_basis`` starts with ``unclear`` (a status the source leaves open)
        are left out unless ``include_unclear``.
        """
        return [
            t
            for t in self.tests
            if not t.runout
            and (include_unclear or not t.runout_basis.startswith("unclear"))
            and (specimen_type is None or t.specimen_type == specimen_type)
        ]


def _read(path: Path, columns: tuple[str, ...], problems: list[str], optional=()):
    header, rows = [], []
    with open(path, encoding="utf-8", newline="") as fh:
        lines = fh.read().splitlines()
    body = []
    for line in lines:
        (header if line.startswith("#") and not body else body).append(line)
    header = [h.lstrip("#").strip() for h in header]
    if not header:
        problems.append(f"{path.name}: no '#' provenance header")
    reader = csv.DictReader(body)
    names = tuple(reader.fieldnames or ())
    extra = names[len(columns) :]
    if (
        names[: len(columns)] != columns
        or any(c not in optional for c in extra)
        or len(set(extra)) != len(extra)
    ):
        allowed = f" (then optional {list(optional)})" if optional else ""
        problems.append(f"{path.name}: columns {reader.fieldnames} != {list(columns)}{allowed}")
        return header, rows
    for i, row in enumerate(reader, start=len(header) + 2):
        row["_line"] = str(i)
        rows.append(row)
    return header, rows


def _float(value: str, what: str, problems: list[str], *, empty: float | None = None) -> float:
    if value == "" and empty is not None:
        return empty
    try:
        out = float(value)
    except ValueError:
        problems.append(f"{what}: not a number ({value!r})")
        return math.nan
    if not math.isfinite(out):
        problems.append(f"{what}: not finite")
    return out


def fe_case_names(path: Path = FE_CASES) -> set[str]:
    """Return the case names of ``tools/fe_notched/cases.csv``."""
    with open(path, encoding="utf-8") as fh:
        return {r["case"] for r in csv.DictReader(line for line in fh if not line.startswith("#"))}


def load_notched_dataset(path: Path | str, *, check_fe_cases: bool = True) -> NotchedDataset:
    """Read and validate one dataset folder; raise ``NotchedDataError`` listing every problem."""
    path = Path(path)
    problems: list[str] = []
    header: dict[str, list[str]] = {}
    for name in ("summary.csv", "geometry.csv", "tests.csv"):
        if not (path / name).is_file():
            raise NotchedDataError(f"{path}: missing {name}")

    header["summary"], rows = _read(path / "summary.csv", SUMMARY_COLUMNS, problems)
    summary = {}
    for r in rows:
        if r["quantity"] in summary:
            problems.append(f"summary.csv: duplicate quantity {r['quantity']}")
        if r["status"] not in STATUS:
            problems.append(f"summary.csv line {r['_line']}: status {r['status']!r}")
        summary[r["quantity"]] = r
    for q in REQUIRED_SUMMARY:
        if q not in summary:
            problems.append(f"summary.csv: missing {q}")
    for q in ("E", "nu"):
        if q in summary:
            _float(summary[q]["value"], f"summary.csv {q}", problems)

    header["geometry"], rows = _read(
        path / "geometry.csv", GEOMETRY_COLUMNS, problems, optional=MATERIAL_COLUMNS
    )
    geometry = {}
    known = fe_case_names() if check_fe_cases else set()
    for r in rows:
        st = r["specimen_type"]
        where = f"geometry.csv line {r['_line']}"
        if not st or st in geometry:
            problems.append(f"{where}: empty or duplicate specimen_type {st!r}")
        if not r["source"]:
            problems.append(f"{where}: no source")
        if r["status"] not in STATUS:
            problems.append(f"{where}: status {r['status']!r}")
        if check_fe_cases and r["fe_case"] and r["fe_case"] not in known:
            problems.append(f"{where}: FE case {r['fe_case']!r} not in tools/fe_notched/cases.csv")
        if r["fe_case_axi"] and not r["fe_case_axi"].endswith("_AXI"):
            problems.append(
                f"{where}: axisymmetric case {r['fe_case_axi']!r} lacks the _AXI suffix"
            )
        for col in ("notch_radius", "opening_angle", "kt_axial", "kt_torsion"):
            if r[col]:
                _float(r[col], f"{where} {col}", problems)
        geometry[st] = r
    _check_material(summary, geometry, problems)

    header["tests"], rows = _read(
        path / "tests.csv", TEST_COLUMNS, problems, optional=TEST_COLUMNS_OPTIONAL
    )
    tests, ids = [], set()
    for r in rows:
        where = f"tests.csv line {r['_line']} ({r['test_id']})"
        if not r["test_id"] or r["test_id"] in ids:
            problems.append(f"{where}: empty or duplicate test_id")
        ids.add(r["test_id"])
        if r["specimen_type"] not in geometry:
            problems.append(f"{where}: specimen_type {r['specimen_type']!r} not in geometry.csv")
        if not r["source"]:
            problems.append(f"{where}: no source")
        v = {
            c: _float(r[c], f"{where} {c}", problems, empty=0.0)
            for c in ("R", "sigma_a", "tau_a", "sigma_b_a", "sigma_m", "tau_m", "sigma_b_m",
                      "phase_deg", "N_f")
        }  # fmt: skip
        if r.get("ci_site", "") and r["ci_site"] not in CI_SITES:
            problems.append(f"{where}: ci_site {r['ci_site']!r} not in {list(CI_SITES)}")
        if (
            r.get("sqrt_area_um", "")
            and not _float(r["sqrt_area_um"], f"{where} sqrt_area_um", problems) > 0
        ):
            problems.append(f"{where}: sqrt_area_um must be positive")
        for col in ("u_stress_pct", "u_log10_N"):
            if r.get(col, "") and not _float(r[col], f"{where} {col}", problems) >= 0:
                problems.append(f"{where}: {col} must not be negative")
        if r["runout"] not in ("0", "1"):
            problems.append(f"{where}: runout {r['runout']!r} is not 0 or 1")
        if r["runout"] == "1" and not r["runout_basis"]:
            problems.append(f"{where}: run-out without runout_basis")
        if not v["N_f"] > 0:
            problems.append(f"{where}: N_f must be positive")
        loaded = [name for name, amp, _ in CHANNELS if v[amp] != 0.0]
        if not loaded:
            problems.append(f"{where}: no loaded channel")
        if r["load"] != "+".join(loaded):
            problems.append(f"{where}: load {r['load']!r} != loaded channels {loaded}")
        if v["R"] >= 1:
            problems.append(f"{where}: R must be below 1")
        else:
            for name, amp, mean in CHANNELS:
                if v[amp] < 0:
                    problems.append(f"{where}: negative {amp}")
                expected = v[amp] * (1 + v["R"]) / (1 - v["R"])
                if abs(v[mean] - expected) > 1e-5 * max(1.0, abs(expected)):
                    problems.append(f"{where}: {mean} {v[mean]:g} disagrees with R ({expected:g})")
        tests.append(
            NotchedTest(
                test_id=r["test_id"], specimen_type=r["specimen_type"], runout=r["runout"] == "1",
                load=r["load"], frequency_Hz=r["frequency_Hz"], runout_basis=r["runout_basis"],
                source=r["source"], note=r["note"], ci_site=r.get("ci_site", ""),
                sqrt_area_um=r.get("sqrt_area_um", ""), **v,
            )
        )  # fmt: skip

    curves = []
    if (path / "curves.csv").is_file():
        header["curves"], rows = _read(path / "curves.csv", CURVE_COLUMNS, problems)
        for r in rows:
            where = f"curves.csv line {r['_line']}"
            if r["specimen_type"] not in geometry:
                problems.append(f"{where}: specimen_type {r['specimen_type']!r} not in geometry")
            for col in ("R", "k", "amplitude_A", "N_A"):
                _float(r[col], f"{where} {col}", problems)
            if not r["source"]:
                problems.append(f"{where}: no source")
            curves.append(r)

    if not any("doi:" in line for lines in header.values() for line in lines):
        problems.append("no header line cites a doi")
    if problems:
        raise NotchedDataError(f"{path.name}: " + "; ".join(problems))
    return NotchedDataset(path.name, path, header, summary, geometry, tests, curves)


def _check_material(summary: dict, geometry: dict, problems: list[str]) -> None:
    """Validate the production route and the process notes of every specimen type (d165)."""
    declared = summary.get("production_route", {}).get("value", "")
    if "production_route" in summary and declared not in PRODUCTION_ROUTES + ("mixed",):
        problems.append(
            f"summary.csv: production_route {declared!r} not in {list(PRODUCTION_ROUTES)} or 'mixed'"
        )
        return
    routes = set()
    for st, r in geometry.items():
        where = f"geometry.csv line {r['_line']} ({st})"
        own = r.get("production_route", "")
        if declared == "mixed":
            if own not in PRODUCTION_ROUTES:
                problems.append(
                    f"{where}: summary production_route is 'mixed': production_route {own!r} must "
                    f"be one of {list(PRODUCTION_ROUTES)}"
                )
                continue
            if not r.get("material", ""):
                problems.append(f"{where}: mixed dataset: the series names no material")
        elif own and own != declared:
            problems.append(
                f"{where}: production_route {own!r} differs from the summary ({declared!r}); "
                "declare 'mixed' in the summary"
            )
        cls = own or declared
        routes.add(cls)

        def note(key, r=r):
            if r.get(key, ""):
                return r[key]
            row = summary.get(key)
            return row["value"] if row else ""

        for key in REQUIRED_NOTES.get(cls, ()):
            if not note(key):
                problems.append(f"{where}: {cls} material without {key}")
        for key, only in ROUTE_ONLY_NOTES.items():
            if r.get(key, "") and cls != only:
                problems.append(f"{where}: {key} given for {cls} material ({only} only)")
        if cls == "welded" and note("weld_zone") and note("weld_zone") not in WELD_ZONES:
            problems.append(f"{where}: weld_zone {note('weld_zone')!r} not in {list(WELD_ZONES)}")
    if declared == "mixed" and len(routes) < 2:
        problems.append(
            f"summary.csv: production_route 'mixed' but one route only {sorted(routes)}"
        )
    for key, only in ROUTE_ONLY_NOTES.items():
        if key in summary and declared != only:
            problems.append(f"summary.csv: {key} given for {declared} material ({only} only)")


def require_one_material(ds: NotchedDataset, specimen_types, what: str) -> tuple[str, str, str]:
    """Return the one ``material_key`` of the specimen types; raise ``MaterialMixError`` otherwise.

    A calibration (and the predictions made with it) stays within one dataset, one production route
    and one material (grade, zone, batch as the dataset names it): base, additive and welded
    material are never pooled (maintainer, d165).
    """
    keys = {ds.material_key(st) for st in specimen_types}
    if len(keys) != 1:
        found = "; ".join(f"{c} {m!r}" for _, c, m in sorted(keys)) or "no specimen type"
        raise MaterialMixError(f"{what}: {ds.name} specimen types span several materials: {found}")
    return keys.pop()


def require_one_route_family(routes, what: str) -> str:
    """Return the one route family (wrought, cast, additive, welded) of the routes, else raise.

    Each production route is a family of its own and is never pooled with another: additive and
    welded material never with base material (maintainer, d165), and wrought and cast base
    material never in one statistic either (maintainer, "Righe separate", d169).
    """
    families = {ROUTE_FAMILY.get(c, f"unknown route {c!r}") for c in routes}
    if len(families) != 1:
        raise MaterialMixError(f"{what}: pools several route families {sorted(families)}")
    return families.pop()


def notched_datasets(folder: Path | str = NOTCHED_DIR) -> list[str]:
    """Return the dataset names (subfolders holding a tests.csv) of the notched folder."""
    return sorted(p.parent.name for p in Path(folder).glob("*/tests.csv"))
