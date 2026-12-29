"""Material and specimen metadata files: loading, validation, completeness and pooling keys (d170).

One JSON file per dataset (``docs/material-metadata.md``):

- plain workbook ``Experimental_Data/<stem>.xlsx``: ``Experimental_Data/metadata/<stem>.metadata.json``;
- notched dataset ``Experimental_Data/notched/<name>/``: ``metadata.json`` beside its CSV files.

The fields, vocabularies, units and tiers are defined once in ``multifat.imp.metadata_vocab``.
:func:`validate` returns every problem of a document (types, vocabularies, canonical units,
status rules, source references, condition references, missing tier A fields); :func:`check`
raises ``MetadataError`` listing them. :func:`completeness` counts the tier B fields addressed.
:func:`calibration_key` and :func:`ranking_stratum` derive the pooling keys of the design (L3 and
L2) from a condition, so that no guard has to read free text.

Metadata describes a dataset; it never feeds a number. The importer and the models do not read
these files, they are not merged into ``block["material"]`` and they do not enter a dataset
fingerprint. The numeric model inputs (E, nu, Su, Sy, the material class) stay in the workbook or
the notched ``summary.csv``; ``monotonic`` and ``material_family`` hold a copy that the tests
compare with the imported values.

Repository choices:
    Required means addressed: a tier A field holds a value or ``status: not_reported`` (the
    source was read and is silent); an absent field is "not yet extracted". A group or a list may
    be replaced as a whole by a ``not_reported`` value object. Tier A gaps of the files written
    at the migration are frozen in ``tests/data/metadata_tier_a_baseline.json``, which may only
    shrink; a dataset added afterwards has no such allowance.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

from multifat.imp import metadata_vocab as vocab
from multifat.imp.metadata_vocab import Group, Leaf, ListOf, MapOf

METADATA_DIR = "metadata"
WORKBOOK_SUFFIX = ".metadata.json"
NOTCHED_FILE = "metadata.json"
_CHECKOUT_DATA = Path(__file__).resolve().parents[3] / "Experimental_Data"
DEFAULT_DATA_FOLDER = _CHECKOUT_DATA if _CHECKOUT_DATA.is_dir() else Path("Experimental_Data")

TOP_KEYS = (
    "schema_version", "dataset", "sources", "curation", "batch", "conditions", "specimen_types",
    "test_conditions", "test_data", "open_questions",
)  # fmt: skip
VALUE_KEYS = ("value", "unit", "status", "source", "note", "min", "max", "sd", "n")
_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.+-]*$")
_SOURCE_PART = re.compile(r"^(S\d+)(?::\s*(.*))?$")
_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_DECISION = re.compile(r"\bd\d{3}\b|maintainer")
_ELEMENT = re.compile(r"^[A-Z][a-z]?$")


class MetadataError(ValueError):
    """A metadata file that does not follow the schema."""


# ----------------------------------------------------------------------------- files


def workbook_metadata_path(workbook: str | Path, data_folder: str | Path | None = None) -> Path:
    """Metadata file of a plain workbook (``metadata/<stem>.metadata.json`` beside it)."""
    workbook = Path(workbook)
    folder = Path(data_folder) if data_folder is not None else workbook.parent
    return folder / METADATA_DIR / f"{workbook.stem}{WORKBOOK_SUFFIX}"


def notched_metadata_path(dataset_dir: str | Path) -> Path:
    """Metadata file of a notched dataset folder."""
    return Path(dataset_dir) / NOTCHED_FILE


def load_metadata(path: str | Path) -> dict:
    """Read one metadata file; raise ``MetadataError`` when it is not a JSON object."""
    path = Path(path)
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise MetadataError(f"{path}: {exc}") from exc
    if not isinstance(doc, dict):
        raise MetadataError(f"{path}: not a JSON object")
    return doc


def dump_metadata(doc: dict) -> str:
    """The canonical text of a metadata document (two-space indent, UTF-8, final newline)."""
    return json.dumps(doc, indent=2, ensure_ascii=False) + "\n"


# ----------------------------------------------------------------------------- helpers


def is_value_object(data) -> bool:
    """True for a value object (a dict with a ``status``)."""
    return isinstance(data, dict) and "status" in data


def value_of(data):
    """The value of a value object; ``not_reported`` for an addressed gap; None when absent."""
    if not is_value_object(data):
        return None
    if data["status"] == "not_reported":
        return "not_reported"
    return data.get("value")


def _get(data, *keys):
    for key in keys:
        if not isinstance(data, dict):
            return None
        data = data.get(key)
    return data


def _is_number(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def condition_route(condition: dict) -> str | None:
    """Production route of a condition (None when absent or not reported)."""
    route = value_of(condition.get("production_route"))
    return route if route in vocab.PRODUCTION_ROUTES else None


def _am_surfaces(condition: dict) -> dict:
    return {
        side: value_of(_get(condition, "additive", "surface_condition", side))
        for side in ("outer", "inner")
    }


def _hollow(specimen: dict) -> bool:
    return value_of(specimen.get("geometry")) in vocab.HOLLOW_GEOMETRIES


# ----------------------------------------------------------------------------- context rules


class _Context:
    """What the ``when`` and ``tier_a_if`` predicates of one walk need to know."""

    def __init__(
        self, condition: dict | None, hollow: bool, side: str = "", digitised: bool = False
    ):
        self.condition = condition or {}
        self.route = condition_route(self.condition)
        self.hollow = hollow
        self.side = side
        self.digitised = digitised

    def with_side(self, side: str) -> "_Context":
        return _Context(self.condition, self.hollow, side, self.digitised)

    def when(self, rule: str) -> bool:
        if not rule:
            return True
        if rule.startswith("route:"):
            return self.route == rule.split(":", 1)[1]
        if rule == "hollow":
            return self.hollow
        if rule == "digitised":
            return self.digitised
        raise KeyError(f"unknown applicability rule {rule!r}")

    def tier_a(self, rule: str, parent) -> bool:
        if not rule:
            return False
        surfaces = _am_surfaces(self.condition)
        as_built = vocab.AS_BUILT_SURFACES
        if rule == "wrought":
            return self.route == "wrought"
        if rule == "additive_or_cast":
            return self.route in ("additive", "cast")
        if rule == "am_as_built":
            return self.route == "additive" and surfaces.get(self.side or "outer") in as_built
        if rule == "am_finished":
            given = [s for s in surfaces.values() if s and s != "not_reported"]
            return self.route == "additive" and any(s not in as_built for s in given)
        if rule == "defects_given":
            keys = ("relative_density", "porosity", "sqrt_area_max")
            return any(value_of(_get(parent, k)) not in (None, "not_reported") for k in keys)
        if rule == "welded_or_am_as_built":
            return self.route == "welded" or (
                self.route == "additive" and surfaces.get("outer") in as_built
            )
        raise KeyError(f"unknown tier rule {rule!r}")


def _effective_tier(node, ctx: _Context, parent) -> str:
    if ctx.tier_a(getattr(node, "tier_a_if", ""), parent):
        return "A"
    return node.tier


# ----------------------------------------------------------------------------- value objects


class _Checker:
    """Collects the problems of one document."""

    def __init__(self, source_ids: set[str]):
        self.source_ids = source_ids
        self.problems: list[str] = []

    def add(self, path: str, text: str) -> None:
        self.problems.append(f"{path}: {text}")

    def source(self, path: str, text) -> None:
        if not isinstance(text, str) or not text.strip():
            self.add(path, "source must be a non-empty string 'S<n>: <locator>'")
            return
        parts = [p.strip() for p in text.split(";")]
        for i, part in enumerate(parts):
            m = _SOURCE_PART.match(part)
            if m is None:
                if i == 0:
                    self.add(path, f"source {text!r} does not start with a source id 'S<n>'")
                continue  # a locator continued after a semicolon
            if m.group(1) not in self.source_ids:
                self.add(path, f"source id {m.group(1)!r} is not in sources")

    def status(self, path: str, data: dict) -> str | None:
        status = data.get("status")
        if status not in vocab.STATUS:
            self.add(path, f"status {status!r} not in {list(vocab.STATUS)}")
            return None
        has_value = any(k in data for k in ("value", "min", "max"))
        if "source" in data:
            self.source(path, data["source"])
        note = data.get("note", "")
        if note is not None and not isinstance(note, str):
            self.add(path, "note must be a string")
            note = ""
        if status == "not_reported":
            if has_value and data.get("value") is not None:
                self.add(path, "a not_reported value carries no value")
            if "source" not in data:
                self.add(path, "not_reported needs the source that was checked")
        elif status in ("published", "derived", "digitised") and "source" not in data:
            self.add(path, f"a {status} value needs a source")
        if status == "derived" and not note:
            self.add(path, "a derived value needs the formula or the reasoning in note")
        if status == "assumed" and not note:
            self.add(path, "an assumed value needs the reason in note")
        if status == "decision" and not _DECISION.search(note or ""):
            self.add(path, "a decision value needs its decision id (dNNN) in note")
        return status

    def leaf(self, path: str, node: Leaf, data) -> None:
        if not is_value_object(data):
            self.add(path, "expected a value object with a status")
            return
        extras = {name: (kind, arg) for name, kind, arg in node.extras}
        for key in data:
            if key not in VALUE_KEYS and key not in extras:
                self.add(path, f"unknown key {key!r}")
        status = self.status(path, data)
        if status is None or status == "not_reported":
            return
        if node.kind != "number":
            for key in ("min", "max", "sd", "n"):
                if key in data:
                    self.add(path, f"{key} is only for numbers")
            if "value" not in data:
                self.add(path, "no value")
        value = data.get("value")
        if node.kind == "number":
            self._number(path, node, data)
        elif node.kind == "integer":
            if not isinstance(value, int) or isinstance(value, bool):
                self.add(path, f"value {value!r} is not an integer")
        elif node.kind == "enum":
            if value not in node.vocab:
                self.add(path, f"value {value!r} not in {list(node.vocab)}")
        elif node.kind == "text":
            if not isinstance(value, str) or not value.strip():
                self.add(path, "value must be a non-empty string")
        elif node.kind == "text_list":
            if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
                self.add(path, "value must be a list of strings")
        elif node.kind == "bool":
            if not isinstance(value, bool):
                self.add(path, f"value {value!r} is not true or false")
        if node.kind != "number" and "unit" in data:
            self.add(path, f"unit given for a {node.kind} field")
        for name, (kind, arg) in extras.items():
            if name in data:
                self._extra(f"{path}.{name}", kind, arg, data[name])
        for name in node.required_extras:
            if name not in data:
                self.add(path, f"{name} is required with a value")

    def _number(self, path: str, node: Leaf, data: dict) -> None:
        value = data.get("value")
        lo, hi = data.get("min"), data.get("max")
        token = isinstance(value, str) and value in node.tokens
        if value is None and lo is None and hi is None:
            self.add(path, "no value (or min and max)")
        if value is not None and not token and not _is_number(value):
            self.add(path, f"value {value!r} is not a finite number")
        for key in ("min", "max", "sd"):
            if key in data and not _is_number(data[key]):
                self.add(path, f"{key} {data[key]!r} is not a finite number")
        if "n" in data and data["n"] is not None and not isinstance(data["n"], int):
            self.add(path, "n must be an integer or null")
        if _is_number(lo) and _is_number(hi) and lo > hi:
            self.add(path, f"min {lo} exceeds max {hi}")
        if _is_number(value) and _is_number(lo) and value < lo:
            self.add(path, f"value {value} below min {lo}")
        if _is_number(value) and _is_number(hi) and value > hi:
            self.add(path, f"value {value} above max {hi}")
        numeric = _is_number(value) or _is_number(lo) or _is_number(hi)
        if node.unit is None:
            if "unit" in data:
                self.add(path, "this field takes no unit")
        elif numeric and data.get("unit") != node.unit:
            self.add(path, f"unit {data.get('unit')!r} is not the canonical {node.unit!r}")
        if node.unit == "%":
            for x in (value, lo, hi):
                if _is_number(x) and not 0 <= x <= 100:
                    self.add(path, f"percentage {x} outside 0-100")

    def _extra(self, path: str, kind: str, arg, value) -> None:
        if kind == "number" and not _is_number(value):
            self.add(path, f"{value!r} is not a finite number ({arg})")
        elif kind == "integer" and (not isinstance(value, int) or isinstance(value, bool)):
            self.add(path, f"{value!r} is not an integer")
        elif kind == "enum" and value not in arg:
            self.add(path, f"{value!r} not in {list(arg)}")
        elif kind == "text" and (not isinstance(value, str) or not value.strip()):
            self.add(path, "must be a non-empty string")

    def node(self, path: str, node, data) -> None:
        """Type-check ``data`` against ``node`` (no completeness rules)."""
        if isinstance(node, Leaf):
            self.leaf(path, node, data)
            return
        if is_value_object(data):  # a whole group or list addressed as not reported
            self.status(path, data)
            if data.get("status") != "not_reported":
                self.add(path, "a group or list may only be replaced by a not_reported object")
            extra = set(data) - {"status", "source", "note"}
            if extra:
                self.add(path, f"unknown keys {sorted(extra)}")
            return
        if isinstance(node, Group):
            if not isinstance(data, dict):
                self.add(path, "expected an object")
                return
            for key, value in data.items():
                if key not in node.fields:
                    self.add(path, f"unknown field {key!r}")
                    continue
                self.node(f"{path}.{key}", node.fields[key], value)
        elif isinstance(node, ListOf):
            if not isinstance(data, list):
                self.add(path, "expected a list")
                return
            for i, item in enumerate(data):
                self.node(f"{path}[{i}]", node.item, item)
        elif isinstance(node, MapOf):
            if not isinstance(data, dict):
                self.add(path, "expected an object")
                return
            for key, value in data.items():
                if not _ELEMENT.match(key):
                    self.add(path, f"key {key!r} is not an element symbol")
                self.node(f"{path}.{key}", node.item, value)


# ----------------------------------------------------------------------------- tiers


def _walk_tiers(node, data, path: str, ctx: _Context, out: dict, raised_only=False) -> None:
    """Record missing tier A paths and the tier B fields (addressed or not) under ``node``.

    With ``raised_only`` (an absent optional group) only the fields raised to tier A by a
    ``tier_a_if`` rule count as missing.
    """
    if not isinstance(node, Group) or not isinstance(data, dict) or is_value_object(data):
        return
    for key, child in node.fields.items():
        if not ctx.when(child.when):
            continue
        cctx = ctx.with_side(key if key in ("outer", "inner") else ctx.side)
        sub = data.get(key)
        here = f"{path}.{key}"
        tier = _effective_tier(child, cctx, data)
        if sub is None:
            if tier == "A" and (not raised_only or child.tier != "A"):
                out["missing_a"].append(here)
                continue
            if tier == "A":
                continue
            if tier == "B":
                out["b"].append((here, False))
            if isinstance(child, Group):  # an absent group may hold a field raised to tier A
                inner = {"missing_a": [], "b": []}
                _walk_tiers(child, {}, here, cctx, inner, raised_only=True)
                out["missing_a"].extend(inner["missing_a"])
            continue
        if tier == "B":
            out["b"].append((here, True))
        if isinstance(child, Group):
            _walk_tiers(child, sub, here, cctx, out)
        elif isinstance(child, ListOf) and isinstance(child.item, Group) and isinstance(sub, list):
            for i, item in enumerate(sub):
                _walk_tiers(child.item, item, f"{here}[{i}]", cctx, out)


def _tier_report(doc: dict) -> dict:
    out = {"missing_a": [], "b": []}
    conditions = {c.get("id"): c for c in doc.get("conditions", []) if isinstance(c, dict)}
    specimens = [s for s in doc.get("specimen_types", []) if isinstance(s, dict)]
    for cid, cond in conditions.items():
        hollow = any(_hollow(s) for s in specimens if s.get("condition") == cid)
        body = {k: v for k, v in cond.items() if k != "id"}
        _walk_tiers(vocab.CONDITION, body, f"conditions[{cid}]", _Context(cond, hollow), out)
    for spec_type in specimens:
        cond = conditions.get(spec_type.get("condition"))
        body = {k: v for k, v in spec_type.items() if k not in ("id", "condition", "geometry_ref")}
        ctx = _Context(cond, _hollow(spec_type))
        _walk_tiers(vocab.SPECIMEN, body, f"specimen_types[{spec_type.get('id')}]", ctx, out)
    tc = doc.get("test_conditions")
    if tc is None:
        out["missing_a"].append("test_conditions")
    elif isinstance(tc, dict):
        _walk_tiers(vocab.TEST_CONDITIONS, tc, "test_conditions", _Context(None, False), out)
    td = doc.get("test_data")
    if td is None:
        out["missing_a"].append("test_data")
    elif isinstance(td, dict):
        ctx = _Context(None, False, digitised=is_digitised(doc))
        _walk_tiers(vocab.TEST_DATA, td, "test_data", ctx, out)
    return out


def is_digitised(doc: dict) -> bool:
    """True when the per-test values of the dataset were read off figures (d170).

    Digitised datasets are never used in paper-reproduction tests; an evaluation may use them,
    and then reports its results with and without them.
    """
    return value_of(_get(doc, "test_data", "basis")) == "digitised"


def digitised_datasets(data_folder: str | Path = DEFAULT_DATA_FOLDER) -> list[str]:
    """Ids of the datasets of ``data_folder`` whose metadata declares digitised per-test values."""
    folder = Path(data_folder)
    paths = sorted((folder / METADATA_DIR).glob(f"*{WORKBOOK_SUFFIX}"))
    paths += sorted((folder / "notched").glob(f"*/{NOTCHED_FILE}"))
    out = []
    for path in paths:
        doc = load_metadata(path)
        if is_digitised(doc):
            out.append(_get(doc, "dataset", "id"))
    return out


def missing_tier_a(doc: dict) -> list[str]:
    """Paths of the tier A fields that are neither given nor marked ``not_reported``."""
    return _tier_report(doc)["missing_a"]


def completeness(doc: dict) -> tuple[int, int]:
    """Tier B fields addressed and applicable: ``(addressed, total)``."""
    items = _tier_report(doc)["b"]
    return sum(1 for _, ok in items if ok), len(items)


# ----------------------------------------------------------------------------- document


def _structure(doc: dict, chk: _Checker) -> None:
    for key in doc:
        if key not in TOP_KEYS:
            chk.add(key, "unknown top-level key")
    if doc.get("schema_version") != vocab.SCHEMA_VERSION:
        chk.add("schema_version", f"must be {vocab.SCHEMA_VERSION}")
    ds = doc.get("dataset")
    if not isinstance(ds, dict):
        chk.add("dataset", "missing or not an object")
        ds = {}
    for key in ("id", "kind", "material_id"):
        if not isinstance(ds.get(key), str) or not ds.get(key):
            chk.add(f"dataset.{key}", "missing")
    if ds.get("kind") not in vocab.DATASET_KINDS:
        chk.add("dataset.kind", f"{ds.get('kind')!r} not in {list(vocab.DATASET_KINDS)}")
    extra = set(ds) - {"id", "kind", "material_id", "title"}
    if extra:
        chk.add("dataset", f"unknown keys {sorted(extra)}")
    sources = doc.get("sources")
    if not isinstance(sources, list) or not sources:
        chk.add("sources", "at least one source is required")
        sources = []
    seen = set()
    for i, s in enumerate(sources):
        where = f"sources[{i}]"
        if not isinstance(s, dict):
            chk.add(where, "not an object")
            continue
        sid = s.get("id")
        if not isinstance(sid, str) or not re.match(r"^S\d+$", sid):
            chk.add(where, f"id {sid!r} must be S<n> (S1, S2, ...)")
        elif sid in seen:
            chk.add(where, f"duplicate id {sid!r}")
        seen.add(sid)
        if s.get("kind") not in vocab.SOURCE_KINDS:
            chk.add(where, f"kind {s.get('kind')!r} not in {list(vocab.SOURCE_KINDS)}")
        if not isinstance(s.get("citation"), str) or not s.get("citation"):
            chk.add(where, "citation missing")
        extra = set(s) - {"id", "kind", "citation", "doi", "url", "licence", "pages_basis", "note"}
        if extra:
            chk.add(where, f"unknown keys {sorted(extra)}")
    cur = doc.get("curation")
    if cur is not None:
        if not isinstance(cur, dict):
            chk.add("curation", "not an object")
        else:
            for key in ("created", "updated"):
                if key in cur and not _DATE.match(str(cur[key])):
                    chk.add(f"curation.{key}", "date must be YYYY-MM-DD")
            for sid in cur.get("checked_against", []):
                if sid not in chk.source_ids:
                    chk.add("curation.checked_against", f"source id {sid!r} not in sources")
            extra = set(cur) - {"created", "updated", "by", "basis", "checked_against"}
            if extra:
                chk.add("curation", f"unknown keys {sorted(extra)}")
    for i, q in enumerate(doc.get("open_questions", []) or []):
        if not isinstance(q, dict) or not q.get("field") or not q.get("question"):
            chk.add(f"open_questions[{i}]", "needs field and question")
        elif set(q) - {"field", "question", "decision"}:
            chk.add(
                f"open_questions[{i}]",
                f"unknown keys {sorted(set(q) - {'field', 'question', 'decision'})}",
            )


def validate(doc: dict, *, allow_missing=()) -> list[str]:
    """Every problem of a metadata document; tier A paths in ``allow_missing`` are tolerated."""
    source_ids = {
        s.get("id") for s in doc.get("sources", []) or [] if isinstance(s, dict) and s.get("id")
    }
    chk = _Checker(source_ids)
    _structure(doc, chk)
    kind = _get(doc, "dataset", "kind")

    conditions = doc.get("conditions")
    if not isinstance(conditions, list) or not conditions:
        chk.add("conditions", "at least one condition is required")
        conditions = []
    if kind == "workbook" and len(conditions) > 1:
        chk.add("conditions", "a plain workbook holds exactly one condition (one material state)")
    cids = []
    for i, cond in enumerate(conditions):
        if not isinstance(cond, dict):
            chk.add(f"conditions[{i}]", "not an object")
            continue
        cid = cond.get("id")
        if not isinstance(cid, str) or not _ID.match(cid):
            chk.add(f"conditions[{i}]", f"id {cid!r} invalid")
        elif cid in cids:
            chk.add(f"conditions[{i}]", f"duplicate id {cid!r}")
        cids.append(cid)
        body = {k: v for k, v in cond.items() if k != "id"}
        chk.node(f"conditions[{cid}]", vocab.CONDITION, body)
        route = condition_route(cond)
        for block in ("additive", "welded", "cast"):
            if block in cond and route != block:
                chk.add(f"conditions[{cid}].{block}", f"route block given for route {route!r}")

    specimens = doc.get("specimen_types")
    if not isinstance(specimens, list) or not specimens:
        chk.add("specimen_types", "at least one specimen type is required")
        specimens = []
    sids = []
    for i, st in enumerate(specimens):
        if not isinstance(st, dict):
            chk.add(f"specimen_types[{i}]", "not an object")
            continue
        sid = st.get("id")
        where = f"specimen_types[{sid}]"
        if not isinstance(sid, str) or not sid:
            chk.add(f"specimen_types[{i}]", "id missing")
        elif sid in sids:
            chk.add(where, "duplicate id")
        sids.append(sid)
        if st.get("condition") not in cids:
            chk.add(where, f"condition {st.get('condition')!r} is not a condition id")
        ref = st.get("geometry_ref")
        if ref is not None and ref != "all rows":
            if not (isinstance(ref, dict) and set(ref) == {"column", "equals"}):
                chk.add(f"{where}.geometry_ref", "must be 'all rows' or {column, equals}")
        body = {k: v for k, v in st.items() if k not in ("id", "condition", "geometry_ref")}
        chk.node(where, vocab.SPECIMEN, body)
    if kind == "workbook" and len(specimens) > 1:
        for st in specimens:
            if isinstance(st, dict) and not isinstance(st.get("geometry_ref"), dict):
                chk.add(
                    f"specimen_types[{st.get('id')}].geometry_ref",
                    "a workbook with several specimen types selects the rows of each",
                )
    for cid in cids:
        if specimens and not any(
            isinstance(s, dict) and s.get("condition") == cid for s in specimens
        ):
            chk.add(f"conditions[{cid}]", "no specimen type refers to this condition")

    if "test_conditions" in doc:
        chk.node("test_conditions", vocab.TEST_CONDITIONS, doc["test_conditions"])
    if "test_data" in doc:
        chk.node("test_data", vocab.TEST_DATA, doc["test_data"])
    if "batch" in doc:
        batch = doc["batch"]
        if isinstance(batch, dict):
            same = batch.get("same_batch_as", [])
            if not isinstance(same, list) or not all(isinstance(x, str) for x in same):
                chk.add("batch.same_batch_as", "must be a list of dataset ids")
            chk.node("batch", vocab.BATCH, {k: v for k, v in batch.items() if k != "same_batch_as"})
        else:
            chk.add("batch", "not an object")
    _derived_checks(doc, chk)

    allowed = set(allow_missing)
    for path in missing_tier_a(doc):
        if path not in allowed:
            chk.add(path, "tier A field not addressed (give a value or status not_reported)")
    return chk.problems


def _derived_checks(doc: dict, chk: _Checker) -> None:
    """Cross-field rules: VED recomputed, Ra <= Rz, density and porosity consistent."""
    for cond in doc.get("conditions", []) or []:
        if not isinstance(cond, dict):
            continue
        cid = cond.get("id")
        par = _get(cond, "additive", "parameters") or {}
        ved = par.get("volumetric_energy_density") if isinstance(par, dict) else None
        if is_value_object(ved) and ved.get("status") == "derived" and _is_number(ved.get("value")):
            vals = [
                value_of(par.get(k))
                for k in ("power", "scan_speed", "hatch_spacing", "layer_thickness")
            ]
            if all(_is_number(v) for v in vals):
                p, v, h, t = vals
                expected = p / (v * h * 1e-3 * t * 1e-3)
                if abs(ved["value"] - expected) > 0.01 * expected:
                    chk.add(
                        f"conditions[{cid}].additive.parameters.volumetric_energy_density",
                        f"derived value {ved['value']} differs from P/(v h t) = {expected:.4g}",
                    )
        defects = _get(cond, "additive", "defects") or {}
        rho = value_of(_get(defects, "relative_density"))
        por = value_of(_get(defects, "porosity"))
        if _is_number(rho) and _is_number(por) and abs(rho + por - 100) > 0.5:
            chk.add(f"conditions[{cid}].additive.defects", "relative_density + porosity != 100 %")
    for st in doc.get("specimen_types", []) or []:
        if not isinstance(st, dict):
            continue
        for side in ("outer", "inner"):
            rough = _get(st, "surface", side, "roughness") or {}
            ra, rz = value_of(_get(rough, "Ra")), value_of(_get(rough, "Rz"))
            if _is_number(ra) and _is_number(rz) and ra > rz:
                chk.add(f"specimen_types[{st.get('id')}].surface.{side}.roughness", "Ra exceeds Rz")


def check(doc: dict, *, allow_missing=(), name: str = "") -> None:
    """Raise ``MetadataError`` listing every problem of ``doc``."""
    problems = validate(doc, allow_missing=allow_missing)
    if problems:
        label = name or _get(doc, "dataset", "id") or "metadata"
        raise MetadataError(f"{label}: " + "; ".join(problems))


# ----------------------------------------------------------------------------- pooling keys


def condition(doc: dict, condition_id: str) -> dict:
    """The condition ``condition_id`` of a document."""
    for cond in doc.get("conditions", []):
        if cond.get("id") == condition_id:
            return cond
    raise MetadataError(f"{_get(doc, 'dataset', 'id')}: no condition {condition_id!r}")


def _v(cond: dict, *keys):
    data = _get(cond, *keys)
    if isinstance(data, list):
        return tuple(value_of(x) for x in data)
    return value_of(data)


def _heat_treatment_state(cond: dict) -> tuple:
    steps = _get(cond, "heat_treatment", "steps")
    if not isinstance(steps, list):
        return (value_of(steps),) if steps is not None else ()
    return tuple(
        (value_of(s.get("type")), value_of(s.get("temperature")), value_of(s.get("time")))
        for s in steps
        if isinstance(s, dict)
    )


def calibration_key(doc: dict, condition_id: str) -> tuple:
    """L3 key: what one calibration (and a cross-batch transfer) may not mix.

    Dataset, route, grade and heat-treatment state; for additive material also the process, the
    machine, the parameter set, the build orientation, the post-treatment and the surface
    condition of each surface; for welded material the process, joint, zone, post-weld treatment
    and misalignment basis; for cast material the process and section thickness.
    """
    cond = condition(doc, condition_id)
    route = condition_route(cond)
    key = (
        _get(doc, "dataset", "id"),
        route,
        _v(cond, "designation", "name"),
        _heat_treatment_state(cond),
    )
    if route == "additive":
        key += (
            _v(cond, "additive", "process"),
            _v(cond, "additive", "machine"),
            _v(cond, "additive", "parameters", "set_id"),
            _v(cond, "additive", "build", "orientation"),
            _v(cond, "additive", "post", "stress_relief"),
            _v(cond, "additive", "post", "hip", "applied"),
            _v(cond, "additive", "post", "surface_treatment"),
            _v(cond, "additive", "surface_condition", "outer"),
            _v(cond, "additive", "surface_condition", "inner"),
        )
    elif route == "welded":
        key += (
            _v(cond, "welded", "process"),
            _v(cond, "welded", "joint", "type"),
            _v(cond, "welded", "zone"),
            _v(cond, "welded", "post_weld_treatment"),
            _v(cond, "welded", "misalignment", "basis"),
        )
    elif route == "cast":
        key += (_v(cond, "cast", "process"), _v(cond, "cast", "section_thickness"))
    return key


def ranking_stratum(doc: dict, condition_id: str) -> tuple:
    """L2 key: one ranking or pooled statistic per stratum (wrought and cast are apart).

    Route; for additive material the process family (PBF, DED, other), the outer surface class
    (as-built or finished) and HIP; for welded material the zone, the post-weld treatment and the
    stress definition; for cast material the initiation site.
    """
    cond = condition(doc, condition_id)
    route = condition_route(cond)
    if route == "additive":
        process = _v(cond, "additive", "process") or ""
        family = process.split("-")[0] if process.startswith(("PBF", "DED")) else "other"
        outer = _v(cond, "additive", "surface_condition", "outer")
        surface = "as-built" if outer in vocab.AS_BUILT_SURFACES else "finished" if outer else None
        return (route, family, surface, _v(cond, "additive", "post", "hip", "applied"))
    if route == "welded":
        return (
            route,
            _v(cond, "welded", "zone"),
            _v(cond, "welded", "post_weld_treatment"),
            _v(cond, "welded", "stress_definition"),
        )
    if route == "cast":
        return (route, _v(cond, "cast", "initiation", "site"))
    return (route,)


# ----------------------------------------------------------------------------- schema and docs


def _vocab_names() -> dict[int, str]:
    return {
        id(v): name
        for name, v in vars(vocab).items()
        if name.isupper() and isinstance(v, tuple) and v and all(isinstance(x, str) for x in v)
    }


def _extra_schema(kind: str, arg) -> dict:
    if kind == "number":
        return {"type": "number", "description": f"unit {arg}"}
    if kind == "integer":
        return {"type": "integer"}
    if kind == "enum":
        return {"enum": list(arg)}
    return {"type": "string"}


def _value_schema(node: Leaf) -> dict:
    value = {
        "number": {"type": "number"},
        "integer": {"type": "integer"},
        "enum": {"enum": list(node.vocab)},
        "text": {"type": "string"},
        "text_list": {"type": "array", "items": {"type": "string"}},
        "bool": {"type": "boolean"},
    }[node.kind]
    if node.tokens:
        value = {"anyOf": [value, {"enum": list(node.tokens)}]}
    props = {
        "value": {"anyOf": [value, {"type": "null"}]},
        "status": {"enum": list(vocab.STATUS)},
        "source": {"type": "string"},
        "note": {"type": "string"},
    }
    if node.kind == "number":
        props.update(min={"type": "number"}, max={"type": "number"}, sd={"type": "number"})
        props["n"] = {"type": ["integer", "null"]}
        if node.unit is not None:
            props["unit"] = {"const": node.unit}
    for name, kind, arg in node.extras:
        props[name] = _extra_schema(kind, arg)
    out = {
        "type": "object",
        "properties": props,
        "required": ["status"],
        "additionalProperties": False,
        "x-tier": node.tier,
    }
    if node.doc:
        out["description"] = node.doc
    if node.fatpy:
        out["x-fatpy"] = node.fatpy
    return out


_NOT_REPORTED = {
    "type": "object",
    "properties": {
        "status": {"const": "not_reported"},
        "source": {"type": "string"},
        "note": {"type": "string"},
    },
    "required": ["status", "source"],
    "additionalProperties": False,
}


def _node_schema(node, extra_props: dict | None = None) -> dict:
    if isinstance(node, Leaf):
        return _value_schema(node)
    if isinstance(node, MapOf):
        return {
            "type": "object",
            "patternProperties": {"^[A-Z][a-z]?$": _node_schema(node.item)},
            "additionalProperties": False,
        }
    if isinstance(node, ListOf):
        body = {"type": "array", "items": _node_schema(node.item)}
    else:
        props = {k: _node_schema(v) for k, v in node.fields.items()}
        props.update(extra_props or {})
        body = {"type": "object", "properties": props, "additionalProperties": False}
    out = {"anyOf": [body, {"$ref": "#/$defs/not_reported"}], "x-tier": node.tier}
    if node.doc:
        out["description"] = node.doc
    if getattr(node, "when", ""):
        out["x-when"] = node.when
    if getattr(node, "tier_a_if", ""):
        out["x-tier-a-if"] = node.tier_a_if
    return out


def json_schema() -> dict:
    """JSON Schema (draft 2020-12) of a metadata file, for external tools and FatPy.

    Tiers, applicability rules and FatPy keys are annotations (``x-tier``, ``x-when``,
    ``x-tier-a-if``, ``x-fatpy``); the completeness rules and the source references are checked
    by :func:`validate`, not by the schema.
    """
    string = {"type": "string"}
    condition_schema = _node_schema(vocab.CONDITION, {"id": string})["anyOf"][0]
    condition_schema["required"] = ["id"]
    specimen_schema = _node_schema(
        vocab.SPECIMEN,
        {
            "id": string,
            "condition": string,
            "geometry_ref": {
                "anyOf": [
                    {"const": "all rows"},
                    {
                        "type": "object",
                        "properties": {"column": string, "equals": {}},
                        "required": ["column", "equals"],
                        "additionalProperties": False,
                    },
                ]
            },
        },
    )["anyOf"][0]
    specimen_schema["required"] = ["id", "condition"]
    batch = _node_schema(vocab.BATCH, {"same_batch_as": {"type": "array", "items": string}})
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "https://github.com/andreachiocca/multiaxial-fatigue/docs/schemas/"
        "material-metadata-v1.schema.json",
        "title": "multifat material and specimen metadata, schema version 1",
        "description": "Generated by tools/generate_metadata_docs.py from "
        "multifat.imp.metadata_vocab; do not edit by hand.",
        "type": "object",
        "$defs": {"not_reported": _NOT_REPORTED},
        "properties": {
            "schema_version": {"const": vocab.SCHEMA_VERSION},
            "dataset": {
                "type": "object",
                "properties": {
                    "id": string,
                    "kind": {"enum": list(vocab.DATASET_KINDS)},
                    "material_id": string,
                    "title": string,
                },
                "required": ["id", "kind", "material_id"],
                "additionalProperties": False,
            },
            "sources": {
                "type": "array",
                "minItems": 1,
                "items": {
                    "type": "object",
                    "properties": {
                        "id": string,
                        "kind": {"enum": list(vocab.SOURCE_KINDS)},
                        "citation": string,
                        "doi": string,
                        "url": string,
                        "licence": string,
                        "pages_basis": string,
                        "note": string,
                    },
                    "required": ["id", "kind", "citation"],
                    "additionalProperties": False,
                },
            },
            "curation": {
                "type": "object",
                "properties": {
                    "created": string,
                    "updated": string,
                    "by": string,
                    "basis": string,
                    "checked_against": {"type": "array", "items": string},
                },
                "additionalProperties": False,
            },
            "batch": batch,
            "conditions": {"type": "array", "minItems": 1, "items": condition_schema},
            "specimen_types": {"type": "array", "minItems": 1, "items": specimen_schema},
            "test_conditions": _node_schema(vocab.TEST_CONDITIONS),
            "test_data": _node_schema(vocab.TEST_DATA),
            "open_questions": {
                "type": "array",
                "items": {
                    "type": "object",
                    "properties": {"field": string, "question": string, "decision": string},
                    "required": ["field", "question"],
                    "additionalProperties": False,
                },
            },
        },
        "required": ["schema_version", "dataset", "sources", "conditions", "specimen_types"],
        "additionalProperties": False,
    }


def field_rows() -> list[dict]:
    """One row per field of the model, for the generated field table."""
    names = _vocab_names()
    rows: list[dict] = []

    def visit(node, path: str) -> None:
        row = {
            "path": path,
            "tier": node.tier,
            "when": getattr(node, "when", ""),
            "tier_a_if": getattr(node, "tier_a_if", ""),
            "doc": getattr(node, "doc", ""),
            "fatpy": getattr(node, "fatpy", ""),
        }
        if isinstance(node, Leaf):
            row["kind"] = node.kind
            if node.kind == "enum":
                row["unit"] = f"`{names.get(id(node.vocab), 'inline')}`"
            else:
                row["unit"] = node.unit or ""
            if node.extras:
                row["extras"] = ", ".join(n for n, _, _ in node.extras)
            rows.append(row)
            return
        if isinstance(node, MapOf):
            row.update(kind="map of element -> value", unit="%")
            rows.append(row)
            return
        if isinstance(node, ListOf):
            row["kind"] = "list"
            rows.append(row)
            visit_children(node.item, f"{path}[]")
            return
        row["kind"] = "group"
        rows.append(row)
        visit_children(node, path)

    def visit_children(node, path: str) -> None:
        if isinstance(node, Group):
            for key, child in node.fields.items():
                visit(child, f"{path}.{key}")
        else:
            visit(node, path)

    for section, node in vocab.SECTIONS.items():
        prefix = f"{section}[]" if section in ("conditions", "specimen_types") else section
        for key, child in node.fields.items():
            visit(child, f"{prefix}.{key}")
    return rows
