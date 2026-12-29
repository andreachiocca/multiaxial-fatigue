"""Validator of the material and specimen metadata files (d170), on synthetic documents."""

import copy
import json

import pytest

from multifat.imp import metadata as md
from multifat.imp import metadata_vocab as vocab


def P(value, source="S1: p.1", unit=None, **extra):
    out = {"value": value}
    if unit is not None:
        out["unit"] = unit
    out.update(status="published", source=source, **extra)
    return out


def NR(source="S1: Section 2"):
    return {"status": "not_reported", "source": source}


TC = {
    "temperature": P("room"),
    "control_mode": P("load"),
    "failure_criterion": P("separation"),
    "life_unit": P("cycles"),
    "stress_definition": P("nominal"),
}


def wrought_doc() -> dict:
    """A complete wrought workbook document (no tier A gap)."""
    return {
        "schema_version": 1,
        "dataset": {"id": "99_Steel_Test", "kind": "workbook", "material_id": "Steel_Test"},
        "sources": [{"id": "S1", "kind": "paper", "citation": "A. Author (2020)", "doi": "10.1/x"}],
        "conditions": [
            {
                "id": "C1",
                "material_family": P("steel"),
                "designation": {"name": P("42CrMo4")},
                "production_route": P("wrought"),
                "product_form": P("bar", dimension=30),
                "monotonic": {
                    "E": P(206000, unit="MPa"),
                    "nu": {"value": 0.3, "unit": "-", "status": "assumed", "note": "d059"},
                    "Su": P(1100, unit="MPa"),
                    "Sy": NR(),
                },
            }
        ],
        "specimen_types": [
            {
                "id": "all",
                "condition": "C1",
                "geometry_ref": "all rows",
                "kind": P("plain"),
                "geometry": P("solid round"),
            }
        ],
        "test_conditions": copy.deepcopy(TC),
        "test_data": {"basis": P("tabulated", source="S1: Table 2")},
    }


def additive_doc() -> dict:
    """A complete additive document: as-built thin-walled tubes."""
    doc = wrought_doc()
    cond = doc["conditions"][0]
    cond["production_route"] = P("additive")
    del cond["product_form"]
    cond["additive"] = {
        "process": P("PBF-LB/M", trade_name="EOS"),
        "machine": P("EOS M290"),
        "parameters": {"set_id": P("vendor default")},
        "build": {"orientation": P("vertical")},
        "post": {"stress_relief": P(False), "hip": {"applied": P(False)}},
        "surface_condition": {"outer": P("as-built"), "inner": P("as-built")},
    }
    spec = doc["specimen_types"][0]
    spec["geometry"] = P("hollow round")
    spec["surface"] = {
        "outer": {"finish": P("as-built"), "roughness": {"Ra": P(12, unit="um")}},
        "inner": {"finish": P("as-built"), "roughness": NR()},
        "residual_stress": NR(),
    }
    return doc


def test_complete_documents_validate():
    assert md.validate(wrought_doc()) == []
    assert md.validate(additive_doc()) == []


def test_vocabulary_and_units_are_checked():
    doc = wrought_doc()
    doc["conditions"][0]["material_family"] = P("bronze")
    doc["conditions"][0]["monotonic"]["E"] = P(206, unit="GPa")
    doc["specimen_types"][0]["geometry"] = P("dog bone")
    problems = " | ".join(md.validate(doc))
    assert "'bronze' not in" in problems
    assert "unit 'GPa' is not the canonical 'MPa'" in problems
    assert "'dog bone' not in" in problems


def test_unknown_fields_and_extras_are_refused():
    doc = wrought_doc()
    doc["conditions"][0]["colour"] = P("blue")
    doc["conditions"][0]["monotonic"]["Sy"] = P(980, unit="MPa", definition="Rp1")
    doc["surprise"] = 1
    problems = " | ".join(md.validate(doc))
    assert "unknown field 'colour'" in problems
    assert "'Rp1' not in" in problems
    assert "surprise: unknown top-level key" in problems


def test_status_rules():
    doc = wrought_doc()
    mono = doc["conditions"][0]["monotonic"]
    mono["E"] = {"value": 206000, "unit": "MPa", "status": "derived", "source": "S1"}
    mono["nu"] = {"value": 0.3, "unit": "-", "status": "assumed"}
    mono["Su"] = {"value": 1100, "unit": "MPa", "status": "decision", "note": "agreed"}
    mono["Sy"] = {"value": 980, "unit": "MPa", "status": "not_reported", "source": "S1"}
    mono["G"] = {"value": 80000, "unit": "MPa", "status": "printed"}
    problems = " | ".join(md.validate(doc))
    assert "derived value needs the formula" in problems
    assert "assumed value needs the reason" in problems
    assert "decision value needs its decision id" in problems
    assert "not_reported value carries no value" in problems
    assert "status 'printed' not in" in problems


def test_not_reported_needs_the_checked_source_and_counts_as_addressed():
    doc = wrought_doc()
    doc["conditions"][0]["monotonic"]["Sy"] = {"status": "not_reported"}
    assert any("needs the source that was checked" in p for p in md.validate(doc))
    doc["conditions"][0]["monotonic"]["Sy"] = NR()
    assert md.missing_tier_a(doc) == []
    # a whole group may be addressed as not reported
    doc["test_conditions"] = NR()
    assert md.validate(doc) == []


def test_source_references_must_resolve():
    doc = wrought_doc()
    doc["conditions"][0]["designation"]["name"] = P("42CrMo4", source="S7: Table 1")
    doc["conditions"][0]["production_route"] = P("wrought", source="Table 1")
    problems = " | ".join(md.validate(doc))
    assert "source id 'S7' is not in sources" in problems
    assert "does not start with a source id" in problems
    # a locator may continue after a semicolon; every S<n> part must resolve
    doc = wrought_doc()
    doc["conditions"][0]["designation"]["name"] = P("x", source="S1: Table 1; p.4; S1: Fig. 2")
    assert md.validate(doc) == []


def test_tier_a_is_an_error_and_baseline_allows_known_gaps():
    doc = wrought_doc()
    del doc["test_conditions"]["life_unit"]
    del doc["conditions"][0]["product_form"]  # tier A for wrought material
    problems = md.validate(doc)
    assert any(p.startswith("test_conditions.life_unit: tier A") for p in problems)
    assert any(p.startswith("conditions[C1].product_form: tier A") for p in problems)
    allowed = ["test_conditions.life_unit", "conditions[C1].product_form"]
    assert md.validate(doc, allow_missing=allowed) == []
    with pytest.raises(md.MetadataError, match="life_unit"):
        md.check(doc)


def test_product_form_is_tier_b_for_cast_material():
    doc = wrought_doc()
    cond = doc["conditions"][0]
    cond["production_route"] = P("cast")
    del cond["product_form"]
    cond["cast"] = {"process": NR()}
    assert md.missing_tier_a(doc) == ["specimen_types[all].surface.outer.finish"]
    doc["specimen_types"][0]["surface"] = {"outer": {"finish": P("turned")}}
    assert md.validate(doc) == []
    addressed, total = md.completeness(doc)
    assert total > addressed


def test_route_blocks_follow_the_route():
    doc = wrought_doc()
    doc["conditions"][0]["welded"] = {"process": P("135 MAG")}
    assert any("route block given for route 'wrought'" in p for p in md.validate(doc))
    doc = additive_doc()
    del doc["conditions"][0]["additive"]
    assert "conditions[C1].additive" in md.missing_tier_a(doc)


def test_additive_inner_surface_and_machining_allowance():
    doc = additive_doc()
    del doc["conditions"][0]["additive"]["surface_condition"]["inner"]
    assert md.missing_tier_a(doc) == ["conditions[C1].additive.surface_condition.inner"]
    # a solid specimen has no inner surface to record
    doc["specimen_types"][0]["geometry"] = P("solid round")
    del doc["specimen_types"][0]["surface"]["inner"]
    assert md.missing_tier_a(doc) == []
    # a machined surface needs the stock removed
    doc["conditions"][0]["additive"]["surface_condition"]["outer"] = P("machined")
    doc["specimen_types"][0]["surface"]["outer"] = {"finish": P("machined")}
    assert md.missing_tier_a(doc) == ["conditions[C1].additive.build.machining_allowance"]


def test_as_built_surface_needs_roughness_and_residual_stress():
    doc = additive_doc()
    surface = doc["specimen_types"][0]["surface"]
    del surface["outer"]["roughness"], surface["residual_stress"]
    assert set(md.missing_tier_a(doc)) == {
        "specimen_types[all].surface.outer.roughness",
        "specimen_types[all].surface.residual_stress",
    }


def test_welded_block_tier_a():
    doc = wrought_doc()
    cond = doc["conditions"][0]
    cond["production_route"] = P("welded")
    del cond["product_form"]
    cond["welded"] = {"process": P("135 MAG"), "zone": P("HAZ")}
    missing = set(md.missing_tier_a(doc))
    assert {
        "conditions[C1].welded.joint",
        "conditions[C1].welded.post_weld_treatment",
        "conditions[C1].welded.misalignment",
        "conditions[C1].welded.stress_definition",
        "specimen_types[all].surface.residual_stress",
    } <= missing


def test_condition_references():
    doc = wrought_doc()
    doc["specimen_types"][0]["condition"] = "C9"
    problems = " | ".join(md.validate(doc))
    assert "condition 'C9' is not a condition id" in problems
    assert "no specimen type refers to this condition" in problems
    doc = wrought_doc()
    doc["conditions"].append(dict(copy.deepcopy(doc["conditions"][0]), id="C2"))
    assert any("exactly one condition" in p for p in md.validate(doc))
    doc["dataset"]["kind"] = "notched"
    doc["specimen_types"].append(
        dict(copy.deepcopy(doc["specimen_types"][0]), id="b", condition="C2")
    )
    assert md.validate(doc) == []


def test_workbook_with_several_specimen_types_selects_rows():
    doc = wrought_doc()
    doc["specimen_types"].append(dict(copy.deepcopy(doc["specimen_types"][0]), id="tube"))
    assert any("selects the rows of each" in p for p in md.validate(doc))
    doc["specimen_types"][0]["geometry_ref"] = {"column": "Geometry type", "equals": "cylindrical"}
    doc["specimen_types"][1]["geometry_ref"] = {"column": "Geometry type", "equals": "hollow"}
    assert md.validate(doc) == []


def test_numbers_ranges_and_derived_checks():
    doc = additive_doc()
    add = doc["conditions"][0]["additive"]
    add["parameters"].update(
        power=P(400, unit="W"),
        scan_speed=P(1000, unit="mm/s"),
        hatch_spacing=P(160, unit="um"),
        layer_thickness=P(50, unit="um"),
        volumetric_energy_density={
            "value": 60.0, "unit": "J/mm^3", "status": "derived", "source": "S1", "note": "P/(vht)"
        },
    )  # fmt: skip
    add["defects"] = {"porosity": P(0.5, unit="%"), "relative_density": P(98, unit="%")}
    doc["specimen_types"][0]["surface"]["outer"]["roughness"]["Rz"] = P(5, unit="um")
    doc["test_conditions"]["frequency"] = {
        "min": 30, "max": 5, "unit": "Hz", "status": "published", "source": "S1"
    }  # fmt: skip
    problems = " | ".join(md.validate(doc))
    assert "differs from P/(v h t) = 50" in problems
    assert "relative_density + porosity != 100" in problems
    assert "Ra exceeds Rz" in problems
    assert "min 30 exceeds max 5" in problems
    assert "conditions[C1].additive.defects.analysis_method: tier A" in problems


def test_hardness_needs_its_scale():
    doc = wrought_doc()
    doc["conditions"][0]["hardness"] = P(300)
    assert any("scale is required" in p for p in md.validate(doc))
    doc["conditions"][0]["hardness"] = P(300, scale="HV10")
    assert md.validate(doc) == []


def test_completeness_counts_tier_b_and_only_goes_up_when_filled():
    doc = wrought_doc()
    before = md.completeness(doc)
    doc["conditions"][0]["material_subfamily"] = P("low-alloy Q&T steel")
    doc["conditions"][0]["hardness"] = NR()
    after = md.completeness(doc)
    assert after[0] == before[0] + 2 and after[1] == before[1]


def test_pooling_keys():
    am = additive_doc()
    machined = copy.deepcopy(am)
    machined["conditions"][0]["additive"]["surface_condition"] = {
        "outer": P("machined"), "inner": P("machined")
    }  # fmt: skip
    assert md.ranking_stratum(am, "C1") == ("additive", "PBF", "as-built", False)
    assert md.ranking_stratum(machined, "C1")[2] == "finished"
    other_machine = copy.deepcopy(am)
    other_machine["conditions"][0]["additive"]["machine"] = P("Renishaw AM250")
    other_set = copy.deepcopy(am)
    other_set["conditions"][0]["additive"]["parameters"]["set_id"] = P("set 2")
    keys = {md.calibration_key(d, "C1") for d in (am, machined, other_machine, other_set)}
    assert len(keys) == 4  # machine and parameter set are part of the AM batch key
    wrought, cast = wrought_doc(), wrought_doc()
    cast["conditions"][0]["production_route"] = P("cast")
    assert md.ranking_stratum(wrought, "C1") != md.ranking_stratum(cast, "C1")


def test_json_schema_and_field_rows_cover_the_vocabulary():
    schema = md.json_schema()
    json.dumps(schema)
    cond = schema["properties"]["conditions"]["items"]["properties"]
    assert cond["material_family"]["properties"]["value"]["anyOf"][0]["enum"] == list(
        vocab.MATERIAL_FAMILIES
    )
    paths = {r["path"] for r in md.field_rows()}
    assert "conditions[].additive.surface_condition.inner" in paths
    assert "test_conditions.life_unit" in paths


def test_vocabulary_trees_use_known_units_and_tiers():
    def walk(node):
        assert node.tier in vocab.TIERS
        for rule in (getattr(node, "when", ""),):
            assert not rule or rule in vocab.WHEN_RULES
        assert not getattr(node, "tier_a_if", "") or node.tier_a_if in vocab.TIER_A_RULES
        if isinstance(node, vocab.Leaf):
            assert node.unit is None or node.unit in vocab.UNITS, node
            assert node.kind != "enum" or node.vocab
        elif isinstance(node, vocab.Group):
            for child in node.fields.values():
                walk(child)
        else:
            walk(node.item)

    for node in vocab.SECTIONS.values():
        walk(node)


def test_digitised_datasets_declare_extraction_and_uncertainty():
    doc = wrought_doc()
    doc["test_data"] = {"basis": P("digitised", source="S1: Fig. 5")}
    assert md.is_digitised(doc)
    assert set(md.missing_tier_a(doc)) == {
        f"test_data.{k}"
        for k in (
            "extraction_method", "source_figure", "uncertainty_stress", "uncertainty_log10_N",
            "runout_verification",
        )
    }  # fmt: skip
    doc["test_data"].update(
        extraction_method=P("vector"),
        source_figure=P("Fig. 5", source="S1: Fig. 5"),
        uncertainty_stress={"value": 0.5, "unit": "%", "status": "assumed", "note": "REPORT"},
        uncertainty_log10_N={"value": 0.005, "unit": "-", "status": "assumed", "note": "REPORT"},
        runout_verification={"value": "arrows checked by hand", "status": "assumed", "note": "x"},
    )
    assert md.validate(doc) == []
    # the extraction fields do not apply to tabulated data
    doc["test_data"]["basis"] = P("tabulated")
    assert md.missing_tier_a(doc) == []


def test_digitised_value_status_needs_its_figure():
    doc = wrought_doc()
    doc["conditions"][0]["monotonic"]["Su"] = {"value": 1100, "unit": "MPa", "status": "digitised"}
    assert any("digitised value needs a source" in p for p in md.validate(doc))
    doc["conditions"][0]["monotonic"]["Su"]["source"] = "S1: Fig. 3"
    assert md.validate(doc) == []
