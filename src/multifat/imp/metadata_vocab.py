"""Material and specimen metadata, schema version 1: fields, vocabularies, units and tiers (d170).

This module is the single definition of the metadata model of ``docs/material-metadata.md``. The
validator (``multifat.imp.metadata``), the generated JSON Schema
(``docs/schemas/material-metadata-v1.schema.json``) and the generated field table
(``docs/material-metadata-fields.md``) are all derived from the tree below; nothing else spells a
field name, a vocabulary or a unit.

A metadata file describes one dataset (a plain workbook or a notched dataset): its sources, its
material conditions (material states), its specimen types and its test conditions. Every leaf is a
*value object*::

    {"value": 450, "unit": "W", "status": "published", "source": "S1: p.13", "note": ""}
    {"status": "not_reported", "source": "S1: Section 2"}          # source read, silent
    {"min": 1500, "max": 2000, "unit": "mm/s", "status": "published", "source": "S1: p.13"}

``status`` is one of ``STATUS``. Tiers: ``A`` must be addressed (a value or ``not_reported``;
absence is a validation error), ``B`` should be addressed (counted in the completeness score, which
may only go up), ``C`` optional. A tier may depend on the condition (``when``): a route block is
required for its route only, the inner surface only for hollow specimens.

Repository choices:
    Leaf names are the standard symbols where one exists (``Ra``, ``Rz``, ``Sa``,
    ``sqrt_area_max``, ``k_m``) and otherwise words built from the FatPy abbreviation list;
    ``fatpy`` records the FatPy key (nomenclature spreadsheet of December 2026) where one exists.
    Units are ASCII (``um`` for micrometre, ``degC``). Metadata never feeds a computation: the
    numeric model inputs stay in the data files, and ``monotonic`` holds a checked copy of them.
"""

from __future__ import annotations

from dataclasses import dataclass, field

SCHEMA_VERSION = 1

#: provenance of a value: printed in the source, computed from printed values (formula in
#: ``note``), declared by the repository (reason in ``note``), a maintainer ruling (decision id in
#: ``note``), checked in the source and not given, or read off a figure (``digitised``, the figure
#: in ``source``)
STATUS = ("published", "derived", "assumed", "decision", "not_reported", "digitised")
TIERS = ("A", "B", "C")
SOURCE_KINDS = (
    "paper", "thesis", "deposit", "database", "report", "book", "personal communication",
    "repository record",
)  # fmt: skip
DATASET_KINDS = ("workbook", "notched")

# ---------------------------------------------------------------- vocabularies (condition)
#: material family of d147; gates the steel form of the uniform material law
MATERIAL_FAMILIES = ("steel", "cast iron", "aluminium alloy", "titanium alloy", "other")
#: recorded, non-gating refinement of the family (decision 9 of the design)
MATERIAL_SUBFAMILIES = (
    "carbon steel", "low-alloy steel", "low-alloy Q&T steel", "structural steel",
    "austenitic stainless steel", "maraging steel", "bearing steel", "tool steel",
    "ductile cast iron", "grey cast iron", "2xxx aluminium alloy", "6xxx aluminium alloy",
    "7xxx aluminium alloy", "alpha-beta titanium alloy",
)  # fmt: skip
#: production route of d165 and d166 (``mixed`` exists only as the set of a dataset's conditions)
PRODUCTION_ROUTES = ("wrought", "cast", "additive", "welded")
PRODUCT_FORMS = (
    "bar", "rod", "plate", "sheet", "tube", "forging", "extrusion", "wire", "roll",
    "casting", "continuous cast", "as-built part", "as-built block", "welded joint",
)  # fmt: skip
SPECIMEN_ORIENTATIONS = ("L", "T", "ST", "radial", "axial")
HEAT_TREATMENT_TYPES = (
    "normalise", "anneal", "solution", "quench", "temper", "age", "stress relief", "HIP",
    "austenitise", "bainitic hardening", "case hardening", "cold work", "stretch", "none",
)  # fmt: skip
COOLING = ("air", "furnace", "oil", "water", "gas", "argon", "polymer", "salt bath", "convection")
ATMOSPHERES = ("air", "argon", "nitrogen", "vacuum", "protective gas")
HARDNESS_SCALES = ("HV", "HV1", "HV10", "HV30", "HB", "HRC", "HRB")
SY_DEFINITIONS = ("Rp0.2", "ReH", "ReL", "Re")

# ---------------------------------------------------------------- vocabularies (additive)
#: ISO/ASTM 52900 process designations
AM_PROCESSES = (
    "PBF-LB/M", "PBF-EB/M", "DED-LB/M", "DED-Arc/M", "DED-EB/M", "BJT/M", "MEX/M", "other",
)  # fmt: skip
FEEDSTOCK_KINDS = ("powder", "wire")
ATOMISATION = ("gas", "plasma", "water", "other")
SCAN_STRATEGIES = ("stripes", "chessboard", "meander", "island", "contour+hatch", "other")
BUILD_ORIENTATIONS = ("vertical", "horizontal", "inclined")
SUPPORTS = ("none", "on specimen", "on gauge")
NEAR_NET = ("near-net specimen", "machined from block", "machined from oversized rod")
REMOVAL = ("wire EDM", "saw", "other")
SURFACE_TREATMENTS = (
    "machining", "turning", "grinding", "polishing", "lapping", "electropolishing",
    "shot peening", "sand blasting", "glass-bead blasting", "chemical etching", "sandpaper",
    "none",
)  # fmt: skip
#: AM surface condition, a grouping key (as-built and machined AM are never pooled)
AM_SURFACE_CONDITIONS = (
    "as-built", "as-built + blasted", "as-built + sandpaper", "machined", "ground", "polished",
    "electropolished", "shot-peened",
)  # fmt: skip
#: as-built classes of ``AM_SURFACE_CONDITIONS``; the others are finished surfaces
AS_BUILT_SURFACES = ("as-built", "as-built + blasted", "as-built + sandpaper")
DENSITY_METHODS = ("Archimedes", "CT", "metallography")
DEFECT_SIZE_BASIS = ("fractography", "CT", "metallography", "extreme-value prediction")
DEFECT_ANALYSIS = ("CT", "metallography", "fractography")
EXTREME_VALUE = ("Gumbel", "GEV")
AM_DEFECT_TYPES = (
    "lack of fusion", "gas pore", "keyhole pore", "unmelted particle", "surface roughness",
    "inclusion", "crack",
)  # fmt: skip
AM_INITIATION = (
    "surface defect or roughness", "subsurface defect", "internal defect", "microstructural",
    "mixed",
)  # fmt: skip

# ---------------------------------------------------------------- vocabularies (welded)
#: ISO 4063 process numbers and names
WELD_PROCESSES = (
    "135 MAG", "131 MIG", "141 TIG", "111 MMA", "121 SAW", "52 laser", "43 FSW", "other",
)  # fmt: skip
JOINT_TYPES = (
    "butt (single V)", "butt (X)", "fillet", "cruciform", "T", "lap", "tube-to-plate",
    "bead-on-plate",
)  # fmt: skip
#: weld zone, a grouping key; ``BM`` is base metal of a welded plate (as ``notched.WELD_ZONES``
#: plus ``fusion line`` and ``BM``)
WELD_ZONES = ("WM", "HAZ", "fusion line", "joint", "BM")
POST_WELD = (
    "as-welded", "stress relieved", "PWHT", "HFMI", "TIG dressing", "burr grinding",
    "shot peening", "machined flush",
)  # fmt: skip
MISALIGNMENT_BASIS = ("measured", "declared")
QUALITY_LEVELS = ("B", "C", "D")
SPECIMEN_EXTRACTION = ("as-welded surface", "machined from joint", "notch machined in zone")
WELD_STRESS_DEFINITIONS = ("nominal", "structural hot spot", "effective notch", "local")

# ---------------------------------------------------------------- vocabularies (cast)
CAST_PROCESSES = (
    "sand", "shell", "investment", "permanent mould", "high-pressure die", "low-pressure die",
    "lost foam", "centrifugal", "continuous",
)  # fmt: skip
CAST_MATRICES = ("ferritic", "pearlitic", "ferritic-pearlitic", "ausferritic", "dendritic")
CAST_DEFECT_TYPES = ("shrinkage pore", "gas pore", "dross", "oxide film", "graphite degeneration")
CAST_INITIATION = ("shrinkage pore", "graphite nodule", "surface", "mixed")
CALIBRATION_BASIS = ("plain_and_notched", "notched_only")

# ---------------------------------------------------------------- vocabularies (specimen, test)
SPECIMEN_KINDS = ("plain", "notched", "welded joint")
SPECIMEN_GEOMETRIES = (
    "solid round", "hollow round", "hourglass", "flat", "cruciform", "mixed",
)  # fmt: skip
#: geometries with an inner surface, whose state is recorded on its own
HOLLOW_GEOMETRIES = ("hollow round",)
SURFACE_FINISHES = (
    "as-built", "as-cast", "as-welded", "as-rolled", "turned", "machined", "ground", "polished",
    "electropolished", "lapped", "shot-peened", "blasted", "chemically etched",
)  # fmt: skip
ROUGHNESS_METHODS = ("stylus", "optical", "CT")
ROUGHNESS_DIRECTIONS = ("axial", "circumferential", "transverse")
RESIDUAL_STRESS_DIRECTIONS = ("axial", "hoop", "transverse", "longitudinal")
RESIDUAL_STRESS_METHODS = ("XRD", "hole drilling", "contour", "neutron")
ENVIRONMENTS = ("laboratory air", "controlled humidity", "vacuum", "inert gas", "corrosive")
CONTROL_MODES = ("load", "strain", "displacement", "rotating bending")
TEST_MACHINES = (
    "servo-hydraulic axial-torsional", "servo-hydraulic axial", "resonant", "electromechanical",
    "rotating bending", "bending-torsion", "tension-torsion-internal pressure",
)  # fmt: skip
WAVEFORMS = ("sine", "triangle", "trapezoid", "block")
FAILURE_CRITERIA = (
    "separation", "crack length", "stiffness drop", "load drop", "displacement change",
    "crack initiation (detected)",
)  # fmt: skip
#: unit in which the source reports lives; repository data files always store cycles
LIFE_UNITS = ("cycles", "reversals")
STRESS_DEFINITIONS = (
    "nominal", "nominal net section", "nominal gross section", "local elastic",
    "structural hot spot", "effective notch",
)  # fmt: skip

#: optional per-test columns of a notched ``tests.csv``: initiation site and initiating defect size
CI_SITES = ("outer surface", "inner surface", "subsurface", "internal", "notch root", "unknown")
TEST_COLUMNS_OPTIONAL = ("ci_site", "sqrt_area_um", "u_stress_pct", "u_log10_N")

#: how the per-test values of a dataset were obtained; one basis per dataset, so digitised and
#: tabulated tests are never mixed (d170)
DATA_BASIS = ("tabulated", "digitised", "fitted curves only")
EXTRACTION_METHODS = ("vector", "raster")
#: optional per-test columns of a notched ``tests.csv`` for digitised points: 1-sigma uncertainty
#: of the stress (percent) and of log10 N_f
TEST_COLUMNS_UNCERTAINTY = ("u_stress_pct", "u_log10_N")

#: canonical units: a value in another unit is converted, with ``status: derived``
UNITS = (
    "MPa", "-", "%", "mm", "um", "cm", "deg", "degC", "h", "Hz", "W", "mm/s", "m/min", "A", "V",
    "J/mm^3", "kJ/mm", "MPa m^0.5", "1/mm^2", "mm^2", "mm^3", "ppm", "cycles",
)  # fmt: skip


@dataclass(frozen=True)
class Leaf:
    """One value object: its kind, canonical unit or vocabulary, tier and attributes."""

    kind: str  # number, integer, enum, text, text_list, bool
    tier: str = "C"
    unit: str | None = None
    vocab: tuple[str, ...] = ()
    doc: str = ""
    fatpy: str = ""
    when: str = ""
    #: extra attributes of the value object: name -> (kind, unit or vocabulary)
    extras: tuple[tuple[str, str, object], ...] = ()
    #: extra attributes required whenever a value is given
    required_extras: tuple[str, ...] = ()
    #: string tokens accepted in place of a number (``room`` for a temperature)
    tokens: tuple[str, ...] = ()
    #: predicate (``TIER_A_RULES``) under which the field becomes tier A
    tier_a_if: str = ""


@dataclass(frozen=True)
class Group:
    """An object of named fields."""

    fields: dict = field(default_factory=dict)
    tier: str = "C"
    doc: str = ""
    when: str = ""
    tier_a_if: str = ""


@dataclass(frozen=True)
class ListOf:
    """A list of value objects or groups."""

    item: object = None
    tier: str = "C"
    doc: str = ""
    when: str = ""
    tier_a_if: str = ""


@dataclass(frozen=True)
class MapOf:
    """An object whose keys are free (chemical element symbols) and whose values share a type."""

    item: object = None
    tier: str = "C"
    doc: str = ""
    when: str = ""
    tier_a_if: str = ""


def _num(unit, tier="C", doc="", **kw):
    return Leaf("number", tier=tier, unit=unit, doc=doc, **kw)


def _enum(vocab, tier="C", doc="", **kw):
    return Leaf("enum", tier=tier, vocab=tuple(vocab), doc=doc, **kw)


def _text(tier="C", doc="", **kw):
    return Leaf("text", tier=tier, doc=doc, **kw)


_ROUGHNESS_EXTRAS = (
    ("method", "enum", ROUGHNESS_METHODS),
    ("direction", "enum", ROUGHNESS_DIRECTIONS),
    ("location", "text", None),
    ("n_measurements", "integer", None),
    ("evaluation_length", "number", "mm"),
)


def _surface_side(when: str = "") -> Group:
    return Group(
        {
            "finish": _enum(
                SURFACE_FINISHES,
                "B",
                "finish of this surface; tier A for additive and cast conditions",
                fatpy="surf_finish",
                tier_a_if="additive_or_cast",
            ),
            "roughness": Group(
                {
                    name: _num("um", doc=doc, fatpy=key, extras=_ROUGHNESS_EXTRAS)
                    for name, doc, key in (
                        ("Ra", "arithmetic mean roughness (ISO 4287 / 21920)", "surf_roughness_Ra"),
                        ("Rz", "maximum height of the profile", "surf_roughness_Rz"),
                        ("Rt", "total height of the profile", ""),
                        ("Rv", "maximum profile valley depth", ""),
                        ("Sa", "areal arithmetic mean height (ISO 25178)", ""),
                        ("Sz", "areal maximum height", ""),
                        ("Sv", "areal maximum valley depth", ""),
                    )
                },
                "B",
                "roughness parameters, all in um; tier A for an additive as-built surface",
                tier_a_if="am_as_built",
            ),
        },
        "B",
        "state of one surface of the gauge section",
        when=when,
    )


_HIP = Group(
    {
        "applied": Leaf("bool", "A", doc="hot isostatic pressing applied"),
        "temperature": _num("degC"),
        "pressure": _num("MPa"),
        "time": _num("h"),
    },
    "A",
    "hot isostatic pressing",
)

_HT_STEP = Group(
    {
        "type": _enum(HEAT_TREATMENT_TYPES, "A", "kind of step"),
        "temperature": _num("degC"),
        "time": _num("h"),
        "cooling": _enum(COOLING),
        "atmosphere": _enum(ATMOSPHERES),
    },
    doc="one heat-treatment step, in the order applied",
)

ADDITIVE = Group(
    {
        "process": _enum(
            AM_PROCESSES,
            "A",
            "ISO/ASTM 52900 designation",
            extras=(("trade_name", "text", None),),
        ),
        "machine": _text("B", "manufacturer and model; part of the AM batch key"),
        "feedstock": Group(
            {
                "kind": _enum(FEEDSTOCK_KINDS, "B"),
                "powder": Group(
                    {
                        "producer": _text(),
                        "atomisation": _enum(ATOMISATION),
                        "D10": _num("um"),
                        "D50": _num("um"),
                        "D90": _num("um"),
                        "size_range": _text(doc="nominal size range as printed"),
                        "reuse": _text(doc="virgin, recycled, number of cycles"),
                    }
                ),
                "wire": Group({"designation": _text(), "diameter": _num("mm")}),
            },
            "B",
        ),
        "parameters": Group(
            {
                "set_id": _text("B", "label of one parameter set; part of the AM batch key"),
                "layer_thickness": _num("um", "B"),
                "power": _num("W", "B"),
                "scan_speed": _num("mm/s", "B"),
                "hatch_spacing": _num("um", "B"),
                "spot_size": _num("um"),
                "volumetric_energy_density": _num(
                    "J/mm^3", doc="P / (v h t); a derived value is recomputed by the validator"
                ),
                "scan_strategy": _enum(
                    SCAN_STRATEGIES,
                    extras=(("rotation_deg", "number", "deg"), ("contour_passes", "integer", None)),
                ),
                "preheat_temperature": _num("degC"),
                "atmosphere": _enum(ATMOSPHERES, extras=(("oxygen_ppm", "number", "ppm"),)),
                "wire_feed_speed": _num("m/min"),
                "travel_speed": _num("mm/s"),
                "current": _num("A"),
                "voltage": _num("V"),
                "heat_input": _num("kJ/mm"),
                "interpass_temperature": _num("degC"),
            },
            "B",
            "process parameters of one set",
        ),
        "build": Group(
            {
                "orientation": _enum(
                    BUILD_ORIENTATIONS,
                    "A",
                    "specimen axis relative to the build direction Z: vertical = axis parallel "
                    "to Z",
                    extras=(("angle_deg", "number", "deg"),),
                ),
                "supports": _enum(SUPPORTS, "B"),
                "near_net": _enum(NEAR_NET, "B"),
                "machining_allowance": _num(
                    "mm",
                    doc="stock removed per surface; tier A when a surface is finished",
                    tier_a_if="am_finished",
                ),
                "job": _text(doc="build job or batch id"),
            },
            "A",
        ),
        "post": Group(
            {
                "stress_relief": Leaf(
                    "bool", "A", doc="stress relief applied (step in heat_treatment.steps)"
                ),
                "hip": _HIP,
                "removal": _enum(REMOVAL),
                "surface_treatment": ListOf(_enum(SURFACE_TREATMENTS), "B"),
            },
            "A",
        ),
        "surface_condition": Group(
            {
                "outer": _enum(AM_SURFACE_CONDITIONS, "A", "outer surface; grouping key"),
                "inner": _enum(
                    AM_SURFACE_CONDITIONS,
                    "A",
                    "inner surface of hollow specimens; grouping key",
                    when="hollow",
                ),
            },
            "A",
            "surface condition per surface: as-built and finished AM are never pooled",
        ),
        "defects": Group(
            {
                "relative_density": _num("%", extras=(("method", "enum", DENSITY_METHODS),)),
                "porosity": _num("%", extras=(("method", "enum", DENSITY_METHODS),)),
                "sqrt_area_max": _num(
                    "um",
                    doc="Murakami sqrt(area) of the largest defect",
                    extras=(("basis", "enum", DEFECT_SIZE_BASIS),),
                ),
                "extreme_value": Group(
                    {
                        "distribution": _enum(EXTREME_VALUE),
                        "location": _num("um"),
                        "scale": _num("um"),
                        "control_volume": _num("mm^3"),
                        "return_period": _num("-"),
                    }
                ),
                "analysis_method": _enum(
                    DEFECT_ANALYSIS,
                    doc="tier A when a defect value is given",
                    tier_a_if="defects_given",
                    extras=(("voxel_size", "number", "um"), ("inspected_area", "number", "mm^2")),
                ),
                "types": ListOf(_enum(AM_DEFECT_TYPES)),
            },
            "B",
        ),
        "initiation": Group(
            {
                "site": _enum(
                    AM_INITIATION,
                    "B",
                    "dominant crack initiation site; ranking-stratum key",
                    fatpy="ci_site",
                    extras=(("fraction_surface", "number", "%"),),
                )
            },
            "B",
        ),
    },
    "A",
    "additively manufactured material",
    when="route:additive",
)

WELDED = Group(
    {
        "process": _enum(WELD_PROCESSES, "A", "ISO 4063 number and name"),
        "joint": Group(
            {
                "type": _enum(JOINT_TYPES, "A"),
                "passes": Leaf("integer"),
                "position": _text(doc="ISO 6947 position"),
                "preparation": _text(),
            },
            "A",
        ),
        "zone": _enum(WELD_ZONES, "A", "zone the specimens sample; grouping key"),
        "base_metal": Group(
            {
                "designation": _text(),
                "condition_ref": _text(doc="id of a base-metal condition, possibly elsewhere"),
            },
            "B",
        ),
        "filler": Group({"designation": _text(), "standard": _text()}, "B"),
        "shielding_gas": _text(doc="ISO 14175"),
        "heat_input": _num("kJ/mm", "B"),
        "preheat_temperature": _num("degC"),
        "interpass_temperature": _num("degC"),
        "post_weld_treatment": ListOf(
            _enum(POST_WELD), "A", "post-weld treatments in order; grouping key"
        ),
        "misalignment": Group(
            {
                "axial": _num("mm"),
                "angular": _num("deg"),
                "k_m": _num("-", doc="misalignment stress magnification factor"),
                "basis": _enum(MISALIGNMENT_BASIS),
                "secondary_bending_included": Leaf("bool"),
            },
            "A",
        ),
        "toe_geometry": Group(
            {
                "toe_radius": _num("mm"),
                "flank_angle": _num("deg"),
                "reinforcement_height": _num("mm"),
                "basis": _enum(MISALIGNMENT_BASIS),
            },
            "B",
        ),
        "quality_level": _enum(QUALITY_LEVELS, extras=(("ndt", "text", None),)),
        "specimen_extraction": _enum(SPECIMEN_EXTRACTION, "B"),
        "hardness_profile": _text(doc="reference to a figure or table"),
        "stress_definition": _enum(WELD_STRESS_DEFINITIONS, "A", "stress the tests report"),
    },
    "A",
    "welded material (weld metal, heat-affected zone, welded joint)",
    when="route:welded",
)

CAST = Group(
    {
        "process": _enum(CAST_PROCESSES, "A"),
        "section_thickness": _num("mm", "B"),
        "casting_modulus": _num("cm"),
        "extraction_position": _text(),
        "graphite": Group(
            {"nodularity": _num("%", "B"), "nodule_count": _num("1/mm^2"), "form_size": _text()},
            "B",
        ),
        "matrix": _enum(CAST_MATRICES, "B", extras=(("pearlite_fraction", "number", "%"),)),
        "sdas": _num("um", doc="secondary dendrite arm spacing (Al castings)"),
        "defects": Group(
            {
                "porosity": _num("%", extras=(("method", "enum", DENSITY_METHODS),)),
                "sqrt_area_max": _num("um", extras=(("basis", "enum", DEFECT_SIZE_BASIS),)),
                "analysis_method": _enum(
                    DEFECT_ANALYSIS, doc="tier A when a defect value is given",
                    tier_a_if="defects_given",
                ),  # fmt: skip
                "types": ListOf(_enum(CAST_DEFECT_TYPES)),
            },
            "B",
        ),
        "hip": Group(dict(_HIP.fields), "C"),
        "initiation": Group({"site": _enum(CAST_INITIATION, "B", fatpy="ci_site")}, "B"),
        "calibration_basis": _enum(CALIBRATION_BASIS),
    },
    "A",
    "cast material",
    when="route:cast",
)

CONDITION = Group(
    {
        "material_family": _enum(MATERIAL_FAMILIES, "A", "material family (d147)"),
        "material_subfamily": _enum(MATERIAL_SUBFAMILIES, "B", "non-gating refinement"),
        "designation": Group(
            {
                "name": _text("A", "grade as printed", fatpy="material_name"),
                "standard": _text("B"),
                "number": _text("B", "material number (e.g. 1.7225)"),
                "equivalents": Leaf("text_list", "C"),
                "condition_code": _text("B", "delivery or temper code (+QT, T651)"),
            },
            "A",
        ),
        "composition": MapOf(_num("%", doc="wt%"), doc="chemical composition by element"),
        "production_route": _enum(
            PRODUCTION_ROUTES,
            "A",
            "published = stated in the source; derived = inferred (e.g. from the designation)",
            fatpy="manufacturing_method",
        ),
        "product_form": _enum(
            PRODUCT_FORMS,
            "B",
            "semi-finished product; tier A for wrought material",
            extras=(("dimension", "number", "mm"),),
            tier_a_if="wrought",
        ),
        "specimen_orientation": _enum(SPECIMEN_ORIENTATIONS),
        "heat_treatment": Group(
            {
                "steps": ListOf(_HT_STEP, "B"),
                "temper_designation": _text(),
            },
            "B",
        ),
        "hardness": Leaf(
            "number",
            "B",
            doc="hardness number; the scale is an attribute",
            fatpy="hardness",
            extras=(("scale", "enum", HARDNESS_SCALES), ("location", "text", None)),
            required_extras=("scale",),
        ),
        "microstructure": Group(
            {
                "description": _text(),
                "grain_size": _num("um", fatpy="grain_size"),
                "phases": _text(fatpy="phase_composition"),
            }
        ),
        "monotonic": Group(
            {
                "E": _num("MPa", "A", "Young's modulus (checked copy)", fatpy="elastic_modulus"),
                "nu": _num("-", "A", "Poisson's ratio (checked copy)", fatpy="poissons_ratio"),
                "Su": _num(
                    "MPa", "A", "ultimate tensile strength (checked copy)",
                    fatpy="ult_tensile_strength",
                ),  # fmt: skip
                "Sy": _num(
                    "MPa",
                    "A",
                    "yield strength (checked copy)",
                    fatpy="yield_strength",
                    extras=(("definition", "enum", SY_DEFINITIONS),),
                ),
                "G": _num("MPa"),
                "elongation_A": _num("%"),
                "reduction_Z": _num("%"),
                "sigma_T": _num("MPa", doc="true fracture strength"),
                "K_Ic": _num("MPa m^0.5", fatpy="fract_toughness"),
                "K_prime": _num("MPa"),
                "n_prime": _num("-"),
            },
            "A",
        ),
        "reported_estimates": ListOf(
            _num(
                "MPa",
                doc="estimates printed by the source that are not test results (never a limit)",
                extras=(("kind", "text", None),),
                required_extras=("kind",),
            )
        ),
        "additive": ADDITIVE,
        "welded": WELDED,
        "cast": CAST,
    },
    doc="one material condition (material state)",
)

SPECIMEN = Group(
    {
        "kind": _enum(SPECIMEN_KINDS, "A"),
        "geometry": _enum(SPECIMEN_GEOMETRIES, "A", fatpy="specimen_design"),
        "dimensions": Group(
            {
                "d_outer": _num("mm"),
                "d_inner": _num("mm"),
                "d_gauge": _num("mm", doc="minimum diameter of an hourglass"),
                "gauge_length": _num("mm"),
                "width": _num("mm"),
                "thickness": _num("mm"),
            },
            "B",
            "gauge-section dimensions (FatPy specimen_dims)",
        ),
        "surface": Group(
            {
                "outer": _surface_side(),
                "inner": _surface_side(when="hollow"),
                "residual_stress": ListOf(
                    _num(
                        "MPa",
                        doc="tier A for welded and additive as-built conditions",
                        fatpy="residual_stresses",
                        extras=(
                            ("direction", "enum", RESIDUAL_STRESS_DIRECTIONS),
                            ("depth", "number", "um"),
                            ("method", "enum", RESIDUAL_STRESS_METHODS),
                        ),
                    ),
                    "B",
                    tier_a_if="welded_or_am_as_built",
                ),
            },
            "B",
        ),
    },
    doc="one specimen type",
)

TEST_CONDITIONS = Group(
    {
        "temperature": _num("degC", "A", fatpy="test_temp", tokens=("room",)),
        "environment": _enum(ENVIRONMENTS, "B", fatpy="env_conditions"),
        "control_mode": _enum(CONTROL_MODES, "A"),
        "machine": _enum(TEST_MACHINES),
        "frequency": _num("Hz", "B", fatpy="load_freq"),
        "waveform": _enum(WAVEFORMS, "B"),
        "failure_criterion": _enum(
            FAILURE_CRITERIA,
            "A",
            extras=(("threshold_pct", "number", "%"), ("crack_length", "number", "mm")),
        ),
        "life_unit": _enum(
            LIFE_UNITS,
            "A",
            "unit of the lives in the source; data files store cycles (reversals are halved)",
        ),
        "runout_criterion": Group(
            {"cycles": _num("cycles"), "rule": _text()},
            "B",
        ),
        "limit_reference_life": _num("cycles", doc="FatPy feedback: fat_lim_ref_life"),
        "stress_definition": _enum(STRESS_DEFINITIONS, "A"),
        "standard": _text(),
    },
    "A",
    "dataset defaults; per-test values stay in the data files",
)

#: predicates that raise a field to tier A (evaluated by ``multifat.imp.metadata``)
TIER_A_RULES = {
    "wrought": "the condition is wrought",
    "additive_or_cast": "the condition is additive or cast",
    "am_as_built": "the additive surface condition of this surface is as-built",
    "am_finished": "an additive surface condition is finished (machined, ground, polished...)",
    "defects_given": "a defect value (density, porosity, sqrt_area_max) is given",
    "welded_or_am_as_built": "the condition is welded, or additive with an as-built surface",
}
#: predicates that make a field applicable at all
WHEN_RULES = {
    "route:additive": "the condition is additive",
    "route:welded": "the condition is welded",
    "route:cast": "the condition is cast",
    "hollow": "a specimen type (of the condition) is hollow",
    "digitised": "the per-test values were read off figures (test_data.basis = digitised)",
}

TEST_DATA = Group(
    {
        "basis": _enum(
            DATA_BASIS,
            "A",
            "how the per-test values were obtained; one basis per dataset (never mixed)",
        ),
        "extraction_method": _enum(
            EXTRACTION_METHODS,
            "A",
            "vector: PDF drawing paths; raster: page image",
            when="digitised",
        ),
        "source_figure": _text("A", "figure(s) the points were read from", when="digitised"),
        "uncertainty_stress": _num(
            "%", "A", "1-sigma uncertainty of a digitised stress", when="digitised"
        ),
        "uncertainty_log10_N": _num(
            "-", "A", "1-sigma uncertainty of a digitised log10 N_f", when="digitised"
        ),
        "runout_verification": _text(
            "A", "how every run-out flag was checked by hand", when="digitised"
        ),
        "tool": _text(doc="extractor and version", when="digitised"),
        "validation": _text(
            doc="cross-check of the extraction (printed fit, table, second extractor)",
            when="digitised",
        ),
    },
    "A",
    "origin of the per-test values in the data files",
)

#: the per-dataset sections whose content is a field tree (the rest is structural)
SECTIONS = {
    "conditions": CONDITION,
    "specimen_types": SPECIMEN,
    "test_conditions": TEST_CONDITIONS,
    "test_data": TEST_DATA,
}
BATCH = Group(
    {
        "heat_or_lot": _text(),
        "supplier": _text(),
        "laboratory": _text(),
    },
    doc="material batch identity",
)
