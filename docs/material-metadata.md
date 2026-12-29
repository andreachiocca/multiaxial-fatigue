# Material and specimen metadata

Every dataset of `Experimental_Data/` has one metadata file that describes its material, its
specimens and its tests in machine-readable form (decision d170, schema version 1):

- plain workbook `Experimental_Data/<stem>.xlsx`: `Experimental_Data/metadata/<stem>.metadata.json`;
- notched dataset `Experimental_Data/notched/<name>/`: `metadata.json` beside its CSV files.

Base material (wrought, cast), additively manufactured material and welded material have
different properties and failure drivers (d165, d166). Additive and welded material depend on many
more parameters: process and machine, parameter set, build orientation, post-treatment, surface
state per surface, defects, weld zone, post-weld treatment, misalignment. The metadata file records
them so that datasets can be placed in the right pooling group without reading free text.

The field table, with every vocabulary, unit and tier, is generated:
[material-metadata-fields.md](material-metadata-fields.md). The JSON Schema for external tools
and FatPy is [schemas/material-metadata-v1.schema.json](schemas/material-metadata-v1.schema.json).
Both come from `multifat.imp.metadata_vocab`, the single definition of the model; the validator is
`multifat.imp.metadata` (standard library only).

## What metadata is not

Metadata describes a dataset; it never feeds a number.

- The importer, the calibration and the models do not read metadata files. They are not merged
  into `block["material"]`, so no `dataset_fingerprint` and no output changes when a file is added
  or edited (`tests/test_material_metadata_data.py` loads a workbook without its metadata and
  finds the recorded fingerprint).
- The numeric model inputs stay where they are: E, nu, Su, Sy, the fatigue limits and the
  `Material class` in the workbook Summary (with its overlay) or in the notched `summary.csv`.
  The metadata file holds a *checked copy* of E, nu, Su, Sy and of the material family, with the
  provenance status that the workbooks lack; a test requires the copy to equal the imported value.
- During the transition (this schema version), `Experimental_Data/production_routes.json` and the
  route columns of the notched `summary.csv` and `geometry.csv` remain the source of the
  production route; the metadata files must agree with them (same test). Retiring those records
  in favour of the metadata files is the next migration step.

## File structure

```json
{
  "schema_version": 1,
  "dataset": {"id": "30_18Ni300_LPBF_Karolczuk", "kind": "workbook",
              "material_id": "18Ni300_LPBF_Karolczuk"},
  "sources": [{"id": "S1", "kind": "paper", "citation": "...", "doi": "10.1016/..."}],
  "curation": {"created": "2026-12-28", "basis": "...", "checked_against": []},
  "batch": {"heat_or_lot": {"value": "charge 2", "status": "published", "source": "S2: Table 2"}},
  "conditions": [{"id": "C1", "material_family": {}, "production_route": {}, "additive": {}}],
  "specimen_types": [{"id": "tube", "condition": "C1", "geometry_ref": "all rows"}],
  "test_conditions": {"failure_criterion": {}, "life_unit": {}},
  "open_questions": [{"field": "conditions[C1].product_form", "question": "..."}]
}
```

- `dataset.id` is the workbook stem or the notched folder name; `material_id` is the workbook
  material ID (stem without its ordering prefix).
- `sources` are numbered `S1`, `S2`, ...; every `source` string of a value names one of them.
- A **condition** is one material state. A plain workbook has exactly one (one batch, one state,
  d101 and d105): as-built and machined specimens of one paper are two workbooks. A notched
  dataset has one condition, or one per material state when its summary says `mixed` (the Braun
  2022 set has ten: grade and zone).
- A **specimen type** names its condition. In a notched dataset the ids are the
  `specimen_type` values of `geometry.csv`; in a workbook with several types, `geometry_ref`
  selects the Dataset rows of each (`{"column": ..., "equals": ...}`), otherwise `"all rows"`.
- `test_conditions` are dataset defaults; per-test values (frequency, run-out flag) stay in the
  data files.

## Value objects and provenance

Every leaf is a value object:

```json
{"value": 450, "unit": "W", "status": "published", "source": "S1: p.13"}
{"min": 1500, "max": 2000, "unit": "mm/s", "status": "published", "source": "S1: p.13"}
{"value": 0.3, "unit": "-", "status": "assumed", "note": "not given by the paper (d167)"}
{"status": "not_reported", "source": "S1: Section 2", "note": "forging not stated"}
```

| `status` | Meaning | Required with it |
|---|---|---|
| `published` | printed in the source | `source` |
| `derived` | computed from printed values, or inferred | `source`, the formula or reasoning in `note` |
| `assumed` | a value the repository declares | the reason in `note` |
| `decision` | a maintainer ruling | its decision id (`dNNN`) in `note` |
| `not_reported` | the source was read and does not give it | the `source` that was checked; no value |
| `digitised` | read off a figure of the source | `source` naming the figure |

- Units are canonical per field (MPa, `um` for micrometres, `degC`, `h`, `Hz`, `W`, `mm/s`,
  `J/mm^3`, `%`, ...); a value given in other units is converted, with status `derived`.
- A `source` string is `S<n>` or `S<n>: <locator>`; a locator may continue after a semicolon,
  and every further `S<n>` part must also name a source.
- A group or a list (for example `test_conditions`, `welded.misalignment`) may be replaced as a
  whole by a `not_reported` value object.
- Extra attributes are declared per field (`Sy.definition`, `hardness.scale`,
  `additive.process.trade_name`, `build.orientation.angle_deg`, roughness `method`, ...).

## Tiers

- **A, must be addressed.** A value or `not_reported`; an absent tier A field is a validation
  error. Some fields are tier A only under a rule: the route blocks for their route,
  `product_form` for wrought material, the surface finish for additive and cast material, the
  inner surface for hollow specimens, the machining allowance for a finished AM surface, the
  roughness of an AM as-built surface, the residual stresses of welded and AM as-built material,
  the defect analysis method when a defect value is given.
- **B, should be addressed.** Counted by `completeness()`; the count of addressed fields per
  dataset (`tests/data/metadata_completeness.json`) may only go up.
- **C, optional.**

Required means *addressed*, not *known*: `not_reported` separates "the paper does not say" from
"not yet extracted" (absent).

The files written at the migration of 28 December 2026 have tier A gaps that need the sources to
be read again (test temperature, control mode, failure criterion, life unit, stress definition,
specimen geometry, ...). They are frozen in `tests/data/metadata_tier_a_baseline.json`: an entry
may only be removed (fill the field, or mark it `not_reported` after reading the source). A dataset
added afterwards has no entry, so its metadata file must be complete at tier A when it is merged.
For additive and welded datasets this is the maintainer's rule: Tier A metadata before any new
AM or welded import is merged (d170).

## Route blocks

**`additive`** (route `additive`): ISO/ASTM 52900 `process`, `machine`, `feedstock`, the
`parameters` of one set (`set_id`, layer thickness, power, scan speed, hatch spacing, energy
density, scan strategy, ...), `build` (orientation relative to the build direction, supports,
near-net or machined from a blank, machining allowance), `post` (stress relief, HIP, surface
treatments), `surface_condition` with **`outer` and `inner` recorded separately** (inner for
hollow specimens), `defects` (density, porosity, `sqrt_area_max` with its basis, extreme-value
parameters, analysis method, defect types) and `initiation.site`.

**`welded`** (route `welded`): ISO 4063 `process`, `joint`, `zone` (`WM`, `HAZ`, `fusion line`,
`joint`, `BM`), base metal, filler, heat input, `post_weld_treatment` (a list, in order),
`misalignment` (axial, angular, `k_m`, basis), toe geometry, quality level, specimen extraction and
the `stress_definition` the tests report.

**`cast`** (route `cast`): casting `process`, section thickness, graphite (nodularity), matrix,
defects, HIP, `initiation.site` and the `calibration_basis` of the notched record.

## Test conditions

Temperature (or `room`), environment, control mode, machine, frequency, waveform, failure
criterion (with its threshold, e.g. a 20 % stiffness drop), run-out criterion, reference life of a
fatigue limit, stress definition and standard. **`life_unit`** is tier A: the unit in which the
source reports lives, `cycles` or `reversals`. The data files always store cycles to failure; a
source in reversals (2N_f) is halved at import.

Per test, a notched `tests.csv` may carry two optional trailing columns: `ci_site` (crack
initiation site: `outer surface`, `inner surface`, `subsurface`, `internal`, `notch root`,
`unknown`) and `sqrt_area_um` (Murakami sqrt(area) of the initiating defect, in um), validated by
`multifat.imp.notched`. A workbook builder may add the same information to the Dataset sheet in
columns the importer does not read.

## Digitised data (maintainer, 29 December 2026)

Per-test values read off figures are *digitised*, a provenance distinct from printed
(`published`), computed (`derived`) and declared (`assumed`) values. The section `test_data`
(tier A) says how the per-test values of a dataset were obtained:

- `basis`: `tabulated` (tables, deposits, databases), `digitised`, or `fitted curves only`
  (the source prints only fitted curves, kept in `curves.csv`). **One basis per dataset:
  digitised and tabulated tests are never mixed in one dataset**; a paper with both gives two
  datasets.
- For a digitised dataset, tier A: `extraction_method` (`vector`: the PDF drawing paths;
  `raster`: the page image), `source_figure`, the 1-sigma uncertainties `uncertainty_stress` (%)
  and `uncertainty_log10_N`, and `runout_verification` (how every run-out flag was checked by
  hand). Optional: `tool`, `validation` (the cross-check: a printed fit reproduced, a table, a
  second extractor).
- Per point, a notched `tests.csv` may carry `u_stress_pct` and `u_log10_N` (1-sigma); only a
  digitised dataset may.

Rules:

- digitised datasets are **never used in paper-reproduction tests** (`tests/methods/`,
  `tests/data/papers/`); `tests/test_material_metadata_data.py` checks it;
- an evaluation may use them, but then reports its results **with and without** the digitised
  datasets (`multifat.imp.metadata.digitised_datasets` lists them).

Recommended uncertainties (1 sigma), from a blind validation of two extractors on 16 figures of 5
papers whose data are also tabulated (vector: stress scatter 0.10-0.17 %, log10 N 0.0001-0.002,
99-100 % of the points found; raster at 300 dpi: 0.13-0.27 %, 0.001-0.006, 88-100 %):

| Extraction | u(S) | u(log10 N) | Note |
|---|---|---|---|
| vector, symmetric markers (circle, square, diamond) | 0.5 % | 0.005 | covers the measured anchor bias (<= 0.5 %) |
| vector, triangles with unverified anchor convention | 2 % | 0.005 | bbox centre or centroid: offset h/6, 2.1 % measured |
| raster, native image >= 300 dpi, isolated markers | 1 % | 0.01 | includes systematic offsets up to 1.4 % (1 panel of 9) |
| raster, overlapping markers separated (k-means, template) | 1 % | 0.03 | |
| raster, triangles with unverified anchor convention | 2.5 % | 0.01 | |

Run-out flags are always verified by hand: vector extraction finds drawn arrows reliably (9 true,
1 false, 6 missed, 5 of them without an arrow in the figure), raster extraction poorly (3 of 14).
A figure-table comparison also reveals figure inconsistencies (swapped tests, missing arrows,
series classified differently), which are recorded, not corrected silently.

The migration marked four existing datasets digitised from their records (`27_AISI316L_Braun`,
`1_Ti6Al4V_Meneghetti`, `15_Ti6Al4V_Berto`, `En3B_SusmelTaylor2007`); their extraction method and
uncertainties are not recorded (tier A baseline). `6_42CrMo4_Santus` mixes digitised (Santus 2018)
and author-supplied (Benedetti 2022) tests: an open question for the maintainer.

## Pooling keys

`multifat.imp.metadata` derives the keys of the design from a condition:

- `ranking_stratum(doc, condition)` (L2): one ranking or pooled statistic per stratum. The route
  (wrought and cast apart, d169); for additive material the process family (PBF, DED), the outer
  surface class (as-built or finished: never pooled) and HIP; for welded material the zone, the
  post-weld treatment and the stress definition; for cast material the initiation site.
- `calibration_key(doc, condition)` (L3): what one calibration, and a cross-batch transfer, may
  not mix. Dataset, route, grade and heat-treatment state; for additive material also the
  **machine and the parameter set**, the build orientation, the post-treatment and the surface
  condition of each surface (one AM batch per machine and parameter set); for welded material the
  process, joint, zone, post-weld treatment and misalignment basis.

No guard calls them yet: the existing guards (`production_route.single_route`,
`notched.require_one_material`, `require_one_route_family`) are unchanged in this schema version.

## Adding a dataset

```bash
uv run python tools/generate_metadata_skeleton.py Experimental_Data/31_New.xlsx
uv run python tools/generate_metadata_skeleton.py Experimental_Data/notched/NewSet
```

The skeleton holds what the repository records say (sources, material family, production route,
copies of E, nu, Su, Sy as imported, one specimen type per geometry row) and prints a to-do list:
the free-text process notes to split by hand into the structured fields, and the tier A fields
still missing. An existing file is never overwritten (`--stdout` prints instead). Complete the file
from the paper, with a source and a status for every value, then run:

```bash
uv run pytest tests/test_material_metadata_data.py -q
uv run python tools/generate_metadata_docs.py --check
```

After a change of `multifat.imp.metadata_vocab`, regenerate the field table and the JSON Schema
with `uv run python tools/generate_metadata_docs.py`.

## FatPy names

Leaf names are the standard symbols where one exists (`Ra`, `Rz`, `Sa`, `sqrt_area_max`, `k_m`,
`E`, `nu`, `Su`, `Sy`) and otherwise words built from the FatPy abbreviation list. The FatPy key
of each field that has one is in the field table and in the *FatPy nomenclature* table of
[notation.md](notation.md); missing keys are proposed in
[research/fatpy-nomenclature-v01-feedback.md](research/fatpy-nomenclature-v01-feedback.md).
