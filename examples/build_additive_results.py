"""Build the separate table of the additively manufactured dataset (decision d169).

The methods are run on ``30_18Ni300_LPBF_Karolczuk`` alone: its own calibration (plane constants
from its own R = -1 tension and torsion failures), its own design set and master curve, never pooled
with wrought material (decisions d165, d166). The statistics come from the code of the homepage
ranking with its route filter set to ``additive`` (``build_load_error_ranking.build(route=...)``),
so the table holds the additive route only and the base ranking holds none of it.

Regenerate after any model or dataset change:

    uv run multifat-pipeline Experimental_Data/30_18Ni300_LPBF_Karolczuk.xlsx --models all \
        --jobs 4 --results-dir <tmp_dir>
    uv run python examples/build_additive_results.py <tmp_dir>

Writes ``examples/data/additive/additive_load_error.csv`` (one row per method: n, mean, SD and RMS
of the load-equivalent error ``Error_load`` on the assessed failures, share within +-20 % of the
load), its provenance manifest, ``additive_skipped.csv`` (the methods the pipeline skipped and
why, from ``<MAT>_run_report.tsv``) and the page ``docs/additive-results.md``. Check that the
committed files match the current models, workbook and each other:

    uv run python examples/build_additive_results.py --check

Caveat (Karolczuk et al. 2024; PROVENANCE): every crack starts at a surface defect of the
unmachined L-PBF tubes, the axial S-N data flatten at about 475 MPa between 4e4 and 1e6 cycles, and
the workbook has no Summary fatigue limit (Sigm1, Taum1 empty): methods that need them are skipped.
"""

from __future__ import annotations

import argparse
import csv
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from examples.build_load_error_ranking import build  # noqa: E402
from examples.homepage_data import check_manifest, in_route, write_manifest  # noqa: E402
from examples.style import DATA_DIR  # noqa: E402

ROUTE = "additive"
#: additive datasets evaluated, each on its own (one row block per material, never pooled)
MATERIALS: tuple[str, ...] = ("18Ni300_LPBF_Karolczuk",)
OUT_DIR = DATA_DIR / "additive"
TABLE_CSV = OUT_DIR / "additive_load_error.csv"
SKIPPED_CSV = OUT_DIR / "additive_skipped.csv"
DOC = REPO_ROOT / "docs" / "additive-results.md"


def route_problems(materials=MATERIALS) -> list[str]:
    """Reasons ``materials`` are not all of the additive route (empty: one route)."""
    return [f"{m}: not of the {ROUTE!r} route (d166)" for m in materials if not in_route(m, ROUTE)]


def _not_scored(results_dir: Path, material: str, method: str) -> str:
    """Why a method that ran has no cell in the table (the ranking's rules, d125)."""
    path = results_dir / f"{method}_{material}.csv"
    if not path.is_file():
        return "no result file"
    frame = pd.read_csv(path)
    assessed = frame[frame["Flag"] == 1]
    errors = pd.to_numeric(assessed.get("Error_load"), errors="coerce")
    finite = int(np.isfinite(errors).sum()) if errors is not None else 0
    if finite == 0:
        native = pd.to_numeric(assessed.get("Nf_native"), errors="coerce")
        zero = native is not None and len(native) and bool((native == 0).all())
        return "no finite load error on any assessed test" + (
            " (native life 0 on every test)" if zero else ""
        )
    if finite < len(assessed):
        return (
            f"non-finite load error on {len(assessed) - finite} of {len(assessed)} assessed tests"
        )
    return f"fewer than 3 assessed tests ({finite})"


def skipped_methods(results_dir: Path, scored: pd.DataFrame) -> list[dict]:
    """Base methods skipped, failed or left without a cell on each additive material, and why."""
    rows = []
    for material in MATERIALS:
        report = results_dir / f"{material}_run_report.tsv"
        frame = pd.read_csv(report, sep="\t", dtype=str).fillna("")
        have = set(scored.loc[scored["Material"] == material, "Method"].astype(str))
        for r in frame.itertuples(index=False):
            model, status, reason = str(r.model), str(r.status), str(r.reason)
            if model.endswith("_ext") or model in have:
                continue
            if status == "ok":
                status, reason = "not scored", _not_scored(results_dir, material, model)
            rows.append(dict(Material=material, Method=model, Status=status, Reason=reason))
    return sorted(rows, key=lambda r: (r["Material"], r["Method"]))


def _csv_text(rows: list[dict], columns: list[str]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=columns, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def _reason(text: str) -> str:
    """One line of a skip reason for the markdown table."""
    return " ".join(str(text).split()).replace("|", "/")


def markdown(table: pd.DataFrame, skipped: list[dict]) -> str:
    """The page ``docs/additive-results.md`` from the committed table and skip list."""
    lines = [
        "# Additively manufactured material: separate results",
        "",
        "<!-- Generated by examples/build_additive_results.py; do not edit by hand. -->",
        "",
        "**Additively manufactured, not part of the base ranking.** Base, additively manufactured",
        "and welded material are never pooled ([d165](decision-log.md#d165),",
        "[d166](decision-log.md#d166)): this table is evaluated on its own",
        "([d169](decision-log.md#d169)). Each method is calibrated on the dataset's own tests (plane",
        "constants from its R = -1 tension and torsion failures) and assessed with its own master",
        "curve, fitted on its own R = -1 uniaxial design set; nothing is taken from wrought",
        "material, and these numbers are not comparable cell by cell with the",
        "[homepage ranking](../README.md#which-criterion-misjudges-the-load-least).",
        "",
        "Cells: the load-equivalent error $e_L = \\ln(1/s^*)$ on the assessed failures, as in the",
        "ranking (n, mean, SD, RMS and share within ±20 % of the load), rows ordered by RMS.",
        "",
        "**Defect-driven caveat.** The specimens are unmachined L-PBF tubes of EOS MS1 maraging",
        "steel (18Ni300), aged 490 °C for 6 h; every crack starts at a surface defect (Karolczuk",
        "et al. 2024). The axial S-N data flatten at about 475 MPa between 4e4 and 1e6 cycles, so a",
        "single power-law master curve misfits the long lives, and the papers print no fatigue",
        "limit from tests: the Summary limits Sigm1 and Taum1 are empty, so every method that needs",
        "them is skipped (list below). Most lives are below 1e5 cycles. The scores measure how a",
        "criterion fits a defect-dominated material calibrated on itself, not its accuracy on base",
        "material.",
        "",
        "Methods with calibrated plane constants (FS, FIN, LI, MSWT, MGSE_ZHU) are scored on fewer",
        "tests: their calibration also uses the R = -1 torsion failures, which are then design",
        "tests, not assessed. The workbook gives no strain-life constants, and the uniform material",
        "law is refused here: at $S_u/E = 0.0111 \\ge 0.011$ it would give",
        "$\\psi = 1.375 - 125\\,S_u/E < 0$, hence $\\varepsilon'_f < 0$ (decision d170). MMCCM is",
        "therefore skipped for missing strain-life constants, and GSA and LIU2021, which would take",
        "$\\sigma'_f = 1.5\\,S_u$ from the same law, are out of scope.",
        "",
    ]
    for material in MATERIALS:
        sel = table[table["Material"] == material].sort_values(["Error_load_rms", "Method"])
        lines += [
            f"## {material}",
            "",
            "| Method | n | mean $e_L$ | SD | RMS $e_L$ | within ±20 % |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
        for r in sel.itertuples(index=False):
            lines.append(
                f"| {r.Method} | {int(r.n)} | {r.Error_load_mean:+.3f} | {r.Error_load_sd:.3f} | "
                f"{r.Error_load_rms:.3f} | {100 * r.Within_20pct:.0f} % |"
            )
        skip = [s for s in skipped if s["Material"] == material]
        lines += [
            "",
            f"{len(sel)} methods scored; {len(skip)} skipped, failed or not scored (a method without",
            "a finite load error on every assessed test has no cell, decision d125):",
            "",
            "| Method | Status | Reason |",
            "| --- | --- | --- |",
        ]
        lines += [f"| {s['Method']} | {s['Status']} | {_reason(s['Reason'])} |" for s in skip]
        lines.append("")
    lines += [
        "Data: `examples/data/additive/additive_load_error.csv` and `additive_skipped.csv`, rebuilt",
        "with `examples/build_additive_results.py` from a `multifat-pipeline --models all` run of",
        "the workbook alone.",
        "",
    ]
    return "\n".join(lines)


def write(results_dir: Path) -> list[Path]:
    """Build the table of the additive route from a pipeline results folder and write the files."""
    problems = route_problems()
    if problems:
        raise SystemExit("\n".join(problems))
    table = build(results_dir, route=ROUTE)
    table = table[table["Material"].isin(MATERIALS)]
    if table.empty:
        raise SystemExit(f"no additive results in {results_dir}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    table.to_csv(TABLE_CSV, index=False, float_format="%.6g", lineterminator="\n")
    manifest = write_manifest(TABLE_CSV, MATERIALS, sorted(table["Method"].astype(str).unique()))
    skipped = skipped_methods(results_dir, table)
    SKIPPED_CSV.write_text(
        _csv_text(skipped, ["Material", "Method", "Status", "Reason"]), encoding="utf-8"
    )
    DOC.write_text(markdown(pd.read_csv(TABLE_CSV), skipped), encoding="utf-8")
    return [TABLE_CSV, manifest, SKIPPED_CSV, DOC]


def check() -> list[str]:
    """Reasons the committed additive files are stale or inconsistent (empty: current)."""
    problems = route_problems() + check_manifest(TABLE_CSV, MATERIALS)
    if problems:
        return problems
    table = pd.read_csv(TABLE_CSV)
    with open(SKIPPED_CSV, encoding="utf-8") as fh:
        skipped = list(csv.DictReader(fh))
    if not DOC.is_file() or DOC.read_text(encoding="utf-8") != markdown(table, skipped):
        problems.append(f"{DOC.name}: differs from the committed CSV files")
    return problems


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, nargs="?", help="pipeline output directory")
    parser.add_argument("--check", action="store_true", help="check the committed files")
    args = parser.parse_args(argv)
    if args.check:
        problems = check()
        for problem in problems:
            print(problem)
        if problems:
            raise SystemExit("stale additive results: rerun examples/build_additive_results.py")
        print(f"{TABLE_CSV.name} and {DOC.name} are current")
        return
    if args.results_dir is None:
        parser.error("results_dir is required unless --check is passed")
    for path in write(args.results_dir):
        print(path)


if __name__ == "__main__":
    main()
