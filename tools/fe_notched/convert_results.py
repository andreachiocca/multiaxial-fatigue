"""Convert the MAPDL results of the notched-specimen jobs and check their stress concentration factors.

Usage:
    uv run python tools/fe_notched/convert_results.py <results_dir> <out_dir>

``results_dir`` is the ``results`` folder written by ``run_all.bat`` (one sub-folder per job, each
with ``fe_result.txt``, ``path_result.txt`` and ``kt_result.txt``). For every job:

- ``fe_result.txt`` becomes ``<out_dir>/<job>.csv``, an atomic FE CSV with one step per unit load
  case (``step_role = unit_case``; MPa, mm, global Cartesian, PRNSOL nodal averaging), through
  ``multifat.fe.solvers.ansys.ansys_listing_to_csv``;
- ``elem_result.txt`` (when present) becomes ``<out_dir>/<job>_elements.csv``: element id, volume,
  centroid and element-average stresses per unit case, for volume-weighted averages (Effective
  Critical Plane, strain energy density);
- the factors of ``kt_result.txt`` go into ``<out_dir>/kt_summary.csv`` next to the published value
  of ``cases.csv`` and the change between mesh levels 1 and 2 (convergence check);
- the ``CHECK_`` lines of the axisymmetric jobs (far-field stresses, reactions, ETABLE VOLU against
  the analytic volume) are printed as warnings when a ratio is not 1 (``check_messages``).
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_package import read_cases  # noqa: E402

KT_LINE = re.compile(r"^(KT_[A-Z_]+)\s+(.*)$")
CHECK_LINE = re.compile(r"^(CHECK_[A-Z_]+)\s+(.*)$")
PAIR = re.compile(r"([A-Za-z0-9_()^/=+\-]+)\s+(-?\d+\.\d+(?:[Ee][+-]?\d+)?)")
UNIT_CASES = {
    "notched_bar": ("axial FY", "torsion MY", "bending MZ"),
    "notched_bar_axi": ("axial FY", "torsion"),
    "flat_notch": ("axial FY",),
    "bar_hole": ("axial FZ", "torsion MZ", "bending MX", "bending MY"),
}


def parse_kt(path: Path) -> dict[str, float]:
    """``{"KT_AXIAL_NET:SY": 4.9, ...}`` from a kt_result.txt."""
    out = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = KT_LINE.match(line.strip())
        if not m:
            continue
        for label, num in PAIR.findall(m.group(2)):
            out[f"{m.group(1)}:{label}"] = float(num)
    return out


def parse_checks(path: Path) -> dict[str, float]:
    """``{"CHECK_FAR_RATIO:SY": 1.0, ...}`` from a kt_result.txt (notched_bar_axi only)."""
    out = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = CHECK_LINE.match(line.strip())
        if m:
            for label, num in PAIR.findall(m.group(2)):
                out[f"{m.group(1)}:{label}"] = float(num)
    return out


def check_messages(checks: dict[str, float], tol: float = 0.01) -> list[str]:
    """Readable verdicts on the checks of notched_bar_axi.

    Every ratio should be 1. The volume ratio tells what ETABLE VOLU is: about 1 means the volume
    of revolution over 360 deg (the meridional area of an element is then VOLU / (2 pi x_c)),
    about 1/(2 pi) = 0.159 a volume per radian, and a much smaller value the meridional area.
    """
    msgs = []
    for key, val in sorted(checks.items()):
        if key == "CHECK_VOLUME_RATIO:SUM":
            continue
        if abs(val - 1) <= tol:
            continue
        if key == "CHECK_VOLUME_RATIO:VOLU":
            if abs(val * 2 * math.pi - 1) <= tol:
                msgs.append(f"{key} = {val:.5f}: ETABLE VOLU is per radian (multiply by 2 pi)")
            else:
                msgs.append(f"{key} = {val:.5f}: ETABLE VOLU is not the 360 deg volume")
        else:
            msgs.append(f"{key} = {val:.5f}: not 1, check the axisymmetric loads")
    return msgs


def headline(
    macro: str, kt: dict[str, float], basis: str = ""
) -> tuple[float | None, float | None]:
    """Axial and torsion factors on the basis of the published ones (net unless ``gross``)."""
    if macro in ("notched_bar", "notched_bar_axi"):
        return kt.get("KT_AXIAL_NET:SY"), (
            abs(kt["KT_TORSION_NET:SYZ"]) if "KT_TORSION_NET:SYZ" in kt else None
        )
    if macro == "flat_notch":
        key = "KT_AXIAL_GROSS:SY_MID" if basis.startswith("gross") else "KT_AXIAL_NET:SY_MID"
        return kt.get(key), None
    return kt.get("KT_AXIAL_GROSS:S1MAX"), kt.get("KT_TORSION_GROSS:TMAX")


def convert_job(job_dir: Path, out_csv: Path, material: str):
    from multifat.fe.solvers.ansys import ansys_listing_to_csv

    fe = job_dir / "fe_result.txt"
    return ansys_listing_to_csv(
        fe,
        out_csv,
        nodes=fe,
        material=material,
        stress_unit="MPa",
        length_unit="mm",
        time_unit="s",
        coordinate_system="global_cartesian",
        averaging="nodal_average_global",
        analysis_type="linear_elastic",
        step_role="unit_case",
    )


STRESS_LABELS = ("ESX", "ESY", "ESZ", "ESXY", "ESYZ", "ESXZ")
GEOMETRY_LABELS = ("EVOL", "ECX", "ECY", "ECZ")
STEP_LINE = re.compile(r"^\s*ELEMENT STRESS STEP\s+(\d+)\.?\s*$")


def _pretab_tables(lines: list[str]):
    """Yield (labels, rows, step) for each PRETAB table; rows map element id to floats.

    A table starts at a header ``ELEM <labels>`` whose labels are not numbers (the ``ELEM`` line
    of the MINIMUM/MAXIMUM summary holds element ids and is skipped) and ends at the first line
    that is not a data row. A data row must have exactly one value per label.
    """
    step = None
    i = 0
    while i < len(lines):
        m = STEP_LINE.match(lines[i])
        if m:
            step = int(m.group(1))
        tok = lines[i].split()
        if len(tok) > 1 and tok[0] == "ELEM" and not re.fullmatch(r"-?\d+", tok[1]):
            labels = tuple(tok[1:])
            rows: dict[int, tuple[float, ...]] = {}
            i += 1
            while i < len(lines):
                t = lines[i].split()
                if not t or not re.fullmatch(r"\d+", t[0]):
                    break
                if len(t) != len(labels) + 1:
                    raise ValueError(f"elem_result: ragged row {lines[i]!r}")
                rows[int(t[0])] = tuple(float(v) for v in t[1:])
                i += 1
            yield labels, rows, step
            continue
        i += 1


def convert_elements(elem_txt: Path, out_csv: Path) -> tuple[int, int]:
    """Write the element table of ``elem_result.txt``; return (elements, unit cases)."""
    geometry = None
    steps: dict[int, dict[int, tuple[float, ...]]] = {}
    lines = elem_txt.read_text(encoding="ascii", errors="strict").splitlines()
    for labels, rows, step in _pretab_tables(lines):
        if labels == GEOMETRY_LABELS:
            if geometry is not None:
                raise ValueError("elem_result: geometry table listed twice")
            geometry = rows
        elif labels == STRESS_LABELS:
            if step is None or step in steps:
                raise ValueError(f"elem_result: stress table without a new step label ({step})")
            steps[step] = rows
        else:
            raise ValueError(f"elem_result: unexpected table {labels}")
    if geometry is None or not steps:
        raise ValueError("elem_result: geometry or stress tables missing")
    for st, rows in steps.items():
        if set(rows) != set(geometry):
            raise ValueError(f"elem_result: step {st} lists other elements than the geometry")
        if any(v <= 0 for v in (g[0] for g in geometry.values())):
            raise ValueError("elem_result: non-positive element volume")
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        fh.write("# format: fe_notched element table 1.0\n")
        fh.write("# stress_unit: MPa\n# length_unit: mm\n# coordinate_system: global_cartesian\n")
        fh.write(
            "# averaging: element_average (ETABLE S); volume and centroid from ETABLE VOLU, CENT\n"
        )
        fh.write("# step_role: unit_case\n")
        w = csv.writer(fh)
        w.writerow(
            ["elem_id", "volume", "x", "y", "z", "step"]
            + ["S_xx", "S_yy", "S_zz", "S_xy", "S_yz", "S_xz"]
        )
        for st in sorted(steps):
            for e in sorted(geometry):
                w.writerow([e, *geometry[e], st, *steps[st][e]])
    return len(geometry), len(steps)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("results_dir", type=Path, help="results folder written by run_all.bat")
    parser.add_argument("out_dir", type=Path, help="folder for the FE CSV files and kt_summary.csv")
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    cases = {r["case"]: r for r in read_cases()}
    rows = []
    for case, row in cases.items():
        levels = {}
        for level in (1, 2):
            job = f"{case}_L{level}"
            jd = args.results_dir / job
            if not (jd / "kt_result.txt").is_file():
                continue
            kt = parse_kt(jd / "kt_result.txt")
            for msg in check_messages(parse_checks(jd / "kt_result.txt")):
                print(f"{job}: WARNING {msg}")
            levels[level] = headline(row["macro"], kt, row.get("kt_basis") or "")
            if (jd / "fe_result.txt").is_file():
                header = convert_job(jd, args.out_dir / f"{job}.csv", material=case)
                print(
                    f"{job}: {header.n_nodes} nodes, {header.n_steps} unit cases "
                    f"({', '.join(UNIT_CASES[row['macro']])})"
                )
            if (jd / "elem_result.txt").is_file():
                n_el, n_st = convert_elements(
                    jd / "elem_result.txt", args.out_dir / f"{job}_elements.csv"
                )
                if n_st != len(UNIT_CASES[row["macro"]]):
                    raise ValueError(f"{job}: {n_st} element stress steps")
                print(f"{job}: {n_el} elements with volume, centroid and stresses")
        if not levels:
            continue
        rec = dict(case=case, macro=row["macro"], kt_basis=row.get("kt_basis", ""))
        for i, name in enumerate(("axial", "torsion")):
            pub = row.get(f"kt_{name}") or ""
            l1 = levels.get(1, (None, None))[i]
            l2 = levels.get(2, (None, None))[i]
            rec[f"{name}_L1"], rec[f"{name}_L2"], rec[f"{name}_published"] = l1, l2, pub
            rec[f"{name}_mesh_change_pct"] = round(100 * (l2 - l1) / l1, 2) if l1 and l2 else ""
            rec[f"{name}_vs_published_pct"] = (
                round(100 * ((l2 or l1) - float(pub)) / float(pub), 2) if pub and (l2 or l1) else ""
            )
        rows.append(rec)
    if rows:
        with open(args.out_dir / "kt_summary.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"kt_summary.csv: {len(rows)} cases")


if __name__ == "__main__":
    main()
