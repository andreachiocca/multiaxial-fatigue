"""Convert the MAPDL results of the notched-specimen jobs and check their stress concentration factors.

Usage:
    uv run python tools/fe_notched/convert_results.py <results_dir> <out_dir>

``results_dir`` is the ``results`` folder written by ``run_all.bat`` (one sub-folder per job, each
with ``fe_result.txt``, ``path_result.txt`` and ``kt_result.txt``). For every job:

- ``fe_result.txt`` becomes ``<out_dir>/<job>.csv``, an atomic FE CSV with one step per unit load
  case (``step_role = unit_case``; MPa, mm, global Cartesian, PRNSOL nodal averaging), through
  ``multifat.fe.solvers.ansys.ansys_listing_to_csv``;
- the factors of ``kt_result.txt`` go into ``<out_dir>/kt_summary.csv`` next to the published value
  of ``cases.csv`` and the change between mesh levels 1 and 2 (convergence check).
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_package import read_cases  # noqa: E402

KT_LINE = re.compile(r"^(KT_[A-Z_]+)\s+(.*)$")
PAIR = re.compile(r"([A-Za-z0-9_()^/=+\-]+)\s+(-?\d+\.\d+(?:[Ee][+-]?\d+)?)")
UNIT_CASES = {
    "notched_bar": ("axial FY", "torsion MY", "bending MZ"),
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


def headline(
    macro: str, kt: dict[str, float], basis: str = ""
) -> tuple[float | None, float | None]:
    """Axial and torsion factors on the basis of the published ones (net unless ``gross``)."""
    if macro == "notched_bar":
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
            levels[level] = headline(row["macro"], kt, row.get("kt_basis") or "")
            if (jd / "fe_result.txt").is_file():
                header = convert_job(jd, args.out_dir / f"{job}.csv", material=case)
                print(
                    f"{job}: {header.n_nodes} nodes, {header.n_steps} unit cases "
                    f"({', '.join(UNIT_CASES[row['macro']])})"
                )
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
