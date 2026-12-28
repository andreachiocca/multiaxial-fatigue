"""Build the APDL package for the notched specimens: case macros, run_all.bat and the zip.

Usage:
    uv run python tools/fe_notched/build_package.py            # writes tools/fe_notched/cases/*.mac
    uv run python tools/fe_notched/build_package.py --zip OUT  # also writes the zip to run on Windows
    uv run python tools/fe_notched/build_package.py --zip OUT --new CASE ...  # zip with run_new.bat

Every case of ``cases.csv`` gives two jobs, ``<case>_L1`` and ``<case>_L2`` (mesh levels 1 and 2:
the element size at the notch root is halved), so that each stress concentration factor comes with
a convergence check. A case macro sets the parameters and reads the generic macro of
``macros/`` (notched_bar, notched_bar_axi, flat_notch, bar_hole). ``run_all.bat`` runs every job in
its own folder ``results\\<job>`` with MAPDL in batch mode, or only the jobs given on its command
line. The axisymmetric macro also receives the size of its uniform mesh around the notch root
(``SUNI``, halved at level 2) and the half-side of that square (``HSQ``).
"""

from __future__ import annotations

import argparse
import csv
import math
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES_CSV = HERE / "cases.csv"
MACRO_DIR = HERE / "macros"
CASE_DIR = HERE / "cases"
ANSYS_EXE = r"C:\Program Files\ANSYS Inc\v252\ansys\bin\winx64\ANSYS252.exe"
LEVELS = (1, 2)
PARAMS = {
    "notched_bar": ("DG", "DN", "RHO", "OMEGA", "EMOD", "PNU"),
    "notched_bar_axi": ("DG", "DN", "RHO", "OMEGA", "EMOD", "PNU"),
    "flat_notch": ("WG", "TH", "HN", "RHO", "OMEGA", "HC", "RC", "RH", "EMOD", "PNU"),
    "bar_hole": ("DG", "DH", "EMOD", "PNU"),
}
# notched_bar_axi: uniform element size around the root at level 1 (halved at level 2) and the
# half-side of the uniform square, so that circles of radius up to AXI_HSQ around the root
# (Effective Critical Plane, r_c = 0.05 to 0.3 mm) lie in the uniform mesh
AXI_SUNI = 0.02
AXI_HSQ = 0.5


def axi_suni(row: dict, level: int) -> float:
    """Uniform element size SUNI of notched_bar_axi around the root at a mesh level.

    AXI_SUNI at level 1, halved at level 2. A sharp root keeps at least four elements across its
    radius (the macro warns when SUNI > RHO/4): the level-1 size is halved until SUNI <= RHO/4.
    Only AM316L_R007 (RHO = 0.07 mm) changes: 0.01 at level 1, 0.005 at level 2.
    """
    s = AXI_SUNI
    while s > value(row, "RHO") / 4 + 1e-12:
        s /= 2
    return s / level


def _axi_notch(row: dict) -> dict:
    """Notch profile of a round bar in the meridional plane (x radius, y axis; mm, rad)."""
    dg, dn, rho, om = (value(row, k) for k in ("DG", "DN", "RHO", "OMEGA"))
    aom = math.radians(om / 2)
    rn, rg = dn / 2, dg / 2
    xc = rn + rho
    p1x, p1y = xc - rho * math.sin(aom), rho * math.cos(aom)
    return dict(rn=rn, rg=rg, rho=rho, aom=aom, xc=xc, p1x=p1x, p1y=p1y, lh=3 * dg, flanks=p1x < rg)


def _arc_end(g: dict) -> float:
    """Arc parameter t (point xc - rho cos t, rho sin t) where the root arc ends."""
    if g["flanks"]:
        return math.pi / 2 - g["aom"]
    return math.acos(max(-1.0, min(1.0, (g["xc"] - g["rg"]) / g["rho"])))


def _simpson(f, a: float, b: float, n: int = 2000) -> float:
    h = (b - a) / n
    return (
        h / 3 * sum((1 if i in (0, n) else 4 if i % 2 else 2) * f(a + i * h) for i in range(n + 1))
    )


def axi_section_volume(row: dict) -> float:
    """Volume of revolution (360 deg) of the modelled section: bar of length 2 LH minus the notch.

    The notch removes, at each height y, the ring between its surface x_n(y) and the outer radius:
    V_notch = 2 int pi (RG^2 - x_n^2) dy, over the root arc (substitution y = rho sin t) and the
    straight flanks. Used to check what ETABLE VOLU of the axisymmetric elements means.
    """
    g = _axi_notch(row)
    rg, rho, xc = g["rg"], g["rho"], g["xc"]

    def ring_arc(t):
        x = xc - rho * math.cos(t)
        return math.pi * (rg**2 - x**2) * rho * math.cos(t)

    v = _simpson(ring_arc, 0.0, _arc_end(g))
    if g["flanks"] and g["aom"] > 0:
        cot = 1 / math.tan(g["aom"])
        y_out = g["p1y"] + (rg - g["p1x"]) * math.tan(g["aom"])

        def ring_flank(y):
            x = g["p1x"] + (y - g["p1y"]) * cot
            return math.pi * (rg**2 - x**2)

        v += _simpson(ring_flank, g["p1y"], y_out, 2)
    return math.pi * rg**2 * 2 * g["lh"] - 2 * v


def _dist_segment(p, a, b) -> float:
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    t = ((p[0] - ax) * dx + (p[1] - ay) * dy) / (dx * dx + dy * dy) if (dx or dy) else 0.0
    t = max(0.0, min(1.0, t))
    return math.hypot(p[0] - ax - t * dx, p[1] - ay - t * dy)


def _dist_notch(g: dict, p) -> float:
    """Distance from p to the upper notch surface (root arc and flank)."""
    t_end, n = _arc_end(g), 4000
    d = min(
        math.hypot(p[0] - g["xc"] + g["rho"] * math.cos(t), p[1] - g["rho"] * math.sin(t))
        for t in (t_end * i / n for i in range(n + 1))
    )
    if g["flanks"]:
        y_out = g["p1y"] + (g["rg"] - g["p1x"]) * math.tan(g["aom"]) if g["aom"] > 0 else g["p1y"]
        d = min(d, _dist_segment(p, (g["p1x"], g["p1y"]), (g["rg"], y_out)))
    return d


def axi_half_side(row: dict, level: int) -> tuple[float, list[str]]:
    """Half-side of the uniform square of notched_bar_axi and the reasons for any change.

    A whole number of elements SUNI, at most 0.8 times the notch depth and DN/4. The square corner
    (RN + HSQ, HSQ) keeps 2 SUNI from the notch surface, so the flanks cross the square edges at
    least 2 SUNI from the corner, and the flank tangent points keep 2 SUNI from the top and right
    edges (no sliver lines). Starting from AXI_HSQ, the size is raised one element at a time up to
    the limit, then lowered, until both clearances hold (larger squares cover larger circles).
    """
    g = _axi_notch(row)
    s = axi_suni(row, level)
    d2 = 2 * s
    n0 = math.floor(AXI_HSQ / s + 1e-9)
    n_lim = math.floor(min(0.8 * (g["rg"] - g["rn"]), 0.5 * g["rn"]) / s + 1e-9)
    reasons = []
    if n_lim < n0:
        n0 = n_lim
        reasons.append("limited by the notch depth or the net radius")

    def clear(n):
        h = n * s
        if _dist_notch(g, (g["rn"] + h, h)) < d2:
            return False
        if not g["flanks"]:
            return True
        p1 = (g["p1x"], g["p1y"])
        return (
            min(
                _dist_segment(p1, (g["rn"] - h, h), (g["rn"] + h, h)),
                _dist_segment(p1, (g["rn"] + h, -h), (g["rn"] + h, h)),
            )
            >= d2
        )

    for n in [*range(n0, n_lim + 1), *range(n0 - 1, 4, -1)]:
        if clear(n):
            if n != n0:
                reasons.append("flank or tangent point within 2 SUNI of the square boundary")
            return round(n * s, 10), reasons
    return 0.0, reasons + ["no clear half-side"]


def read_cases(path: Path = CASES_CSV) -> list[dict]:
    """Rows of cases.csv (comment lines start with '#')."""
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    for r in rows:
        if r["macro"] not in PARAMS:
            raise ValueError(f"{r['case']}: unknown macro {r['macro']!r}")
    return rows


def value(row: dict, key: str) -> float:
    """Numeric parameter; empty cells are 0 (unused by the macro branch)."""
    text = (row.get(key) or "").strip()
    return float(text) if text else 0.0


def check_geometry(row: dict) -> list[str]:
    """Offline consistency checks of a case (the macros assume them)."""
    problems = []
    m = row["macro"]
    if m == "notched_bar_axi" and not check_geometry({**row, "macro": "notched_bar"}):
        for level in LEVELS:
            if axi_half_side(row, level)[0] < 5 * axi_suni(row, level):
                problems.append(f"uniform square below 5 elements at level {level}")
    if m in ("notched_bar", "notched_bar_axi"):
        dg, dn, rho, om = (value(row, k) for k in ("DG", "DN", "RHO", "OMEGA"))
        if not (0 < dn < dg and rho > 0 and 0 <= om < 180):
            problems.append("needs 0 < DN < DG, RHO > 0, 0 <= OMEGA < 180")
        else:
            # tangent point of the upper flank must lie inside the bar, or the notch is an arc only
            a = math.radians(om / 2)
            xc = dn / 2 + rho
            p1x = xc - rho * math.sin(a)
            if p1x >= dg / 2 and xc - rho >= dg / 2:
                problems.append("notch does not cut the bar")
    elif m == "flat_notch":
        wg, th, hn, rho, hc, rc, rh = (
            value(row, k) for k in ("WG", "TH", "HN", "RHO", "HC", "RC", "RH")
        )
        if wg <= 0 or th <= 0:
            problems.append("needs WG, TH > 0")
        if rh > 0:
            if 2 * rh >= wg:
                problems.append("hole wider than the specimen")
        else:
            if not (0 < rho <= hn):
                problems.append("edge notch needs 0 < RHO <= HN")
            if hn + hc >= wg:
                problems.append("no net section left")
            if hc > 0 and rc < hc:
                problems.append("cutout radius smaller than its depth")
    elif m == "bar_hole":
        if not (0 < value(row, "DH") < value(row, "DG")):
            problems.append("needs 0 < DH < DG")
    return problems


def case_macro(row: dict, level: int) -> str:
    """Text of the case macro for one mesh level."""
    lines = [
        "/BATCH",
        f"! {row['case']} (mesh level {level}) - generated by tools/fe_notched/build_package.py",
        f"! source: {row['source']}",
    ]
    if row.get("note"):
        lines.append(f"! note: {row['note']}")
    if row.get("kt_axial") or row.get("kt_torsion"):
        lines.append(
            f"! published Kt: axial {row.get('kt_axial') or '-'}, torsion "
            f"{row.get('kt_torsion') or '-'} ({row.get('kt_basis') or '-'})"
        )
    for key in PARAMS[row["macro"]]:
        lines.append(f"{key} = {value(row, key):g}")
    if row["macro"] == "flat_notch":
        lines.append("CLAMP = 1")
    if row["macro"] == "notched_bar_axi":
        hsq, reasons = axi_half_side(row, level)
        if reasons:
            lines.append(f"! HSQ moved from {AXI_HSQ:g} by build_package: {'; '.join(reasons)}")
        suni = axi_suni(row, level)
        if suni != AXI_SUNI / level:
            lines.append(
                f"! SUNI reduced from {AXI_SUNI / level:g} by build_package: SUNI <= RHO/4"
            )
        lines.append(f"SUNI = {suni:g}")
        lines.append(f"HSQ = {hsq:g}")
        lines.append(f"HSQNOM = {AXI_HSQ:g}")
        lines.append(f"VREV = {axi_section_volume(row):.10g}")
    lines.append(f"LEVEL = {level}")
    lines.append(f"/INPUT,{row['macro']},mac")
    lines.append("/EXIT,NOSAVE")
    return "\n".join(lines) + "\n"


def run_all_bat(jobs: list[str]) -> str:
    """Windows batch file running every job (or those given as arguments) in results\\<job>."""
    job_list = " ".join(jobs)
    return "\r\n".join(
        [
            "@echo off",
            "rem Runs the notched-specimen jobs with ANSYS MAPDL in batch mode.",
            "rem Usage: run_all.bat            (every job)",
            "rem        run_all.bat JOB1 JOB2  (only those, e.g. GJS_C_SHARP_AX_L1)",
            "setlocal enabledelayedexpansion",
            f'if not defined ANSYS_EXE set "ANSYS_EXE={ANSYS_EXE}"',
            "rem accept ANSYS_EXE with or without quotes",
            'set "EXE=%ANSYS_EXE:"=%"',
            "if not defined NPROC set NPROC=4",
            'set "ROOT=%~dp0"',
            'if not exist "%ROOT%results" mkdir "%ROOT%results"',
            f"set JOBS={job_list}",
            'if not "%~1"=="" set JOBS=%*',
            "set FAILED=",
            "for %%J in (%JOBS%) do (",
            '  set "JOBDIR=%ROOT%results\\%%J"',
            '  if not exist "!JOBDIR!" mkdir "!JOBDIR!"',
            '  copy /Y "%ROOT%macros\\*.mac" "!JOBDIR!" >nul',
            '  copy /Y "%ROOT%cases\\%%J.mac" "!JOBDIR!" >nul',
            "  echo === %%J",
            '  pushd "!JOBDIR!"',
            '  if exist "%%J.lock" del "%%J.lock"',
            "  rem -smp: shared-memory solver (the default distributed solver needs MPI)",
            '  "!EXE!" -b -smp -np %NPROC% -j %%J -i %%J.mac -o %%J.out',
            "  set RC=!errorlevel!",
            "  popd",
            "  rem keep only the files needed by multifat (set KEEP_ALL=1 to keep everything)",
            '  if not defined KEEP_ALL call "%ROOT%clean_results.bat" "!JOBDIR!" %%J',
            '  if not "!RC!"=="0" (',
            "    echo     MAPDL exit code !RC! for %%J",
            "    set FAILED=!FAILED! %%J",
            "  )",
            '  if not exist "!JOBDIR!\\fe_result.txt" (',
            "    echo     fe_result.txt missing for %%J",
            "    set FAILED=!FAILED! %%J",
            "  )",
            ")",
            "echo.",
            "if defined FAILED (echo Jobs to check:!FAILED!) else (echo All jobs finished.)",
            "echo Send back the folder results (fe_result.txt, path_result.txt, kt_result.txt, *.out).",
            "endlocal",
            "",
        ]
    )


def run_new_bat(jobs: list[str]) -> str:
    """Windows batch file running only the given jobs through run_all.bat."""
    return "\r\n".join(
        [
            "@echo off",
            "rem Runs only the jobs added in this package (both mesh levels of each new case).",
            "rem Same settings as run_all.bat (ANSYS_EXE, NPROC, KEEP_ALL).",
            f'call "%~dp0run_all.bat" {" ".join(jobs)}',
            "",
        ]
    )


KEEP_FILES = ("fe_result.txt", "elem_result.txt", "path_result.txt", "kt_result.txt")


def clean_results_bat() -> str:
    """Windows batch file deleting every file of a job folder except those multifat needs."""
    keep = " ".join(KEEP_FILES)
    return "\r\n".join(
        [
            "@echo off",
            "rem Deletes the files multifat does not need from the job folders (.rst, .db, .esav,",
            "rem .full, .emat, copies of the macros, ...). Kept: " + keep + ",",
            "rem <job>.out, <job>.err and the case macro <job>.mac.",
            "rem Usage: clean_results.bat               (every folder in results)",
            "rem        clean_results.bat FOLDER JOB    (one job folder; called by run_all.bat)",
            "setlocal",
            'if not "%~2"=="" (',
            '  call :clean "%~1" "%~2"',
            "  goto :eof",
            ")",
            'for /D %%D in ("%~dp0results\\*") do call :clean "%%~fD" "%%~nxD"',
            "goto :eof",
            "",
            ":clean",
            'pushd "%~1" || goto :eof',
            "for %%F in (*) do (",
            "  set KEEP=",
            f'  for %%K in ({keep} %~2.out %~2.err %~2.mac) do if /I "%%F"=="%%K" set KEEP=1',
            '  if not defined KEEP del /Q "%%F"',
            ")",
            "popd",
            "goto :eof",
            "",
        ]
    )


def new_jobs(rows: list[dict], new_cases: list[str]) -> list[str]:
    """Jobs (both mesh levels) of the named cases, in the order of cases.csv."""
    known = {r["case"] for r in rows}
    unknown = sorted(set(new_cases) - known)
    if unknown:
        raise SystemExit(f"--new: cases not in cases.csv: {unknown}")
    wanted = set(new_cases)
    return [f"{r['case']}_L{lv}" for r in rows if r["case"] in wanted for lv in LEVELS]


def build(zip_path: Path | None = None, new_cases: list[str] | None = None) -> list[str]:
    rows = read_cases()
    bad = {r["case"]: p for r in rows if (p := check_geometry(r))}
    if bad:
        raise SystemExit(f"invalid cases: {bad}")
    if new_cases and zip_path is None:
        raise SystemExit("--new needs --zip: run_new.bat is written to the zip only")
    CASE_DIR.mkdir(exist_ok=True)
    jobs = []
    for row in rows:
        for level in LEVELS:
            job = f"{row['case']}_L{level}"
            (CASE_DIR / f"{job}.mac").write_text(case_macro(row, level), encoding="utf-8")
            jobs.append(job)
    (HERE / "run_all.bat").write_bytes(run_all_bat(jobs).encode("ascii"))
    (HERE / "clean_results.bat").write_bytes(clean_results_bat().encode("ascii"))
    if zip_path is not None:
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
            for p in sorted(MACRO_DIR.glob("*.mac")):
                zf.write(p, f"fe_notched/macros/{p.name}")
            for p in sorted(CASE_DIR.glob("*.mac")):
                zf.write(p, f"fe_notched/cases/{p.name}")
            for name in ("run_all.bat", "clean_results.bat", "README.md", "cases.csv"):
                zf.write(HERE / name, f"fe_notched/{name}")
            if new_cases:
                bat = run_new_bat(new_jobs(rows, new_cases)).encode("ascii")
                zf.writestr("fe_notched/run_new.bat", bat)
    return jobs


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--zip", type=Path, default=None, help="also write the package zip here")
    parser.add_argument(
        "--new", nargs="+", default=None, metavar="CASE", help="cases of run_new.bat in the zip"
    )
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    jobs = build(args.zip, args.new)
    print(f"{len(jobs)} jobs written to {CASE_DIR}" + (f"; zip {args.zip}" if args.zip else ""))
    if args.new:
        print(f"run_new.bat: {' '.join(new_jobs(read_cases(), args.new))}")


if __name__ == "__main__":
    main()
