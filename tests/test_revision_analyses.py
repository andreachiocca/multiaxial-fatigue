"""Revision analyses R1-R3 (post hoc): leakage table, grouped LODO, cluster bootstrap."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.accuracy_ceiling import lodo_selection  # noqa: E402
from examples.revision_analyses import (  # noqa: E402
    COHORT_DIR,
    INPUTS,
    OUT_DIR,
    build_leakage_table,
    channels,
    check,
    cluster_draw,
    is_reference,
    lodo_picks,
    match_table,
    n_distinct_draws,
    oracle_picks,
    same_loads,
)
from multifat.report.cohort import FrozenCohort  # noqa: E402

CELLS = pd.read_csv(COHORT_DIR / "cell_stats_all.csv")


def _cells(rows):
    return pd.DataFrame(rows, columns=["Method", "Material", "Assessment", "z", "rms"])


def test_lodo_without_variant_is_the_primary_rule():
    assert lodo_picks(CELLS) == lodo_selection(CELLS)


def test_oracle_without_exclusion_is_the_primary_oracle():
    mats = pd.read_csv(INPUTS["ceiling_by_material.csv"]).set_index("Material")["ORACLE_method"]
    picks = oracle_picks(CELLS)
    assert all(picks[m] == mats[m] for m in mats.index)


def test_grouped_lodo_ignores_the_whole_group_as_evidence():
    # A is best on its sibling a2 only; left out as a group, a1 must pick B
    rows = []
    for mat in ("a1", "a2", "b", "c"):
        rows.append(("A", mat, "fatigue_life", -1.0 if mat == "a2" else 0.5, 0.1))
        rows.append(("B", mat, "fatigue_life", 0.0, 0.1))
    cells = _cells(rows)
    assert lodo_picks(cells)["a1"] == "A"
    assert lodo_picks(cells, groups=(("a1", "a2"),))["a1"] == "B"


def test_leaked_cells_leave_the_evidence_and_the_candidates():
    rows = []
    for mat in ("d", "e", "f", "g"):
        rows.append(("A", mat, "fatigue_limit", -1.0 if mat == "d" else 0.0, 0.1))
        rows.append(("B", mat, "fatigue_limit", -0.1, 0.2))
    cells = _cells(rows)
    assert lodo_picks(cells)["e"] == "A"
    # without its source cell (A, d) as evidence, A is no longer the best elsewhere
    assert lodo_picks(cells, drop_cells={("A", "d")})["e"] == "B"
    # and A is no candidate on d itself
    assert lodo_picks(cells, exclude={("A", "d")})["d"] == "B"
    assert oracle_picks(cells)["d"] == "A"
    assert oracle_picks(cells, exclude={("A", "d")})["d"] == "B"


def test_cluster_draw_takes_whole_datasets():
    strata = np.array(["a"] * 4 + ["b"] * 2 + ["c"] * 3)
    rng = np.random.default_rng(1)
    for _ in range(20):
        idx = cluster_draw(strata, rng)
        counts = pd.Series(strata[idx]).value_counts()
        sizes = {"a": 4, "b": 2, "c": 3}
        assert all(n % sizes[k] == 0 for k, n in counts.items())
        assert sum(n // sizes[k] for k, n in counts.items()) == 3  # three datasets drawn
    assert n_distinct_draws(3) == 10 and n_distinct_draws(5) == 126


def test_load_match_rules():
    a = channels((200.0, 0.0, 0.0), shear=(100.0, 0.0, 90.0))
    b = channels((201.0, 0.0, 0.0), shear=(99.0, 0.0, 270.0))  # mirrored lag, within 1.5 MPa
    assert same_loads(a, b)
    assert not same_loads(a, channels((200.0, 0.0, 0.0), shear=(100.0, 0.0, 60.0)))
    assert is_reference(channels((300.0, 0.0, 0.0)))
    assert not is_reference(channels((300.0, 50.0, 0.0)))
    rows = [{"k": 1}, {"k": 2}]
    readers = {1: (a, None, 1000.0), 2: (a, None, 5000.0)}
    reader = lambda r: readers[r["k"]]  # noqa: E731
    # a life dataset needs the printed life within 1 %
    hits = match_table([(a, 1005.0)], rows, reader, life_grade="7075")
    assert sum(len(v) for v in hits.values()) == 1
    # without a printed life, the paper's label must name the grade
    hits = match_table([(a, 1005.0)], [{}], lambda r: (a, "Al 6082-T6", None), life_grade="6082")
    assert hits
    assert not match_table(
        [(a, 1005.0)], [{}], lambda r: (a, "hard steel", None), life_grade="6082"
    )


def test_leakage_table_is_reproduced_and_has_the_reviewed_cells():
    cohort = FrozenCohort.from_json(INPUTS["cohort_manifest.json"])
    table = build_leakage_table(cohort, CELLS)
    committed = pd.read_csv(OUT_DIR / "leakage_table.csv")
    pd.testing.assert_frame_equal(
        table.reset_index(drop=True)[["Method", "Material", "evidence", "R1a"]],
        committed[["Method", "Material", "evidence", "R1a"]],
    )
    ev = table.set_index(["Method", "Material"])["evidence"]
    assert ev[("WANG2018", "Al7075_T651_Wang")] == "source"
    assert ev[("RFB", "30NCD16")] == "source"
    assert ev[("SIH", "34Cr4")] == "source"
    assert ev[("GAM", "982FA")] == "load_match"
    assert ev[("BP", "30NCD16")] == "database"
    assert ev[("CAIM", "S65A")] == "database"


def test_committed_outputs_are_intact():
    assert check() == []
