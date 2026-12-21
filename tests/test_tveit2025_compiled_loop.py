"""The compiled TVEIT2025 block loop (extra ``fast``) gives the pure-Python results exactly.

Same life, termination rule and block count for every termination: explicit failure, shakedown,
cyclic steady state and extrapolation after max_blocks.
"""

import numpy as np
import pytest

pytest.importorskip("numba")

from multifat.models.invariant_methods import tveit2025 as tv  # noqa: E402


def _tensor(axial, shear, mean=0.0):
    return np.array([[0.0, shear, 0.0], [shear, axial + mean, 0.0], [0.0, 0.0, 0.0]])


CASES = {
    # (S_mean, S_sin, S_cos, f_m1, t_m1, A, C, K, L, options)
    "explicit_failure": (
        _tensor(0, 0, 0), _tensor(600.0, 0.0), _tensor(0, 0), 300.0, 200.0, 0.2, 1.0, 1e-2, 5.0, {}
    ),
    "steady_state_tension_torsion": (
        _tensor(0, 0, 50.0), _tensor(330.0, 0.0), _tensor(0, 150.0), 300.0, 200.0, 0.2, 1.0,
        1e-6, 5.0, {},
    ),
    "steady_state_reis_like": (
        _tensor(0, 0, 0), _tensor(520.0, 0.0), _tensor(0, 0), 452.0, 372.0, 0.285, 1.3335,
        3.68e-5, 8.93, {},
    ),
    "extrapolation": (
        _tensor(0, 0, 0), _tensor(320.0, 0.0), _tensor(0, 0), 300.0, 200.0, 0.2, 1e-4, 1e-9,
        3.0, {"max_blocks": 50},
    ),
    "near_limit": (
        _tensor(0, 0, 0), _tensor(301.0, 0.0), _tensor(0, 0), 300.0, 200.0, 0.2, 5.0, 1e-6, 3.0, {}
    ),
    "shakedown": (
        _tensor(0, 0, 0), _tensor(250.0, 0.0), _tensor(0, 0), 300.0, 200.0, 0.2, 10.0, 1e-6, 3.0,
        {"max_blocks": 500},
    ),
}  # fmt: skip


@pytest.mark.parametrize("name", sorted(CASES))
def test_compiled_loop_equals_python(name, monkeypatch):
    *args, options = CASES[name]
    compiled = tv.tveit2025_life(*args, **options)
    monkeypatch.setenv("MULTIFAT_TVEIT_PYTHON", "1")
    python = tv.tveit2025_life(*args, **options)
    assert (compiled.Nf, compiled.termination, compiled.blocks) == (
        python.Nf,
        python.termination,
        python.blocks,
    )


def test_every_termination_is_covered(monkeypatch):
    monkeypatch.setenv("MULTIFAT_TVEIT_PYTHON", "1")
    seen = {tv.tveit2025_life(*CASES[n][:-1], **CASES[n][-1]).termination for n in CASES}
    assert seen == {
        "explicit_failure",
        "shakedown",
        "cyclic_steady_state",
        "max_block_extrapolation",
    }
