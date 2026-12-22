"""Value of information (d163, goal 4): fixed-physics predictor, Su shift, committed outputs."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from examples.accuracy_ceiling import equivalent_amplitudes  # noqa: E402
from examples.value_of_information import (  # noqa: E402
    VON_MISES,
    check,
    paired_bootstrap,
    quadratic_load_error,
    su_shift,
)


@pytest.mark.parametrize("sa,ta", [(300.0, 0.0), (0.0, 150.0), (250.0, 120.0)])
def test_l1_equals_the_von_mises_control(sa, ta):
    s_fit = 410.0
    vm, tr = equivalent_amplitudes(dict(sigma_a=sa, tau_a=ta))
    l1_vm = quadratic_load_error(sa, ta, s_fit, s_fit * VON_MISES)
    l1_tr = quadratic_load_error(sa, ta, s_fit, s_fit * 0.5)
    assert l1_vm == pytest.approx(math.log(vm / s_fit))
    assert l1_tr == pytest.approx(math.log(tr / s_fit))


def test_l2_reduces_to_the_torsion_curve_on_pure_shear_and_to_l1_on_axial_tests():
    s_fit, t_fit = 400.0, 260.0
    assert quadratic_load_error(0.0, 260.0, s_fit, t_fit) == pytest.approx(0.0)
    assert quadratic_load_error(380.0, 0.0, s_fit, t_fit) == pytest.approx(
        quadratic_load_error(380.0, 0.0, s_fit, s_fit * VON_MISES)
    )


def test_su_shift_is_a_load_scaling():
    e = np.array([0.1, -0.05])
    shifted = su_shift(e, su_target=1100.0, su_design=875.0)
    assert shifted == pytest.approx(e - math.log(1100.0 / 875.0))
    assert su_shift(e, 900.0, 900.0) == pytest.approx(e)


def test_paired_bootstrap_of_identical_errors_is_zero():
    rng = np.random.default_rng(0)
    a = rng.normal(0, 0.1, 40)
    strata = np.repeat(["M1", "M2"], 20)
    assert np.all(paired_bootstrap(a, a, strata, rng) == 0.0)


def test_committed_outputs_match_manifest():
    assert check() == []
