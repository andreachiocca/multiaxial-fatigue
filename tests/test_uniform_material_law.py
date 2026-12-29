"""Validity bound of the uniform material law, steel form (decision d170).

psi = 1.375 - 125 Su/E reaches 0 at Su/E = 0.011; at and above it epsilon'_f <= 0, so the
estimate is refused with MaterialScopeError and the models that would run on it are skipped.
"""

import math
from pathlib import Path

import numpy as np
import pytest

from multifat.cli.calibrate import calibrate_workbook
from multifat.eval.material_fits import strain_life_fill
from multifat.models.cp_methods.gsa import GSA
from multifat.models.cp_methods.liu2021 import Liu2021
from multifat.models.errors import MaterialScopeError
from multifat.models.utils.fatigue_estimation import (
    UML_STEEL_SU_E_MAX,
    ensure_axial_fatigue_props,
    ensure_shear_fatigue_props,
    estimate_axial_fatigue_props_uniform_material_law as uml,
)

DATA = Path(__file__).resolve().parents[1] / "Experimental_Data"
# (Su, E) of the two workbooks beyond the bound: Su/E = 0.0111 and 0.0122
NI300 = (2004.0, 180000.0)
S65A = (2467.0, 202000.0)
STRAIN_LIFE = ("epsilon_f", "c_fat", "gamma_f", "c0")


def test_bound_is_where_psi_vanishes():
    assert UML_STEEL_SU_E_MAX == pytest.approx(0.011, abs=1e-15)
    assert 1.375 - 125.0 * UML_STEEL_SU_E_MAX == pytest.approx(0.0, abs=1e-12)


@pytest.mark.parametrize(
    "Su, E, psi",
    [
        (600.0, 210000.0, 1.0),  # Su/E = 0.00286 <= 0.003: psi = 1
        (1050.0, 210000.0, 0.75),  # Su/E = 0.005: psi = 1.375 - 0.625
        (2268.0, 210000.0, 1.375 - 125.0 * 0.0108),  # just inside the bound
    ],
)
def test_closed_form_inside_the_bound(Su, E, psi):
    props = uml(Su=Su, E=E)
    assert props.sigma_f == pytest.approx(1.5 * Su)
    assert props.epsilon_f == pytest.approx(0.59 * psi)
    assert props.epsilon_f > 0.0
    assert (props.b, props.c) == (-0.087, -0.58)


@pytest.mark.parametrize("Su_E", [0.011, 0.0111, 0.0122, 0.02])
def test_refused_at_and_beyond_the_bound(Su_E):
    with pytest.raises(MaterialScopeError, match="d170"):
        uml(Su=Su_E * 200000.0, E=200000.0)


@pytest.mark.parametrize("Su, E", [NI300, S65A])
def test_whole_law_refused_for_every_consumer(Su, E):
    params = {"Su": Su, "E": E, "nu": 0.3, "material_class": "steel"}
    with pytest.warns(RuntimeWarning), pytest.raises(MaterialScopeError):
        ensure_axial_fatigue_props(params)  # sigma'_f = 1.5 Su included
    with pytest.warns(RuntimeWarning), pytest.raises(MaterialScopeError):
        ensure_shear_fatigue_props(params)
    with pytest.raises(MaterialScopeError):
        strain_life_fill(Su, E, "steel")


def test_workbook_constants_still_bypass_the_estimate():
    params = {"Su": S65A[0], "E": S65A[1], "sigma_f": 3000.0, "epsilon_f": 0.1}
    params |= {"b_fat": -0.08, "c_fat": -0.6}
    assert ensure_axial_fatigue_props(params).sigma_f == 3000.0


@pytest.mark.parametrize("model", [GSA(), Liu2021()])
def test_dependent_plane_models_raise_material_scope(model):
    s = np.diag([0.0, 400.0, 0.0])
    eps = s / S65A[1]
    params = {"Su": S65A[0], "E": S65A[1], "nu": 0.3}
    with pytest.warns(RuntimeWarning), pytest.raises(MaterialScopeError):
        model.evaluate_on_plane(S0r=-s, E0r=-eps, S1r=s, E1r=eps, params=params)


def test_calibration_records_the_refusal():
    record = calibrate_workbook(DATA / "30_18Ni300_LPBF_Karolczuk.xlsx", planes=False)
    assert not set(STRAIN_LIFE) & set(record["params"])
    for name in STRAIN_LIFE:
        assert "d170" in record["unidentified"][name]
    assert all(math.isfinite(v) for v in record["params"].values())
