"""LI: Li, Wang, Li & Qiu (2021) Eur J Mech A/Solids 90:104353, doi:10.1016/j.euromechsol.2021.104353,
Eqs. (3), (20)-(31) pp.4-6 and Table 1 p.7 (PDF supplied by the maintainer, 2026-12-11).

Findings:
- Eq. (3) and its critical plane (maximum shear strain energy density, ties to the larger normal
  strain energy density) are implemented as published, on elastic strains (the paper uses the
  effective Poisson ratio of Eq. 6 and stabilised elastic-plastic stresses).
- The weight L is fitted on uniaxial test data (Eq. 32) that the paper does not print. The Table 1
  strain-life curves do not reproduce it (e.g. 304 SS gives L > 10 against 3.78, S460N 2.0 against
  0.53), so L is transcribed but not checked.
"""

import numpy as np
import pytest
from _paper import bending_torsion, load_table

from multifat.eval.evaluator import best_cp_for_case
from multifat.models.cp_methods.li import LI
from multifat.planes.sampling import build_R_list

LI21 = load_table("li2021_table1")
PLANES = build_R_list()


def _best(method, params, sigma, tau, E, nu):
    """Plane search on R = -1 bending/torsion with elastic strains."""
    S = bending_torsion(sigma, tau)
    strain = ((1 + nu) * S - nu * np.trace(S) * np.eye(3)) / E
    return best_cp_for_case(
        S0=S, S1=-S, E0=strain, E1=-strain, R_list=PLANES, method=method, params=params
    )


@pytest.mark.parametrize("r", list(LI21.itertuples()), ids=lambda r: r.material)
def test_li_uniaxial_is_the_left_side_of_eq31(r):
    """R = -1 tension: (Delta sigma Delta eps / 8) [(1 + nu) + L (1 - nu)/2] (Eqs. 26-31)."""
    E, nu, s_a = r.E_GPa * 1e3, r.nu_e, 0.5 * r.sigma_f
    eps_a = s_a / E
    best = _best(LI(), {"E": E, "nu": nu, "L_LI": r.L}, s_a, 0.0, E, nu)
    expected = (2 * s_a) * (2 * eps_a) / 8 * ((1 + nu) + r.L * (1 - nu) / 2)
    assert best.by_metric == pytest.approx(expected, rel=1e-9)


@pytest.mark.parametrize("r", list(LI21.itertuples()), ids=lambda r: r.material)
def test_li_torsion_is_the_elastic_part_of_eq24(r):
    """R = -1 torsion (Eqs. 20-24): (Delta tau/2)(Delta gamma/2) = tau_a^2 / G."""
    E, nu = r.E_GPa * 1e3, r.nu_e
    tau_a = r.tau_f * (2 * 1e5) ** r.b0
    best = _best(LI(), {"E": E, "nu": nu, "L_LI": r.L}, 0.0, tau_a, E, nu)
    assert best.by_metric == pytest.approx(tau_a**2 * 2 * (1 + nu) / E, rel=1e-9)
