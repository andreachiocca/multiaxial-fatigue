"""MGSE_YU: Yu, Zhu, Liu & Liu (2017) Materials 10:923, doi:10.3390/ma10080923, Eq. (11) p.4 and
Table 1 p.5 (PDF supplied by the maintainer, 2026-12-11).

Findings:
- Eq. (11) is implemented as printed; on elastic strains its torsion value is the elastic part of
  the life relation of Eq. (11), checked below with the Table 1 constants of TC4.
- The paper places the critical plane "close to the maximum shear strain plane" (p.4); the
  repository maximises MGSE itself (method audit), which makes MGSE_YU equal to GSE (Ince & Glinka
  2014) on every case. The experimental lives are given only in figures.
"""

import numpy as np
import pytest
from _paper import bending_torsion, load_table

from multifat.eval.evaluator import best_cp_for_case
from multifat.models.cp_methods.mgse_yu import MGSE_Yu
from multifat.planes.sampling import build_R_list

YU = load_table("yu2017_table1").iloc[0]
PLANES = build_R_list()


def _best(method, params, sigma, tau, E, nu):
    """Plane search on R = -1 bending/torsion with elastic strains."""
    S = bending_torsion(sigma, tau)
    strain = ((1 + nu) * S - nu * np.trace(S) * np.eye(3)) / E
    return best_cp_for_case(
        S0=S, S1=-S, E0=strain, E1=-strain, R_list=PLANES, method=method, params=params
    )


@pytest.mark.parametrize("N", [1e4, 1e5, 1e6])
def test_mgse_yu_torsion_is_the_elastic_part_of_eq11(N):
    """Fully reversed torsion with tau_a = tau_f' (2N)^b0: MGSE = tau_f'^2/G (2N)^(2 b0)."""
    E, nu = YU.E_GPa * 1e3, YU.nu_e
    G = E / (2 * (1 + nu))  # elastic workbook strains: isotropic G
    tau_a = YU.tau_f * (2 * N) ** YU.b0
    best = _best(MGSE_Yu(), {"E": E, "nu": nu}, 0.0, tau_a, E, nu)
    assert best.by_metric == pytest.approx(YU.tau_f**2 / G * (2 * N) ** (2 * YU.b0), rel=1e-9)
