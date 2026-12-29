"""Empirical estimation of missing fatigue properties.

The Excel material files used by this repository may not contain full
strain-life parameters (σ'_f, ε'_f, b, c, etc.).

When they are missing, they are estimated with the empirical relations of
Zhao et al. (2020) *Fatigue Properties Estimation and Life Prediction for
Steels under Axial, Torsional, and In-Phase Loading*.

The formulas used here are **not dependent on hardness**: the *Uniform Material
Law* variant (Baumel & Seeger), as summarized in Zhao et al. (2020):

  σ'_f = 1.5 σ_u
  b    = -0.087
  ε'_f = 0.59 ψ
  c    = -0.58
  ψ = 1                       if (σ_u/E) <= 0.003
      1.375 - 125 (σ_u/E)     otherwise

These relations were developed for steels. They are the fallback when the workbook
does not provide fatigue properties, with a warning, for a material declared as steel
or whose class is not declared (Summary column "Material class"); a material declared
as another class gets no estimate (issue #176).

Repository choices:
  - Validity bound psi > 0, i.e. sigma_u/E < 1.375/125 = 0.011 (decision d170). The original
    source (Baumel & Seeger 1990, Materials Data for Cyclic Loading, Supplement 1) is not
    available to the repository, so no validity range stated there could be checked; the bound
    is mathematical: at sigma_u/E >= 0.011 the psi line gives epsilon'_f <= 0 (and gamma'_f <= 0),
    which no strain-life curve admits. Outside it the whole law is refused, sigma'_f = 1.5 sigma_u
    included, with ``MaterialScopeError``: the models that would run on the estimate are reported
    as out of scope instead of running on invalid constants. Affected workbooks (sigma_u/E):
    13_S65A (0.0122) and 30_18Ni300_LPBF_Karolczuk (0.0111).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping
import math
import warnings

from multifat.models.errors import MaterialScopeError

# psi = 1.375 - 125 sigma_u/E reaches 0 here: epsilon'_f <= 0 at and above (decision d170).
UML_STEEL_SU_E_MAX = 1.375 / 125.0


@dataclass(frozen=True)
class AxialFatigueProps:
    sigma_f: float  # σ'_f  [MPa]
    epsilon_f: float  # ε'_f [-]
    b: float
    c: float


@dataclass(frozen=True)
class ShearFatigueProps:
    tau_f: float  # τ'_f [MPa]
    gamma_f: float  # γ'_f [-]
    b0: float
    c0: float


def estimate_axial_fatigue_props_uniform_material_law(*, Su: float, E: float) -> AxialFatigueProps:
    """Estimate (σ'_f, ε'_f, b, c) from Su and E (no hardness).

    Raises
    ------
    MaterialScopeError
        If Su/E >= 1.375/125 = 0.011, where psi <= 0 would give epsilon'_f <= 0 (decision d170).
    """
    Su = float(Su)
    E = float(E)
    if Su <= 0 or E <= 0:
        raise ValueError(f"Su and E must be > 0. Got Su={Su}, E={E}")
    if Su / E >= UML_STEEL_SU_E_MAX:
        raise MaterialScopeError(
            f"uniform material law (steel form) outside its range: Su/E = {Su / E:.5f} >= "
            f"{UML_STEEL_SU_E_MAX:.3f} gives psi = 1.375 - 125 Su/E <= 0, so epsilon'_f <= 0 "
            f"(Su = {Su:g} MPa, E = {E:g} MPa; decision d170)"
        )

    sigma_f = 1.5 * Su
    b = -0.087

    r = Su / E
    psi = 1.0 if r <= 0.003 else (1.375 - 125.0 * r)
    epsilon_f = 0.59 * psi
    c = -0.58
    return AxialFatigueProps(
        sigma_f=float(sigma_f), epsilon_f=float(epsilon_f), b=float(b), c=float(c)
    )


def ensure_axial_fatigue_props(params: Mapping[str, float]) -> AxialFatigueProps:
    """Return axial fatigue props from params, estimating if missing."""
    # Prefer user-provided values
    have = all(
        k in params and params[k] is not None for k in ("sigma_f", "epsilon_f", "b_fat", "c_fat")
    )
    if have:
        return AxialFatigueProps(
            sigma_f=float(params["sigma_f"]),
            epsilon_f=float(params["epsilon_f"]),
            b=float(params["b_fat"]),
            c=float(params["c_fat"]),
        )

    # The uniform material law is used in its steel form only (issue #176): a material declared
    # as another class gets no estimate, and the model needing it is skipped.
    material_class = params.get("material_class")
    if material_class not in (None, "steel"):
        from multifat.models.errors import MissingParamsError

        raise MissingParamsError(
            "uniform material law",
            ["sigma_f", "epsilon_f", "b_fat", "c_fat"],
            hint=f"the steel-form estimate does not apply to a material declared as "
            f"{material_class!r} (issue #176)",
        )

    # Estimate from Su and E
    Su = params.get("Su", None)
    E = params.get("E", None)
    if Su is None or E is None:
        raise KeyError(
            "Missing axial fatigue properties and cannot estimate because Su and/or E are missing."
        )

    warnings.warn(
        "Axial fatigue properties (sigma_f, epsilon_f, b_fat, c_fat) were not present in the material data file. "
        "Estimating them using the Uniform Material Law (Zhao et al., 2020). "
        "Note: this empirical law is validated for steels.",
        RuntimeWarning,
        stacklevel=2,
    )
    return estimate_axial_fatigue_props_uniform_material_law(Su=float(Su), E=float(E))


def ensure_shear_fatigue_props(params: Mapping[str, float]) -> ShearFatigueProps:
    """Return shear fatigue props, deriving from axial if missing.

    Uses the common von Mises relations (also used in several of the attached
    multiaxial fatigue papers):

      τ'_f = σ'_f / √3
      γ'_f = √3 ε'_f
      b0 = b
      c0 = c
    """
    have = all(k in params and params[k] is not None for k in ("tau_f", "gamma_f", "b0", "c0"))
    if have:
        return ShearFatigueProps(
            tau_f=float(params["tau_f"]),
            gamma_f=float(params["gamma_f"]),
            b0=float(params["b0"]),
            c0=float(params["c0"]),
        )

    warnings.warn(
        "Shear fatigue properties (tau_f, gamma_f, b0, c0) were not present in the material data file. "
        "Deriving them from axial fatigue properties using von-Mises relations: "
        "tau_f = sigma_f/sqrt(3), gamma_f = sqrt(3)*epsilon_f, b0=b, c0=c.",
        RuntimeWarning,
        stacklevel=2,
    )

    axial = ensure_axial_fatigue_props(params)
    rt3 = math.sqrt(3.0)
    return ShearFatigueProps(
        tau_f=float(axial.sigma_f / rt3),
        gamma_f=float(axial.epsilon_f * rt3),
        b0=float(axial.b),
        c0=float(axial.c),
    )
