# Feedback on the FatPy nomenclature v01

Notes from mapping the multifat parameters onto `nomenclature_v01.xlsx` (sheets *Material
parameters*, *Experiment parameters*, *Abbreviations*, *checkup*). multifat
(`andreachiocca/multiaxial-fatigue`, FABER WG4.3) is expected to merge into FatPy. The resulting
correspondence is the *FatPy nomenclature* table of [`docs/notation.md`](../notation.md). Most
multifat material quantities have a FatPy key. The points below are what a multiaxial
fatigue-assessment code needs, or found ambiguous.

## 1. Quantities without a key

| Quantity | Why it is needed | Suggested key |
| --- | --- | --- |
| Run-out flag (censored test) | A run-out is a lower bound on life, not a failure. Fits and error statistics must treat it differently. | `runout` (bool) or `test_status` (`failure` / `runout`) |
| Torsional ultimate strength $\tau_b$ | Used by mean-shear corrections (e.g. Gerber in Liu, Xie & Hao 2025) | `ult_shear_strength` |
| Reference life of a fatigue limit | A limit is defined at a number of cycles (e.g. $2\cdot10^6$). Run-outs stopped earlier are not limit states. | `fat_lim_ref_life` |
| Per-component load description | Multiaxial tests need, per component (axial, torsional, radial): amplitude, mean and phase. `stress_amp`, `mean_stress` and `phase_shift` are scalars. | e.g. `stress_amp_ax`, `stress_amp_tor`, `phase_shift_tor` |
| Strain amplitudes | Strain-controlled and strain-based criteria | `strain_amp`, `shear_strain_amp` |
| Method constants | Criteria carry fitted constants (Fatemi–Socie $k$, Findley $k$, …) | a convention such as `<method>_<symbol>`, e.g. `fs_k`, `findley_k` |
| Source of each value | Several sources often report one property. multifat keeps every source row with its DOI. | `reference` per value |

## 2. Ambiguous definitions

- **`fat_lim_ten_0`, `fat_lim_tor_0`.** They don't say whether the repeated (R = 0) limit is
  the amplitude or the maximum stress; the two differ by a factor of 2. multifat stores the
  maximum.
- **`fat_lim_ten_m1` versus `fat_lim_ben_m1`.** The split is useful, and multifat now records it
  per source. A bending limit is usually higher than the push-pull limit because of the stress
  gradient. The note could say which one a criterion's calibration expects.
- **`biaxiality_ratio` (λ).** Is it $\sigma_2/\sigma_1$, or the amplitude ratio
  $\sigma_a/\tau_a$ used in tension–torsion papers? Both are in use.
- **`stress_ratio` (R).** For multiaxial loading it is defined per component; a single R is
  ambiguous.

## 3. Units

- Young's modulus is in **GPa** while the torsion elastic modulus and every stress are in
  **MPa**. A single unit for stresses and moduli would avoid factor-1000 errors; multifat uses
  MPa throughout.
- `hardness` lists the unit as `HV, HB, HRC`. The scale would need its own field.

## 4. Spelling and form of the keys

- **Typo.** "coeffecient" in the *Abbreviations* and *checkup* sheets.
- **`coef` suffix.** The abbreviation list gives `coef`, but keys mix `coef` (`fat_strength_coef`)
  and `coeff` (`cyc_hard_coeff`, `bergmann_coeff`).
- **`cyc_hard_ext`** (cyclic hardening exponent) should probably be `cyc_hard_exp`, by analogy
  with `fat_strength_exp`.
- **Torsion symbols.** The LaTeX symbols of the torsion coefficients are written $\sigma_f't$
  and $\varepsilon_f't$. The usual symbols are $\tau_f'$ and $\gamma_f'$.
- **Invalid Python identifiers.** `fat_lim_tor_A_-1` and `fat_lim_tor_B-1` contain `-`. The
  `m1` suffix of `fat_lim_ten_m1` already solves this.
- **Rows without a final key.** About 30 rows, e.g. `C_FIN`, `W_F-1`, `NF_F-1`, `R_AS`,
  `KD_DEFF_S`, `L_CHAR`, `D_K_TH`, have no description or key yet.

## 5. What multifat does in the meantime

- multifat keeps its own Python names. `docs/notation.md` lists the FatPy key of each one, for
  translation at the merge.
- New multifat names are built from the FatPy abbreviation list when no paper symbol applies.
- Workbooks may record how the axial R = -1 fatigue limit was obtained, through the Summary
  column `Axial fatigue limit loading`. This maps it onto `fat_lim_ten_m1` or `fat_lim_ben_m1`.

## 6. Material, process and specimen metadata (updated spreadsheet, December 2026)

Checked against the updated spreadsheet `nomenclature_updated_1.xlsx` (sheet *Experiment
parameters* and the abbreviation list). multifat now records, per dataset, the material state,
the production route and the specimen and test conditions (`docs/material-metadata.md`, d170).
Additively manufactured and welded material need many more descriptors than base material,
because process, surface and defects decide where the cracks start.

### 6.1 Keys that are missing

| Quantity | Why it is needed | Suggested key |
| --- | --- | --- |
| Production route (`wrought`, `cast`, `additive`, `welded`) as a controlled value | Datasets of different routes are never pooled; `manufacturing_method` is free text | `manufacturing_route` (enum) |
| Provenance status of a value (`published`, `derived`, `assumed`, `decision`, `not_reported`) and its source | Separates a printed value from a declared one, and "not given" from "not extracted" | `status`, `reference` per value |
| Hardness scale | `hardness` lists HV, HB and HRC as one unit | `hardness_scale` |
| Material family / subfamily | Family-specific estimates (uniform material law) | `material_family`, `material_subfamily` |
| Heat-treatment steps (type, temperature, time, cooling) and temper designation | Strength class and microstructure | `heat_treat_steps`, `temper_designation` |
| Product form and dimension | Rolled, forged, extruded, cast, as-built | `product_form` |
| AM process (ISO/ASTM 52900), machine, parameter set | One AM batch per machine and parameter set | `am_process`, `am_machine`, `am_params_set` |
| AM parameters | layer thickness, laser power, scan speed, hatch spacing, energy density, scan strategy | `layer_thick`, `laser_power`, `scan_speed`, `hatch_spacing`, `vol_energy_density`, `scan_strategy` |
| Build orientation | Defect orientation relative to the load | `build_orient` (+ angle) |
| HIP and stress relief | Close or relax the defects and residual stresses | `hip_applied`, `hip_temp`, `hip_pressure`, `hip_time`, `stress_relief_applied` |
| Surface state per surface | Tubes have an outer and an inner surface; as-built and machined fail differently | `surf_finish_outer`, `surf_finish_inner` (or a per-surface dict) |
| Areal roughness (ISO 25178) and profile Rt, Rv | AM surfaces | `surf_roughness_Sa`, `surf_roughness_Sv`, `surf_roughness_Rt`, `surf_roughness_Rv` |
| Defect descriptors | porosity, relative density, Murakami sqrt(area) of the largest or initiating defect, extreme-value parameters, inspection method and resolution | `porosity`, `rel_density`, `defect_sqrt_area`, `defect_ev_location`, `defect_ev_scale`, `defect_analysis_method` |
| Initiating defect size per test | Murakami-type estimates | `ci_defect_sqrt_area` (with `ci_site`) |
| Weld process (ISO 4063), joint type, zone, filler, heat input | Welded material | `weld_process`, `weld_joint_type`, `weld_zone`, `weld_filler`, `weld_heat_input` |
| Post-weld treatment, misalignment (`k_m`), toe geometry, quality level | Weld fatigue strength | `post_weld_treat`, `misalign_axial`, `misalign_angular`, `misalign_km`, `weld_toe_radius`, `weld_quality_level` |
| Casting process, section thickness, nodularity, matrix | Cast iron and cast aluminium | `cast_process`, `cast_section_thick`, `graphite_nodularity`, `matrix` |
| Control mode, waveform, failure criterion with threshold, run-out criterion | Lives at separation and at a 20 % stiffness drop are not comparable | `control_mode`, `waveform`, `failure_criterion`, `runout_criterion` |
| Life unit of the source | Strain-life papers give reversals 2N_f | `life_unit` (`cycles`, `reversals`) |
| Stress definition | nominal, net or gross section, local, hot spot, effective notch | `stress_definition` |

### 6.2 Points on the updated spreadsheet

- The *Material parameters* sheet of v01 (with `fat_lim_ten_m1`, `cyc_hard_coeff`, ...) is not in
  the updated file. Is it superseded, or kept separately?
- `fract_toughness` (Final) is built from `fract`, while the abbreviation list gives `frac`
  (the suggested `frac_toughness` follows it); likewise `fract_surf_analysis`.
- `residual_stresses` (Final) against `res` in the abbreviation list (suggested `res_stress`,
  as used by `res_stress_micro` and `res_stress_surf_treated`).
- `thermo_chemical_fat_type` (Final) where the suggestion and the description say
  thermomechanical (`thermomech_fat_type`).
- `crack_growth_model_VAL`, `total_fat_life_VAL`, `residual_stresses_after_VAL` mix upper case
  into snake case; `va` is the listed abbreviation.
- `surf_roughness_Ra` keeps the standard symbol `Ra` (good), but then `Rz`, `Sa`, ... should follow
  the same rule.
- `fat_strength` ("endurance limit or fatigue strength at a given cycle number") needs the
  loading mode, the stress ratio and the reference life to be usable (see section 2).
- `stress_concentration_factor` does not distinguish the loading mode (axial, torsion, bending).
- "coeffecient" is still misspelt in the abbreviation list.

### 6.3 Data read off figures

Experimental points are often available only in figures. multifat marks them `digitised` (a
value status distinct from published, derived and assumed) and records, per dataset, the
extraction method (`vector` or `raster`), the source figure, the 1-sigma uncertainty of the
stress (%) and of log10 N, and how the run-out flags were verified. Suggested keys:
`data_basis` (`tabulated`, `digitised`, `fitted_curves_only`), `digitisation_method`,
`source_figure`, `stress_uncert`, `log_life_uncert`, `runout_verification`.
