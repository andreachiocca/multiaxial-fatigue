# Bibliography and source mapping

The method names below match the registry. `_ext` variants inherit the base source but change plane selection; see [the audit](method-audit.md). A citation associates a formulation with its source; it does not imply that full text or all validation data were available.

## FS

Fatemi & Socie (1988), A critical plane approach to multiaxial fatigue damage including out-of-phase loading.

Original article: https://doi.org/10.1111/j.1460-2695.1988.tb01169.x

## FIN

Findley (1959), A theory for the effect of mean stress on fatigue of metals under combined torsion and axial load or bending.

Original article: https://doi.org/10.1115/1.4008327

## SWT

Smith, Watson & Topper (1970), A stress-strain function for the fatigue of metals, Journal of Materials 5(4), 767–778.

No DOI is asserted; the full bibliographic citation above identifies the original publication.

## MATAKE

Matake (1977), An explanation on fatigue limit under combined stress.

Original article: https://doi.org/10.1299/jsme1958.20.257

## MCD

McDiarmid (1991), A general criterion for high cycle multiaxial fatigue failure.

Original article: https://doi.org/10.1111/j.1460-2695.1991.tb00673.x

## MGSE_YU

Yu, Zhu, Liu & Liu (2017), Multiaxial fatigue damage parameter and life prediction without any additional material constants, Eq. (11).

Original article: https://doi.org/10.3390/ma10080923

## MGSE_ZHU

Zhu et al. (2018), Evaluation and comparison of critical plane criteria for multiaxial fatigue analysis of ductile and brittle materials.

Original article: https://doi.org/10.1016/j.ijfatigue.2018.03.028

## MSWT

Modified SWT form reported by Zhu et al. (2018), Evaluation and comparison of critical plane criteria for multiaxial fatigue analysis of ductile and brittle materials.

Original article: https://doi.org/10.1016/j.ijfatigue.2018.03.028

## MKBM

Li et al. (2011), Multiaxial fatigue life prediction for various metallic materials based on the critical plane approach.

Original article: https://doi.org/10.1016/j.ijfatigue.2010.07.003

## LIU2021

Liu, Ran, Wei & Zhang (2021), A critical plane-based multiaxial fatigue life prediction method considering the material sensitivity and the shear stress.

Original article: https://doi.org/10.1016/j.ijpvp.2021.104532

## LI

Li et al. (2021), Multiaxial fatigue life prediction for metals by means of an improved strain energy density-based critical plane criterion.

Original article: https://doi.org/10.1016/j.euromechsol.2021.104353

## GSE

Ince & Glinka (2014), A generalized fatigue damage parameter for multiaxial fatigue life prediction under proportional and non-proportional loadings.

Original article: https://doi.org/10.1016/j.ijfatigue.2013.10.007

## GSA

Ince & Glinka (2014), A generalized fatigue damage parameter for multiaxial fatigue life prediction under proportional and non-proportional loadings.

Original article: https://doi.org/10.1016/j.ijfatigue.2013.10.007

## BP

Böhme & Papuga (2024), Advancements in stress-based multiaxial fatigue prediction: A data-driven approach and a new criterion.

Original article: https://doi.org/10.1111/ffe.14281

## CAIM

Böhme, Papuga & Lange (2026), Decoupling amplitude and mean stress effects in multiaxial fatigue: A critical–integral approach.

Original article: https://doi.org/10.1111/ffe.70244

## CARSPA

Carpinteri & Spagnoli (2001), Multiaxial high-cycle fatigue criterion for hard metals.

Original article: https://doi.org/10.1016/S0142-1123(00)00075-X

Averaging of the principal directions: Carpinteri, Macha, Brighenti & Spagnoli (1999), Expected principal stress directions under multiaxial random loading. Part I: theoretical aspects of the weight function method, https://doi.org/10.1016/S0142-1123(98)00046-2

Notation of the Euler angles: Carpinteri, Brighenti & Spagnoli (2000), A fracture plane approach in multiaxial high-cycle fatigue of metals, https://doi.org/10.1046/j.1460-2695.2000.00265.x

## DANGVAN

Dang Van (1973), Sur la résistance à la fatigue des métaux, Sciences et Technique de l'Armement 47, 647–722.

Implemented form and calibration: Böhme, Papuga & Lange (2026), Eq. (3), https://doi.org/10.1111/ffe.70244

## OTT

Tveit et al. (2024), A continuum approach to multiaxial high-cycle fatigue modeling for ductile metallic materials.

Original article: https://doi.org/10.1016/j.rineng.2024.102171

## SWTD

Kujawski (2014), A deviatoric version of the SWT parameter.

Original article: https://doi.org/10.1016/j.ijfatigue.2013.12.002

## ZHU_EDP

Zhu et al. (2019), A novel energy-based equivalent damage parameter for multiaxial fatigue life prediction.

Original article: https://doi.org/10.1016/j.ijfatigue.2018.11.025

## CROSSLAND

Crossland (1956), Effect of large hydrostatic pressures on the torsional fatigue strength of an alloy steel, Proceedings of the International Conference on Fatigue of Metals.

Implemented as restated by Papadopoulos et al. (1997), Eqs. (44), (65)-(66): https://doi.org/10.1016/S0142-1123(96)00064-3

## SINES

Sines (1959), Behavior of metals under complex static and alternating stresses, in Metal Fatigue, McGraw-Hill.

Implemented as restated by Papadopoulos et al. (1997), Eqs. (44), (62)-(64): https://doi.org/10.1016/S0142-1123(96)00064-3

## Additional formulation sources

- GSE/GSA equations were cross-checked in Yu et al. (2017), Eqs. (3)–(4), [open full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC5578289/). MGSE_YU is Eq. (11), not that paper's separate final proposed parameter.
- MSWT lineage: Jiang (2000), *A fatigue criterion for general multiaxial loading*, https://doi.org/10.1046/j.1460-2695.2000.00247.x. The current code implements the scalar form recorded in Zhu (2018), not a full incremental implementation of Jiang (2000).
- BP implementation equations and R=0 estimates: Böhme, Papuga & Lange (2026), https://doi.org/10.1111/ffe.70244. The user-supplied MATLAB file `damage_criteria_CAIM.m` applies specifically to CAIM.
- FS maximum-damage extension: Chiocca (2024), *Closed-form solution for the Fatemi-Socie extended critical plane parameter in case of linear elasticity and proportional loading*, https://doi.org/10.1111/ffe.14153. The repository uses a numerical plane scan, not this closed-form solution.
- Harmonic shear and deviatoric amplitudes (MCC, MCE; `models/utils/shear_amplitude.py`, `invariant_methods/stress_invariants.py`): Papuga, Cízová & Karolczuk (2021), Validating the methods to process the stress path in multiaxial high-cycle fatigue criteria, Materials 14, 206, https://doi.org/10.3390/ma14010206; Cízová (2021), master thesis, Czech Technical University in Prague. See [shear-amplitude.md](shear-amplitude.md).

## Notch methods

- TCD: Taylor (1999), *Geometrical effects in fatigue: a unifying theoretical model*, International Journal of Fatigue 21, 413–420, https://doi.org/10.1016/S0142-1123(99)00007-9; Susmel & Taylor (2007), *A novel formulation of the theory of critical distances to estimate lifetime of notched components in the medium-cycle fatigue regime*, Fatigue & Fracture of Engineering Materials & Structures 30, 567–581, https://doi.org/10.1111/j.1460-2695.2007.01122.x; El Haddad, Topper & Smith (1979), *Prediction of non propagating cracks*, Engineering Fracture Mechanics 11, 573–584, https://doi.org/10.1016/0013-7944(79)90081-X.
- MWCM with the TCD: Susmel & Taylor (2003), *Two methods for predicting the multiaxial fatigue limits of sharp notches*, Fatigue & Fracture of Engineering Materials & Structures 26, 821–833, https://doi.org/10.1046/j.1460-2695.2003.00683.x; Lazzarin & Susmel (2003), *A stress-based method to predict lifetime under multiaxial fatigue loadings*, Fatigue & Fracture of Engineering Materials & Structures 26, 1171–1187, https://doi.org/10.1046/j.1460-2695.2003.00723.x; Susmel (2008), *Multiaxial fatigue limits and material sensitivity to non-zero mean stresses normal to the critical planes*, Fatigue & Fracture of Engineering Materials & Structures 31, 295–309, https://doi.org/10.1111/j.1460-2695.2008.01228.x; Susmel & Taylor (2008), *The Modified Wöhler Curve Method applied along with the Theory of Critical Distances to estimate finite life of notched components subjected to complex multiaxial loading paths*, Fatigue & Fracture of Engineering Materials & Structures 31, 1047–1064, https://doi.org/10.1111/j.1460-2695.2008.01296.x.

- SED: Lazzarin & Zambardi (2001), *A finite-volume-energy based approach to predict the static and fatigue behavior of components with sharp V-shaped notches*, International Journal of Fracture 112, 275–298, https://doi.org/10.1023/A:1013595930617; Lazzarin & Berto (2005), *Some expressions for the strain energy in a finite volume surrounding the root of blunt V-notches*, International Journal of Fracture 135, 161–185, https://doi.org/10.1007/s10704-005-3943-6; Berto & Lazzarin (2009), *A review of the volume-based strain energy density approach applied to V-notches and welded structures*, Theoretical and Applied Fracture Mechanics 52, 183–194, https://doi.org/10.1016/j.tafmec.2009.10.001; Berto, Lazzarin & Yates (2011), *Multiaxial fatigue of V-notched steel specimens: a non-conventional application of the local energy method*, Fatigue & Fracture of Engineering Materials & Structures 34, 921–943, https://doi.org/10.1111/j.1460-2695.2011.01585.x.

- ECP: Chiocca & Frendo (2024), *Fatigue assessment of structural components through the Effective Critical Plane factor*, International Journal of Fatigue 189, 108565, https://doi.org/10.1016/j.ijfatigue.2024.108565 (data: https://doi.org/10.5281/zenodo.12721131); Chiocca, Pedranz, Zanini, Carmignato, Fontanari, Benedetti & Frendo (2025), *Application of the Effective critical plane approach for the fatigue assessment of ductile cast iron under multiaxial and non-proportional loading conditions*, International Journal of Fatigue 192, 108716, https://doi.org/10.1016/j.ijfatigue.2024.108716 (data: https://doi.org/10.5281/zenodo.14198237); Chiocca & Frendo (2026), *Fatigue assessment of welded joints subjected to multiaxial loading conditions through the Effective Critical Plane approach*, Fatigue & Fracture of Engineering Materials & Structures, https://doi.org/10.1111/ffe.70429; Frendo, Chiocca & Sgamma (2025), *A perspective on the structural integrity of notched components through the Effective Critical Plane approach*, Engineering Failure Analysis 175, 109517, https://doi.org/10.1016/j.engfailanal.2025.109517.

## Master-curve (S-N) models

Not fatigue criteria: the curves that convert a damage parameter to life (`--sn-model`, `multifat.eval.sn_curves`).

- Kohout & Věchet (2001), *A new function for fatigue curves characterization and its multiple merits*, International Journal of Fatigue 23, 175–183, https://doi.org/10.1016/S0142-1123(00)00082-7. Implemented: form (H2), finite-life and high-cycle region.
- Basquin (1910), *The exponential law of endurance tests*, Proceedings ASTM 10, 625–630 (default master curve).
- Stromeyer (1914), *The determination of fatigue limits under alternating stress conditions*, Proceedings of the Royal Society A 90, 411–425.
