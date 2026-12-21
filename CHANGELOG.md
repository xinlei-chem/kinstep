# Changelog

All notable changes to KinSTEP are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and versions follow
[Semantic Versioning](https://semver.org/).

## [0.2.0] - 2026-12-24

<!-- Replace this planned date with the actual release date before publication. -->

### Fixed

- The solver checks each irreversible step's projected net flux against its forward rate.
  A negative projection or the loss of a positive flux to zero triggers automatic precision
  refinement. The sonochemical benchmark now solves the cold phase, hot spot and
  mean-temperature reference separately at 60-digit precision.
- The photocatalytic benchmark now brackets the crossover over the full generation range.
  For the hole-driven example at `f = 0.2`, the self-consistent crossover occurs at
  `G = 5.287 × 10⁹` pairs per site per second, with `G/(2G*) = 1.000`. The
  fixed-coverage estimate of `G* = 3.84 × 10¹⁸` uses the same units.
- The CatMAP CO-oxidation benchmark now distinguishes 193 matching solutions, four
  different converged solutions and 28 unconverged KinSTEP points out of 225. Coverage
  deviations use the 193 matches. Median relative step-rate deviations use the 91
  matching points with a CatMAP balance residual below 10⁻¹⁰.

- **High-precision solver ignored driver corrections.** When `steady_state` escalated to the
  arbitrary-precision backend (`precision="high"`, or `"auto"` when double precision was judged
  insufficient), it received the uncorrected energies, so the electrode potential (and any other
  driver correction) was silently dropped. The escalated result was the solution at `U = 0`.
  Example: two-step HER at `U = -0.20 V` gave `j = -1.86e3 A m^-2` instead of `-9.29e4 A m^-2`.
  In the v0.1.0 HER potential–pH map, 321 of the 1728 points (pH >= 6.8, low current) were
  affected; the qualitative conclusion is unchanged, the Tafel-slope statistics change. Steps whose
  rate constant is not of the form `A exp(-Ga/kT)` with the common prefactor (`given`, `collision`,
  per-step `A_pre`) are now also passed to the backend as equivalent barriers. Covered by T18 (6).
- **`photo_steady` returned a non-converged steady state without saying so.** When the inner
  steady state failed (for example a dark coverage of ~1e-37 under a near-equilibrium step, beyond
  double precision), `photo_steady` returned its rates as the answer: in one such case the
  back-contact current was 2.5e9 A m^-2 with a hole-balance residual of -6.8e8 and no warning.
  The solver now retries a stalled inner solve with coverages in the interior of the
  allowed range. It verifies surface mass balance from the net fluxes after a stage-4
  solve and can increase precision in automatic mode. An unresolved surface state
  raises `SolverError`. Returned results report both carrier balances and warn when
  either relative imbalance exceeds 1e-6.
- `transient()` gained a wall-clock budget (`budget_s`) checked inside the right-hand side, so an
  integration that never returns in a stiff corner now degrades to the next solver stage instead of
  hanging.
- **Photocatalytic carrier balance counted each consumed electron–hole pair twice.** In
  `photo_steady` the generation `G` (absorbed photons) and the recombination term are counted in
  electron–hole pairs, but the interface drain was `Σ(ν_cb + ν_vb)·r`, the number of electrons plus
  holes. The drain is now `½·Σ(ν_cb + ν_vb)·r`, so that the electron balance `G = R_rec + R_e` and
  the hole balance `G = R_rec + R_h` both close. Before the fix only half of the absorbed photons
  were accounted for at low flux (`R_e/G → 0.5`); the low- and high-flux limits of the light-intensity
  exponent are unchanged, but the crossover and the absolute rates shift. Covered by T12 (7).
- **Quantum yield renamed to what it is.** The quantity reported as `AQY` was divided by the
  *absorbed* photon flux, i.e. the internal quantum efficiency. `photo_steady` and the photo driver
  now report `IQE` (per absorbed photon) and `AQY` (per incident photon, `IQE × absorptance`).
  Code that read `info["AQY"]` and meant the old value must read `info["IQE"]`.
- **Missing `mpmath` no longer falls back silently to double precision.** When arbitrary precision is
  needed (`precision="high"`, or `"auto"` when double precision is judged insufficient) and `mpmath`
  is not installed, `steady_state` raises `kinstep.hp.HighPrecisionUnavailable`, whose message names
  the package to install; a scan stops instead of recording the point as unconverged. Pass
  `precision="double"` to obtain a double-precision result explicitly. Covered by T20, which blocks
  `mpmath` to simulate its absence.

### Added

- **General Shockley–Read–Hall recombination.** The photo driver supports unequal
  electron and hole lifetime weights and finite trap-level carrier concentrations.
  The defaults for `srh_weight_ratio`, `srh_n1_over_n0` and `srh_p1_over_p0`
  (1, 0 and 0) reproduce the previous expression at every splitting.

- **Enthalpy and entropy inputs.** `Ha_fwd` + `Sa_fwd` may replace `Ga_fwd`, and `dH_rxn` + `dS_rxn`
  may replace `dG_rxn` (eV and eV/K), so that `G(T) = H - T*S` is evaluated at every temperature.
  Needed for temperature-dependent kinetics (apparent activation energy, prefactor, activation
  entropy). Accepted in Python and in `.kinstep.toml`; DRC and the high-precision backend carry the
  entropy through; entropies are energy-type inputs for the provenance gate. With zero entropy the
  results are bit-identical to the free-energy inputs. Covered by T18.
- **Faradaic admittance spectrum.** `analyze.faradaic_admittance()` linearises the steady state and
  returns `Y_F(omega)`, its low- and high-frequency limits and the coverage relaxation times, for
  direct comparison with AC voltammetry and impedance data. Validated against re-solved steady-state
  `dj/dU` and against a time-domain small-sine simulation with the transient solver. Covered by T19.
- **Back-contact carrier extraction for photoelectrodes.** The pair-counted interface drain
  `½·Σ(ν_cb + ν_vb)·r` is only right for a particulate photocatalyst, where both carriers are
  consumed at the same surface. On a photoanode the surface consumes holes and the electrons leave
  through the back contact, so that drain counts only half of the hole consumption. The new state
  parameter `carrier_extraction` (`"none"`, `"electrons"` for a photoanode, `"holes"` for a
  photocathode) closes the two balances separately: the minority-carrier balance
  `G = R_rec + R_h,surf` fixes the splitting, and charge neutrality gives the extracted majority
  flux `R_back = R_h,surf − R_e,surf`, so that `G = R_rec + R_e,surf + R_back` also holds.
  `photo_steady` reports both residuals, `R_back`, the external current `j_back = e·Γ·R_back`, its
  mismatch with the electro driver's `j_curr` when one is stacked, and whether the splitting hit
  `qfl_max_eV`. Covered by T12 (8).
- **Coverage-dependent energies are now solved self-consistently.** `Driver.needs_theta` was
  declared in the driver API, but `steady_state` evaluated the energies once with `theta=None`.
  When a stacked driver needs the coverages, `steady_state` now freezes them, solves the ordinary
  steady state, and iterates `ln θ_out(θ_in) = ln θ_in` to closure with `scipy.optimize.root`;
  if the direct start fails it retries from a scan of starting coverages. The whole solver ladder
  (ODE, Newton, flux projection, arbitrary precision) is reused unchanged in the inner solve, and
  `photo_steady` composes with it.
- **`double_layer` driver: coverage-dependent interfacial potential drop.** `Δφ = Σ c_i θ_i`
  (state parameter `dl_coeff_V`) shifts only the steps tagged with `nu_dl` (charges crossing the
  interface) by `nu_dl·Δφ`, with `beta_dl` of it entering the barrier; purely chemical steps keep
  plain mass-action kinetics. For a single equilibrated charge-transfer step this is the Frumkin
  isotherm with `g = e·c`. Covered by T21: Frumkin closed form to 8.7e-13 at `c = 12.5 V`,
  reduction to Langmuir at `c = 0`, chemical steps unaffected, and both carrier balances of a
  photoanode closed together with the coverage self-consistency.

### Changed

- Automatic stage-4 refinement uses the relative flux-projection correction (above
  1e-6 by default) and the full scaled residual (above 1e-11). Removing the separate
  reversibility trigger preserves every net rate and all 234 refined points in the
  401-point ammonia synthesis scan.
- The hydrogen-evolution example now enforces activation barriers consistent with the
  reaction free energies. Its operating map scans hydrogen binding free energy and
  potential vs RHE at pH 0.
- The BiVO₄ example fits one recombination coefficient across potentials. Removing
  the potential-width parameter preserves all 27 held-out decisions across three
  models and three site densities. The source distribution includes the frozen
  parameters and all 144 predicted voltages in `paper/jcp/fig5/bivo4_fit/constant_kr/`.

- `rate_constants()` now runs through the same compiled path as the solver (`compile_rates` +
  `apply_state`) instead of a separate copy of the same arithmetic.
- **`mpmath` is now a required dependency.** The bundled ammonia volcano and flow-reactor
  examples use arbitrary precision, so a plain `pip install kinstep` must bring it in. The
  `highprec` extra is removed; `all` now only adds `matplotlib`. The regression suite checks the
  required dependencies first and no longer relaxes its thresholds when `mpmath` is absent.
- The figure and table reproduction scripts and reference data are collected in
  `paper/jcp/`. The v0.1.0 manuscript and supplementary sources remain in the
  v0.1.0 archive.

## [0.1.0] - 2026-10-24

Initial public release. Archived as DOI [10.5281/zenodo.23613004](https://doi.org/10.5281/zenodo.23613004).
