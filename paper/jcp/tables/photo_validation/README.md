# Verification of the illuminated carrier balance

All rates in `analytical.dat` are per site per second, quasi-Fermi-level (QFL) splittings are in eV, and current densities are in A m⁻². The external-circuit current is inapplicable to the particle and is recorded as `nan`. The electron and hole balance residuals are evaluated separately and divided by the generation rate $G$.

## Analytical references

Both benchmarks use 300 K, unit reactant activity, site density $10^{19}$ m⁻², absorptance 0.5, and bimolecular recombination $2[\exp(x)-1]$ per site per second, with $x=\Delta E_{\rm QFL}/k_BT$. The operating points use $G=8,30,300$ per site per second. The two steps have zero-bias forward barriers of 0.68 and 0.77 eV and the Eyring prefactor. These are kinetic verification cases.

- **Illumination only, three operating points.** Electron capture forms an intermediate and hole capture releases the product. Both irreversible rate constants scale with $y=\exp(x/2)$. With dark rate constants $a,b$, the site balance gives $r=aby/(a+b)$. Substitution in $G=k_{\rm bi}(y^2-1)+r$ gives the positive quadratic root.
- **Biased photoanode, six operating points.** Reversible adsorption has forward and reverse constants $a,d$, with adsorption free energy −0.035 eV. The irreversible oxidation rate constant is $by$, where $y=\exp(x)$ and $b$ includes the Butler–Volmer shift at −0.12 or +0.12 V vs SHE ($\beta=0.5$). The site balance gives $r=aby/(a+d+by)$. The positive root of $G=k_{\rm bi}(y-1)+r$ fixes the splitting and the external current $j=e\Gamma r$.

The reference evaluates these roots at 80 decimal digits directly from the constants and barriers. The production driver uses Brent's method in double precision for the outer carrier balance. The two numerical paths select double precision or force 60 decimal digits for the inner surface solve. Each result is checked against the reference. The last three columns of `analytical.dat` compare the numerical paths directly. The 18 solves cover nine distinct operating points. All are interior roots and pass both balance checks.

| Operating points | Surface path | max electron or hole residual / G | max relative splitting error | max relative elementary rate error | max relative current error |
|---|---|---:|---:|---:|---:|
| Particle (3) | double | 4.35e−15 | 6.66e−16 | 6.11e−15 | — |
| Particle (3) | 60 digits | 4.52e−15 | 6.66e−16 | 3.96e−15 | — |
| Biased photoanode (6) | double | 5.80e−14 | 2.19e−13 | 1.32e−11 | 1.32e−11 |
| Biased photoanode (6) | 60 digits | 1.83e−14 | 1.22e−14 | 8.79e−15 | 8.66e−15 |

## BiVO₄ diagnosis

The published four-point calibration spot check includes 0.8014, 1.1507, 1.5034 and 1.9144 V vs RHE at 12.6 mW cm⁻². The largest reported M1η discrepancy occurs at 0.8014 V and Γ = 1000 nm⁻². On `65ebec5` the charge-transfer step has a forward flux of $1.24\times10^{37}$ per site per second. Its 50-digit result gives a net drain of 0.00645936, while the two irreversible outlet steps require approximately 0.00650908. A surface residual scaled by the gross forward flux of order $10^{-42}$ passed the stage-4 stopping criterion. The small absolute error in the difference between the forward and reverse fluxes produced a 0.764% error in current even though the splitting agreed within $7.74\times10^{-11}$ eV. In automatic mode the carrier solver now checks the net surface flux balance and retries with extra working digits when this check fails.

For M0 at the same point, the initial dark-state integration returned a coverage at the log-coordinate floor ($10^{-300}$). At that seed Newton failed and the old outer routine used the unconverged drain to select zero splitting. The new routine retries from an interior, site-balanced seed and checks the surface solution before using it to bracket the carrier balance. The closed-form illuminated current here is $6.56524\times10^{-16}$ mA cm⁻². At this particular point the corrected M0 current agrees to $1.8\times10^{-13}$ relative and the splitting to $4.7\times10^{-15}$ eV absolute. An unresolved inner state now raises a solver error. A fixed requested high precision can be insufficient at extreme forward-to-net flux ratios.

## Grid and held-out checks

The full Γ = 1000 nm⁻² current scan contains 23 measured potentials. The maximum relative current deviations from the same-mechanism closed solution are:

| Model | Manuscript four-point subset, before → revised | Full 23-point scan, before → revised | Converged in full scan, before → revised |
|---|---:|---:|---:|
| M1 | 3.98e−4 → 1.55e−11 | 6.69e−4 → 1.55e−11 | 23 → 23 |
| M1η | 7.64e−3 → 5.01e−12 | 7.64e−3 → 1.55e−11 | 23 → 23 |
| M0 | 1 failed → 1.52e−10 | 6 failed → 1.63e−10 | 17 → 23 |

The failed M0 potentials were 0.8014, 0.8527, 0.9041, 0.9521, 1.0034 and 1.1027 V. The revised dark seed at 0.8014 V converges to θ = 6.85437e−38. The illuminated inner solve uses 77 digits there for M0 and 65 for M1η in automatic mode. All 213 revised BiVO₄ points have finite converged results and clear the carrier-balance warning threshold. The largest normalized electron or hole residual is 2.28e−10. NumPy may still warn about overflow in rejected intermediate trials. The `warning` and `converged` columns refer to the returned solution.

For the held-out experiment, each of the 9 model–density combinations was run at all 16 light intensities. The largest revised voltage difference from the analytical reference was 5.87e−12 V. The largest change from the old numerical predictions was 1.19e−7 V. All 144 voltages agree with the archived table at its four printed decimal places, and the published slopes, RMS deviations, residual-slope confidence intervals, and all P1/P2/P3 decisions are preserved at the tabulated precision. All nine models retain the overall verdict “不通过”. The new diagnostic columns (number of warnings and deviation from the closed solution) are in `revised/bivo4_criteria.dat`.

The 32 × 24 Fig. 4(c) comparison in `fig4c_check.dat` covers the two axes, splitting, net rate, internal quantum efficiency and local reaction order. All 768 points reproduce their archived double-precision arrays exactly.

## Suggested text for the manuscript

- **Sec. IV.** “At three illumination-only and six biased-photoanode operating points, the maximum relative errors in elementary net rates were 1.32 × 10⁻¹¹ with the double-precision surface solver and 8.79 × 10⁻¹⁵ with the 60-digit surface solver. Both paths used double precision for the outer carrier balance.”
- **Sec. V.** “At Γ = 1000 nm⁻², all 69 illuminated BiVO₄ currents agreed with the closed-form solutions of the fitted mechanisms to within a relative deviation of 1.7 × 10⁻¹⁰. All nine model–density combinations retained their original verdicts on the held-out photovoltage data.”
- **Abstract.** “Across nine operating points under illumination with and without applied bias, computed net rates agreed with analytical solutions to within a relative deviation of 1.4 × 10⁻¹¹.”

For Table III, report the maxima over both surface solvers for each observable.

| Reference | System | Quantities compared | Conditions compared | Maximum relative deviations, in order |
|---|---|---|---|---|
| Analytical site and carrier balances | Illuminated particle | QFL splitting, elementary net rate | 3 generation rates | 6.66 × 10⁻¹⁶, 6.11 × 10⁻¹⁵ |
| Analytical site and carrier balances | Biased photoanode | QFL splitting, elementary net rate, current | 3 generation rates × 2 potentials | 2.19 × 10⁻¹³, 1.32 × 10⁻¹¹, 1.32 × 10⁻¹¹ |

Electron and hole residuals are absolute balance errors normalized by generation (5.8e−14 or smaller). These comparisons verify the numerical implementation for the specified mechanisms.

## Running the comparisons

Run these commands from the repository root in the scientific Python environment.

```sh
python tests/t22_photo_reference.py --output paper/jcp/tables/photo_validation/analytical.dat
python paper/jcp/tables/photo_validation/audit_map.py
OPENBLAS_NUM_THREADS=1 python paper/jcp/tables/photo_validation/audit_bivo4.py \
  --repo . --output paper/jcp/tables/photo_validation/revised --workers 4
```

For the before/after comparison run the same `audit_bivo4.py` with `--repo` pointing to a separate checkout of `65ebec5` and a separate output directory. The script reads the frozen calibration parameters, the measured potentials and the held-out light intensities from the selected tree. It does not refit. Its current output is in mA cm⁻² and its photovoltage output is in V. The blinded prediction criteria are recomputed by the original `predict_fig4a.criteria` function.

Use `trace_inner.py --repo <checkout>` to reproduce `inner_trace.dat` on standard output. Each before/after directory includes the first and last dark surface trials and the final returned trial for the two diagnostic cases.
