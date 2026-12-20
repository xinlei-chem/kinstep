# BiVO₄ re-fit with potential-independent recombination (M6.5)

For all three models, the revised law is $k_r(U)=10^{\mathrm{lkr}}$. The original law fitted a width bounded by 0.02–5 V, including in M0. A constant rate is the infinite-width limit, outside those finite bounds. Removing the width can therefore lower the unscaled calibration χ². For M1η the unscaled χ² rises slightly even as χ²/dof falls.

The 201 calibration observations, five data groups, illuminated J–U normalization, parameter bounds for the retained coordinates, 24 start vectors (seed 1), and objective Σ[(prediction − measurement)/u]² are shared with the original fits. At each fixed Γ, M0 now has four fitted parameters (197 degrees of freedom), and M1 and M1η each have five (196 degrees of freedom). The fixed efficiency of M1η comes from the calibration measurements. Parameter errors in each JSON are scaled by √(χ²/dof). The 16 held-out photovoltages never enter this optimization or the choice among starts.

## Table IV at Γ = 100 nm⁻²

Each entry shows the original manuscript value → re-fit, using the precision of the manuscript column. RMS values are in V. The interval is the 95% confidence interval of the residual slope for the eight high-intensity points, in V per decade.

| Model | Calibration χ²/dof | Slope ratio | RMS, 16 | RMS, low 8 | RMS, high 8 | Residual-slope interval | P1 / P2 / P3, both fits |
|---|---:|---:|---:|---:|---:|---|---|
| M0 | 19,202 → 19,101 | 0.111 → 0.111 | 0.510 → 0.509 | 0.703 → 0.703 | 0.156 → 0.156 | [−0.71, −0.22] → [−0.71, −0.22] | fail / fail / fail |
| M1 | 545 → 541 | 1.097 → 1.093 | 0.178 → 0.177 | 0.120 → 0.120 | 0.222 → 0.219 | [−0.62, −0.15] → [−0.62, −0.15] | pass / fail / fail |
| M1η | 168 → 167 | 0.898 → 0.894 | 0.1015 → 0.1021 | 0.119 → 0.120 | 0.081 → 0.081 | [−0.03, 0.53] → [−0.03, 0.53] | pass / fail / pass |
| Inverted dark J–U | — | — | — | 0.119 → 0.119 | — | — | — |

The old manuscript prints 0.510 V for M0. The unrounded old and revised 16-point RMS values are 0.509469 and 0.509440 V, a change of 0.029 mV. For M1η the excess above the 0.100 V P2 limit increases from 1.5 to 2.1 mV. Its low-intensity RMS is now 0.11968 V, compared with 0.1191 V for the baseline.

## Calibration across the three site densities

| Model | χ²/dof at Γ = 30 | χ²/dof at Γ = 100 | χ²/dof at Γ = 1000 | Illuminated J–U RMS at Γ = 100 (mA cm⁻²) |
|---|---:|---:|---:|---:|
| M0 | 5,641.48 → 5,610.56 | 19,202.49 → 19,101.49 | 1,921,365.31 → 1,911,608.77 | 1.068926 → 1.068082 |
| M1 | 545.10 → 540.74 | 545.36 → 540.99 | 545.37 → 541.00 | 0.195870 → 0.195488 |
| M1η | 168.24 → 167.40 | 168.23 → 167.39 | 168.23 → 167.39 | 0.151913 → 0.151835 |

The illuminated J–U RMS decreases at all nine optima. At Γ = 100 the dark J–U RMS values are 0.167456 → 0.167456 (M0), 0.052438 → 0.052192 (M1), and 0.018738 → 0.018437 (M1η), in mA cm⁻². The large absolute calibration residuals persist, particularly for M0.

All 27 individual criterion decisions and all nine overall verdicts are unchanged. All 144 revised KinSTEP holdout solves converged without a returned carrier warning or a voltage cap. The largest absolute voltage difference from the closed form was 5.66 × 10⁻¹² V or less.

## Data and reproduction

- `fit_*.json` contains the nine frozen parameter sets, scaled errors, correlations, residuals by calibration group and all 24 optimization starts per group.
- `table_iv_comparison.dat` gives the full-precision comparison, including the separate P1, P2 and P3 decisions, the high-intensity residual-slope confidence interval and the model-free baseline. Old calibration values come from the parent directory's fit JSONs. Old held-out values come from `paper/jcp/tables/photo_validation/revised/bivo4_criteria.dat`, the verified rerun of the fits with w.
- `heldout_predictions.dat` gives the 144 KinSTEP photovoltages alongside closed-form predictions and measured voltages. `JU_comparison.dat` gives both predicted currents at every measured dark and illuminated potential in the calibration set. The illuminated measurements use the original normalization.
- `fig5_predictions.csv` is the plotting table for Figure 5. Its photovoltages are taken at full precision from `heldout_predictions.dat`, while its measurements and dark baseline retain their original plotting values. `fig5_changes.tsv` compares each of the 144 new voltages with the value in the previous figure.
- `JU_solver_check.dat` checks the 23 illuminated calibration currents for each model at Γ = 1000 nm⁻² against the closed form. All 69 solves converged without a carrier warning.

From the repository root, with the KinSTEP analysis environment active:

```sh
export PYTHONPATH="$PWD" OPENBLAS_NUM_THREADS=1
fit=paper/jcp/fig5/bivo4_fit
for model in M0 M1 M1eta; do
    for gamma in 30 100 1000; do
        python "$fit/fit_bivo4.py" "$model" "$gamma" --constant-kr
    done
done
python "$fit/compare_constant_kr.py" "$fit/constant_kr" --workers 9
python paper/jcp/fig5/make_fig5.py
python paper/jcp/tables/photo_validation/audit_bivo4.py --fit-dir "$fit/constant_kr" --output "$fit/constant_kr" --ju-only --workers 9
```
