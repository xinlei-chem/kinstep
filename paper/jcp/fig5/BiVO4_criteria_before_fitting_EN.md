# Water oxidation on bare BiVO₄: model, free parameters, and held-out criteria

Supplementary attachment to Sec. V D of the main text. Sections 1–8 reproduce, in English, the plan written before the held-out data (Fig. 4a of Li *et al.*) were compared with any model. Section 9 states what records exist for the timing. Section 10 describes the post hoc revision M1η, which was made after the held-out data had been opened and is not part of the test under the criteria fixed before fitting. The results of that test are reported in Sec. V D and TABLE IV of the main text.

Sources of the data:

- Li *et al.*: B. Li, L. I. Oldham, L. Tian, G. Zhou, S. Selim, L. Steier, and J. R. Durrant, J. Am. Chem. Soc. **146**, 12324 (2024), and its supporting information (SI).
- Ma *et al.*: ACS Energy Lett. **1**, 618 (2016), SI Fig. S3; used only as corroboration.

Neither publication deposits raw data. All values were digitized from the published figures, with an uncertainty assigned to each point; the digitized files and scripts are in the archive.

## 1. Division of the data

| Use | Data | Points |
|---|---|---|
| Calibration | Li SI Fig. S4: photocurrent J(φ) at 1.7 V vs RHE | 12 (three points marked uncertain are weighted by their uncertainty, not removed) |
| Calibration | Li SI Fig. S4: photoinduced absorption at 550 nm, PIA(φ), at 1.7 V vs RHE | 15 |
| Calibration | Li Fig. 1: dark J–U, only the segment with J > 3u_J (about 1.95–2.59 V vs RHE) | 128 (the number of points actually read by the fit; the plan before fitting gave the estimate "about 60") |
| Calibration | Li Fig. 1: J–U under the same 365 nm LED at 12.6 mW cm⁻²; shape only, normalized at 1.7 V to Fig. S4 | 23 |
| Calibration | Li Fig. 2: dark PIA at 550 nm versus U, 1.91–3.01 V vs RHE | 23 |
| Not used (corroboration only) | Li Fig. 2: dark current J(U), measured together with the PIA, up to 3.01 V | 22 |
| **Held out** | Li Fig. 4a: photovoltage V_photo(φ) at 1.7 V vs RHE | 16; not used in any fit or in the choice of model |
| Corroboration, not part of the verdict | Li SI Table S1 (orders in surface holes); Ma SI Fig. S3 | — |

## 2. Carrier balance of a photoanode

The surface of a photoanode consumes only holes (n_cb = 0), and electrons leave through the back contact. Counting electron–hole pairs at the surface, as is correct for a particulate photocatalyst, would record only half of the hole consumption. KinSTEP therefore has the input `carrier_extraction` (main text, Sec. II B 2).

- `"none"` (particulate photocatalyst): pair counting, G = R_rec + ½(R_e + R_h).
- `"electrons"` (photoanode): the hole balance alone fixes the splitting, G = R_rec + R_h,surf. The electrons extracted at the back contact are R_e,back = G − R_rec − R_e,surf, and the anodic current in the external circuit is j = eΓR_e,back.
- `"holes"` (photocathode): the symmetric case.

A photoanode must satisfy both balances:

- holes: G = R_rec + R_h,surf;
- electrons: G = R_rec + R_e,surf + R_e,back.

R_e,back follows from charge neutrality, so the electron balance introduces no adjustable quantity. The checks are that the hole balance closes with the minority carriers alone, and that j_back agrees with the current j_curr counted independently by the electrochemical driver from `nu_elec`.

Test T12 (8) in the KinSTEP test suite uses a hole-only photoanode with f = 0 at photon fluxes of 10¹⁴, 10¹⁸, and 10²² m⁻² s⁻¹:

- the largest residual of the two balances is 3.6 × 10⁻¹³, against a tolerance of 10⁻¹⁰;
- j_back and j_curr agree exactly;
- the IQE at low intensity is 0.99998.

The same mechanism with `"none"` gives R_h/G = 1.9999, which shows that the test detects the pair-counting error. A photocathode with `"holes"` closes to 2.7 × 10⁻¹⁵.

## 3. Model

Notation: E_Fp is the hole quasi-Fermi level (V vs RHE), U the applied potential, and V_photo = E_Fp − U.

**Reference of potential and intensity.** In n-type BiVO₄ the electron quasi-Fermi level is held at U by the back contact, so the whole splitting falls on the holes (`qfl_frac_n` = f = 0).

- In the dark: E_Fp = U (the assumption of Li *et al.*, Scheme 1 of their paper).
- Under illumination: E_Fp = U + ΔE_qfl/e.

The model's ΔE_qfl/e is therefore its prediction of V_photo. This is the same quantity as Li's definition, V_photo = U_dark(p_s) − 1.7 V. Two assumptions are stated in the main text: series losses are small, and the surface chemistry is the same in the dark and under illumination (the conclusion of Li *et al.*, Figs. 3 and 4b).

**Elementary steps** (per site, mean field):

1. Formation of a surface hole: * + h⁺(vb) ⇌ h*, `nu_hole_vb: 1`, electrochemical charge 1. Its driving force is e·E_Fp: −eU from the electrochemical driver in the dark, plus the splitting from the photo driver under illumination.
2. First-order hole consumption (low p_s; assigned by Li *et al.* to ·OH formation): h* + H₂O → * + products. A chemical step with rate constant k₁.
3. Three-hole O–O bond formation (high p_s): 3h* + 2H₂O → OOH* + 2* + 3H⁺. A chemical step with rate constant k₃, third order in θ in the mean field.
4. Fourth hole: OOH* + h⁺ → O₂ + * + H⁺. Taken as fast and merged into step 3 (step 3 yields the products directly). This changes only the meaning of k₃ and adds no free parameter.

**Recombination.** `recomb_rate_const` is used. With f = 0, R_rec = k_r(e^x − 1), first order in the minority holes, which corresponds to recombination of surface holes with majority electrons at fixed concentration. The illuminated J–U curve rises with U, which indicates that recombination weakens with potential. The form k_r(U) = k_r,1.7·exp[−(U − 1.7 V)/w] is used. It is phenomenological and is labeled as such; w is determined only by the illuminated J–U curve.

**Broadening of the isotherm (the key term).** The reason rests on two sets of calibration data only.

- In Li Fig. 2, the dark PIA rises almost linearly with U: p_s increases from 0.6 to 9.0 nm⁻² as U increases from 1.91 to 3.01 V. A linear regression gives dU/dp_s = 0.132 V nm². A single-site Nernst isotherm at θ ≪ 1 gives dU/dp_s = k_BT/(e·p_s), which is 0.005 V nm² at p_s = 5 nm⁻², about 25 times narrower than measured.
- Under illumination, the PIA of Fig. S4 covers p_s = 0.3–10.1 nm⁻², the same range as the dark data of Fig. 2. The illuminated surface therefore uses the part of the isotherm measured in Fig. 2, without extrapolation.

Model M1 therefore adds a coverage-dependent energy to step 1, ΔG₁(θ) = ΔG₁⁰ + g·θ (Frumkin type). It can be read as a potential drop across the Helmholtz layer that grows linearly with surface charge, or as a first-order approximation to a distribution of trap energies. The model cannot distinguish these readings.

In KinSTEP this is the `double_layer` driver (commit 2d4620d). The potential drop Δφ = c·θ acts only on charge-transfer steps; chemical steps keep mass-action kinetics. The driver interface had declared `needs_theta`, but the solver evaluated the energies only once, with θ = None. The same commit adds coverage self-consistency, solving ln θ_out = ln θ_in in an outer loop. Test T21 checks it:

- for strong repulsion, it agrees with the closed-form Frumkin isotherm to 8.7 × 10⁻¹³;
- for a photoanode, both carrier balances and the coverage self-consistency close together to 3 × 10⁻¹⁴.

**Disclosure.** A first order-of-magnitude estimate of the broadening had looked at Fig. 4a: from Fig. S4 and Fig. 4a together, E_Fp appeared to rise by about 0.8 V per decade of p_s. That estimate was withdrawn. The introduction of g and its value rest only on the two calibration data sets above, and no point value of Fig. 4a enters any fit.

## 4. Estimate of g recorded before the held-out comparison

This estimate uses only the dark PIA(U) of Li Fig. 2, with the lower bound of Γ taken from the p_s range of Fig. S4. The script and its output are `bivo4_fit/g_estimate.py` and `bivo4_fit/g_estimate_output.txt`.

The Frumkin isotherm U = U₀ + (k_BT/e)·ln[θ/(1 − θ)] + g·θ/e, with θ = p_s/Γ, was fitted to the 23 points by weighted least squares, and the uncertainties were scaled by χ²/dof:

| Γ (nm⁻²) | g (eV) | g/Γ (eV nm²) | U₀ (V vs RHE) |
|---|---|---|---|
| 12 | 1.47 ± 0.08 | 0.123 ± 0.007 | 1.929 |
| 20 | 2.49 ± 0.14 | 0.125 ± 0.007 | 1.939 |
| 50 | 6.29 ± 0.35 | 0.126 ± 0.007 | 1.962 |
| 100 | 12.6 ± 0.7 | 0.126 ± 0.007 | 1.980 |

- Only the combination g/Γ = 0.125 ± 0.007 eV nm² is determined. It changes by less than 3% for Γ between 12 and 1000 nm⁻².
- Γ alone is not determined. χ²/dof is practically constant for Γ = 12–1000 nm⁻² (139), and a fit with Γ free drifts to 333 nm⁻². Neither Fig. 2 nor Fig. S4 shows saturation; the data lie at θ ≪ 1.
- The RMS residual in U is 0.067 V and χ²/dof ≈ 139. The scatter comes from the experiment itself: near a given potential the PIA fluctuates by ±0.08 mΔOD, far more than the digitization error.

**Treatment of Γ** (an amendment to the originally approved plan, approved before fitting). Because the data cannot determine Γ, it is not a free parameter. Γ = 100 nm⁻² is used as a numerical reference (θ ≤ 0.1), and g enters the fit as g/Γ with the initial value 0.125 eV nm² from above. The calibration is repeated separately for Γ = 30 and 1000 nm⁻². P1, P2, and P3 are reported for all three values of Γ, and any change of verdict with Γ is to be stated.

**Null model M0**: g = 0, otherwise identical to M1. The isotherm of M0 is about 25 times narrower than Fig. 2 requires, so M0 is expected to fit the dark PIA(U) poorly already in calibration. M0 is nevertheless used to predict the held-out data and is reported as the control without g.

## 5. Free parameters (six for M1; M0 lacks g/Γ and has five)

| Parameter | Meaning | Determined mainly by |
|---|---|---|
| ΔG₁⁰ | Free energy of surface-hole formation (reference of E_Fp) | Fig. 2 dark PIA(U) |
| g/Γ | Broadening of the isotherm | Fig. 2 dark PIA(U); range of p_s from Fig. S4 |
| k₁ | First-order hole consumption | Fig. S4 J–PIA at low φ, and Fig. 1 dark J–U |
| k₃ | Third-order O–O bond formation | Fig. S4 J–PIA at high φ, and Fig. 1 dark J–U |
| k_r,1.7 | Recombination constant at 1.7 V | Fig. S4 J(φ) and PIA(φ) |
| w | Decay width of recombination with potential | Shape of the illuminated J–U curve |

**Fixed quantities:**

- T = 298.15 K.
- Photon flux: φ converted at 365 nm; 12.6 mW cm⁻² = 2.32 × 10²⁰ m⁻² s⁻¹.
- Absorptance 1. Absorption losses are absorbed into k_r, so the reported IQE is in fact the APCE.
- β_photo = 1; `qfl_frac_n` = 0; the barrier of step 4.
- p_s = PIA/ε with ε = 420 M⁻¹ cm⁻¹ (Li *et al.*, main text), so that 1 mΔOD corresponds to 14.34 h⁺ nm⁻².
- Γ = 100 nm⁻² as the numerical reference; sensitivity checked with 30 and 1000 nm⁻² (Sec. 4).

**Fitting method.** Weighted least squares with weights 1/u², where u is the uncertainty column of the digitized tables. After the fit, the following are reported: the parameter covariance and correlation matrices, and the residuals of each calibration data set separately.

## 6. Two decisions taken before fitting

1. **The absolute currents of Fig. 1 and Fig. S4 disagree.** At 1.7 V and 12.6 mW cm⁻², the chopped-light J–U of Fig. 1 gives 2.09 mA cm⁻², and the steady state of Fig. S4 gives 1.42–1.52 mA cm⁻², a difference of about 40%. The cause may be the difference between chopped illumination and a 10 s steady state, or drift between measurements. The illuminated J–U curve is therefore fitted for its shape only, normalized at 1.7 V to Fig. S4, and the ratio is reported (about 0.70).
2. **The criteria are split into two ranges.** The dark J–U of Fig. 1 covers only J ≤ 0.39 mA cm⁻² (up to 2.59 V). By the J(φ) of Fig. S4, this corresponds to φ ≲ 3 mW cm⁻², the first eight points of Fig. 4a in order of φ. Only the φ coordinates of Fig. 4a were used for this split, not its V_photo values. In this range, V_photo can also be obtained without a model, by inverting the dark J–U. For the last eight points only the model can extrapolate, and that is the real test. The dark current of Fig. 2 reaches 3.01 V; including it would extend the invertible range to φ ≲ 8. Under the approved calibration set it is therefore not used for calibration and serves only as corroboration.

## 7. Held-out criteria (Fig. 4a, 16 points)

All 16 points are predicted directly from the parameters frozen after calibration, with nothing further adjusted.

- **P1, slope.** Predicted and measured V_photo are each regressed linearly on log₁₀φ. Criterion: the predicted slope lies within ±15% of the measured slope.
- **P2, overall deviation.** RMS(V_pred − V_obs) over the 16 points ≤ 0.10 V. The threshold is the scatter between repeated points at the same φ within Fig. 4a: points 3 and 4 differ by 0.075 V, and points 10–13 by about 0.08 V. The digitization error is ≤ 0.006 V and negligible.
- **P3, extrapolation range.** For the last eight points (φ > 3 mW cm⁻²), the RMS deviation is ≤ 0.10 V, and the residuals show no significant trend with log φ (the 95% interval of the regression slope contains 0).
- **Pass:** P1, P2, and P3 all hold. If P1 and P2 hold but P3 does not, the result is recorded as "valid only in the range supported by dark data".
- **Baseline.** For the first eight points, V_photo is also obtained without a model, by inverting the dark J–U. In this range the model should not do worse than the baseline.
- **Control model.** M0 is predicted and reported in the same way. If M1 passes and M0 does not, the conclusion in the main text is that broadening of the isotherm is required. If both fail, this is reported as such, with the shape of the residuals.
- **Identifiability.** The parameter correlation matrix is reported; for parameter pairs with |ρ| > 0.95 only their combination is reported.

## 8. Outside the scope of this test

The orders in surface holes of Li SI Table S1 (1.06 and 2.99) and Ma SI Fig. S3 serve only as corroboration: the model's values are reported but do not enter the verdict. The other samples of Li SI Fig. S13 are left for a later check of sample-to-sample scatter.

## 9. Timing records

The criteria text in Secs. 1–8 is not under version control, so no git commit dates it. The records that do exist are listed below, and they are of two kinds.

**Commits in the KinSTEP repository** (committer time, UTC+08:00):

| Commit | Time | Content |
|---|---|---|
| 2b36c5d | 2026-12-16T15:56:09 | Back-contact carrier extraction for photoelectrodes (Sec. 2) |
| 2d4620d | 2026-12-16T16:13:33 | Coverage self-consistency and the `double_layer` driver, which implements the broadening of model M1 (Sec. 3) |
| b0306b7 | 2026-12-16T16:31:19 | Warning when the inner steady state of `photo_steady` is not trustworthy. Committed after the first M1 and M0 fits; it changes no result, and it is the reason M0 is evaluated with the closed form (main text, Sec. V D) |

**File modification times** in the working directory (local time, UTC+08:00). Unlike commits, these can be changed and are not tamper-evident; they are given as the available record, not as proof.

| File | Modified |
|---|---|
| Digitized held-out data, `li2024_Fig4a_Vphoto_vs_LED.csv` | 2026-12-16 15:08:55 |
| Estimate of g from Fig. 2, `g_estimate_output.txt` (Sec. 4) | 2026-12-16 16:00:33 |
| First calibration output, `fit_M1_G30.json` | 2026-12-16 16:19:10 |
| First calibration outputs of M0 | 2026-12-16 16:22:15–16:22:40 |
| First calibration output of M1η, `fit_M1eta_G30.json` | 2026-12-16 16:35:46 |
| Predictions and criteria, `fig4a_predictions.csv`, `fig4a_criteria.csv` | 2026-12-16 16:52:34 |

The criteria document was last modified after the results were appended, so its own modification time does not date the criteria. The held-out values had been digitized at 15:08:55, before the model form was committed; Sec. 3 discloses the one estimate that used them.

## 10. Post hoc revision M1η (not part of the test under the criteria fixed before fitting)

**Order of events.** The result under the criteria fixed before fitting (main text, Sec. V D and TABLE IV) is the primary result and is kept as it is. M1η is a revision made afterward. The held-out Fig. 4a had already been opened, so the prediction of Fig. 4a by M1η is a post hoc comparison only.

**Basis.** The revision rests on a misfit in the calibration stage itself, not on Fig. 4a. For the original M1, the χ² per point of the Fig. S4 photocurrent is 4930. The APCE of Fig. S4 (J divided by the incident photon flux) stays between 0.30 and 0.41 from 0.7 to 25.6 mW cm⁻². In M1, with absorptance 1 and recombination k_r(e^x − 1), recombination grows exponentially with V_photo. The APCE therefore approaches 1 at low φ, and above φ ≈ 5 mW cm⁻² J saturates at 1.6 mA cm⁻² and V_photo at 1.55 V. The data require a loss that does not depend on φ, such as absorption or bulk collection. Assigning all losses to k_r, as Sec. 5 did, is incompatible with the linear J(φ) of Fig. S4.

**Change.** An efficiency η that does not depend on φ is added; in the code it is the absorptance. η is fixed from Fig. S4 and adds no free parameter. It is the mean APCE of the 11 photocurrent points of Fig. S4 at φ ≥ 0.7 mW cm⁻²: η = 0.353, with individual values from 0.300 to 0.412. Everything else is identical to M1: six free parameters, and each Γ recalibrated separately (`fit_M1eta_G*.json`).

**Results** (same criteria):

| Γ (nm⁻²) | Calibration χ²/dof | P1 slope ratio | P2, RMS over 16 points | RMS, first 8 points | P3, RMS over last 8 points | 95% interval of residual slope | Verdict |
|---:|---:|---|---|---:|---|---|---|
| 100 | 168 | 0.898, passes | 0.1015 V, fails | 0.119 V | 0.081 V, passes | −0.03 to 0.53, contains 0 | fails (P2 only) |
| 30 | 168 | 0.898, passes | 0.1017 V, fails | 0.119 V | 0.081 V, passes | −0.03 to 0.53 | fails (P2 only) |
| 1000 | 168 | 0.898, passes | 0.1015 V, fails | 0.119 V | 0.081 V, passes | −0.03 to 0.53 | fails (P2 only) |

- The verdict is the same for all three values of Γ. P2 exceeds its threshold by 0.0015 V and is recorded as failed under the criteria.
- Over the first eight points, the RMS deviation is 0.119 V, equal to the baseline obtained by inverting the dark J–U (0.119 V). At the two lowest φ the prediction is 0.13–0.19 V too high; this is the main source of the P2 excess.
- Parameters (Γ = 100):

  | Parameter | Value |
  |---|---|
  | ΔG₁⁰ | 2.01 ± 0.03 eV |
  | g/Γ | 0.123 ± 0.005 eV nm², consistent with 0.125 ± 0.007 estimated from Fig. 2 alone in Sec. 4 |
  | log k₁ | −0.77 ± 0.33 |
  | log k₃ | 2.64 ± 0.02 |
  | log k_r,1.7 | −26.6 ± 0.6 |
  | w | 2.9 V (σ ≈ 19 V, not determined) |

- The largest correlation is between ΔG₁⁰ and g/Γ, −0.937; no pair exceeds 0.95 in magnitude.
- Residuals of each calibration set (Γ = 100), given as absolute RMS / χ² per point:
  - Fig. S4 photocurrent: 0.093 mA cm⁻² / 239;
  - Fig. S4 PIA: 0.048 mΔOD / 854;
  - Fig. 1 dark: 0.019 mA cm⁻² / 6.8;
  - Fig. 1 illuminated: 0.152 mA cm⁻² / 461;
  - Fig. 2 dark PIA: 0.036 mΔOD / 246.
- Agreement with the closed form:
  - the V_photo of Fig. 4a computed by KinSTEP differs from the closed form by ≤ 1.2 × 10⁻⁷ V;
  - the illuminated J of Fig. 1 differs by up to 8 × 10⁻³ at Γ = 1000. This reflects the precision of KinSTEP's carrier balance for steps near equilibrium, and the new warning was issued.

**Open question: the physical meaning of η.** η absorbs, as a whole, a loss that does not depend on light intensity. Candidates include:

- the actual absorptance of the film at 365 nm;
- the collection efficiency of holes, limited by bulk recombination;
- loss of electron collection at the back contact.

The present data cannot separate these, and no conclusion is drawn here.
