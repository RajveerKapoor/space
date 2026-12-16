# Attack C: pre-registration (class 𝒲_both: "both calibration chains are right; the physics is new")

Written 2026-12-16 12:29 UTC (from `date -u`), **before any Attack-C computation**. This file refines the Attack C
pre-registration in ../../BREAKTHROUGH.md (Phase 3). It tightens that pre-registration and does not loosen it.
Prior: I argue *for* 𝒲_both as hard as the data allow. If the data kill it, I deliver the strongest rigorous no-go.

## 0. The target number and sign conventions

- ΔM_B = M_B(cal) − M_B(IDL) = −19.253 − (−19.425) = **0.172 ± 0.033** (RESULTS.md §1).
- Hubble-flow (HF) SNe Ia are *brighter* than calibrator SNe Ia. Define
  **Q ≡ ln(L_HF / L_cal) = 0.4 ln10 × 0.172 = 0.158 ± 0.030**, so L_HF/L_cal = 1.172.
- In 𝒲_both, calibrator SNe (look-back < 0.13 Gyr) sit in the "new" epoch, and HF SNe (look-back > 0.32 Gyr) in the "old" epoch.
- A constant X has the value X_new (the laboratory value) and X_old. **Δ ≡ ln(X_old/X_new)**.
- s_X ≡ d ln L_Ia,std / d ln X, where L_Ia,std is the *standardised* (Tripp-corrected) SN Ia luminosity.
- The required step is **Δ_req = Q / s_X**.

## 1. Literature check (2024–2026; prior work credited)

- **G step:** Banik, Desmond & Samaras, arXiv:2411.15301 (MNRAS 2025, staf567). They analyse G only, with a step
  ≳ 130 Myr ago and "higher G prior to the transition". They use L_Ia ∝ G^1.46 (the Desmond+2019 App. B fit to
  Wright & Li 2018, PRD 97, 083505, arXiv:1710.07018) and L_⊙ ∝ G^5.6 (degl'Innocenti+1996). Their arguments are
  the Sun's luminosity and the absence of a Snowball Earth in the last 500 Myr, days per year, the Sun's fuel and
  helioseismic age, and stellar ages. They give no formal significance.
- **Ultra-late G transitions:** Marra & Perivolaropoulos 2021 (arXiv:2102.06012); Perivolaropoulos & Skara 2022;
  Perivolaropoulos 2022, "Is the Hubble crisis connected with the extinction of dinosaurs?" (arXiv:2201.08997);
  Ruchika+ (arXiv:2306.05450, Cepheid G transition); arXiv:2503.11365 (false-vacuum G_eff bubble at z ≈ 0.01).
- **α:**
  - Oklo, Damour & Dyson 1996 (hep-ph/9606486);
  - Oklo, Davis & Hamdan 2015 (arXiv:1503.06011): |Δα/α| < 1.3 × 10⁻⁸ over 1.8 Gyr;
  - ¹⁸⁷Re in meteorites, Olive+2004 (astro-ph/0309252): Δα/α = (−8 ± 8) × 10⁻⁷ over 4.6 Gyr, with Δλ/λ ≃ 2 × 10⁴ Δα/α;
  - quasars, Murphy+2022 (A&A 658, A123; ESPRESSO): Δα/α = (1.3 ± 1.3 ± 0.4) ppm at z = 1.15.
- **μ = m_p/m_e:** Bagdonaite+2013 (Science 339, 46; PRL 111, 231101): Δμ/μ = (−1.0 ± 0.8 ± 1.0) × 10⁻⁷ at z = 0.89 (7 Gyr).
- **Quark masses:** Oklo, Flambaum & Wiringa 2009 (arXiv:0807.4943) and Flambaum & Berengut: |ΔX_q/X_q − 0.1 Δα/α| ≲ 4 × 10⁻⁹, with X_q = m_q/Λ_QCD.
- **Verdict of the search.** I found no paper that maps *every* fundamental constant onto the 0.13–0.32 Gyr SN Ia
  window and closes it. The closest is Banik+ (G only, no formal σ). The new elements here are:
  1. the all-constants map;
  2. the "old-epoch bracketing" lemma (§2);
  3. a quantified significance for the climate kill;
  4. an internal SN Ia light-curve-width test of the M_Ch channel;
  5. the class-level dilemma for SN-only physics (§5).

## 2. The bracketing lemma (logic stated before computing)

The SN Hubble diagram agrees in shape with BAO from z = 0.023 to about 2: P3 ≤ 0.04 mag (BREAKTHROUGH §1.0). So
L_Ia is constant to ≤ 0.04 mag over look-back 0.32 Gyr to about 10 Gyr. For a single-constant mechanism this fixes
X = X_old over that whole range.

Therefore **any record that samples X at any look-back between 0.32 and ~10 Gyr, compared with the lab value today,
measures the full step Δ directly**. This holds however the step is shaped inside 0.13–0.32 Gyr.

Examples of such records: Oklo (1.8 Gyr); meteorites (4.56 Gyr); quasar and radio absorbers at z = 0.89–1.15
(7–8 Gyr); the Sun and Phanerozoic climate before 0.32 Ga.

Caveat to report: two constants that co-vary so as to keep L_Ia fixed over 0.32–10 Gyr while the records move.
This is fine tuning, and I will flag it rather than test it.

## 3. C2: sensitivities s_X (cited; the plausible range declared now)

| X | Channel | s_X (adopted) | Source / derivation | Declared conservative range |
|---|---|---|---|---|
| G (at fixed m_p) | M_Ch ∝ (ħc/G)^{3/2}(μ_e m_p)^{−2}; M_Ni and ejecta mass ∝ M_Ch; width–luminosity standardisation | **+1.46** (standardised) | Desmond+2019 App. B fit to Wright & Li 2018, as used by Banik+ | \|s\| ∈ [1.0, 2.0], **both signs** (raw Arnett: L ∝ M_Ni ∝ M_Ch ∝ G^{−1.5}) |
| m_p (gravitational part, α_G = G m_p²/ħc) | M_Ch/m_p ∝ α_G^{−3/2}, so at fixed G, ln α_G = 2 ln m_p | s_mp = 2 × 1.46 = 2.92 | same model; treats G's effect as entering via α_G | \|s\| ∈ [2, 4], both signs |
| G_F | ⁵⁶Ni → ⁵⁶Co EC rate λ ∝ G_F²; Arnett's rule L_peak = ε(t_peak) ∝ λ e^{−λ t_peak}, so d ln L/d ln λ = 1 − t_peak/τ_Ni = 1 − 18/8.8 = −1.05 | **s ≈ −2.1** | Arnett 1982 rule; τ_Ni = 8.8 d, t_peak ≈ 18 d | \|s\| ∈ [1, 4] (an EC/neutronisation channel of the same order may add) |
| α | Coulomb correction to M_Ch, Coulomb part of nuclear Q-values / ⁵⁶Ni EC rate, atomic line opacity | no cited value exists | — | \|s\| ≤ **10³** (deliberately absurd upper bound) |
| μ = m_p/m_e | electron captures, atomic opacity (M_Ch is independent of m_e in the relativistic limit) | no cited value | — | \|s\| ≤ 10³ |
| X_q = m_q/Λ_QCD | nuclear binding → NSE ⁵⁶Ni yield, Q-values | no cited value | — | \|s\| ≤ 10³ |

The kill uses the **largest** declared |s| for each X, because a larger |s| makes Δ_req smaller and the kill harder.

## 4. C2: records and the kill rule

**Gaussian records.** Δ_obs ± σ comes from the published value.
- Z_X = |Δ_req − Δ_obs| / sqrt(σ² + (σ_Q/s)²), evaluated at the worst case in the declared s range and sign.
- Records: α (Oklo, Davis & Hamdan, as a 1σ = 1.3 × 10⁻⁸ upper bound; quasar ESPRESSO as an independent check);
  μ (Bagdonaite PRL); X_q (Oklo, Flambaum et al., 4 × 10⁻⁹ taken as 1σ); G_F (¹⁸⁷Re: Δλ/λ = 2 ΔlnG_F, from Olive+2004's
  Δλ/λ = 2 × 10⁴ × (−8 ± 8) × 10⁻⁷ = −0.016 ± 0.016). The G_F use is flagged: Olive+ attribute Δλ to α, and
  Fujii & Iwamoto (hep-ph/0309087) dispute the isochron logic.

**G and m_p (α_G): climate/solar record.**
- Sun: L_⊙ ∝ G^5.6 (degl'Innocenti+1996, via Banik+). Lower bound on the exponent: 4 (homology with Thomson opacity).
  Both are reported.
- Earth's orbit: adiabatic, so a ∝ 1/(G M_⊙) and the flux carries an extra factor (G M_⊙)².
- Old-epoch top-of-atmosphere insolation relative to standard: S_old/S_std = exp(Δ (5.6 + 2)) for G.
- For m_p, the gravitational part is treated through α_G. The flagged approximation is L_⊙ ∝ α_G^5.6 and flux ∝ (G m_p)².
- Forcing: ΔF = (S_old/S_std − 1) × S0(1 − A)/4, with S0 = 1361 W m⁻² and A = 0.30.
- Maximum CO₂ compensation: Phanerozoic pCO₂ ∈ [180, 5000] ppm (Foster, Royer & Lunt 2017, *to be verified*),
  with F_CO₂ = 5.35 ln(C/C0). The total CO₂ greenhouse (C → 0) is taken as ≤ 30 W m⁻².
- Allowed temperature excursion: GMST must stay within the PhanDA envelope 11–36 °C (Judd+2024, Science 385, eadk3705).
  From a 15 °C baseline that allows ≤ +21 K or ≤ −4 K. I adopt the looser |ΔT| ≤ 25 K for either sign.
- Z_G = Φ⁻¹ of the probability that equilibrium climate sensitivity (ECS) is small enough to keep
  |ΔT| = (ECS/3.7) × |ΔF_net| ≤ 25 K. ECS is lognormal from Sherwood+2020 (5–95% = 2.3–4.7 K). This is conservative,
  because Phanerozoic ESS ≈ 8 K (Judd+).
- Independent deterministic check for the bright branch: runaway-greenhouse inner edge S_eff ≤ 1.107 (Kopparapu+2014).
  The standard solar evolution factor at 0.32–0.5 Ga is ≈ 0.97 (Gough 1981).

**Kill rule for C2 (per constant):** Z_X ≥ 4 at the worst case in the declared range. C2 is killed if every X is killed.

**Lunar laser ranging** bounds today's Ġ/G and does not constrain a step completed ≥ 0.13 Gyr ago. It is therefore
*not used*; reported as non-applicable. Days per year (cyclostratigraphy, P_orb ∝ (G M)⁻²) is reported qualitatively
following Banik+, without a σ.

## 5. C1, C3, C4 and escapes (kill rules fixed now)

- **C1 propagation.**
  - (i) Any effect common to Cepheid and SN light from the same calibrator host cancels exactly in M_B(cal).
  - (ii) Any effect between the HF SNe and us that does not touch the calibrator hosts must be a photon *gain*
    (sign argument, SOLUTION_SPACE §4). Gain is killed by sign for dust, lensing (flux conservation) and absorption.
  - (iii) The only geometric loophole is a gain "shell" at 40–100 Mpc. It is a C4 case and is tested there.
- **C3 environmental:** cite K3 (4.6σ), G6 (4.0σ), G7/G7b, the screened fifth force null (Högås+ 2512.14814) and the twins (Ruiz-Lapuente+).
  Minimum cited significance = 4.0σ.
- **C4 / SN-only escapes:** any 𝒲_both mechanism that changes *only* SN Ia (degenerate-matter physics, WD explosions,
  ⁵⁶Ni yield), in time or in space, must satisfy two conditions, and they are combined:
  1. T1 (Δχ²(B−A) = 6.8 nominal / 3.7 doubled PV; the nearby non-calibrator step 0.04 ± 0.03).
  2. The no-SN HF routes (H0DN without SNe = 73.43 ± 1.80) must equal the 𝒲_both truth H0 = 68.5 ± 0.5 (BAO+BBN).
     A pull of ≈ 2.7σ is expected; it is computed exactly.

  Combination: Fisher's method on the two independent p-values, with the T1 Δχ² taken as χ²(1 dof).
  Kill if the combination ≥ 4σ under nominal **and** doubled PV.
- **M_Ch-channel internal test (W):** a ±15% change in M_Ch changes ejecta mass, so τ_m ∝ M^{1/2} at fixed E/M.
  The predicted Δs ≈ ∓7–8%, and with s ≈ 0.98 + 0.091 x1 (Guy+2007) that is Δx1 ≈ ∓0.8 between HF and calibrators.
  Measured: ⟨x1⟩_HF − ⟨x1⟩_cal in Pantheon+, raw and host-mass-matched. Reported as a consistency test (not in the
  class verdict), because population differences enter.
- **Degenerate-only M_Ch escape:** four branches (modification active now or in the past × standardised or raw sign),
  each confronted with the white-dwarf record (maximum observed WD masses; eclipsing-binary and Sirius B
  mass–radius tests; ultramassive WDs with cooling ages > 0.32 Gyr). A branch with no constraining record is
  reported as an escape, with its prediction.

## 6. Class-level verdict rule

- **KILLED** if every sub-class C1–C4 (including every escape) is ≥ 4σ. The reported significance is the minimum over sub-classes.
- **SURVIVES** otherwise. The surviving escape is reported prominently, with its falsifiable prediction and current significance.
- No result here claims the goal is solved; adversarial review follows.
