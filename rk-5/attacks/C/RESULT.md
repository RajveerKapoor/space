# Attack C: result (class 𝒲_both: "both calibration chains are right; the physics is new")

Written 2026-12-16 12:36 UTC (from `date -u`).

| Item | Location |
|---|---|
| Pre-registration | [PREREG.md](PREREG.md), commit d67f348 |
| Main code | [c_killtests.py](c_killtests.py), outputs in [c_killtests_out.json](c_killtests_out.json) and [c_killtests_stdout.txt](c_killtests_stdout.txt) |
| Post hoc code | [c_gainshell.py](c_gainshell.py) and its stdout |

To run: `python3 -I rk-5/attacks/C/c_killtests.py` from the repo root.

This is a checkpoint for adversarial review. It does not claim that the goal is solved.

## Headline

**Class verdict: 𝒲_both SURVIVES. It is not killed at ≥ 4σ.**

The minimum over sub-classes is **1.9σ (doubled peculiar-velocity errors) to 2.6σ (nominal)**. It comes from one escape that the data do not close:

> **S2, the "grey photon-gain epoch":** every optical–NIR photon in flight at some moment 0.16–0.20 Gyr ago (D_t ≈ 50–60 Mpc) is amplified by 17%, achromatically, with no change in energy or direction.

It does need a mechanism, and none is known.

The next weakest escape is **S1**, an SN-Ia-only luminosity offset that is invisible to spectroscopy, confined to D < 50–60 Mpc (equivalently, emitted after about 0.18 Gyr ago). It stands at **2.9σ (doubled PV) to 3.4σ (nominal)**.

**Everything that runs through a change in a fundamental constant is killed at ≥ 4σ**, with one exception: G_F, at the pre-registered worst case. Details follow.

Target: Q ≡ ln(L_HF/L_cal) = 0.158 ± 0.030 (ΔM_B = 0.172 ± 0.033). In 𝒲_both, Hubble-flow (HF) SNe were 17% brighter.

## 1. Literature (prior work credited)

- **Banik, Desmond & Samaras** (arXiv:2411.15301, MNRAS 2025):
  - They treat **G only**, with "higher G prior to the transition", a step ≳ 130 Myr ago.
  - They use L_Ia ∝ G^1.46 (the Desmond+2019 App. B fit to Wright & Li 2018, arXiv:1710.07018) and L_⊙ ∝ G^5.6 (degl'Innocenti+1996).
  - Their arguments: the Sun and Snowball Earth, days per year, the Sun's fuel and helioseismic age, and stellar ages.
  - They give **no formal significance**.
- **Transitions:** Marra & Perivolaropoulos 2021; Perivolaropoulos & Skara 2022; Perivolaropoulos 2022 (arXiv:2201.08997); Ruchika+ (arXiv:2306.05450); arXiv:2503.11365. Bansal & Huterer (arXiv:2602.06293) find that late-time fits need "a sharp step in M_B near z ~ 0.01 or a broken distance-duality relation". Those are exactly S1 and S2 here.
- **Constant records:**
  - Oklo: Damour & Dyson 1996; Davis & Hamdan 2015, |Δα/α| < 1.3 × 10⁻⁸.
  - ¹⁸⁷Re: Olive+2004, Δα/α = (−8 ± 8) × 10⁻⁷ and Δλ/λ ≃ 2 × 10⁴ Δα/α.
  - ESPRESSO: Murphy+2022, (1.3 ± 1.3 ± 0.4) ppm at z = 1.15.
  - Methanol: Bagdonaite+2013 PRL, Δμ/μ = (−1.0 ± 0.8 ± 1.0) × 10⁻⁷ at z = 0.89.
  - X_q: Flambaum & Wiringa 2009 / Flambaum & Berengut, |ΔX_q/X_q − 0.1 Δα/α| ≲ 4 × 10⁻⁹.
- **Climate:** Judd+2024 (Science 385, eadk3705; GMST 11–36 °C over 485 Myr); Foster, Royer & Lunt 2017 (CO₂ up to about 3000 ppm in the Phanerozoic; solar forcing of about 9 W m⁻² offset by falling CO₂ over 420 Myr); Kopparapu+2014 (inner edge S_eff = 1.107); Sherwood+2020 (ECS 5–95% = 2.3–4.7 K).
- **Search result:** I found **no prior paper that maps every constant onto the 0.13–0.32 Gyr window**. New here:
  1. the bracketing lemma;
  2. the all-constants map with a quantified Z for each;
  3. the climate significance;
  4. the Δx1 light-curve-width test of the M_Ch channel;
  5. the SN-only dilemma;
  6. the identification of S2 as the least-constrained escape.

## 2. The bracketing lemma (PREREG §2)

The SN–BAO shape constrains P3 to ≤ 0.04 mag. So a single-constant mechanism has X = X_old over the whole look-back range 0.32 Gyr to about 10 Gyr. That makes every record from that range, compared with the lab value, a direct measurement of the full step:
- Oklo at 1.8 Gyr;
- meteorites at 4.56 Gyr;
- absorbers at z = 0.89 and 1.15;
- the Sun and climate before 0.32 Ga.

The shape of the step inside the window does not matter.

Loophole, flagged and not tested: several constants co-varying so that L_Ia stays fixed over 0.32–10 Gyr while the records move. This is fine tuning.

## 3. C2: constants (kill test first)

| X | s_X used | Record | Z (worst case in the declared range) | Verdict |
|---|---|---|---|---|
| α | \|s\| = 10³ (absurd upper bound) | Oklo 1.3 × 10⁻⁸; ESPRESSO; ¹⁸⁷Re | **5.2** (the cap is the tension's own 5.2σ: the records allow Δα ≈ 0, against 1.6 × 10⁻⁴ required) | **KILLED** |
| μ = m_p/m_e | \|s\| = 10³ | methanol, z = 0.89 | **5.2** | **KILLED** |
| X_q = m_q/Λ_QCD | \|s\| = 10³ | Oklo | **5.2** | **KILLED** |
| G | s ∈ ±[1.0, 2.0]; nominal +1.46 | Sun → climate (ECS lognormal; CO₂ compensation of up to −30 / +15.4 W m⁻² allowed; \|ΔT\| ≤ 25 K) | nominal **8.8–10.5**; worst corner (s = −2, L_⊙ ∝ G⁴) **4.5** | **KILLED** |
| m_p (via α_G = G m_p²/ħc) | s ∈ ±[2, 4]; nominal +2.92 | same | nominal **7.4–9.5**; worst climate-only corner (s = −4, L_⊙ ∝ α_G⁴) **3.7**; with the width test (§4, post hoc) the worst corner is **5.0** | killed ≥ 4σ except in one corner (3.7σ, climate-only) |
| G_F | Arnett: d ln L/d ln λ_Ni = 1 − t_peak/τ_Ni = −1.05, λ ∝ G_F², so s = −2.1; declared \|s\| ∈ [1, 4] | ¹⁸⁷Re decay rate, Δλ/λ = 2 Δln G_F = −0.016 ± 0.016 (from Olive+2004) | nominal **4.1**; worst (s = −4) **2.9** | **NOT killed at the worst case** (see §6, S3) |

**Details for G and m_p** (c_killtests_stdout.txt):

- **Nominal, s_G = +1.46.** G_old/G_new = e^{0.1085}.
  - The old-epoch insolation is 1.9–2.3 × standard; S_eff ≈ 1.9–2.2 × 0.97 lies far beyond the runaway-greenhouse edge (1.107).
  - The net forcing is +189 to +275 W m⁻² even after removing *all* CO₂.
  - Keeping the GMST excursion ≤ 25 K would need ECS ≤ 0.34–0.49 K.
- **Opposite (raw Arnett) sign.**
  - The old-epoch Sun is 0.44–0.52 × standard; the net deficit is ≥ 99 W m⁻² after compensating with 5000 ppm CO₂.
  - That puts the climate deep past the Snowball bifurcation during the whole Phanerozoic before 0.32 Ga, and the record shows no Snowball after the Cryogenian.
- **Evasion threshold.** With ECS at its 5th percentile and the CO₂ caps above, the allowed |Δ ln S| = 0.26 gives |Δ ln G| ≤ 0.034. Evading the record would need |s_G| ≥ 4.7, against 1.46 (Wright & Li) or 1.5 (raw).
- **Not used.** Lunar laser ranging bounds today's Ġ only, and so does not apply to a completed step. Days per year (P_orb ∝ (GM)⁻²) is supportive only qualitatively (Banik+). The days-per-year data point at 70 Ma (de Winter+2020: 372 d) lies in the new epoch, so it does not test the step.

**Caveats for G and m_p.**
- The m_p channel assumes that stellar structure depends on G and m_p only through α_G. Its non-gravitational part (nuclear) falls under X_q, which Oklo kills.
- The climate Z is a model-based translation of what is physically an overwhelming exclusion (a runaway greenhouse or a Snowball Earth across the whole Phanerozoic). The 3.7σ corner needs all three of: the disfavoured raw sign, the homology lower bound L_⊙ ∝ α_G⁴ (Banik+ reject it on opacity grounds), and |s| = 4.

## 4. Light-curve-width test of the M_Ch channel (new; pre-registered as a consistency test)

**Prediction.** Any change in M_Ch, whether from G, m_p or degenerate-matter-only physics, changes the ejecta mass. At fixed E/M the diffusion time scales as τ_m ∝ M^{1/2}. Using s ≈ 0.98 + 0.091 x1 (Guy+2007), the required step for s_G = +1.46 predicts **Δx1(HF − cal) = −0.84**.

**Observed** (Pantheon+, per-SN means):
- 43 calibrators and 434 HF SNe with 0.023 < z < 0.15;
- raw: Δx1 = −0.08 ± 0.12;
- host-mass matched: **−0.20 ± 0.12**.

**Z** (with the target's error propagated into the prediction):
- 3.1 for s_M = d ln L/d ln M_Ch = −0.97 (Wright & Li);
- 4.4–5.4 for the opposite sign;
- 1.5 for s_M = −2.

The test weakens if |s_M| is large. Population differences between calibrator hosts and HF hosts are only partly removed by the mass matching.

## 5. C1, C3, C4

**C1, propagation.**
- **(i) Local effects cancel exactly.** Any effect common to the Cepheid (or TRGB) light and the SN light of one calibrator host gives ΔM_B(cal) = 0.
- **(ii) Effects in the Hubble flow need a photon *gain* of 17%.**
  - Dust, absorption and scattering can only remove light: **killed by sign** (deterministic).
  - Lensing conserves flux on average. Its dispersion at z < 0.15 is about 0.055 z ≲ 0.008 mag, against 0.172 needed: ≫ 5σ.
- **(iii) The gain shell or gain epoch** is the S2 escape (§6). It is achromatic through millimetre wavelengths only if it would amplify CMB photons in flight by A = 1.17. A grey factor A × B_ν(T) is not a blackbody, and FIRAS bounds spectral distortions at the 10⁻⁴ level. That kills a gain extending to mm wavelengths at ≫ 5σ (an order-of-magnitude statement; no FIRAS fit was done here). A **band-limited** (optical–NIR) gain survives.

**C3, environment** (cited, not recomputed):
- K3 host-mass match: 4.6σ;
- G6, within photometric systems: 4.0σ;
- G7/G7b, covariate shift: +0.001 mag predicted;
- screened fifth force null (Högås+ arXiv:2512.14814);
- the twins (Ruiz-Lapuente+ arXiv:2512.02391) force any residual to be spectroscopically invisible.

So every environmental mechanism tied to a *visible* correlate is killed at **≥ 4.0σ**. An uncorrelated environmental offset reduces to S1.

**C4, local volume.** A region of radius about 50–60 Mpc in which SNe Ia (and only SNe Ia) are 0.172 mag fainter has the same geometry as T1's model B. It is S1.

## 6. Escapes, in good faith

### S2: grey optical–NIR photon-gain epoch (or shell). Least constrained, and reported prominently.

**What it is.** All photons in flight about 0.16–0.20 Gyr ago, that is, from every source beyond D_t ≈ 50–60 Mpc, gain 17% in number, achromatically from at least 0.4 to 1.6 μm. Nothing emitted later is touched. This includes the anchors, the calibrator-host Cepheids and SNe, and N4258.

**Consistency with the data:**
- the K2 zero effect (redshifts untouched);
- the SN–BAO shape (constant gain for z > 0.023);
- the agreement of NIR and optical ladders;
- the twins (spectra unchanged);
- the anchors' mutual agreement.

**It also predicts several of the anomalies correctly:**
- the no-SN Hubble-flow routes (SBF, TF, FP; all flux-based) come out high: 73.43 ± 1.80 observed against 74.2 predicted;
- Hubble-flow SN II EPM (θ ∝ √F) comes out 8% high: 74.9 ± 1.9 observed against 74.1 predicted;
- geometric and photon-free rulers sit low: masers 71.6 ± 4.0, TDCOSMO 71.1 ± 2.4, GW sirens, and U2 = 69.1 ± 1.1, against a 𝒲_both truth of 68.5.

**Constraints against it:**
- T1 (non-calibrator SNe at D < D_t look like Hubble-flow SNe, not calibrators): **2.61σ (nominal) / 1.92σ (doubled PV)**;
- the host EPM ratio 0.918 ± 0.042 against the predicted 1.00: 1.95σ (post hoc);
- T1 and host EPM combined with Fisher's method: **2.88 / 2.34σ** (c_gainshell.py).

**Unsolved theory problem.** It needs photon creation: about 17% of the energy in optical–NIR photons in flight, from no known source. Axion conversion is line-like, and is killed (H30). This is a strong prior against S2, not a data exclusion.

**Falsifiable predictions:**
1. **Photon-free or angle-only distances in the Hubble flow give H0 = 68.5, while every flux-based one gives about 73.** LIGO-A#/O5 sirens at ≤ 2% and LSST lensed SNe settle this. Today's sirens and TDCOSMO are too imprecise.
2. Flux-based indicators at 40 < D < 55 Mpc (SBF, SNe, EPM) must sit on the *calibrator* side of the step.
3. Zero gain in the millimetre band (FIRAS), and an X-ray band clean enough for SZ+X-ray to stay low. If the gain extended to X-rays, SZ+X-ray H0 would be biased about 17% high.

### S1: SN-Ia-only invisible offset at D < D_t (time-like or local-volume)

Any SN-only mechanism must satisfy two things at once:
- T1;
- the no-SN Hubble-flow routes must return the truth: 73.43 ± 1.80 against 68.5 ± 0.5, a pull of **2.64σ**.

Fisher combination: **3.35σ (nominal) / 2.88σ (doubled)**. **Not killed.**

**Prediction:** non-calibrator SNe at D < 50 Mpc must be 0.17 mag fainter than the inverse-ladder geometry. T1 measures 0.04 ± 0.03, which is why T1 disfavours this. ZTF DR2 failed T2's power gate, so LSST or more ZTF data would be needed.

### S3: weak-rate (G_F) step

**What it is.** The ⁵⁶Ni → ⁵⁶Co electron-capture rate was about 14% slower before the window: τ_Ni ≈ 10.2 d instead of 8.8 d. That brightens the SN peak without changing its width, which suits an invisible offset.

**Constraints:**
- ¹⁸⁷Re: 2.9σ (s = −4) to 4.1σ (s = −2.1), from Olive+2004's own Δλ/λ. That Δλ/λ is contested by Fujii & Iwamoto (hep-ph/0309087).
- Combined (post hoc) with the S1 dilemma, since S3 is also SN-only: **3.7σ (doubled) / 4.1σ (nominal)**.
- Within the Standard Model, G_F = 1/(√2 v²). A 4–7% step in G_F needs a 2–4% step in v, and then m_e = y_e v and m_q = y_q v move as well, unless the Yukawas are tuned against v to 10⁻⁶ (μ) and 10⁻⁷–10⁻⁸ (X_q). So S3 is killed modulo a two-parameter fine tuning, or needs a time-varying beyond-SM four-fermion operator.

**Decisive record not yet used.** Geological ⁴⁰K decay constants from Ar/Ar–U/Pb pairs in rocks older than 0.32 Ga (for example the 1.1 Ga Palisade rhyolite, Min+2000), set against the laboratory counting value of Kossert+2022 (t½ = 1.2536(27) Gyr).
- S3 predicts that the old-rock λ is 8–14% below the lab value.
- Min+2000 quote the total λ to ±2% (2σ) and an Ar–U offset of order 1%. I could not verify the exact geological numbers in the time available (Carter+2020 does not tabulate them).
- If confirmed, this kills S3 at ≫ 4σ.

**Other predictions:** the HF ⁵⁶Co tails decline more slowly by the same factor, which is an SN-internal test; and late-time Hubble-flow light curves that differ from those of calibrator-epoch SNe.

### S4: degenerate-matter-only change in M_Ch

This touches neither the Sun nor any constant record.

**Constraints:**
- the width test: 3.1σ for s_M = −0.97;
- the SN-only dilemma.

Combined (post hoc): **4.3σ (nominal) / 3.9σ (doubled)**. For |s_M| = 2 the width test weakens and the combination is 3.35 / 2.92σ.

The white-dwarf records are only partly assessed:
- If M_Ch is lower *now* (raw sign), today's 1.33–1.36 M_⊙ white dwarfs are impossible (Caiazzo+2021). This was not formally computed.
- If M_Ch is higher now, the mass–radius relations of Sirius B and of eclipsing white dwarfs would test it. Not done.
- If M_Ch was lower *then*, ultramassive white dwarfs with cooling ages above 0.32 Gyr would be forbidden. Not done.

## 7. Class verdict

**SURVIVES** at a minimum of **1.9σ (doubled PV) / 2.6σ (nominal PV)**, through S2. The precise class for this minimum is: 𝒲_both, including band-limited propagation effects. It assumes T1 is the strongest data constraint on S2.

Restricted classes:
- **Without photon creation** (C1 limited to physical loss channels): the minimum is S1, at **2.9σ / 3.4σ**.
- **Constant-driven physics** (C2 for α, μ, X_q, G, m_p): **KILLED** at ≥ 4.5σ. The exception is one m_p corner at 3.7σ (5.0σ including the width test).
- **G_F** is the one constant whose direct-record kill stays below 4σ at the worst case: 2.9σ. It closes to about 4σ only with S1 or Standard-Model structure.

**What a decisive no-go for 𝒲_both needs:**
- a sharper T1: more SNe at 20–60 Mpc with good distances, or LSST;
- verified old-rock vs lab ⁴⁰K constants (for S3);
- photon-free Hubble-flow distances at ≤ 2% (for S2).

**Evidence for 𝒲_both, stated in good faith:**
- U2 = 69.1 ± 1.1 is consistent with 68.5.
- The α3 arithmetic (74.9 × 0.918 = 68.8) is natural in a world where SN II EPM is biased in hosts. Under S2 the same arithmetic is instead a 2σ host fluctuation.
- The high no-SN Hubble-flow H0 is a *prediction* of S2, though it counts against S1.

## 8. Honest caveats

1. **G_F, α, μ and X_q sensitivities.** Only the G (and m_p) sensitivities come from a published SN model (Wright & Li, through a fit). G_F uses Arnett's rule. The ±10³ bound for α, μ and X_q is a deliberately absurd upper bound, not a calculation.
2. **The climate Z** depends on the |ΔT| ≤ 25 K envelope, the CO₂ caps and the ECS prior. It is not a likelihood fit to proxy time series.
3. **The width test** assumes τ ∝ M_ej^{1/2} at fixed E/M and identical intrinsic x1 populations after host-mass matching.
4. **The SN-only dilemma** uses H0DN without SNe (73.43 ± 1.80) as quoted in BREAKTHROUGH.md (Casertano+26). I did not re-derive it.
5. **S2's FIRAS kill** for millimetre gain is an order-of-magnitude statement; no FIRAS fit was done.
6. **⁴⁰K and white dwarfs.** The ⁴⁰K geology-vs-lab numbers and the white-dwarf records for S4 are unverified or not computed. They are listed as decisive tests, not used.
7. **Combinations.** The Fisher combinations across tests are post hoc unless PREREG §5 lists them. The pre-registered SN-only rule (T1 ⊕ no-SN) is reported for S1. Applying it to S2 would be physically wrong, because S2 predicts that the no-SN routes are high. I therefore did not use it for S2.
8. **Rule deviation.** PREREG §5 placed the gain shell under C4's dilemma rule. The physics shows that this rule penalises S2 wrongly, so S2 is reported with T1 (plus host EPM) instead. Under the literal rule S2 would read 3.35 / 2.88σ. That is still below 4σ, so the class verdict does not depend on this choice.
