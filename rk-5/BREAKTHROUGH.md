# BREAKTHROUGH MODE (user directive, received 2026-12-16 ≈ 10:38 UTC)

The goal is unchanged: (a), (b) or (c) as defined in SOLUTION_SPACE.md. From this point, compute goes only to work that
could plausibly reach one of them. S1′/S4 (SN II) keep running in the background and get no attention unless a
selected hypothesis needs them.

---

## Phase 1: break the frame (thinking only; written 2026-12-16 10:54 UTC, no computation run for it)

### 1.0 Why the cause has only six places to live

The 5.2σ fact is ΔM_B = M_B(anchors → Cepheids → calibrator SNe) − M_B(r_d → BAO → SNe at z > 0.1) = 0.172 ± 0.033.
Writing the two chains out link by link gives an exact partition. A single cause has to sit in one of these links:

| Link | What it carries | Status (see SOLUTION_SPACE.md) |
|---|---|---|
| P1 | geometric anchors → Cepheid/TRGB/JAGB zero point in SN hosts | killed as the whole explanation (anchors agree; N4258 host-like check ≥ 3.3σ; H0DN multi-route) |
| P2 | calibrator SNe (z < 0.01) ≡ Hubble-flow SNe | every *visible* correlate killed (K3 4.6σ, G6 4.0σ, G7, G7b); an "invisible" 0.17 mag remains (L5: 2–2.6σ) |
| P3 | Hubble-flow SNe (0.02–0.15) ≡ SNe at z > 0.1 | SN–BAO shape plus G6: ≤ 0.04 mag (Efstathiou's low-z offset) |
| P4 | BAO measurement of D_M/r_d, D_H/r_d | killed (independent surveys and tracers agree) |
| P5 | r_d from pre-recombination physics | E1 limited (2.5σ), E2–E4 killed, E5/E6 limited |
| P6 | CDDR / photon number between SN and BAO | killed by sign (needs a photon *gain* of 17% by z ≈ 0.3) |

Everything that enters only through redshifts (voids, flows, frames, the CMB dipole, Malmquist bias, a non-cosmological
redshift) contributes exactly zero to ΔM_B. That is K2's construction.

### 1.1 Assumption ledger

**Assumption codes.**
- A1: geometric anchors (MW parallax, LMC DEB, N4258 maser).
- A2: Cepheid PL transfer, anchors → hosts.
- A3: TRGB/JAGB zero point and transfer.
- A4: calibrator SN Ia ≡ Hubble-flow SN Ia. A4s marks the SH0ES calibrator sample.
- A5: SN Ia identical across surveys and redshift.
- A6: redshift / peculiar-velocity frame.
- A7: secondary-indicator zero point (SBF/TF/FP) taken from A2/A3.
- A8: line velocity × time photosphere physics. A8-II is H-rich SN II NLTE atmospheres; A8-KN is kilonova blackbody plus Sr II.
- A9: lens mass model.
- A10: stellar-evolution clocks.
- A11: hot-gas physics and X-ray calibration.
- A12: GW strain calibration and host association.
- A13: pre-recombination physics → r_d.
- A14: BAO ruler is comoving and constant.
- A15: BBN rates → ω_b.
- A16: late H(z) model, used only for extrapolation.
- A17: CDDR / photon conservation.
- A18: shared constants (T0, G, τ_n, σ_T, recombination rates).

| Measurement | H0 | Assumption vector |
|---|---|---|
| SH0ES Cepheid–SN (R22; DR4-recalibrated 73.05 ± 1.20) | 73.0 ± 1.0 | A1 A2 A4s A6 |
| SH0ES TRGB/JAGB (JWST) | ≈ 72.5 | A1 A3 A4s A6 |
| CCHP TRGB / JWST JAGB | 70.4 ± 1.9 / 67.8 ± 2.7 | A1 A3 A4 A6 |
| SBF (Blakeslee/Jensen) | 73.8 ± 2.4 | A1 A2/A3 A7 A6 |
| TF / FP / SN II SCM | 75–76 ± 3–5 | A1 A2/A3 A7 A6 |
| H0DN (all local routes) | 73.50 ± 0.81 | A1 A2 A3 A4s A7 A6 |
| H0DN without SNe (SBF/TF/FP) | 73.43 ± 1.80 | A1 A2/A3 A7 A6 |
| Megamasers (rulers compilation) | 71.6 ± 4.0 | disc geometry, A6 |
| SN II tailored EPM (Vogl+25) | 74.9 ± 1.9 (stat) | A8-II A6 |
| Kilonova EPM, NGC 4993 | R = 1.09 ± 0.09 vs ladder | A8-KN |
| SN 1993J VLBI ESM, NGC 4151 dust parallax | R = 1.06, 1.20 | A8-like, geometry |
| TDCOSMO-2026 time delays | 71.1 ± 2.4 | A9 |
| Sirens, SZ+X-ray, CC, ages | 67–70 ± 3–8 | A12, A11 + A17, A10, A10 |
| U2 ladder-free (rulers + clocks, any FLRW) | 69.1 ± 1.1 | union of the above, no A1–A4, A13 |
| Planck / SPT-3G / CMB-SPA | 67.3 / 66.7 / 67.2 ± 0.4 | A13 A16 A18 |
| BAO + BBN; P-ACT + DESI | 68.5 ± 0.5; 68.4 ± 0.3 | A13 A14 A15 A16 |
| r_d-free (k_eq / θ* compilation) | 69.4 ± 0.3 | equality physics, A16 |
| Inverse ladder (M_B) | −19.425 vs −19.253 | A13 A14 A17 A5 |

**Smallest separating set (high = H0 ≥ 72, low ≤ 70.5).**
- No single assumption separates the groups.
  - A2 (Cepheids) misclassifies the SH0ES TRGB/JAGB results and SN II EPM.
  - A13 (r_d physics) does not separate either: CCHP TRGB, kilonova EPM, CC, ages, SZ, sirens, TDCOSMO and k_eq all sit low or mid without any r_d physics.
- The minimal separating set has two members: **{SH0ES-chain calibration (A2 ∪ A3 ∪ A4s, via SH0ES's calibrator sample), A8-II (H-rich SN II atmospheres)}**.
  - Every precise high measurement carries one of the two.
  - No low or mid measurement carries either.
  - Kilonova EPM is also an EPM, and it sits high in ratio (R = 1.09), i.e. low in H0. So the separator is A8-II, not "EPM".

**Consequence.** Structurally, the low values do not need r_d physics, but every high value needs one of two specific local chains. That is the shape of world (ii) (local systematics). The significance of this pattern is not established: the individual non-r_d low values are weak, which is Challenger 2's ceiling.

### 1.2 Inversion of shared assumptions

| Shared assumption | False by the amount needed: what would we see? | Who has looked | Verdict |
|---|---|---|---|
| FLRW / homogeneity | Local-expansion versions give ΔM_B = 0 (K2). A non-comoving BAO ruler (backreaction) would have to shrink r_d by 7.6% *identically* for galaxy BAO (walls) and Lyα BAO (IGM), since both give BAO+BBN ≈ 68.5. That is indistinguishable from P5 | K2; DESI galaxy vs Lyα BAO | dead as a separate class |
| CDDR | A photon gain of 17% by z ≈ 0.1, flat above it (BAO at 0.1–2.3 fixes the shape). It would also brighten galaxy surface brightness at z = 0.01–0.1 by 17% (low-z Tolman/FP) | SOLUTION_SPACE §4 (sign) | dead (no gain mechanism; an ALP background gives line-like, not achromatic, gain) |
| Photon conservation | as CDDR | — | dead |
| Constant atomic physics | z ≈ 1100: varying m_e (E2, 4.25σ). z ≈ 0 spatial: a few % in α or m_e between MW and hosts would be needed; quasar and clock limits are ~10⁻⁶ | E2; quasar absorption | dead |
| Local gravity = cosmic gravity | ΔG/G ≈ 10% in SN hosts (L_Ia ∝ G^−1.5), or a step about 130 Myr ago. Solar L ∝ G^5.6 would then change by more than 50%, which Phanerozoic climate excludes | Banik+ 2411.15301; Högås+ 2512.14814 | dead |
| Peculiar-velocity frame | zero effect on ΔM_B | K2 | dead |
| Universal dust law | A 0.17 mag calibrator extinction error would vanish in the NIR. NIR SN Ia ladders give the same H0 (Dhawan+18, Galbany+22) | prior art | dead |
| Purely cosmological redshift | Zero effect on ΔM_B. Besides, a non-expansion redshift fraction f gives a time-dilation exponent b = 1 − f, and DES b = 1.003 ± 0.005 | prior art | dead |
| Shared constants (T0, G, τ_n, σ_T, H 2s→1s rate, QED N_eff, AU/pc) | T0 off by ~5% (FIRAS: 0.02%); τ_n beam–bottle (1%) → ΔY_p ≈ 0.002 → ΔH0 ≈ 0.1%; G at the 10⁻⁵ level; σ_T and AU/pc exact | Ivanov+20 for T0 | dead. A cheap rigorous (c) over a precise class (H1) |
| One SN Ia population across z | the P2/P3 hinge (see the hypotheses) | K3, G6, G7, T1, T3 | the live hinge |
| Gaussian, independent errors | ΔM_B's true error would have to be about 2.5× the quoted one | — | statistics class (H21) |

### 1.3 Anomalies first

| # | Anomaly | Size |
|---|---|---|
| α1 | ΔM_B | 0.172 ± 0.033 (5.2σ) |
| α2 | Ladder-free absolute scale sits at the midpoint | 69.1 ± 1.1 (69.3–70.3 across neutral selections) |
| α3 | Absolute-method split in shared hosts | SN II tailored EPM 0.918 ± 0.042 vs kilonova/ESM/dust 1.096 ± 0.065 (2.3σ) |
| α4 | CCHP vs SH0ES for the same methods (TRGB/JAGB) | ≈ 0.06 mag |
| α5 | SN–BAO Ω_m gap / DDE | ΔΩ_m ≈ 0.037 (low-z SN offset ≈ 0.04 mag) |
| α6 | Negative effective Σm_ν (CMB+BAO) | 2–3σ |
| α7 | Oldest stars vs t0(73.5) | 2.4σ |
| α8 | Matter dipole ≈ 2× kinematic | ≈ 5σ; zero effect on ΔM_B |

**What a real answer must do with α3.**
1. The split is not "EPM vs geometry". The kilonova EPM sits on the high-R side, so the split is "H-rich SN II atmospheres vs everything else".
2. NGC 6946 (R = 0.853) carries most of the weight, and it has by far the largest foreground extinction of the six hosts (E(B−V)_MW ≈ 0.3).
3. An arithmetic coincidence: 74.9 × 0.918 = 68.8 ± 3.6.
   - If SN II EPM is short by the same factor in the ladder hosts and in the Hubble flow, then EPM agrees with the ladder in hosts and with the CMB/U2 in the flow.
   - That forces the break *between* the calibrator hosts and the Hubble flow (P2), for SH0ES's SNe but also (at about 2σ) for the H0DN no-SN routes.
   - So α1 + α2 + α3 need **two** causes: an SN II atmosphere bias and a P2 break.
4. The alternative, "EPM right", puts the truth at 73–75. Then α2 is wrong at 2.6σ and α7 at 2.4σ.
5. **No single cause explains α1–α3.** The data are "frustrated", and this is the structural fact to exploit.

### 1.4 Hypotheses

Band: DS = dead simple, M = middle, X = extremely complicated. "Out" marks hypotheses from outside cosmology: 16 of 33.

| # | Band | Domain | Hypothesis | Needed | First-look status |
|---|---|---|---|---|---|
| H1 | DS | metrology/atomic/nuclear (out) | An error in a shared external constant (T0, G, τ_n, σ_T, recombination rates, QED N_eff, AU/pc) | ≥ 5% (T0) or equivalent | dead; cheap rigorous (c) over a precise class |
| H2 | DS | nuclear (out) | Neutron-lifetime anomaly → Y_p → damping tail / BBN | ΔH0 ≈ 0.1% only | dead |
| H3 | DS | metrology (out) | Redshift conventions (radio vs optical, air vs vacuum, frame) | — | dead (K2: zero effect) |
| H4 | DS | software (out) | Shared Boltzmann/recombination code error | > 5% | dead (independent codes agree to 0.1%) |
| H5 | DS | cosmo | Inverse-ladder bookkeeping (r_s vs r_d, h-scaling of μ) | — | dead (literature reproduced) |
| H6 | DS | metrology (out) | Common astrometric bias in all three anchors (ICRF/Gaia, VLBI, DEB) | 8% common | dead (independent techniques) |
| H7 | DS | instrument (out) | Brightness-dependent photometry (bright calibrators m ≈ 11–14: shutter, saturation, host subtraction) | 0.17 | dead (T1: nearby bright non-calibrators show no step, 0.04 ± 0.03) |
| H8 | DS | statistics (out) | Quality selection of calibrators (low extinction, good sampling) | 0.17 | dead (G7 lever arm) |
| H9 | M | stellar (out) | "Invisible", calibrator-specific SN Ia offset tied to Cepheid-host star formation | 0.17 | live hinge; spectroscopic-twin test (check prior art) |
| H10 | M | cosmo/stellar | SN Ia step at D ≈ 50–60 Mpc (L5t) | 0.12 | parked (3 inconclusive attempts) |
| H11 | M | cosmo | SH0ES-chain vs CCHP-chain calibration (TRGB zero point, SN sample) | ≈ 0.06–0.10 | ladder debate; banned unless decisive |
| H12 | M | stellar/atomic (out) | SN II atmosphere bias: EPM ≈ 8% short (NLTE, time-dependent recombination, dilution, or extinction) | 8% | S1′/S4 running; best case 1.4σ |
| H13 | M | cosmo | EDE + one compensating ingredient (m_e, Σm_ν, IDM–DR) | Q_DMAP < 2σ | G3 gap; World Cup II minimal EDE 2.5σ |
| H14 | M | cosmo | "Midpoint world" via (b): any early model reaching H0 ≈ 70.5–71 with no dataset above 2σ (the ladder then at ≤ 1.9σ) | — | the only (b) route consistent with α2 |
| H15 | M | cosmo | PMF baryon clumping | — | killed as a full solution (ACT b < 0.41, H0 69.1) |
| H16 | M | particle/nuclear | Lepton asymmetry + ΔN_eff + EMPRESS low Y_p | — | check against CMB-SPA N_eff |
| H17 | M | cosmo | Larger τ (Planck low-ℓ EE systematic) | — | killed (agnostic τ 5.41σ) |
| H18 | M | gravity | Screened fifth force | — | killed (Högås+25) |
| H19 | M | cosmo | Late DE / IDE / void | — | killed (inverse ladder, K2) |
| H20 | M | photon physics | CDDR photon gain | — | killed (sign, mechanism) |
| H21 | M | statistics (out) | An unmodelled common error floor per distance method (2–3%) makes the data "frustrated" rather than discrepant | ΔM_B error × 2.5 | testable on same-galaxy multi-method χ² |
| H22 | M | instrument (out) | X-ray effective-area calibration biases SZ+X-ray low | — | affects one U2 input; leave-one-out bounded |
| H23 | M | stellar (out) | Oldest-star ages biased high | 0.9 Gyr | affects α7/U1 only; not a cause of ΔM_B |
| H24 | M | cosmo | Lens mass-sheet / kinematics | — | affects TDCOSMO only |
| H25 | X | GR | Timescape / backreaction (BAO ruler non-comoving in walls) | 7.6% for all tracers | collapses to P5 (galaxy and Lyα BAO agree) |
| H26 | X | geology (out) | G-step about 130 Myr ago | ΔG/G ≈ 10% | dead (paleoclimate, Banik+) |
| H27 | X | cosmo | Tilted universe / matter-dipole frame | — | zero effect on ΔM_B |
| H28 | X | cosmo | Scaling symmetry + mirror sector (E6) | — | limited (ages, BBN) |
| H29 | X | cosmo | Small-scale isocurvature / inhomogeneous recombination beyond PMF | — | limited (n_e variance < 0.21) |
| H30 | X | particle (out) | Photon gain from an ALP dark-matter background | achromatic 17% | dead (line-like, not achromatic) |
| H31 | X | statistics (out) | Two-cause world (H0 ≈ 70: SN II bias + SH0ES-chain 0.09 mag, or early physics to 70.5 + ladder at 2σ) | — | the frustration structure; a (c) "no single cause" is the matching theorem |
| H32 | X | stellar (out) | Cepheid helium abundance at fixed [Fe/H] differs between hosts and anchors | 0.17 | dead (N4258/LMC/MW anchors agree despite different Y) |
| H33 | DS | instrument (out) | HST WFC3/IR count-rate nonlinearity | 0.17 | dead (N4258 host-like anchor agrees) |

**Phase 1 synthesis.** Five things survive.
- **(i)** The hinge (H9/H10): SNe Ia at z < 0.01 vs z > 0.1.
- **(ii)** The midpoint (b) route (H13/H14): it needs only H0 ≈ 70.5–71, not 73.
- **(iii)** A "no single cause" theorem (H31/H21).
- **(iv)** A cheap, precise external-constants no-go (H1).
- **(v)** The SN II atmosphere route (H12), already running.

Everything else is dead on first look, with the reason in the row.

---

## Phase 2: score and select (written 2026-12-16 11:02 UTC)

### 2.1 Literature checks, 2024–2026 (prior work credited)

**EDE family with SPT-3G D1.**
- Khalife+25 ([2507.23355](https://arxiv.org/abs/2507.23355)): SPT alone gives f_EDE < 0.12 and 2.3σ residual tension; SPT + DESI gives 1.5σ.
- The same paper reports 3.6σ for Planck + ACT + SPT (abstract-level reading).
- Poulin+25 ([2505.08051](https://arxiv.org/abs/2505.08051)) gets below 2σ with ACT DR6 + DESI DR2, without SPT.
- Bella, Poulin, Vagnozzi & Knox 2026 ([2604.13535](https://arxiv.org/abs/2604.13535)): two-field axion EDE relaxes the Planck NPIPE limits. They list SPT-3G and ACT DR6 as future work.
- **The B-criterion test of two-field EDE with SPT-3G D1 + ACT DR6 + DESI DR2 is therefore open.**

**Lepton asymmetry + N_eff.** Toda 2026 ([2610.39579](https://arxiv.org/abs/2610.39579)) finds H0 = 69.24 ± 0.92, which leaves the ladder at about 2.7σ. That fails (b). H16 dropped.

**SN Ia spectroscopic twins.** Ruiz-Lapuente+ ([2312.10334](https://arxiv.org/abs/2312.10334); [2512.02391](https://arxiv.org/abs/2512.02391)) find twins H0 = 72.6 ± 1.3 ± 1.1. Spectroscopically matched calibrator and Hubble-flow pairs keep the high value. H9 reduces to a *spectroscopically invisible* offset; dropped as a separate attack, with credit.

**Time-like physics change.**
- G-step: paleoclimate argument of Banik, Desmond & Samaras ([2411.15301](https://arxiv.org/abs/2411.15301)).
- α: the Oklo bounds, Damour & Dyson 1996 ([hep-ph/9606486](https://arxiv.org/abs/hep-ph/9606486)) and Fujii+98 ([hep-ph/9809549](https://arxiv.org/abs/hep-ph/9809549)).
- I found no paper that maps *every* fundamental constant onto the SN Ia luminosity window and closes it with terrestrial, solar and stellar records.

### 2.2 Scores

| H | Novelty | Best case with public data | Cost | Explains α1 / α2 / α3 | Keep? |
|---|---|---|---|---|---|
| "Both right + new physics" no-go (H10, H26, H20, H27, H30 merged; class 𝒲_both) | generalises Banik+ from G to all constants and channels | ≫ 4σ for constant-driven physics; T1/twins/K3 for the rest | low | eliminates a world | **KEEP: attack C** |
| Midpoint (b) via the E-family with SPT (H13 + H14; two-field EDE first) | gap (no SPT test of two-field EDE) | (b) solved, if every dataset is ≤ 2σ | high | α1 partly (ladder ≤ 1.9σ) / α2 yes / α3 no | **KEEP: attack B** |
| Ladder-wrong world W_L, consequence test (H11 + H12 + the P1/P2 split) | the decision lever Challenger 2 identified (the α3 split) | ≥ 4σ kill of W_L, or (a) if a mechanism appears | moderate | α1 yes if positive / α2 yes / α3 needs EPM bias | **KEEP: attack A** |
| H31 "no single cause" | meta-result | ≥ 4σ if A, B and C all kill | none | — | the union of A, B and C |
| H1 external constants | low (Ivanov+20 for T0) | ≫ 4σ, narrow class | trivial | — | folded into C as an appendix |
| H9 twins | prior art | — | — | — | dropped |
| H10 L5t step | 3 attempts | ≤ 2.6σ | — | — | parked (its physics versions sit in C) |
| H12 SN II atmospheres | — | 1.4σ (S4) | — | α3 | background only |
| H13 single-field EDE | prior art | fails with SPT | — | — | folded into B |
| H16 lepton asymmetry | prior art | 2.7σ residual | — | — | dropped |
| H21 error floor | robustness in disguise | < 3σ | — | — | dropped |
| all others | — | — | — | — | dead in Phase 1 |

### 2.3 Why the chosen attack could be decisive

A single cause of ΔM_B has to sit in **the ladder chain** (W_L), in **the r_d chain** (W_E), or in **neither**. "Neither" means both chains are correct and new physics changes the SNe or the light between them (W_both). These three worlds are a complete partition. Each attack takes one world, with a prior that deliberately favours it.
- It must first look for a positive result ((a) for W_L, (b) for W_E, a (b)-type physics model for W_both).
- If there is none, it must produce that world's strongest no-go.

The possible outcomes:
- **Two no-goes at ≥ 4σ:** the third world is the answer by elimination. That is a decisive (c) plus an identification.
- **Three no-goes:** no single cause exists (H31). This is a decisive (c).
- **A positive anywhere:** it goes to adversarial review.

---

## Phase 3: attack (pre-registrations; written 2026-12-16 11:02 UTC, before any Phase-3 computation)

Each session must commit a refined pre-registration of its own **before** computing. It may tighten these conditions but not loosen them. Kill tests run first. After two failed approaches the angle changes, not the effort. Real data and real likelihoods only. Every claim goes to an adversarial reviewer.

### Attack C: prior "both chains are right; the physics is new" (class 𝒲_both)

**Definition.**
- Anchor-based stellar distances to the calibrator hosts are correct to ≤ 2%.
- r_d (from CMB/BBN within ΛCDM physics) and the BAO distances are correct to ≤ 1%.
- So the ΔM_B = 0.172 ± 0.033 must be a real difference, between SNe in the calibrator volume (D < 40 Mpc, look-back < 0.13 Gyr) and Hubble-flow SNe (z > 0.023, look-back > 0.32 Gyr), in SN Ia luminosity or in photon propagation.

**Sub-classes.**
- C1: propagation (CDDR / photon number / grey dust / lensing).
- C2: a time-like change in a fundamental constant or law (G, α, m_e/m_p, m_p, G_F, Λ_QCD, a new field), with the transition 0.13–0.32 Gyr ago.
- C3: spatial or environmental physics (screening, local environment).
- C4: we sit in a region where SN physics differs (local-volume physics).

**Success (positive).** A mechanism that produces ΔL/L ≈ 15.6% for SNe Ia across the window, while every terrestrial, solar and stellar record of the last 0.4 Gyr allows it (each ≤ 2σ), with a falsifiable prediction.

**Kill.** Every sub-class is excluded at ≥ 4σ.
- For C2: compute, for each constant, the change needed in standardised L_Ia (with a cited sensitivity, e.g. L ∝ M_Ch^p and M_Ch ∝ (ħc/G)^{3/2}(μ_e m_p)^−2; for G, L_Ia ∝ G^−1.46 after standardisation, Wright & Li). Set that against the strongest record over the window: solar luminosity and Phanerozoic climate; Oklo and meteorite decay rates; isochrone vs white-dwarf ages of clusters older than 0.3 Gyr; helioseismology; lunar laser ranging only where it applies.

**Kill test first.** C2 for G and m_p (the largest SN Ia sensitivities).

### Attack B: prior "the CMB/BAO inference is wrong" (class 𝒲_E: pre-recombination physics)

**Success ((b)).** A specific model in which every dataset is ≤ 2σ by leave-one-out Q_DMAP:
- the full joint fit is Planck + ACT DR6 + SPT-3G D1 + DESI DR2 + Pantheon+ (DES-Y5 as a variant) + BBN + SH0ES M_B;
- the ladder needs H0 ≳ 70.8 (≤ 2σ);
- plus one prediction that differs from ΛCDM at ≥ 3σ for SO, SPT-3G full, CMB-S4 or DESI DR3.

The global fit, including the ladder-free U2 and the clock (U1) data, is reported alongside.

**Kill.** For every candidate tried (two-field axion EDE first, then NEDE or EDE plus one ingredient), Q_DMAP(ladder) ≥ 2σ, or any other dataset > 2σ. After two failed approaches, switch to the strongest possible E-family no-go.

**Kill test first.** A MAP or profile (not a full MCMC) of the candidate with SPT-3G D1 included.

### Attack A: prior "the ladder is wrong" (class 𝒲_L)

**Required consequences.** W_L puts true H0 at about 68.5–69 and needs one of two sub-worlds.
- **P1 sub-world:** host distances are about 7% short. Necessary consequences:
  - the N4258 host-like transfer must fail (now −0.028 ± 0.043, which excludes the effect at 3.3σ);
  - non-SN-II c×t distances must show R ≈ 1.07 (now 1.096 ± 0.065);
  - SN II EPM must be about 14% short in hosts and about 9% short in the flow.
- **P2 sub-world:** host distances are right, and calibrator SNe Ia carry an offset invisible in colour, stretch, mass, survey, spectra and redshift. Necessary consequences:
  - the no-SN Hubble-flow routes (SBF/TF/FP) must be about 7% high, i.e. H0DN without SNe = 73.43 ± 1.80 must be biased (2.7σ now);
  - SN II EPM must be about 8% short everywhere.

**Success ((a)).** A specific ladder-side systematic with a physical mechanism, shown in two independent datasets, that brings the ladder within 2σ of CMB+BAO once corrected.

**Kill.** Both sub-worlds excluded at ≥ 4σ by their necessary consequences, using public data. No re-measurement of known SH0ES numbers; only tests of consequences not yet tested.

**Kill test first.** The single strongest new consequence test for each sub-world.

### Agent X: break Challenger 2

Find a test, on data public in December 2026, that separates W_L from W_E (or kills W_both) at ≥ 4σ, which results/challenger2/CHALLENGE.md missed. Report it with an explicit power calculation, or report a sharper proof that none exists.

### Phase 3 launch log (2026-12-16 12:21 UTC)

- **Attack C** (prior: both right, new physics): session_01E8DK3oqQPCZ1tQafDX31Lu.
  - Created 11:04. It hit the shared account usage limit at once, and was restarted at 12:20 after the reset.
- **Attack B** (prior: CMB/BAO wrong; (b) search, two-field EDE first): session_01E8DK3ne7wHpCY99gT8PgyB, created 12:21.
- **Attack A** (prior: ladder wrong; P1/P2 sub-world consequences and the α3 split): session_01E8DK3n1oQ6Dqc34Eto4z12, created 12:21.
- **Agent X** (break Challenger 2): in-process agent.
  - Started 11:04 and stopped at the usage limit. Resumed 12:20.
  - Output: results/challenger3/CHALLENGE3.md.
- Each session writes only under rk-5/attacks/{A,B,C}/ and must push PREREG.md before any computation.
- **Caveat:** the parallel sessions share one usage limit, so their wall-clock progress depends on it.
- S1′ (SN II) continues in the background: two local runners, and the worker session.
  - All worker S1′ models so far reach conv = True: em_2_11500 at 12 iterations, em_2_12010 at 13.

### Phase 3 interim scoreboard (2026-12-16 12:59 UTC)

| World | Session | Status | Strongest result |
|---|---|---|---|
| 𝒲_L (ladder wrong) | A | **not killed** | P1 is excluded at 3.3σ by the N4258 host-like transfer. P2 is excluded at 3.31σ by a new same-scale calibrator-vs-non-calibrator SN Ia test (blind SBF arm 3.50σ). A 50/50 P1/P2 mixture is disfavoured at only ≈ 2.7σ. No ladder-side mechanism was found. The α3 split (SN II EPM vs other absolute methods) survives every choice of host distance, at 1.9–3.5σ. |
| 𝒲_both (both right, new physics) | C | **survives at 1.9σ (doubled PV) to 2.6σ (nominal)** | The surviving escape is S2, a band-limited grey photon-gain epoch about 0.16–0.20 Gyr ago, with no known mechanism. Constant-driven physics is killed at ≥ 4.5σ: α, μ and X_q through Oklo, methanol and ¹⁸⁷Re; G and m_p through solar climate. One exception is an m_p corner at 3.7σ. G_F survives at a worst case of 2.9σ. The SN-only offset S1 sits at 2.9–3.4σ. |
| 𝒲_E (r_d chain wrong) | B, **run in the coordinator session** with the user's approval, because B's container refused the build | C1 two-field EDE kill test running (attacks/B/KILLTEST_local.md) | mAxiCLASS is validated: single-field EDE matches CAMB within 0.30 χ² (pass). ΛCDM is off by 1.09, which fails the 0.5 tolerance; the offset is a code-level ACT difference whose direction favours the candidate, so a kill stands while a pass needs calibration. |

**Elimination logic (state now).** No world is killed at ≥ 4σ, so neither a single-cause elimination nor a (c) "no single cause" result is reached yet. The weakest points of the three no-go arguments are:
- 𝒲_L: P1/P2 mixtures;
- 𝒲_both: S2;
- 𝒲_E: the C1/C2 multi-field EDE pending.

Each weak point names its own decisive future data:
- photon-free Hubble-flow distances at ≤ 2%;
- more SNe Ia in TRGB/JAGB/SBF hosts;
- SO / SPT-3G full CMB damping-tail and TE.

### Agent X (Challenger 3) result and corrections (recorded 2026-12-16 13:14 UTC)

Agent X finished: results/challenger3/CHALLENGE3.md. Verdict: **Challenger 2 survives, and in sharpened form.** No test on data public in December 2026 separates W_L from W_E at ≥ 4σ.

**The scale-dual theorem.** W_L-P1x (every non-anchor stellar distance 6.8% short) and W_E-CGK (the exact Cyr-Racine–Ge–Knox scaling) agree on every relative observable and on every dimensionless early observable. B-gain, attack C's S2, is the W_both copy of the same dual. Only four kinds of evidence break the duality:
- absolute rulers, as in U2;
- one-sided clocks;
- non-stellar distances to non-anchor galaxies (2 public);
- the CGK microphysics, which has no complete model (arXiv:2611.38373).

**Joint likelihood.** 9 blocks, 4 profiled nuisances, 108 configurations and 5 anchor-correlation models.
- Realized result: −3.8 to +3.8σ-eq. The sign flips (56 configurations favour W_E, 52 favour W_L), and the U2 selection decides it.
- Rejecting W_E-CGK at 4σ needs the combined non-ladder absolute arms at σ ≤ 0.69 km/s/Mpc. Today they are about 1.0–1.5.

**Corrections, checked arithmetically by the coordinator; they supersede the earlier figures:**
1. **N4258 against P1.**
   - The measured −0.028 ± 0.043 against P1's prediction −0.143 gives **2.7σ** with s fixed and **2.2σ** with s's ±0.029 carried.
   - The "3.3σ" quoted in this file (Phase 1 and the Attack A section), in Challenger 2 and in attack A is the best-case power, not the realized rejection.
   - N4258 cannot see P1x, because N4258 is itself an anchor.
2. **Attack A's same-scale test against P2.**
   - With the prediction's own error carried, −0.172 ± 0.033 gives **2.6σ**, and the correct P2 prediction at h = 68.5, −0.141 ± 0.027, gives **2.2σ**. These replace the 3.31σ.
   - The interim scoreboard above is corrected accordingly: **𝒲_L's sub-worlds are disfavoured at about 2.2–2.7σ each, not 3.3σ.**
3. **H0DN V13 ("no SNe Ia") is SBF plus megamasers**, not SBF/TF/FP (2510.23823, Table 4). Its maser part is already in U2, so it is not an independent witness. Attack C's S1 dilemma (2.64σ from V13) is therefore partly double-counted with U2.
4. **Challenger 2's arXiv:2612.03531 citation** for globular-cluster parallaxes could not be verified: the paper is about Gaia DR4 classical pulsators.

**Prior art Agent X flagged, which is relevant to the decisive U2 lever:**
- Pantos & Perivolaropoulos, arXiv:2601.00650: H0 = 69.37 ± 0.34 from 88 sound-horizon-free measurements. The precision they claim is below the 0.69 needed. Their independence and systematics treatment is not vetted here, and it must be before any use.
