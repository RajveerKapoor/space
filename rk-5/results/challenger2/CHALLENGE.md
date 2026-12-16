# Challenger 2: is there a decisive test with data public in December 2026?

Assessment under attack: *"With current public data, no test can identify the cause of the Hubble tension at the level a skeptic from either camp must accept."*

Inputs: the brief, plus the REVIEW_U2 corrections:
- A_eff = 0.959 ± 0.009;
- t0(H0 = 73.5) = 12.76 ± 0.19 Gyr;
- the ladder-free H0 is a range, 69.3–70.3 for neutral selections (0.7–3.8σ across all selections);
- the masers overlap with O2 has been removed.

Computations are in `ceiling.py`; its output is in `ceiling.out`. That is arithmetic on published and project numbers; no likelihood was refitted. Web sources were checked on 15–16 Dec 2026.

## 0. Verdict

**The assessment survives.** I found no test on public data that separates world (i) from world (ii) at ≥ 4σ, and I can say exactly why. Three independent reasons:

1. **A scale symmetry (§1).** Every observable built from redshifts, angles, flux ratios, Doppler velocities, G and ladder distances is predicted identically by the two worlds. That covers every "relative" test proposed, including peculiar velocities, local dynamics, distance ratios, BAO ratios, twin SNe and dipoles. Only absolute length or time standards discriminate: c×Δt rulers and microphysical clocks.
2. **A precision ceiling, and a bad-luck central value (§5).**
   - The absolute-scale data have σ ≈ 1.0–1.2 km/s/Mpc. With that precision a 4σ decision would have been possible only if the value had landed on one of the predictions: σ ≤ 0.83 is needed if (i) is true, σ ≤ 1.06 if (ii) is true.
   - It landed between them (69.3–70.3). From the midpoint, **even a perfect ladder-free measurement could reject neither world at 4σ.** At H0 = 70.3 the best possible rejections are 3.6σ (i) and 3.5σ (ii), because the two predictions carry their own errors (BAO+BBN ± 0.5; O1+O2 ± 0.82).
   - The present likelihood ratio between the worlds runs from −3.3 to +3.9σ-equivalent across defensible selections (−4.5 at the ladder-friendly end if world (i) is pinned to CMB-SPA). For the neutral selections its sign also flips with which early-universe number defines world (i): BAO+BBN or CMB-SPA (table A in `ceiling.out`).
3. **No hidden common mode (§2).** I found no "obvious, unaudited" assumption shared by O1 and O2 that can reach 5–6%.
   - Everything that enters through redshifts has exactly zero effect on the 5.2σ ΔM_B; that is K2's construction. This covers frames, the CMB dipole, flow models, Malmquist bias and the H0 of a lumpy universe.
   - The only live candidate is a local expansion excess at z < 0.023. It can lift O2's Hubble-flow tie by 1.9 ± 1.4%, which softens world (i)'s O2 penalty but does nothing to ΔM_B.

**What this challenge adds:**
- (a) **The scale-symmetry no-go** as a classification of every proposed relative test. The concept is prior art (Greene & Cyr-Racine 2022; Cyr-Racine, Ge & Knox 2022; Bernal+21). The exhaustive classification of the brief's list is new here.
- (b) **The ceiling numbers above.**
- (c) **A same-galaxy "transfer-standard" test (TSCT).** It puts c×t distances against ladder distances in the same galaxies. It reproduces the U2 stalemate on independent objects: the c×t family itself splits.
  - SN II tailored EPM: R = 0.92 ± 0.04.
  - Kilonova + VLBI shock front + dust parallax: R = 1.10 ± 0.06.
  - The split is 2.3–2.5σ, and the world verdict flips on the same input (SN II EPM) that flips U2.
- (d) **A pre-registered decider for when the data arrive:** LSST lensed SNe Ia.
  - The direct observable is M_B from F·Δt². It is free of H0, of the mass sheet, of the ladder, of r_d and of stellar ages.
  - It needs about 13–34 systems. The LSST "gold" rate is about 10 a year from the survey start on 29 June 2026, so **≈ 2029–2030**.

## 1. Why no relative test can decide: the scale symmetry

Take world (ii): ladder distances right, r_d ≈ 137 Mpc. Map it onto world (i): true distances = s × ladder distances, r_d = 147 Mpc, s = H0_lad/H0_true ≈ 1.07.

On the late-universe side, the map rescales:
- every length and every time by s;
- every dynamical mass by s;
- every density by s⁻²;
- every luminosity inferred from flux and distance by s².

c and G are unchanged. GR with any mix of gravitating fluids is invariant under this map. So are all the quantities in the list below. Both worlds therefore predict them identically, once each world has fitted its own scale:
- redshifts and angles;
- flux ratios;
- Doppler velocities;
- the expansion shape E(z) and the Ω's;
- D/r_d ratios;
- lens configurations and time-delay *ratios*;
- peculiar-velocity fields and growth rates;
- galaxy and cluster dynamics;
- lensing masses;
- the relative steps of the ladder.

Four kinds of observable break the symmetry, because each ties the sky to a non-gravitational unit:

| Breaker | Examples | Status in the two worlds |
|---|---|---|
| (a) c×Δt or v×Δt rulers | ladder anchors (parallax/AU, DEB v·P, maser v and v̇), lens delays, GW waveforms, EPM/KN/ESM photospheres, reverberation (dust, SARM) | the ladder's anchors are (a); so are the ladder-free rulers |
| (b) microphysical clocks | MSTO/WD/asteroseismic ages, U/Th, SPS (CC), redshift drift ż | ladder-free |
| (c) microphysical densities and cross-sections | T0 → n_γ, σ_T, BBN rates, atomic emissivities: CMB/BAO r_d, k_eq, damping tail, BBN, FRB DM, f_gas, SZ, kSZ, Lyα τ_eff | the early-universe chain that world (ii) says is modified; CGK-type models leave most of (c) invariant |
| (d) luminosities from first principles | theoretical TRGB, Arnett-rule SNe | ≥ 5% systematics; not competitive |

So the dispute is between the ladder's (a) anchors combined with its *relative* chain, and the (c) chain. A decision needs either an independent (a)/(b) measurement at about 1%, or a named mechanism.

This classification settles most of task 2 at once:

| Proposed discriminator | Class | Can it decide (i) vs (ii)? |
|---|---|---|
| LSST/ZTF/DESI peculiar velocities; "anchor-free" PV H0 (Piras+, 2504.10453) | invariant; any absolute scale comes via P(k) shape, i.e. class (c) | no (and CGK-invariant) |
| Lens distance *ratios* vs BAO | invariant (shape) | no. Absolute D_Δt and D_d = lens H0, already 57% of the ruler weight |
| Twin SNe (Murakami+23, 2306.00070: 73.29 ± 0.90; Ruiz-Lapuente+, 2512.02391) | relative calibration only | no. It does constrain the SN-intrinsic form of world (i) physically (§3) |
| Local Group timing, Virgo infall, cluster dynamics | invariant; they return t0 in ladder units = A/H0_lad in *both* worlds | no |
| DESI DR2 full-shape k_eq | (c). DR2 FS **not released**: an interim DR1-FS + DR2-BAO paper exists (2602.18761) | tests EDE-type (ii) only; CGK-invariant; prior art Zaborowski+, Pantos & Perivolaropoulos |
| Cluster gas fractions, kSZ, FRB DM | (c) via σ_T or emissivity, combined with BBN ω_b | 7–20% (depletion factor, baryon profiles, f_IGM): no |
| 21 cm | (c) | no cosmological data |
| Redshift drift | (b) | needs cm/s/yr over decades (ELT/ANDES, 2040s): no data |
| Gaia DR4 (released **2 Dec 2026**) | strengthens (a) anchors and the distances behind (b) clocks | GC parallaxes improve 1.7× (9 µas per cluster, no DR3 offset, arXiv:2612.03531). Clocks need ≤ 0.16 Gyr in total (§5C), while isochrone physics alone is 0.23–0.5 Gyr: **not decisive** |
| JWST white-dwarf ages of the oldest GCs | (b) | Bedin+24 (2405.01631) give no new age (IR-excess complications); the WD age is 12.9 ± 0.5, Z < 1: no |

## 2. Task 1: hidden assumptions shared by O1 and O2 but not by the ladder-free probes

**Key structural fact.**
- ΔM_B (5.2σ) is built from geometric calibrator distances (no redshifts) and BAO (z > 0.3).
- K2 shows it is constant, 0.172–0.181, for z_min = 0.023 to 0.40.
- Hence **anything that acts through Hubble-flow redshifts or velocities has exactly zero effect on ΔM_B.** It can only move the H0 *values* of O1 and O2.

| Candidate common mode | Shared by | Max effect on ΔM_B | Max effect on O1 / O2 H0 | Strongest constraint | Status |
|---|---|---|---|---|---|
| CMB-frame conversion; non-kinematic CMB dipole (quasar-dipole anomaly) | O1, O2 (and masers, KN, SN II in ladder-free) | 0 | dipole → monopole only via sky anisotropy. O1 ≤ 0.5%; O2's 5 masers within the ±3.4% velocity-model spread (71.8–76.9, Pesce+20, 2001.09213) → ≤ 1.4% on O2 | Pantheon+ dipole ≈ CMB amplitude, misaligned; monopole/quadrupole "of the expected order" (Sorrenti+, 2212.10328, 2403.17741) | excluded at the 5% level |
| Flow model / local expansion excess (void, Local Sheet) | O1, O2 | 0 (K2) | O1 ≤ 0.5% (K2 z-trend). **O2 (SBF, masers at z ≲ 0.03): 1.9 ± 1.4%** (T1 non-calibrator step 0.04 ± 0.03 mag; ≤ 4.7% at 2σ) | T1, K2 | **the only live one.** It softens world (i)'s O2 penalty by ≈ 1σ; it cannot touch ΔM_B |
| "H0 of a lumpy universe" (local vs global) | O1, O2 | 0 | 0.31 km/s/Mpc for SN-scale volumes (Wu & Huterer, 1706.09723); ≈ 1–2% for O2's volume (same as above) | same | excluded |
| Malmquist / selection in Hubble-flow samples | O1, O2 | 0 (bias would grow with z; K2 is flat) | ≤ 1% (SBF bias treatment) | K2 | excluded |
| H0 *definition* (extrapolated H(z = 0) vs cosmographic intercept) | ladder vs clocks | n/a | **+0.5% on t0**: found by REVIEW_U2 (A → A_eff) | `a_nodes.csv` | real, now fixed, small |
| Photometric zero points / CALSPEC flux scale | O1 (HST Cepheids, SNe), O2 (HST/JWST TRGB) | cancels within each system | cancels (anchor and hosts on the same instrument) | G6: Δ_s = 0.17–0.23 inside each of six systems | excluded |
| Anchor physics | O1: Gaia parallax (AU = c × radar time), LMC DEB (v·P, SBCR); O2: N4258 maser (v, v̇, VLBI) | a common 7% error would need the Doppler/time scale wrong by 7% | — | N4258-only vs MW: Δ = −0.028 ± 0.043 mag (rk-4 C12) | excluded |
| Gaia parallax zero point | O1's MW anchor **and** the GC distances behind the MSTO clocks (REVIEW_U2) | ≤ 0.5–1.7% per 5 µas (R22 fits the zp) | same sign on both sides, so it *shrinks* the tension | DR4 vs DR3 GC parallaxes consistent; cluster Cepheids 3 ± 10 µas (2612.03531) | real, small |
| Grey dust in anchor sight lines | O1 (MW Cepheids, A_V ~ 1–3) | would split MW (high extinction) from LMC (low) | — | three anchors agree to ≤ 0.04 mag | excluded |
| d_L vs d_A confusion | anchors and hosts | ≤ 0.3% (z ≤ 0.0015 for N4258) | ≤ 0.3% | — | excluded |
| Gravitational redshift of group galaxies | O2 (SBF in groups) | 0 | ≤ 0.4% (10–20 km/s at 5000 km/s) | — | excluded |
| "Same consortium" (H0DN choices, error model) | O1, O2 | could scale errors, not shift them | inflating O1+O2 errors ×1.5 lowers the tension | — | cannot decide |

**Bottom line for task 1.** No common mode reaches 5–6%. The one that can move O2 by about 2% relaxes world (i)'s cost but does not remove ΔM_B. The "orthogonal paths" claim stands for ΔM_B-type biases. It is weaker, at about 2%, for flow-type effects at z < 0.03.

## 3. Where a single cause would have to live (both corners are tight, about equally)

**World (i)** must put 0.17 mag into M_B(cal) = m − μ_anchor − Δμ(anchor → host). Three options:

1. **The anchors are wrong together.** Excluded: three independent c×t anchors agree to ≤ 0.04 mag.
2. **Cepheid and TRGB distances beyond the anchors are short by 7%.**
   - This would have to hold for both indicators, because H0DN without Cepheids gives 72.51.
   - NGC 4258 sits at host distance with host-like HST data, yet its maser distance and the MW-anchored ladder agree (−0.028 ± 0.043 mag). That excludes every distance- or crowding-type version at ≥ 3.3σ.
   - What is left is an effect specific to SN hosts that spares N4258. No mechanism is known. Calibrator M is flat from 7 to 80 Mpc (+0.022 ± 0.021 mag/mag).
3. **Calibrator SNe are intrinsically 0.17 mag fainter.**
   - That would have to hold at identical light curves *and* spectra: spectroscopic twins agree to 0.07–0.08 mag, and twinning leaves H0 at 73.3.
   - It is also contradicted by H0DN without SNe: 73.43 ± 1.80, i.e. 2.7σ, or about 2σ after the ≤ 2% flow allowance of §2.
   - On top of this, O2 must be high by about 2σ.

**World (ii)** must have the ladder-free (a)+(b) family low by 2.2–2.9σ (neutral selections), plus a model:
- EDE: SPT-3G pushes it to 2.7σ, and the Lyα forest to more than 4σ with modelling caveats (Goldstein+23, 2303.00746).
- CGK: the ages give Z = 2.4 in quadrature (1.9 linear), and BBN needs an α shift.

Each corner costs about 2–3σ, so the data are symmetric, as the coordinator states.

## 4. Task 2: decisive-discriminator search, worlds (i) vs (ii)

Predictions:
- **world (i):** H0_true = 68.5 ± 0.5 (BAO+BBN), 67.4 ± 1.0 (free-form inverse ladder) or 67.19 ± 0.38 (CMB-SPA); t0 = 13.69 ± 0.16 Gyr; same-galaxy R = D_true/D_lad = 1.068 (to 1.086);
- **world (ii):** H0_true = 73.18 ± 0.82 (O1+O2); t0 = 12.76 ± 0.18 Gyr; R = 1.000.

| Test | Δ(prediction) | Current error | Separation now | Done? | Notes |
|---|---|---|---|---|---|
| Ladder-free absolute H0 (rulers + clocks) | 4.7 km/s/Mpc | 1.0–1.2 (selection: 68.4–72.6) | LR −3.3…+3.9σ-eq; neutral 1.0–1.9 | yes (U2, review) | the ceiling, §5 |
| Clock arm alone (one-sided) | 0.93 Gyr | 0.37 (quadrature), 0.52 (linear), ~0.65 (error scale ×1.8) | LR 2.8 / 2.2 / 1.9σ-eq | yes (U1) | needs ≤ 0.16 Gyr in total |
| TDCOSMO-2026 alone, 71.1 (+2.4/−2.3) (2610.14781, 2610.14881) | 4.7 | 2.35 | (i) +1.1σ, (ii) −0.8σ | yes | 57% of the ruler weight; moved by about 3 between releases |
| **Same-galaxy c×t / ladder ratio (TSCT)** | 0.068 | 0.033–0.065 (N = 6) | all six: (i) disfavoured 2.8–3.1σ, but driven by SN II EPM; non-EPM only: (ii) disfavoured 1.5σ, (i) consistent (+0.4σ) | **prototype here** | §6. The class split is the decision |
| Lensed-SN-Ia M_B from F·Δt² | 0.172 mag | ≈ 0.2–0.3 (2 usable systems: H0pe, Encore) | ≤ 1σ | partly (Birrer+22; 2507.12754) | **future decider**, §7–8 |
| NGC 4993: kilonova EPM 44.5 ± 0.8 (2306.12468) vs SBF 40.7 ± 2.4 (1801.06080) | 0.068 in R | 0.087 (5% KN systematic added) | (i) +0.3σ, (ii) +1.1σ | included in TSCT | flow-free version of the kilonova H0 |
| SN Ia in a maser host | — | — | — | — | no MCP host has had a SN Ia (checked); N4258 had only SN 1981K (type II) |
| H0DN no-SN variant (SBF/TF/FP), 73.43 ± 1.80 | 4.7 | 1.8 | (i) at −2.7σ (≈ −2σ after the flow allowance) | yes (H0DN) | penalises only the SN-specific form of (i) |
| k_eq / r_d-free H0 | EDE-type only | ≈ 2% (DR1) | ≈ 2–3σ for EDE; 0 for CGK | yes (prior art) | cannot cover all of (ii) |

**No row reaches 4σ, and none can on present errors.**

## 5. The ceiling, quantified (`ceiling.out` §A–C)

**A. Likelihood ratio between the worlds for the ladder-free value.** Each entry is a Gaussian-equivalent significance; positive values favour world (i).

| Selection | H0 | (i) BAO+BBN vs O1+O2 | (i) CMB-SPA vs O1+O2 | (i) BAO+BBN vs H0DN |
|---|---|---|---|---|
| CMB-friendly | 68.37 ± 1.07 | +3.6 | +3.5 | +3.9 |
| masers removed | 69.06 ± 1.22 | +2.8 | +2.5 | +3.0 |
| baseline v2 | 69.28 ± 1.17 | +2.7 | +2.2 | +2.9 |
| neutral-b | 70.34 ± 1.04 | +1.5 | **−1.8** | +1.9 |
| neutral (KN with 250 km/s) | 70.55 ± 1.07 | +1.0 | **−2.2** | +1.4 |
| ladder-friendly (LF3) | 72.58 ± 1.12 | −3.3 | −4.5 | −3.2 |

Under the neutral selections the preference is ≤ 2.2σ. Its *sign* depends on whether world (i) is pinned to BAO+BBN or to CMB-SPA. This is the formal version of "the data do not say which family is biased".

**B. Precision needed for a decision** (world (i) = BAO+BBN, world (ii) = O1+O2):
- if (i) is true and the value lands on it, a 4σ decision needs σ_lf ≤ 0.83;
- if (ii) is true and the value lands on it, a 4σ decision needs σ_lf ≤ 1.06;
- if the value stays at 70.3, then even with σ_lf → 0 the rejections reach only 3.6σ for (i) and 3.5σ for (ii);
- a value at the midpoint can be decided only once the *predictions* tighten as well (O1+O2 to ≲ 0.5 and BAO+BBN to ≲ 0.3). That outcome would reject *both* single-cause worlds, i.e. a decisive two-cause result.

**C. The clock arm.**
- World (ii) gives t0 = 12.76 ± 0.18 Gyr; world (i) gives 13.69 ± 0.16.
- With the oldest-object age T = 13.74, rejecting (ii) at 4σ needs a total age error ≤ 0.16 Gyr (1.2%).
- Today the error is 0.37 Gyr in quadrature and about 0.65 on the REVIEW_U2 error scale.
- Gaia DR4 shrinks only the distance part (≈ 0.4 Gyr for NGC 6397 at 2.2%, smaller for the nearest clusters). It does not touch the isochrone physics.

## 6. TSCT prototype: c×t vs ladder in the same galaxy (`ceiling.out` §D)

**Why this test is worth running.** It is the only test that places a ladder-free (a)-type standard directly on the anchor → host step, where world (i) has to live. It uses no Hubble-flow velocities, no FLRW shape, no r_d and no stellar physics.

| Galaxy | c×t distance | Ladder distance | R |
|---|---|---|---|
| NGC 4993 | kilonova EPM 44.5 ± 0.8 (+5% systematic) | SBF 40.7 ± 2.4 | 1.093 ± 0.087 |
| M81 | SN 1993J VLBI shock-front 3.96 ± 0.29 (Bartel+07, 0707.0881) | Cepheid 3.60 / TRGB 3.73–3.85 → 3.73 ± 0.12 | 1.062 ± 0.101 |
| NGC 4151 | dust parallax 19.0 ± 2.5 (Hönig+14, 1411.7032) | Cepheid 15.8 ± 0.4 (Yuan+20, 2007.07888) | 1.203 ± 0.172 |
| M51 | SN 2005cs tailored EPM 7.34 ± 0.39 | Cepheid 7.59 ± 0.30 | 0.967 ± 0.064 |
| NGC 1637 | SN 1999em tailored EPM 11.4 ± 0.95 | JAGB 11.38 ± 0.58 | 1.002 ± 0.098 |
| NGC 6946 | SN 2004et + 2017eaw tailored EPM 6.26 ± 0.23 | TRGB 7.72 / 6.95 → 7.34 ± 0.39 | 0.853 ± 0.055 |

Class means (without → with a 3% ladder-heterogeneity term):
- **non-EPM c×t: 1.096 ± 0.061 → 0.065.** Against (ii) +1.5σ; against (i) +0.4σ.
- **SN II tailored EPM: 0.917 ± 0.038 → 0.042.** Against (ii) −2.2σ; against (i) −3.9σ. It lies *below both* worlds.
- **All six: 0.967–0.971 ± 0.033–0.035,** χ² = 8–9.3 for 5 dof. Against (i) −2.8 to −3.1σ.
- **The split between the two classes is 2.3–2.5σ.**

Two further facts:
- The ladder side is itself heterogeneous at about 10% for these galaxies, which are not calibrators: M51 Cepheid 7.59 vs TRGB 8.58; NGC 6946 TRGB 7.72 vs 6.95.
- A 4σ separation needs σ(⟨R⟩) ≤ 0.017, i.e. **≥ 9 galaxies at 5%**. Six exist, and they disagree.

**Reading.** The TSCT is not decisive. It reproduces, on independent objects, the same lever that decides U2: **SN II tailored EPM versus the other c×t methods.** Any decisive future verdict must first adjudicate tailored EPM. The prototype numbers were computed before the pre-registration in §7 was written; they are disclosed as such and are not a pre-registered result.

## 7. Top three pathways

Score = P(decisive) × feasibility in this sandbox. All scores are small; that is the verdict.

| Rank | Pathway | P(decisive now) | Feasibility | Score | Why it ranks here |
|---|---|---|---|---|---|
| 1 | **TSCT-H:** same-galaxy c×t/ladder ratio on *one homogeneous* ladder scale, with consistency and power gates | 0.02 | 0.8 (published numbers; homogeneous ladder distances from EDD/CCHP or H0DN tables) | 0.016 | the only test that touches the anchor → host step with independent physics. Underpowered now (N = 6, needs ≥ 9) |
| 2 | **Lensed-SN-Ia M_B from F·Δt²**: L = 4πF(cΔt)²R²/(μΔφ²). μΔφ² is invariant under the mass-sheet transform, R is a dimensionless distance ratio, and no H0, kinematics, ladder or r_d enters | 0.005 (2 usable systems) | 0.5 | 0.003 now; **≈ 0.5 by 2030** | measures ΔM_B itself, the 5.2σ fact, in c×t units. Method prior art: Oguri & Kawano 03 (astro-ph/0211499), Birrer+22 (2107.12385), 2507.12754, Pascale+25 (2403.18902). The M_B-direct framing is a restatement |
| 3 | **Clock arm after Gaia DR4:** refit the oldest-GC MSTO ages with DR4 parallaxes and distance-free eclipsing-binary masses | 0.005 | 0.4 (days) | 0.002 | needs ≤ 0.16 Gyr in total; isochrone physics (0.23–0.5 Gyr) is not reduced by DR4 |

### Pre-registration of #1: TSCT-H (written 2026-12-16, after the §6 prototype)

- **Hypotheses.**
  - W(i): ⟨R⟩ = 1.068 (allowed 1.068–1.086).
  - W(ii): ⟨R⟩ = 1.000.
  - R_g = D_c×t,g / D_ladder,g.
- **Galaxies.** Every galaxy with a c×t distance from one of these methods:
  - tailored spectral-modelling EPM (TARDIS primary; CMFGEN/SEAM as variants; classical EPM excluded);
  - kilonova EPM;
  - VLBI expanding shock front;
  - dust-reverberation parallax;
  - SARM.

  NGC 4258 is excluded: it is an anchor, and its check is rk-4 C12.
- **Ladder distances.** One homogeneous scale for every galaxy: the H0DN/SH0ES Cepheid or JWST TRGB/JAGB scale where it exists, otherwise the EDD TRGB catalogue for *all* galaxies. Both runs are reported. If only heterogeneous literature values exist for a galaxy, add 3% in quadrature.
- **Errors.**
  - c×t: the stated error, plus 5% for single-object methods without a quantified budget (KN, ESM, dust, SARM).
  - Tailored EPM: stated error ⊕ 3%.
- **Gate 1 (consistency).** Compute class means: tailored EPM vs all other c×t methods.
  - If they differ by > 3σ, or the global χ² has p < 0.01, the c×t family is declared systematics-limited. No world verdict is given; the outlier class is reported.
- **Gate 2 (power).** A verdict is given only if σ(⟨R⟩) ≤ 0.017. Otherwise the result is a checkpoint.
- **Success.**
  - Decisive for W(i): ⟨R⟩ − 1 ≥ 4σ and |⟨R⟩ − 1.068| < 2σ.
  - Decisive for W(ii): 1.068 − ⟨R⟩ ≥ 4σ and |⟨R⟩ − 1| < 2σ.
- **Kill (of the pathway).** If, after all public c×t hosts have been added, Gate 2 fails, TSCT is declared non-decisive on public data. The required data are then recorded: tailored EPM for SN II in ≥ 6 SH0ES/CCHP hosts (SN 2023ixf in M101, SN 2024ggi in NGC 3621, SN 2009hd in M66, SN 2001du in NGC 1365, SN 2003hn in NGC 1448), plus homogeneous JWST TRGB for M51 and NGC 6946.
- **Data sources** (arXiv abstract pages, arxiv.org/abs/…):
  - 2306.12468 (KN EPM);
  - 1801.06080 (SBF, NGC 4993);
  - 0707.0881 (SN 1993J ESM);
  - 1006.2036 (M81 TRGB);
  - 1411.7032 (dust parallax);
  - 2007.07888 (NGC 4151 Cepheids);
  - 2305.13943, 1911.04444, 2302.03112 (tailored EPM);
  - 1807.05229 (NGC 6946 TRGB);
  - 2601.09087 (NGC 1637 JAGB);
  - 2510.23823 (H0DN scale);
  - EDD (edd.ifa.hawaii.edu) for the homogeneous TRGB catalogue.
- **Computation.** `ceiling.py` §D, extended to a per-class GLS with the two gates. Run with `python -I -B`.
- **Expected outcome (honest).** Gate 2 fails with present data (N_eff ≈ 6 against ≥ 9 needed), so the result is a checkpoint. The run is still useful, because it measures the size of the SN II EPM split on a homogeneous scale. That split is the lever on which U2 also turns.

## 8. What will decide, and when

**Decisive condition.** A ladder-free σ ≲ 0.8 km/s/Mpc, *and* a central value that moves off the midpoint. If the value stays at about 70, the ladder and r_d predictions must also tighten (σ ≲ 0.5 and ≲ 0.3). That outcome would reject both single-cause worlds.

| Dataset | Status (Dec 2026) | Contribution | When it could decide |
|---|---|---|---|
| **LSST lensed SNe Ia** | LSST started **29 June 2026**. The gold sample is about 10 per year (Arendse+, 2312.04621) | H0 to 1.5% after 3 years (forecast). M_B directly from F·Δt² needs 13–34 systems at 0.15–0.25 mag each | **2029–2030: the primary decider.** It is the only route that measures ΔM_B in c×t units, free of H0, the mass sheet and kinematics |
| TDCOSMO expansion (JWST kinematics) | 3.0–3.3% with 11 lenses | 2% plausible with roughly 2.5× the information (no published forecast found) | 2028+, together with the LSST lenses |
| SN II tailored-EPM adjudication | 3 common hosts, split vs other c×t at 2.3–2.5σ | settles the U2/TSCT lever | ≥ 6 SH0ES-host SN II modelled (data exist; days–weeks of TARDIS work) |
| GW sirens | IR1 run started Nov 2026 (6 months); O5 timing under review | 2% needs about 50 bright sirens | 2030s |
| Clocks | Gaia DR4 out (2 Dec 2026); PLATO launch April 2027; Gaia DR5 ≈ late 2030 | needs ≤ 0.16 Gyr in total | 2030s, if ever, through stellar-model calibration (EB masses, asteroseismology) |

## 9. Prior art credited

Already credited by rk-5, not re-derived here:
- Krishnan+21 (2105.09790);
- Pantos & Perivolaropoulos 26 (2601.00650);
- Sousa-Neto+26 (2610.27209);
- 2510.26355;
- Bernal+21 (2102.05066);
- Cyr-Racine, Ge & Knox (2107.13000);
- Cooray & Melchiorri (2611.38373).

Additional, for the scale symmetry: Greene & Cyr-Racine 2022 (2112.11567, "Hubble distancing": every distance relies on one absolute dimensionful scale).

Lensed-SN magnification: Oguri & Kawano 2003; Birrer, Dhawan & Shajib 2022; arXiv:2507.12754; Arendse+ (2312.04621).

Common-host comparisons: rk-5 rulers agent (`results/rulers/epm_vs_ladder.csv`); PATHWAYS_CHALLENGE #3; H0DN future work.

## Summary

**No ≥ 4σ test exists on public data in December 2026; the assessment survives.**

**The reasons, stated precisely:**
1. **The scale symmetry.** Every relative test is blind; only c×Δt rulers and microphysical clocks can discriminate.
2. **The ceiling.** The best absolute data (σ ≈ 1.1) landed midway, at 69.3–70.3.
   - From there even a perfect measurement rejects either world at ≤ 3.6σ.
   - The likelihood ratio between the worlds changes sign with the input selection and with which early-universe number pins world (i).
3. **No hidden common mode.** No O1/O2 common mode reaches 5–6%.
   - Redshift-borne effects cannot touch ΔM_B.
   - A ≤ 2% local-flow excess can soften only O2's penalty.

**The new same-galaxy test (TSCT)** shows the c×t family itself splits along SN II tailored EPM, the same lever that flips U2.

**The decider is LSST lensed SNe Ia (≈ 2029–2030).** They give M_B from F·Δt², independent of H0, the mass sheet, the ladder and r_d. Before that, the cheapest useful step is a homogeneous TSCT plus tailored EPM in at least 6 SH0ES hosts.
