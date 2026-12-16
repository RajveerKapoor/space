# Challenger 3 (Agent X): is there a ≥ 4σ test of W_L against W_E on public data?

**Verdict: SURVIVES, sharpened.** No test on data public by December 2026 separates W_L from W_E at ≥ 4σ, and none could have.

The least-constrained member of each world is the scale dual of the other:
- **W_L-P1x:** every non-anchor stellar distance is short by 6.8%.
- **W_E-CGK:** the exact Cyr-Racine–Ge–Knox scaling.

These two agree on every relative observable and on every dimensionless early-universe observable.

**Power.** A real joint likelihood of all public arms (9 blocks, explicit correlations, 4 profiled nuisances) separates the pair by at most:
- **3.4–3.7σ if W_E is true, 3.6–3.8σ if W_L is true**, even with the data landing exactly on one member (BAO+BBN pin);
- **4.5–4.9σ** only if W_E is true and the CMB-SPA pin is used. That has P(≥ 4σ) = 0.68, and the data did not land there.

**Realized result.** Over 108 configurations × 5 correlation models, the likelihood ratio is **−3.8 to +3.8σ-eq**, and its sign flips: in the baseline, 56 of the 108 configurations favour W_E and 52 favour W_L.

**One exception, which the data did not take.** A ≥ 4σ best case exists for one physical W_L member. If P2 were true, the same-scale SN test from attack A would let the joint reject W_E at 4.75–5.2σ. The measured Δ sits near W_E's value instead, and it disfavours P2 at 2.2–3.0σ.

**W_both is not killed either.** Its photon-gain member is the W_both scale dual, and W_E against W_both gives −3.0 to +3.6σ-eq.

Written 2026-12-16. Everything was computed on one core with `python3 -I -B`. All files are in `rk-5/results/challenger3/`.

## 0. The answer in numbers

| Question | Answer | Where |
|---|---|---|
| Realized LR, W_E vs W_L, all members (108 configurations) | −3.57 to +3.83σ-eq (median +0.59); never \|LR\| ≥ 4; 56 positive, 52 negative | joint.out §A |
| Same, over 5 anchor-correlation models | −3.76 to +3.83 | anchorcorr.out |
| Realized LR, W_E vs physical W_L (P2, P1g) | −2.49 to +4.66 (≥ 4 in 8/108; < 0 in 15/108) | joint.out §A |
| Same, with attack A's same-scale SN test added | −2.46 to +4.86 (≥ 4 in 12/108; < 0 in 13/108) | variants2.out |
| Best case if W_L-P2 is true, with the same-scale test | 5.22σ (BAO+BBN), 4.75σ (CMB-SPA): a ≥ 4σ test exists for this member only, and the data did not land on it | p2ss.out |
| Best-case power, scale-dual pair, E-CGK true | 3.40–3.67σ (BAO+BBN pin); 4.49–4.86σ (CMB-SPA pin) | joint.out §B |
| Best-case power, scale-dual pair, L-P1x true | 3.61–3.76σ (BAO+BBN); 3.1–3.4σ (CMB pins, where EDE is the best W_E) | joint.out §B, anchorcorr.out |
| Best-case power, L-P2 true, without the same-scale test | 3.67–4.25σ (BAO+BBN, by anchor model); 3.05–3.77σ (CMB-SPA) | anchorcorr.out |
| Realized LR, W_E vs W_both (best member; T1 penalty 6.8 / 3.7) | −2.43 to +3.64 / −3.00 to +3.19; the best W_both member is always B-gain | variants2.out |
| Required precision to reject W_E-CGK at 4σ if W_L is true | σ of all non-ladder absolute arms ≤ 0.69 km/s/Mpc; now ≈ 1.0–1.5 | joint.out §C |

"Best case" for the joint test means an Asimov data set placed exactly on one member's predictions, using the real errors. That is also the median expected separation if that member is true. P(≥ 4σ) uses Δχ² ~ N(A, 4A).

## 1. Worlds and members

A world is rejected only when its least-constrained member is rejected. Rejecting a physical member while a mechanism-free one survives is not a kill.

| Member | World | Content | Mechanism status |
|---|---|---|---|
| E-CGK | W_E | Exact scaling (mirror sector plus a free-streaming dark sector). Every dimensionless early-universe observable is unchanged, so there is no CMB or BAO cost. True H0 = ladder H0. | Cooray & Melchiorri (arXiv:2611.38373) show a thermal mirror sector at BBN needs Δα/α ≈ −2.4% (−3.65% at fixed hydrogen binding), with the opposite sign at recombination. They state that "a complete model that realizes it is still missing". |
| E-EDE | W_E | Axion-like EDE. CMB+BAO+SN profile from the rk-5 fits: χ²(h) = −3.51 + ((h − 69.72)/1.10)² relative to the ΛCDM best fit. | A model exists; the CMB disfavours H0 = 73 (Q_DMAP 2.7–3.2). |
| L-P2 | W_L | Calibrator SNe Ia are 0.172 mag off; host distances are right. SBF, TF and SN II SCM are therefore unbiased witnesses. | None found (attack A). |
| L-P1g | W_L | Stellar distances are short at host-like distances, NGC 4258 included. | None (crowding, CRNL, extinction and metallicity each fail a check; attack A). |
| L-P1x | W_L | Stellar distances are short in every galaxy except the three anchors (MW, LMC, N4258). | None. This is the scale dual of E-CGK. |
| B-time | W_both | Both chains are right. A time-like SN Ia luminosity step at D_t ≈ 50–60 Mpc, so non-SN tracers read the true H0. It pays the T1 penalty Δχ² = 6.8 (3.7 with doubled PV). | None. This is attack C's S1. |
| B-gain | W_both | Both chains are right. Every optical–NIR photon in flight 0.16–0.20 Gyr ago gained 17%, so every flux-based Hubble-flow distance beyond D_t reads short. Pays the same T1 penalty. | None. This is attack C's S2, its least-constrained escape (1.9–2.6σ). |

## 2. The scale-dual theorem (sharpening Challenger 2's symmetry argument)

**Statement.** Let s = H0_ladder / H0_early ≈ 73.18/68.5 = 1.068. Compare two worlds:
- **P1x:** true H0 = 68.5; distances to all non-anchor galaxies from stellar indicators are short by 1/s; the anchors are right.
- **CGK:** true H0 = 73.18; all late-universe distances are right; every early length scale is divided by s.

These two predict identical values for:
1. every ratio of two stellar distances to non-anchor galaxies;
2. every H0 built from a relative indicator calibrated in non-anchor hosts (SBF, TF, FP, SN II SCM, SN Ia), and every same-scale comparison (attack A's Δ = 0 in both);
3. every dimensionless early-universe observable (θ*, D_M/r_d, D_H/r_d, and BBN if the CGK α-tuning is realized);
4. the N4258 host-like transfer (N4258 is an anchor, so it is spared in P1x);
5. the inverse ladder ΔM_B.

B-gain is the W_both version of the same dual. Its Hubble-flow flux distances read the ladder value, its local distances are right, and its absolute arms read 68.5.

**Proof sketch.** Both worlds put the ladder scale at 73.18 for every relative indicator. The early universe is identical up to the CGK rescaling, which leaves every dimensionless early quantity fixed. The proof follows by construction (CGK 2107.13000 for the early part; Greene & Cyr-Racine 2112.11567 for the "distance-only" framing).

**What breaks the duality, and only that.**

| Class | Observables | Status (best case vs the dual pair) |
|---|---|---|
| (A) Absolute rulers (c·Δt, geometry, GW) | time-delay lenses, lensed SNe, Hubble-flow megamasers, GW sirens, SZ/X-ray, kilonova | U2 combined: best case 3.3–4.0σ alone; Fisher 3.1–3.25σ |
| (B) Microphysical clocks | MSTO, WD cooling, U/Th | One-sided: they cut W_E (t0 = 12.81 Gyr) but give no power when W_E is true. Best case 2.1–2.2σ. |
| (C) Non-stellar distances to non-anchor galaxies at host-like distance | SN 1993J VLBI (M81), NGC 4151 dust parallax, GW170817 (in U2), SN II EPM if b is known | TSCT (2 galaxies) has a best case of 0.8σ. 4σ needs σ(ratio) ≲ 0.017, about 50 galaxies at current per-object precision. None is public. |
| (D) The CGK microphysics itself | BBN with Δα, mirror-sector signatures | No complete model, so there is no prediction to test (2611.38373). |

**Consequence.** Every test in class (A) or (B) compares an absolute H0 with the ladder value 73.18 ± 0.92 (O1). The W_L → W_E direction is therefore capped by σ(O1): rejecting W_E-CGK at 4σ needs the combined non-ladder absolute arms at σ ≤ 0.69 km/s/Mpc, or ≤ 0.95 if W_E's anchor is H0DN's all-route 73.18 ± 0.81 rather than O1. The W_E → W_L direction is capped by the one-sidedness of (B) and by the CMB-free pin (BAO+BBN, σ = 0.5). Only the CMB-SPA pin (σ = 0.38) lifts it to 4.5–4.9σ, and that pin is the contested early chain itself.

## 3. The joint likelihood

**Blocks.** Correlations are noted in the last column.

| Key | Value | Source (verified) | Notes |
|---|---|---|---|
| O1 | 73.11 ± 0.92 | H0DN arXiv:2510.23823 §V.3.1 (MW+LMC/SMC, Cepheids, SNe Ia, FP) | Anchor common term with SBF, TF and SCM |
| SBF | 73.8 ± 0.7 ± 2.3 | Jensen+25 arXiv:2502.15935 (JWST TRGB on N4258 → SBF; Cepheid-free) | |
| TF | 76.3 ± 2.1 ± 1.5 | Scolnic+24 arXiv:2412.08449; variant Boubel+24 73.3 ± 2.1 ± 3.5 (ID not re-verified here) | |
| SCM | 73.32 ± 3.04 | IVW of de Jaeger+22 75.4 ± 3.75 ± 1.5 (2203.08974) and Holas+26 70.6 ± 4.4 ± 1.4 (2609.39804) | |
| N42 | −0.028 ± 0.043 mag | rk-4 anchor_consistency_zp.csv: N4258-only prediction of the MW Cepheid zero point | Shares s with P1 members |
| TSCT | 1.098 ± 0.087 | IVW of M81 1.062 ± 0.101 and NGC 4151 1.203 ± 0.172 (Challenger 2); NGC 4993 dropped because the kilonova is in U2 | Shares s |
| EPM | host R = 0.918 ± 0.042; flow H0 = 74.9 ± 1.9 | Challenger 2; Vogl+ arXiv:2411.04968 | One bias b in both, profiled |
| U2 | full ladder-free likelihood (rulers + one-sided clocks, A_eff = 0.959 ± 0.0085) | results/review_u2/combine.py; SN II removed (it enters through EPM) | 6 selections; internal correlations as in REVIEW_U2 |
| Early pin (W_L, W_both) | BAO+BBN 68.5 ± 0.5; CMB-ΛCDM 68.245 ± 0.45; CMB-SPA 67.19 ± 0.38 | rk-5 cmbfit | 3 choices |
| SS (variant) | Δ = −0.035 ± 0.041 | attack A (rk-5/attacks/A), from Li+25 arXiv:2504.08921, Pantheon+SH0ES, Jensen+21/+25 | P2 predicts −δ with δ = 5 log10(O1/h), carrying O1's error (−0.141 ± 0.027 at h = 68.5). Not used for B-time: it overlaps T1/T3 |

**Nuisances, profiled on grids:**
- h, the true H0;
- f, the local expansion excess on z < 0.04 routes. Prior N(0.019, 0.014) from T1, or N(0, 0.014).
- s, the ladder bias (P1 members) or the photon gain (B-gain);
- b, the SN II EPM bias: free, N(1, 0.025) or N(1, 0.05).

**Not added as blocks, to avoid double counting:**
- H0DN O2 and V13: their Hubble-flow content is SBF plus masers, and the masers are already in U2.
- TDCOSMO, lensed SNe, masers and sirens: they are inside U2.

**Statistic.** σ-eq = sign·√|χ²_L − χ²_E| (positive favours W_E). The best member is taken in each world.

**Configurations.** 6 U2 selections × 3 early pins × 3 b priors × 2 f priors = 108. EDE enters only with the CMB pins: with BAO+BBN no CMB is used on either side.

## 4. Results

### 4a. Realized LR (W_E vs W_L, all members), by analysis choice

| Factor | Level | LR range (σ-eq) |
|---|---|---|
| U2 selection | CMB-friendly (68.37 ± 1.07) | −3.57 to −0.81 |
| | baseline v2 (69.21 ± 1.13) | −2.85 to +2.07 |
| | neutral (69.75 ± 1.15) | −2.33 to +2.72 |
| | LF1 (70.47 ± 1.34) | −1.33 to +3.38 |
| | LF6 (70.38 ± 1.16) | −1.48 to +3.43 |
| | LF2, MSTO systematics 0.5/0.8 (71.36 ± 1.50) | +1.12 to +3.83 |
| Early pin | BAO+BBN / CMB-ΛCDM / CMB-SPA | −3.57 to +2.75 / −3.27 to +2.98 / −3.11 to +3.83 |
| EPM bias prior | free / N(1, 0.025) / N(1, 0.05) | −3.57 to +2.29 / −2.57 to +3.83 / −3.23 to +2.94 |

**Best members.** The best W_L member is L-P1x in all 108 configurations. The best W_E member is CGK in 62 and EDE in 46.

**The sign is set by defensible choices.** The ladder-free selection and the EPM bias prior decide it. This is Challenger 2's sign flip, now in a full joint likelihood with every witness included.

**Reference configuration:** neutral U2, CMB-ΛCDM, b ~ N(1, 0.05), f from T1. The fit with both chains displaced ("two-cause": h, O1 and the early pin all free) gives χ² = 6.69 at h = 70.65. The excess of each member over it:

| Member | Excess Δχ² | σ-eq |
|---|---|---|
| E-CGK | +3.15 | 1.77 |
| E-EDE | +2.22 | 1.49 |
| L-P2 | +5.17 | 2.27 |
| L-P1g | +6.15 | 2.48 |
| L-P1x | +1.08 | 1.04 |
| B-time | +11.97 | 3.46 |

The data sit between the worlds, which is why no arm decides.

### 4b. Asimov power (best case = median expected)

Neutral U2 unless a range is given. "Rejects" means the best member of the other world.

| Truth | Pin | Rejection of the other world | P(≥ 4σ) |
|---|---|---|---|
| E-CGK | BAO+BBN | P1x 3.40 (3.40–3.67 over U2 selections); physical W_L 3.96 (3.96–4.17) | 0.26 |
| E-CGK | CMB-SPA | P1x 4.49 (4.49–4.86); physical W_L 5.29 (5.29–5.59) | 0.68 |
| L-P1x | BAO+BBN | E-CGK 3.67 (3.62–3.76) | 0.36 |
| L-P1x | CMB-SPA | best W_E (EDE) 3.22 (3.19–3.27) | ≈ 0.2 |
| L-P2 | BAO+BBN | E-CGK 3.87 (3.67–4.25 over anchor models) | 0.45 (0.37–0.60) |
| L-P2 | CMB-SPA | E-EDE 3.29 (3.05–3.77) | 0.22 (0.14–0.41) |
| L-P2, with attack A's same-scale test | BAO+BBN / CMB-SPA | best W_E 5.22 / 4.75 | 0.86 / 0.75 |
| L-P1g | either | 4.8–5.2 | — |
| B-gain | BAO+BBN / CMB-SPA | best W_E 3.46 / 3.03 | 0.28 / 0.13 |
| E-CGK | BAO+BBN / CMB-SPA | B-gain 4.11 / 4.92 (includes the realized T1 penalty 6.8; without it, 3.2 / 4.2) | — |

### 4c. Sensitivities (sens.out, anchorcorr.out, variants2.out)

| Variant | LR all members | LR physical W_L | Asimov E→P1x (BAO \| SPA) | Asimov P1x→CGK |
|---|---|---|---|---|
| Baseline | −3.57 to +3.83 | −2.49 to +4.66 | 3.40 \| 4.49 | 3.67 |
| TF → Boubel+24 | −3.47 to +3.87 | −2.92 to +4.23 | 3.40 \| 4.49 | 3.66 |
| No SN II SCM | −3.56 to +3.83 | −2.56 to +4.56 | 3.40 \| 4.49 | 3.65 |
| No SN II EPM block | −3.70 to +2.22 | −2.59 to +4.13 | 3.25 \| 4.27 | 3.51 |
| No TSCT | −3.40 to +3.99 | −2.49 to +4.66 | 3.34 \| 4.39 | 3.58 |
| SBF the only P2 witness | −3.44 to +3.87 | −3.11 to +3.94 | 3.40 \| 4.49 | 3.64 |
| EPM host R without ladder term | −3.55 to +3.91 | −2.51 to +4.63 | 3.41 \| 4.49 | 3.68 |
| Anchor correlation: uniform 0 / 0.012 | −3.76 to +3.83 / −3.38 to +3.83 | −2.58 to +4.73 / −2.47 to +4.58 | 3.40 \| 4.49 | 3.76 / 3.61 |
| Anchor correlation: pairwise physical / maximal | −3.62 to +3.83 / −3.46 to +3.83 | −2.50 to +4.69 / −2.46 to +4.61 | 3.40 \| 4.49 | 3.71 / 3.69 |
| + attack A same-scale test | −3.57 to +3.83 | −2.46 to +4.86 | 3.40 \| 4.49 (E→P2: 3.96 → 4.57 \| 5.29 → 6.20) | unchanged (P1-blind) |
| T1 penalty 3.7 (doubled PV) | −3.57 to +3.83 | −2.49 to +4.66 | — | — |

**Anchor correlation fixed during this run.** sens.py's "anchor common fraction 0.015" row gave "P2 true: CGK 4.89". That row is an artefact and is superseded. A common variance of (0.015 × 73)² = 1.20 exceeds O1's whole variance of 0.846, so it is unphysical; the physical bound is a fraction of 0.0126.

anchorcorr.py replaces it with uniform 0, 0.008 and 0.012, plus pairwise models that respect the anchors: O1 is MW+LMC, SBF is N4258-only, and TF and SCM use all three. The P2-true power rises with the correlation: from 3.67 (0) through 3.79 (pairwise physical) to 4.25 (uniform 0.012). It does so because a shared anchor cancels in the O1-minus-witness difference.

This is one of two best cases that cross 4σ in the W_L → W_E direction. The other is P2 with attack A's same-scale test added: 5.2σ (BAO+BBN) and 4.75σ (CMB-SPA) (p2ss.out). Both concern the physical member P2, not the dual pair, and the realized data landed on neither: the witnesses read 73–76, not 69.8, and the same-scale Δ reads −0.035, not −0.141.

## 5. Ranked candidate tests

Common notation for the table:
- W_E predicts h = 73.18 ± 0.82 (H0DN O1+O2); W_L and W_both predict 68.5 ± 0.5 (BAO+BBN).
- Relative witnesses read h(1+f): **74.57 ± 1.32** under W_E, P1x and B-gain; **69.80 ± 1.09** under P2 and B-time.
- **Fisher** is |Δμ| / √(σ_m² + σ_E² + σ_L²).
- **Best case** is the measurement landing on one prediction (on W_E / on W_L).
- **Now** is the signed √Δχ² at the measured value (positive favours W_E).

Sources: joint.out §D, plus attack A for test 4.

| # | Test | Members it sees | W_L | W_E | W_both | Measured | Fisher | Best case (E / L) | Now | Prior art |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | **Joint all-arm likelihood** (this work) | all | per member | per member | per member | §4 | = Asimov | 3.40–3.67 / 3.61–3.76 (dual pair, BAO+BBN); 4.49–4.86 (E true, CMB-SPA) | −3.8 to +3.8 | Hughes, Wilensky & Bull 2511.19341 (Bayesian jackknife of biased subsets); Perivolaropoulos 2408.11031; Pantos & Perivolaropoulos 2601.00650 |
| 2 | **U2 ladder-free absolute scale** (rulers + one-sided clocks) | all (class A+B) | 68.5 ± 0.5 | 73.18 ± 0.82 | 68.5 ± 0.5 | 68.37 ± 1.07 to 71.36 ± 1.50 by selection (neutral 69.75 ± 1.15) | 3.11–3.25 | 3.71–3.95 / 3.30–3.47 | −3.56 to −1.29 (neutral −2.21) | REVIEW_U2; Krishnan+21 2105.09790; Bernal+21 2102.05066; Sousa-Neto+26 2610.27209; 2510.26355 |
| 3 | **N4258 host-like Cepheid transfer** (mag) | P1g only | P1g −0.143 ± 0.029; others 0 | 0 | 0 | −0.028 ± 0.043 | 2.75 | 2.75 / 3.34 | +2.12 | rk-4; Riess+ N4258 anchor work |
| 4 | **Same-scale calibrator vs non-calibrator SN Ia** (attack A) | P2 only | P2 −5 log10(O1/h) = −0.141 ± 0.027 at h = 68.5 (−0.183 at 67.19); P1 0 | 0 | B-time ≈ 0 (D1) and partial (D2); B-gain 0 | −0.035 ± 0.041 (−0.023 ± 0.049 with σ_extra) | 2.87 | 2.87 / 3.45 | +1.98 vs P2 (z_P2 = 2.16; 3.0 at h = 67.19; attack A's 3.31 assumes −0.172 with no error) | attack A; Li+25 2504.08921; Garnavich+23 |
| 5 | H0DN O2 / V13 (= SBF + masers) | P2, B-time | 69.80 ± 1.09 | 74.57 ± 1.32 | 69.80 (B-time) / 74.57 (B-gain) | 73.45 ± 1.78 / 73.43 ± 1.80 | 1.92 | 2.28 / 2.14 | +1.67 | H0DN 2510.23823 |
| 6 | MSTO clocks t0 (Gyr; two-sided approximation) | all | 13.69 ± 0.16 | 12.81 ± 0.18 | 13.69 | 13.74 ± 0.37 | 1.98 | 2.18 / 2.12 | −2.24 | Bernal+21; Vagnozzi 2308.16628 |
| 7 | TDCOSMO-2026 | all | 68.5 | 73.18 | 68.5 | 71.1 (+2.4/−2.3) | 1.84 | 1.95 / 1.88 | +0.69 | TDCOSMO 2610.14881 |
| 8 | SBF (N4258-anchored JWST TRGB) | P2, P1g, B-time | 69.80 | 74.57 | 69.80 / 74.57 | 73.8 ± 2.40 | 1.61 | 1.80 / 1.73 | +1.49 (0 vs P1x) | Jensen+25 2502.15935 |
| 9 | TF, Cepheid+TRGB | P2, B-time | 69.80 | 74.57 | 69.80 / 74.57 | 76.3 ± 2.58 (Boubel: 73.3 ± 4.08) | 1.53 (1.08) | 1.70 / 1.64 | +2.24 (+0.77) | Scolnic+24 2412.08449 |
| 10 | SN II EPM flow, b = 1 ± 0.025 | all | 69.80 | 74.57 | 69.80 / 74.57 | 74.9 ± 2.67 | 1.50 | 1.65 / 1.60 | +1.76 | Vogl+ 2411.04968 |
| 11 | Lensed SNe (Refsdal 8-model, H0pe, Encore, SN 2025wny) | all | 68.5 | 73.18 | 68.5 | 68.39 ± 3.09 | 1.45 | 1.50 / 1.46 | −1.50 | as compiled in REVIEW_U2 |
| 12 | SN II SCM | P2, B-time | 69.80 | 74.57 | 69.80 / 74.57 | 73.32 ± 3.04 | 1.36 | 1.47 / 1.44 | +1.02 | de Jaeger+22; Holas+26 |
| 13 | SN II EPM host ratio, b = 1 ± 0.025 | P1 members | 1.068 ± 0.014 (P1); 1 (P2) | 1 | 1 | 0.918 ± 0.049 | 1.34 | 1.34 / 1.40 | +2.42 vs P1 | Challenger 2 (α3); attack A (mechanism tests) |
| 14 | SN II EPM R_host × H_flow (b cancels) | P2, B-time | 69.80 (P2); 74.57 (P1) | 74.57 | 69.80 / 74.57 | 68.76 ± 3.60 | 1.19 | 1.27 / 1.24 | −1.49 vs P2 | this work |
| 15 | Megamasers | all | 69.80 | 74.57 | 69.80 | 71.6 ± 4.0 | 1.09 | 1.15 / 1.13 | −0.56 | Stiskalek & Desmond 2609.17684 |
| 16 | TSCT, non-EPM c×t / ladder (M81, NGC 4151) | P1g, P1x | 1.068 ± 0.014 | 1 | 1 | 1.098 ± 0.087 | 0.77 | 0.77 / 0.78 | −1.08 | Challenger 2 |
| 17 | GWTC-5 sirens | all | 68.5 | 73.18 | 68.5 | 71.7 ± 8.5 | 0.55 | 0.55 / 0.55 | +0.33 | as compiled in rk-5 |

**Candidates considered but not quantified, because each fails the power gate:**
- **EDE-specific CMB signatures** (ACT/SPT high-ℓ, Q_DMAP 2.7–3.2; attack B). They kill E-EDE at most, and E-CGK is immune by construction. Route 1's "EDE CMB signature + clocks + rulers" is therefore bounded by test 1 with CGK as the W_E member.
- **The CGK BBN α test.** No complete model exists, so there is no prediction (2611.38373).
- **M31 eclipsing binaries against Cepheids**, a TSCT-like Local Group check. The M31 EB modulus is 24.36 ± 0.08 (Vilardell+10, arXiv:0911.3391). Against a 0.143 mag P1x shift, one galaxy gives ≲ 1.7σ at best. The Cepheid modulus and the M33 EB value were not re-verified here, so they are not used.
- **Gaia DR4** (2612.03531). It improves the anchors and the GC parallaxes, but clocks need ≤ 0.16 Gyr in total, while isochrone physics alone is 0.23–0.5 Gyr (Challenger 2).
- **DESI DR2 full-shape.** Not released. The interim DR1-FS + DR2-BAO analysis (2602.18761) and the DR2 Lyα AP analysis (2607.27410) are r_d-dependent or AP-only, so they are blind to the scale.
- **r_d-free BAO+FS H0** (Zaborowski+ 2510.19149: 69.2–70.3 ± 1.3–1.8). It uses a θ* anchor, so it is correlated with the CMB pin and is not an independent absolute arm.

**Ranking logic.**
- Only tests 1 and 2 see the dual pair at all. Neither can reach 4σ in the W_L → W_E direction, because of σ(O1).
- Tests 3 and 4 are the strongest single tests, but they see only one physical W_L member each (P1g and P2).
- Everything else is below 2.3σ best case.

## 6. W_both: the class, precisely, and its status

**The class.**
- Both calibration chains are right: the true H0 is the early chain's (≈ 68.5), and stellar distances are right.
- ΔM_B = 0.172 ± 0.033 comes from a change in what SNe Ia, or photons, do between the calibrator volume (z < 0.01, D ≲ 40 Mpc) and the Hubble-flow sample (z > 0.023).
- T1 confines the change to D_t ≈ 50–60 Mpc (look-back 0.16–0.20 Gyr).

**Sub-classes and their status:**
- **Constant-variation members:** attack C killed these at ≥ 4σ via Oklo, ¹⁸⁷Re, the absorbers and climate. G_F is the exception: 2.9σ at the worst case.
- **B-time (S1):** an SN Ia-only step.
  - Its relative witnesses read 69.8, so they reject it against W_E. Realized LR W_E vs B-time: +0.78 to +5.34; vs the best world, +2.27 to +5.40.
  - Its kill if P2 holds rests on T1/T3 alone: √6.8 = 2.6σ; 2.35σ with the T1+T3 joint 5.53; 1.1σ with doubled PV (1.27).
- **B-gain (S2):** the photon gain.
  - Every Hubble-flow flux indicator reads the ladder value, so it escapes every relative witness, exactly as P1x does.
  - Realized LR W_E vs B-gain: **−2.43 to +3.64** (T1 penalty 6.8), and **−3.00 to +3.19** (3.7). W_both is preferred over W_E in 22–38 of the 108 configurations.
  - Asimov: E true rejects B-gain at 4.11σ (BAO+BBN) or 4.92σ (CMB-SPA), but only by including the realized T1 penalty; without it, the remaining arms give 3.2σ (BAO+BBN) or 4.2σ (CMB-SPA, the contested pin). B-gain true rejects W_E at 3.46 or 3.03.

**W_both is not killed at ≥ 4σ** under any defensible choice. Its weakest point is a mechanism-free photon gain, the W_both copy of the scale dual. This independently confirms attack C's 1.9–2.6σ class minimum.

## 7. Data new in 2025–2026 (route 2)

| Datum | Value | Adds power against the dual pair? |
|---|---|---|
| TDCOSMO-2026 (2610.14881) | 71.1 (+2.4/−2.3); 71.3 (+2.2/−2.1) with SLACS+SL2S. No-ladder combination 2.7σ from Planck; no-SN combination 3.7σ from Planck (no H0 printed for either) | Inside U2; Fisher 1.84 |
| SN 2025wny, Encore, H0pe (lensed SNe) | combined with Refsdal: 68.39 ± 3.09 | Inside U2; 1.45 |
| GWTC-5 sirens | 71.7 ± 8.5 | 0.55 |
| Stiskalek & Desmond masers (2609.17684) | 71.6 ± 4.0 | Inside U2; 1.09 |
| Holas+26 SN II SCM (2609.39804) | 70.6 ± 4.6 | Relative; blind to P1x and B-gain |
| H0DN (2510.23823), Table 4 | V13 (no SNe Ia) 73.434 ± 1.795; V08 (no Cepheids) 72.509 ± 1.296; V16 (no HST) 73.754 ± 1.325; all routes 73.18 ± 0.82 | Relative; blind to P1x |
| Jensen+25 SBF (2502.15935) | 73.8 ± 2.4 | Relative; blind to P1x |
| Cooray & Melchiorri (2611.38373) | CGK fits 72–75; mirror BBN needs Δα | Theory; no test yet |
| Gaia DR4 classical pulsators (2612.03531) | PV paper, 2 Dec 2026 | Anchor-side only |
| DESI DR2 FS | not released | — |

None adds ≥ 4σ power. The newest absolute rulers (TDCOSMO-2026, SN 2025wny) are each at 2–3% precision. They would need to be ≲ 1% combined for σ_rest ≤ 0.69.

## 8. Statistical structure (route 4): do independent 2–3σ arms add to ≥ 4σ?

**No, and the reason is structural, not a matter of correlations.**

**The arms point at different members.**
- The absolute arms (U2, clocks, lensed SNe) favour W_L: now −1.3 to −3.6σ.
- The relative witnesses (SBF, TF, SCM, O2, the EPM flow, the same-scale test) and N4258 favour W_E, but only against P2 or P1g: +0.8 to +2.4σ each. Two local tests lean the other way: the EPM product (−1.5 vs P2) and TSCT (−1.1 vs P1).
- P1x and B-gain pass every relative witness by construction (§2). So the witnesses' evidence never transfers to the world, and the world-level LR is set by the absolute arms against σ(O1).

**Correlations used, all explicit:**

| Correlation | How it is handled |
|---|---|
| Anchor common term among O1, SBF, TF and SCM | Uniform fraction 0.008 (fractions 0–0.012, plus pairwise models: O1–SBF 0, O1–TF/SCM up to 0.0125, SBF–TF/SCM up to 0.010) |
| Local flow f | Shared by every z < 0.04 route |
| EPM bias b | Shared by the EPM host and flow measurements |
| Ladder bias s | Shared by O1, N42, TSCT and the P1 witnesses |
| U2 internal | As in REVIEW_U2 |
| SN II | Removed from U2 (it enters via EPM) |
| NGC 4993 | Removed from TSCT (it is in U2) |
| O2/V13, TDCOSMO, lensed SNe, masers, sirens | Not double-counted (§3) |

**The sign flip survives.** It survives every variant and every correlation model: the LR runs from −3.76 to +3.99 across all of them. The U2 selection alone moves it from ≤ −0.8 (CMB-friendly) to ≥ +1.1 (LF2).

**A naive Stouffer sum is invalid.** Adding each arm's "now" against its own target member would exceed 4σ, but it is not a world-level test: it rejects a union of members, each by a different arm, while the dual member passes them all.

## 9. Corrections to project claims (found in this pass)

1. **H0DN V13 is SBF plus masers.** H0DN's "no SNe Ia" variant V13 (73.434 ± 1.795) keeps only SBF and megamasers as Hubble-flow tracers (2510.23823, Table 4). BREAKTHROUGH.md (rows A7 and the no-SN line), Challenger 2's table and attack C describe it as "SBF/TF/FP". It is nearly the same data as O2, and its maser part is already in U2, so it must not be counted as an extra independent witness.
2. **N4258 rejects P1 at 2.7σ, not "≥ 3.3σ".**
   - P1g predicts −5 log10(1.068) = −0.143 mag. The measured −0.028 ± 0.043 rejects that at **2.7σ** with s fixed, and at **2.2σ** with the s uncertainty (±0.029).
   - The "≥ 3.3σ" in BREAKTHROUGH.md (lines 18, 263, 298), results/challenger2/CHALLENGE.md (line 116) and attacks/A/RESULT.md is 0.143/0.043. That figure is the best-case power (the measurement landing on 0), not the realized rejection.
   - The N4258 test also cannot see P1x, because N4258 is an anchor.
3. **arXiv:2612.03531 is a pulsators paper.** Challenger 2 cites it for "GC parallaxes improve 1.7× (9 µas per cluster)". It is a Gaia DR4 classical-pulsators PV paper. The globular-cluster claim could not be verified from its abstract.
4. **Challenger 2's Table A misses witnesses.** It does not charge W_L for O2 or the no-SN witnesses. Charging them, as here, moves physical W_L to −2.5 to +4.7σ-eq, but leaves the minimal member untouched. Challenger 2's ±3.3–3.9 range survives because P1x exists, not because the witnesses are weak.
5. **The sens.py anchor row is withdrawn.** sens.py's "anchor common fraction 0.015" row (P2 true → 4.89) is an unphysical artefact (§4c) and is withdrawn.
6. **Attack A's P2 prediction is too sharp.** Attack A's "P2 excluded at 3.31σ" (attacks/A/RESULT.md §1) tests Δ against a fixed −0.172.
   - Under P2, Δ = −δ, where δ is the calibrator offset. That offset is set by the ladder and P2's own true H0: δ = 5 log10(O1/h).
   - −0.172 is the inverse-ladder ΔM_B. It corresponds to h ≈ 67.5 and carries ±0.033 of its own, which attack A did not propagate.
   - At W_L's BAO+BBN value h = 68.5, P2 predicts −0.141 ± 0.027, and the measured −0.035 ± 0.041 rejects it at **2.2σ**. At the CMB-SPA value 67.19 the rejection is 3.0σ; with the propagated ±0.033 on −0.172 it is 2.6σ.
   - The test is well designed and blind to anchors and to P1. Its significance against P2 is 2.2–3.0σ, not 3.3σ.

## 10. Caveats

- **EDE is a parabola** fitted to the rk-5 profile (χ²_min −3.51 at 69.72 ± 1.10), not a live Boltzmann run. Attack B's two-field EDE fits are still pending. CGK, not EDE, sets every bound that matters here.
- **TF's systematic** differs by a factor of 2.3 between Scolnic+24 and Boubel+24. Both are run, and the bounds move by ≤ 0.45σ.
- **The f prior** comes from rk-5 T1, which is project-internal. The N(0, 0.014) variant is run alongside.
- **MSTO clocks appear only through U2 (one-sided).** The two-sided entry in §5 is illustrative only.
- **The Asimov P(≥ 4σ)** uses the Gaussian approximation Δχ² ~ N(A, 4A). It is not a toy Monte Carlo.
- **B-gain's EPM treatment.** The EPM angular size scales with flux^½, so the photon gain shortens the EPM flow distances by the same s. Any extra chromatic response is ignored.
- **The same-scale test (attack A)** comes from a same-day, project-internal analysis with one non-blind arm (D1). It is therefore a variant here, not the baseline. It changes no bound on the dual pair. Its O1 error is added to P2's prediction without O1's small anchor correlation with SBF, TF and SCM.
- **Some IDs were not re-verified in this pass:** Boubel+24, the individual lensed-SN papers and GWTC-5. Their values are as compiled in REVIEW_U2/combine.py.

## 11. What would decide (and by how much)

| Target | Requirement | Feasible on |
|---|---|---|
| Reject W_E-CGK at 4σ if W_L (any member) is true | Non-ladder absolute arms combined to σ ≤ 0.69 km/s/Mpc (≈ 1%) | LSST/Roman lensed SNe and TDCOSMO (13–34 systems; Challenger 2 §5), more bright sirens |
| Reject P1x and B-gain directly | Non-stellar distances to ≈ 50 non-anchor galaxies at host-like distance, σ(ratio) ≲ 0.017 | sirens with counterparts, VLBI SN expansion parallaxes, dust parallaxes |
| Reject W_L-P2 at 4σ with the same-scale test alone | σ(Δ) ≤ 0.022 at h = 68.5, given O1's 0.027 mag (≈ 3.5× attack A's sample) | JWST TRGB/JAGB/SBF hosts (attack A) |
| Kill W_both | T1/T3 step test with ~3× more SBF hosts inside 100 Mpc, or ZTF DR2.5 volume-limited | JWST/NIRCam SBF; ZTF |
| Kill E-CGK theoretically | A complete mirror-sector model with its BBN and α predictions | theory (2611.38373) |

## 12. Prior art (credited)

- **Scale symmetry and the distance-only framing:** Cyr-Racine, Ge & Knox 2107.13000; Greene & Cyr-Racine 2112.11567. The mirror-BBN cost: Cooray & Melchiorri 2611.38373.
- **Early physics alone is insufficient:** Vagnozzi 2308.16628. **Ladder vs one-step methods:** Perivolaropoulos 2408.11031. **Ladder vs everything else:** Pantos & Perivolaropoulos 2601.00650 (69.37 ± 0.34 from 88 sound-horizon-free measurements).
- **Biased-subset jackknife, the closest prior art to the joint test:** Hughes, Wilensky & Bull 2511.19341 (95% range 66.7–72.7).
- **Ages and clocks:** Bernal+21 2102.05066; Krishnan+21 2105.09790; Sousa-Neto+26 2610.27209; 2510.26355.
- **Model comparisons:** 2512.07281; 2602.06115. **EDE:** Poulin+ 2505.08051.
- **Transitions:** Perivolaropoulos & Skara 2208.11169; Perivolaropoulos & Stamou 2604.12587; Bansal & Huterer 2602.06293 (via attack C).
- **r_d-free BAO:** Zaborowski+ 2510.19149.
- **Data:** H0DN 2510.23823; Jensen+25 2502.15935; Scolnic+24 2412.08449; de Jaeger+22 2203.08974; Holas+26 2609.39804; Vogl+ 2411.04968; TDCOSMO 2610.14881; Stiskalek & Desmond 2609.17684; Li+25 2504.08921.
- **Project work:** Challenger 2 (results/challenger2); REVIEW_U2; attacks A, B and C (rk-5/attacks), whose same-day results are used as variants and credited.

**New here:**
- the scale-dual theorem and its four-class breaker list;
- the first joint likelihood that profiles all world members together, with explicit correlations, over 108 configurations and 5 correlation models;
- the Asimov power cap and the σ_rest ≤ 0.69 requirement;
- the identification of B-gain as the W_both scale dual, and its joint-likelihood status.

## 13. Reproduction

All commands run from `rk-5/results/challenger3/`, single core (`taskset -c 3 nice -n 5`):

```
python3 -I -B joint.py      > joint.out        # 28 s; also writes joint.json
python3 -I -B sens.py       > sens.out         # ~4 min; 10 variants
python3 -I -B anchorcorr.py > anchorcorr.out   # ~2.5 min; 5 anchor-correlation models
python3 -I -B variants2.py  > variants2.out    # ~3 min; attack A same-scale test, B-gain member
python3 -I -B p2ss.py       > p2ss.out         # ~1 min; Asimov power if W_L-P2 is true, with the same-scale test
```

- joint.py imports results/review_u2/combine.py (the U2 likelihood) read-only.
- After the optional `PAIRCOV` hook was added, joint.py was rerun and its output is byte-identical.
