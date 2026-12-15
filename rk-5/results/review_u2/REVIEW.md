# rk-5 referee report U2 (adversarial): the universal clock test (U1) and the ladder-free absolute scale (U2)

Date: 2026-12-15. Scope: the U1 verdict (PLAN.md "U1", "U1 result"), the U2 combination (PLAN.md "U2", RESULTS.md §5h), their inputs (results/rulers/, results/clocks/, results/u1/) and code (code/u1_verdict.py, code/abs_scale_audit.py, code/abs_scale_combined.py, code/age_factor.py, code/k1_mc.py, rk-4 inverse_ladder.py). Nothing outside results/review_u2/ was modified. Every script here was run with `python -I -B`.

**Scripts and outputs in this directory**
- `combine.py`: an independent rewrite of the U2 combination. It imports no project code. Outputs: `scenarios.csv`, `scenarios_extra.csv`.
- `calibrate.py`: Monte Carlo calibration of the tension statistic and of the χ².
- `a_nodes.py`: free-form node sets, the definition of A, f_x and lens distance ratios. Output: `a_nodes.csv`.
- `u1_recheck.py`: Z values under alternative t0 and clock budgets. Output: `u1_recheck.csv`.
- `extra2.py`, `extra3.py`: time-delay systematic, kilonova/GW170817 covariance, and the neutral selections.

## Verdicts

| Claim | Verdict | Corrected statement |
|---|---|---|
| **U1 verdict** ("disfavoured, not decisive", Z = 2.4) | **WEAKENED** | "Not decisive" is robust. "Disfavoured" holds only with systematics in quadrature and the published 0.23/0.40 Gyr MSTO systematics. Using the ladder's own H0 definition, t0 = **12.75 ± 0.18 Gyr** (not 12.67 ± 0.20). Then Z(A+B) = **2.37** in quadrature, 1.91 linear, 2.85 with a 0.2 Gyr delay. Added linearly, every single MSTO class has Z < 2 (1.7–1.9, or 1.66–1.77 with the corrected t0), which the pre-registered rules call "allowed". |
| **U2 numbers** (H0 = 69.1 ± 1.1; 3.1σ from H0DN; 2.6σ with SN II) | **WEAKENED** | The numbers reproduce exactly and the statistics are sound (Monte Carlo calibration gives 3.0σ). Input selection dominates, though, and 3.1σ is near the top of the defensible range. A neutral selection gives H0 = 69.6–70.6 ± 1.1 at **2.2–2.9σ**. Ladder-friendly but defensible choices give 70.3–72.6 at **0.7–2.0σ**. CMB-friendly choices give 68.4 at 3.8σ. |
| **U2 interpretation** ("favours a distance-network systematic over any FLRW new physics at ~3σ") | **WEAKENED (overstated)** | What U2 shows is this: ladder and ladder-free absolute data disagree at roughly 2–3σ, and no FLRW model can remove that disagreement. It does not say which side is biased. Under the neutral selection the ladder-free H0 is about equidistant: 2.2σ from H0DN and 2.0σ from CMB-ΛCDM. The project's newer wording (PLAN.md U2 addendum: "a measurement-level systematic must exist somewhere among the direct local measurements") is the defensible version. |
| **Novelty** ("no prior paper combines them") | **CONFIRMED, narrowly; prior art missing** | I found no paper that jointly profiles non-ladder rulers with stellar clocks through a free-form A. The logic and the conclusion are prior art, though. Krishnan+21 (arXiv:2105.09790) and Sousa-Neto+26 (2610.27209) are not credited. Pantos & Perivolaropoulos 2026 already give a sound-horizon-free ladder-independent average of 69.37 ± 0.34. |

---

## 0. Reproduction

My independent code (`combine.py`) reproduces abs_scale_combined.py exactly:

| Set | H0 | 68% | χ²/inputs | T vs H0DN | T vs CMB-ΛCDM |
|---|---|---|---|---|---|
| no SN II, delay 0 | **69.08** | [67.95, 70.23] | 1.65/9 | **3.14σ** | 0.69σ |
| no SN II, delay 0.2 | 68.76 | [67.63, 69.91] | 2.46/9 | 3.36σ | 0.43σ |
| + SN II (sys = stat) | 69.97 | [68.92, 71.03] | 5.59/10 | 2.64σ | 1.51σ |
| rulers only | 69.66 | [68.30, 71.02] | 1.06/6 | 2.42σ | 0.99σ |

The project reports 3.38σ for the delay-0.2 case; I get 3.36σ. The difference is grid resolution. U1 Z values reproduce from code/u1_verdict.py.

**One reporting artefact.** The "clocks only: H0 = 62.79 (+7.04/−0.00)" line in abs_scale_combined.txt is the scan edge (λ = 0.92). A one-sided likelihood has no best fit. The correct output is an upper limit: H0 ≤ 69.8 (Δχ² = 1) or ≤ 71.2 (95%, one-sided). With the corrected A of §4.1 these become 70.2 and 71.6.

---

## 1. Input selection bias

### 1.1 Literature checks (arXiv abstracts and full text, fetched today)

- **TDCOSMO-2026** (2610.14881, companion 2610.14781) gives 71.1 (+2.4/−2.3), flat ΛCDM with an Ω_m prior from DES-Dovekie. With SLACS+SL2S, the companion abstract reports 3.0% precision but no central value; the rulers agent's 71.3 could not be checked against an abstract.
- **TDCOSMO-2025 v4** (2506.03023, Table 6) matches rulers.csv exactly:
  - lenses only: 73.7 (+4.7/−4.4);
  - with Pantheon+: 71.6 (+3.9/−3.3);
  - with SLACS + SL2S + Pantheon+: **74.3 (+3.1/−3.7)**;
  - with SLACS + SL2S + DESI: 74.8 (+3.5/−3.4).
  - Footnote 2 of v4: a coding error had assigned the B1608 κ_ext distribution to every lens. Fixing it moved the SLACS-combined H0 by **+2 km/s/Mpc**.
- **Masers, Stiskalek & Desmond 2026** (2609.17684): 71.6 ± 3.7, statistical only. The 1.5 systematic was added by the rulers agent.
- **Valcin+26, GC-IV** (2603.04872): 13.61 ± 0.25 (stat) ± 0.23 (sys). The paper itself uses 0.25 both as the intrinsic dispersion σ_old and as the "statistical" error on t_GC. The 0.23 is cited from V21 and is not broken down.
- **Banik+26** (2607.00764, v2): 13.80 (+0.20/−0.16) ± 0.4, from YY isochrones. v1 gave 13.73. The authors are proponents of the local-void (KBC) explanation; see §5.

### 1.2 One change at a time, against the baseline of 3.14σ

| Change (no SN II unless stated) | H0 | T vs H0DN |
|---|---|---|
| masers → Pesce+20, 73.9 ± 3.0 | 69.55 | 2.86 |
| masers → H0DN's own MCP value, 72.1 ± 2.7 | 69.39 | 3.01 |
| time delays → TDCOSMO-2026 alone, 71.1 | 69.12 | 2.92 |
| time delays → TDCOSMO-2026 + SLACS + SL2S, 71.3 | 69.28 | 2.86 |
| time delays → TDCOSMO-2025 v4 + SLACS + SL2S + PP, 74.3 | 69.28 | **2.65** |
| time delays → H0LiCOW XIII, 73.3 (mass-sheet degeneracy broken by assumption) | 70.41 | **2.20** |
| time delays → Refsdal 8-model weighting, 64.8 | 69.01 | 3.15 |
| time delays: TDCOSMO-2026 with +1.5 analysis-choice systematic | 68.93 | 3.16 |
| drop kilonova EPM (keep SARM) | 69.32 | 2.86 |
| CC → IMF + SPS + stellar library, 68.5 ± 6.1 (REVIEW_1's value) | 69.14 | 3.04 |
| MSTO → GC-III, 13.39 ± 0.25 | 69.62 | 2.97 |
| MSTO → GC-III with GC-I's 0.5 Gyr systematic | 69.64 | **2.62** |
| MSTO → M92 alone, Ying+23 13.80 ± 0.75 (20-parameter physics Monte Carlo) | 69.43 | 2.67 |
| MSTO → field, Tomasetti+25 13.6 ± 1.6 | 69.63 | **2.47** |
| MSTO A + B with systematics 0.5 / 0.8 | 69.52 | 2.70 |
| + SN II, systematic = statistical (rk-5) | 69.97 | 2.64 |
| + SN II, statistical only, 74.9 ± 1.9 (authors: systematic "comparable to or less than" statistical) | 70.64 | **2.23** |
| + SN II, H0DN refit 74.83 ± 1.85 | 70.68 | 2.21 |

### 1.3 Composite selections (`scenarios*.csv`)

| Selection | H0 | χ²/n | T vs H0DN | T vs CMB-ΛCDM |
|---|---|---|---|---|
| **CMB-friendly:** Watkins+26 masers 69.7; TDCOSMO-2026 + Refsdal 8-model; Alfradique sirens; kilonova; CC; no SN II; MSTO with 0.2 Gyr delay; DES-Y5 A | 68.37 ± 1.07 | 3.1/9 | **3.80** | 0.10 |
| rk-5 headline | 69.08 ± 1.14 | 1.65/9 | 3.14 | 0.69 |
| **Neutral-b:** H0DN's maser value; rk-5 time delays; kilonova as published; CC with stellar library; SN II systematic = statistical; rk-5 MSTO; A_eff | 70.34 ± 1.04 | 5.4/10 | **2.40** | 1.87 |
| Neutral-b without SN II | 69.57 ± 1.11 | 2.1/9 | 2.85 | 1.11 |
| **Neutral:** as Neutral-b, kilonova with a 250 km/s velocity term | 70.55 ± 1.07 | 4.8/11 | **2.19** | **2.00** |
| Neutral with MSTO systematics 0.5 / 0.8 | 71.08 ± 1.14 | 3.4/11 | 1.74 | 2.31 |
| **LF1:** Pesce masers; TDCOSMO-2025 v4; lensed SNe; no kilonova; CC with stellar library; asymmetric errors | 70.34 ± 1.35 | 6.2/13 | **2.00** | 1.49 |
| LF2: LF1 with MSTO systematics 0.5 / 0.8 | 71.25 ± 1.48 | 4.5/13 | 1.35 | 1.94 |
| LF3: LF2 + SN II statistical only | 72.58 ± 1.12 | 6.8/14 | **0.67** | **3.50** |
| LF6, moderate: TDCOSMO-2026 + SLACS + SL2S; SN II systematic = statistical | 71.02 ± 1.09 | 7.7/14 | 1.82 | 2.39 |
| LF4/LF5, aggressive, with H0LiCOW (not defensible, listed for completeness) | 72.2 / 73.0 | | 0.92 / 0.43 | 2.75 / 4.06 |

**Findings.**
1. **The defensible range is 0.7–3.8σ, and every selection fits acceptably** (χ²/n ≤ 0.6). The data cannot choose between these selections, so the choice is a systematic of the method. The rk-5 headline is in the upper third of the range. A neutral reading gives 2.2–2.9σ.
2. **"Agrees with CMB-ΛCDM" is selection-dependent too.** Ladder-friendly selections put the ladder-free H0 1.5–3.5σ above CMB-ΛCDM. The neutral selection sits midway: 2.2σ from H0DN and 2.0σ from CMB.
3. **Systematics were inflated asymmetrically:**
   - SN II, the one precise anchor-free input that agrees with the ladder, got systematic = statistical (variance ×2) and was dropped from the headline.
   - The kilonova EPM is a single object. The authors flag its blackbody photosphere as preliminary, and its peculiar-velocity error is dominant and shared with GW170817. It got no added systematic and stays in the headline.
   - TDCOSMO-2026 got no analysis-choice term, although the same collaboration's central value moved by about 3 between releases.
   - CC uses the IMF + SPS covariance (± 3.9), not REVIEW_1's stellar-library version (± 6.1).
   - Treating SN II and the kilonova alike gives 2.86σ (both excluded) or 2.35σ (SN II in, kilonova out).
4. **The time-delay class carries 57% of the ruler weight**, so its central value is the single most important choice. 71.1 versus 74.3 moves the tension by 0.5σ, and 73.3 (H0LiCOW) by 0.9σ.

---

## 2. Double counting and correlations

| Issue | Size | Effect on 3.14σ |
|---|---|---|
| Kilonova (AT2017gfo) and GW170817 share NGC 4993's peculiar velocity (3.0–3.4 km/s/Mpc in common) | GLS, rulers only: 69.66 → 69.62–69.64 | none (2.42 → 2.42–2.43) |
| MSTO A and B, systematics fully correlated | rk-5 uses stat-only weights (B 0.71); the full-covariance BLUE weights B at 0.20 | none (Z 2.52 vs 2.51). With systematics 0.5/0.8 the BLUE gives B a negative weight, so the rk-5 heuristic is acceptable. |
| CC as clock and ruler | CC is a *differential* SPS age, nearly independent of MSTO absolute ages. But CC H0 = H(z)/E(z) uses the same DESI + Pantheon+ E(z) that defines A (σ_E part = 0.74) | correlation positive and negligible (CC has 12% of ruler weight); dropping CC gives 2.99 |
| Lensed SNe vs TDCOSMO | no shared data; only the flat-ΛCDM / Ω_m-prior convention is shared | none |
| A shared by all clocks (code adds σ_A to each clock independently) | profiled as one nuisance | none (3.14) |
| **Masers on both sides (new in the U2 addendum)** | H0DN's orthogonal path O2 includes "Hubble-flow masers", the same MCP galaxies that SD26 re-analyses. At 72.1 ± 2.7 they could be up to about 40% of O2's weight | the claim "ladder-free vs O2: 2.07σ, sharing nothing" double-counts. Correlation is positive. Exact size needs H0DN's internal weights. |
| **Gaia parallax zero point** (not modelled) | feeds both the MW anchor (O1) and the GC distances behind the MSTO ages | Same sign: if parallaxes are overestimated, the ladder H0 *and* the MSTO ages both fall, so the tension shrinks from both sides. Probably small (three anchors; Baumgardt–Vasiliev distances average several methods), but it is a common mode across the two "independent" sides. |
| Flat-ΛCDM shape in lenses and dark sirens, used to test non-ΛCDM members | `a_nodes.py`: D_Δt·H0 for the free-form DESI + PP shape vs flat ΛCDM (Ω_m = 0.315) differs by −0.4% to −0.8% at (z_d, z_s) = (0.5, 2.0) and −0.1% to +0.3% at (0.3, 1.5). Ω_k = ±0.1 gives ±1.7%. TDCOSMO-2025's flat w0waCDM + DESI + PP gives 73.2, against 74.3 in ΛCDM (−1.5%). | Inside C_FLRW, the lens H0 shifts by ≤ 1%, against an error of 3.4%. Not a real loophole. Dark sirens (1.2% of weight) and SZ (0.3%) are irrelevant. |

**Conclusion.** No double-counting moves U2 by more than 0.1σ. The maser overlap with O2 matters for the newer O1/O2 addendum, not for the headline.

---

## 3. Statistics

| Treatment | H0 | T vs H0DN |
|---|---|---|
| rk-5: one-sided clock, max(z,0)², i.e. profiled over a formation lag ≥ 0 | 69.08 | 3.14 |
| clock marginalised over a flat lag prior (−2 ln Φ) | 68.43 | **3.61** |
| clock two-sided Gaussian (lag fixed at 0) | 69.54 | 2.98 |
| Barlow asymmetric errors on the rk-5 classes | 69.11 | 3.13 |
| time-delay class split into components, asymmetric errors | 69.35 | 2.97 |
| A as a single nuisance shared by the clocks | 69.09 | 3.14 |
| **Monte Carlo calibration** (null: H0 = 73.5, lag 0 as worst case, 20,000 mocks): P(T ≥ 3.14) = 0.0024 | | **3.04σ equivalent** |

Notes on each point:
- **max(z,0)²** is the profile likelihood over a lag ≥ 0. It is defensible and *more* conservative than the marginal likelihood.
- **Δχ² = 1 intervals.** The MSTO term is active at the minimum (pull 0.64). Its kink is at H0 = 67.75, just below the lower edge of 67.95, so the interval is essentially Gaussian.
- **The tension statistic** is a likelihood-ratio parameter-difference test, equivalent to the Gaussian difference. Its calibration is close to nominal: 3.14 → 3.04.
- **The point estimate is biased low.** Several noisy one-sided bounds only ever pull H0 down. The Monte Carlo bias of Ĥ0 is −0.56, −0.38 and −0.18 km/s/Mpc for true lags of 0, 0.2 and 0.5 Gyr. So "69.1" is biased low by about 0.2–0.6. The calibrated tension already includes this.
- **χ² = 1.65 for 9 inputs.** Against Monte Carlo with a common true H0, P(χ² ≤ 1.65) = 0.05 at lag 0 and 0.08 at lag 0.5. Rulers alone give 1.06 for 5 dof (p = 0.042). This is mildly low and consistent with curated "best per class" values plus inflated errors. It is not strong enough to justify shrinking the errors; doing so would *raise* the tension.

**Net.** With the rk-5 inputs, a proper treatment gives 3.0–3.1σ; the marginal clock likelihood would give 3.6σ. The statistics are not the weak point. The input selection (§1) and the clock systematics (§4.3) are.

---

## 4. Physics loopholes and the U1 pre-registration

### 4.1 New finding: t0 = A/H0DN uses the wrong H0 definition (+0.08 Gyr)

A is defined relative to the free-form **H(z = 0) node**. That node is extrapolated below the lowest SN redshift (0.023). The distance network quotes H0 as the **cosmographic intercept** (q0 = −0.55, j0 = 1) of the Hubble flow over 0.023 < z < 0.15.

I mapped the two onto each other through each fit's d_L(z) (`a_nodes.py`):

| Node set | χ² | A (H(0) node) | H_eff/H_node | **A_eff (ladder-equivalent)** | σ(A_eff) |
|---|---|---|---|---|---|
| rk default (11 nodes), z_min 0.023 | 1210.7 | 0.9537 | 1.0048 | **0.9584** | 0.0078 |
| rk default, z_min 0.05 | 923.7 | 0.9494 | 1.0100 | 0.9589 | 0.0082 |
| sparse (6 nodes) | 1212.7 | 0.9560 | 1.0027 | 0.9586 | 0.0076 |
| dense (17 nodes) | 1210.2 | 0.9592 (± 0.015) | 1.0001 | 0.9593 | 0.0085 |
| low-z dense (nodes 0, 0.03, 0.06, …) | 1208.8 | **0.9911 (± 0.028)** | 0.9676 | 0.9590 | 0.0077 |

- **A, as pre-registered, depends on the node set** (0.949–0.991), because H(0) is unconstrained below z = 0.023.
- **A_eff is node-independent** (0.9584–0.9593) and more precise.
- For the ladder's H0 = 73.5:
  - **t0 = 12.75 ± 0.18 Gyr (flat), ≈ 12.74 Gyr curved**, against the pre-registered 12.67 ± 0.20.
  - The pre-registered t0 is biased young by 0.07–0.08 Gyr, which is 0.15σ on every Z.
- For U2 this moves H0 to 69.21 and T to 3.07σ.

### 4.2 The tail closure f_x ≤ 0.10 is an assumption, not a consequence of C_FLRW

At H0 = 73.5 with E(2.4) = 3.60, f_x ≤ 0.10 requires a physical matter density at z = 2.4 of ω_m ≥ 0.161.

| Member type | ω_m | Implied f_x | Effect |
|---|---|---|---|
| CGK scaling world | 0.143 × 1.077² = 0.166 | ≈ 0.07 | bound holds |
| EDE-like members | ≈ 0.150–0.152 | ≈ 0.15 | A + 0.0057, t0 + 0.075 Gyr, ΔZ ≈ −0.2 |
| member with standard ω_m = 0.143 (w < 0 fluid at z ≈ 2.4) | 0.143 | ≈ 0.20 | A + 0.012, t0 + 0.16 Gyr, ΔZ ≈ −0.4 |

The large "negative energy" escape is correctly closed by the D_M(z*) argument. This moderate one is not closed, and it should be stated.

### 4.3 Other checks (fine)

- **Radiation** is neglected: ΔA ≈ −3 × 10⁻⁴ (≈ 4 Myr). Negligible, and the neglect is conservative.
- **Curvature** is included via k1_mc (Ω_k = 0.024 ± 0.077); A_curved − A_flat = −0.001.
- **DES-Y5 vs Pantheon+:** confirmed that Pantheon+ is the conservative choice. DES-Y5 raises the U2 tension to 3.39σ.
- **Formation delay 0** is the conservative choice.

### 4.4 The clock systematic is the decisive input, and the 0.23 Gyr budget is optimistic

- **Same group, smaller systematic.** Valcin GC-I (2007.06594) quoted 0.5 Gyr systematic. The 0.23 Gyr (V21) comes from a single isochrone family (DSED).
- **M92 alone spans 12.75–13.80 Gyr in modern analyses:**
  - VandenBerg+13: 12.75 ± 0.25 (fit only; distance and abundances add 1.5–2 Gyr);
  - GC-III: 13.07;
  - O'Malley+17: 13.1 ± 1.5, with [α/Fe] alone moving it 13.1 ↔ 13.9;
  - Ying+23: 13.80 ± 0.75.
- **Per-cluster errors look underestimated (my calculation).** The GC-III − VandenBerg+13 MSTO differences for the five common clusters (NGC 6397, M4, 47 Tuc, NGC 6752, M92) are 0.08, 1.74, 1.17, −1.56 and 0.32 Gyr. About a common offset of 0.48 this gives **χ² = 12.65 for 4 dof (p = 0.013)**, an error scale of about 1.8. Errors underestimated in the per-cluster inputs to a hierarchical mixture inflate the intrinsic width and push the mean of the *oldest* component upward.
- **The field-star systematic is thinner than its peers'.** Banik's 0.4 Gyr is "conservative", yet Tomasetti+25 quote 1.3 Gyr for the same kind of measurement. Xiang & Rix note that neglecting α-enhancement biases old ages by up to 2 Gyr, and that MIST and YY differ by 0.5 Gyr.

**U1 Z values** (from `u1_recheck.csv`):

| t0 definition | A+B (rk-5) quadrature / linear / delay 0.2 | GC-III q / lin | MSTO systematics 0.5/0.8, q / lin | M92 Ying+23 | Tomasetti |
|---|---|---|---|---|---|
| rk-5, 12.67 ± 0.20 | 2.52 / 2.04 / 2.99 | 2.24 / 1.86 | 1.42 / 1.23 | 1.45 | 0.56 |
| **A_eff, 12.76 ± 0.18** | **2.37 / 1.91 / 2.85** | 2.05 / 1.68 | 1.32 / 1.14 | 1.35 | 0.51 |
| A_eff with f_x ≤ 0.15 | 2.19 / 1.76 / 2.66 | 1.80 / 1.48 | 1.22 / 1.05 | 1.25 | 0.46 |
| DES-Y5 (H(0) node) | 3.02 / 2.44 / 3.50 | 2.91 / 2.41 | 1.69 / 1.46 | 1.71 | 0.68 |

### 4.5 Was the U1 pre-registration applied honestly?

- **Good practice:**
  - the A update (0.951 → 0.9526) is conservative;
  - the clocks were compiled after registration, and the disclosure lists the numbers already seen;
  - both readings of the consistency sub-test were recorded.
- **The verdict label depends on choices made after seeing the data:**
  1. **Quadrature vs linear.** The rule "Disfavoured: 2 ≤ Z < 4" does not say which. Added linearly, every single MSTO class is "allowed": A 1.80, A′ 1.86, B 1.90 (rk-5 t0), and 1.66–1.77 with A_eff. Only the combination reaches 2.04, and with A_eff it is 1.91 ("allowed").
  2. **Clock-consistency sub-test.**
     - NGC 6752 ([Fe/H] −1.48 to −1.55, on the metal-poor boundary) is "old" by its white-dwarf age, 13.1 ± 0.4. The same Valcin pipeline that produces class A dates its turnoff at 10.94 ± 0.66, a 2.7σ disagreement.
     - The narrow reading, under which NGC 6752 is "not an oldest object", was chosen after seeing that the strict reading gives "allowed".
     - The white-dwarf age itself depends on the opacity choice (10.7 with Blouin+20 opacities). The sub-test is therefore ill-posed, not clearly triggered.
  3. **Valcin's ±0.25.** The sensitivity is shown only in the direction that raises Z (to about 3.0, if 0.25 is a population width). The direction that lowers Z is not shown: the group's own earlier 0.5 Gyr systematic gives Z = 1.3–1.6.
- **Fair label:** "disfavoured at Z ≈ 2.2–2.4 with systematics in quadrature and the published budgets; 1.8–1.9 (allowed) with systematics added linearly; not decisive under any reading."

---

## 5. Interpretation

**What U2 actually tests.** Within FLRW every member has one H0, so ladder and ladder-free absolute measurements must agree whatever the new physics. U2 finds that they disagree at about 2–3σ (0.7–3.8σ across selections). The correct inference is the one in the project's own addendum: *some* direct local measurement family carries a systematic, or non-FLRW local physics is acting.

The jump to "the *distance network* is the biased side" rests on two arguments, and both are symmetric:
1. **"Many independent ladder-free classes would all have to be low."** H0DN is equally robust to dropping any one element: 72.5–74.8 across variants, and its two orthogonal paths agree.
2. **"Agreement with CMB-ΛCDM."** It is 0.7σ in the headline, but 2.0σ under the neutral selection.

Non-FLRW options fall into "world (i)" by construction even though they are new physics: a local void (Banik's group, the authors of class B), and screened forces or a G transition in calibrator environments. So "systematic vs new physics" is not the dichotomy the data test. The test is "true cosmic H0 = 73.5 vs ≈ 69–71".

**Strongest ladder-camp argument.**
- H0DN has three geometric anchors and four primary indicators. It is robust to dropping any of them (no Cepheids 72.51 ± 1.30; no SNe Ia 73.43 ± 1.80; no NGC 4258 73.08 ± 0.92). A 6–7% common-mode error has not been found despite JWST rechecks.
- On the other side, U2's precision rests on one lens analysis and one or two stellar-age analyses:
  - TDCOSMO has 57% of the ruler weight, and its SLACS-combined central value moved 74.3 → 71.3 between consecutive releases, after a κ_ext bug worth +2.
  - The MSTO systematic of 0.23 Gyr is half the same group's 2020 budget. M92 alone spans 12.75–13.80 Gyr in modern work, and VandenBerg+13's M92 is fully consistent with t0 = 12.76.
- The only anchor-free Hubble-flow method with < 3% statistical error, SN II tailored EPM, gives 74.9. It was down-weighted and left out of the headline, while a single-object, preliminary kilonova distance was kept.
- With defensible ladder-friendly choices the tension falls to 0.7–2.0σ, and the ladder-free scale then disagrees with CMB-ΛCDM instead (1.5–3.5σ).

**Strongest CMB-camp argument.**
- The ages are cosmology-free inside FLRW. With the measured shape, any H0 = 73.5 universe is ≤ 12.76 Gyr old (12.9 at most with exotic f_x). Three independent stellar techniques put the oldest objects at 13.4–13.8: GC turnoffs, field subgiants, and the NGC 6397 white dwarfs at 12.9 ± 0.5 (consistent).
- Every ladder-free H0 class except SN II sits at 67–72, including cosmology-free z < 0.04 methods (masers, kilonova).
- BBN + BAO (5.0σ from H0DN) and the CMB agree with them. Within the ladder itself, JWST CCHP (≈ 70) shows that analysis choices move H0 by 3 units.
- The neutral U2 still sits 2.2–2.9σ below H0DN, and the DES-Y5 shape (A 2σ lower) would raise every number.

**Assessment.** "At ~3σ" is the top of the range. "Favours a distance-network systematic over any FLRW new physics" is overstated. "Disfavours FLRW new physics *as the sole explanation*, at 2–3σ, conditional on the ladder-free inputs" is justified.

The U2 corollary (r_d = 143.9 ± 2.8, "mild EDE lands where the ladder-free data put H0") inherits the same selection range: r_d = 147.09 × 67.56/H0 spans 145.3 (CMB-friendly) to 139.5 (LF2). The "coincidence" with EDE at 144.4 is therefore not diagnostic.

---

## 6. Novelty (arXiv 2019–2026, searched today: web search plus arXiv API queries)

**No paper found that jointly profiles anchor-independent rulers with stellar clocks through a free-form H0·t0.** That narrow claim stands.

**Prior art, and prior conclusions, not credited:**
- **Krishnan, Colgáin, Sheikh-Jabbari & Yang 2021** (arXiv:2105.09790): a model-independent age constraint plus the low-z (z ≲ 2.5) expansion leaves no FLRW member at H0 ≈ 73. This is the U1 logic. They read it the *opposite* way, as evidence for an FLRW breakdown.
- **Sousa-Neto, Landau & Alcaniz 2026** (2610.27209): age floors of 13.6–13.85 Gyr imposed on DESI DR2 + CMB + Pantheon+ fits.
- **arXiv:2510.26355:** a model-independent "cosmic-age-improved inverse distance ladder" with strong lensing + CC + DESI DR2.
- **Pantos & Perivolaropoulos 2026** (2601.00650): 58 sound-horizon-free, ladder-independent H0 values average 69.37 ± 0.34 (the "pure local" class gives 71.03 ± 0.69). The U2 central value is therefore not new information. Its value lies in the explicit, model-agnostic clock arm.
- **Already credited by rk-5:** Jimenez+19, Bernal+21 (cosmic triangles), Vagnozzi+22, Cimatti & Moresco 23, Tomasetti+25, Banik+26, Cooray & Melchiorri 26, and the model-independent siren + lens papers (2606.03634; 2612.15168).

---

## 7. Requested corrections

1. Use the ladder-equivalent A_eff = 0.959 ± 0.009 (σ inflated by about 10% per REVIEW_1's MC/Laplace ratio). Then t0(H0DN) = 12.75 ± 0.19 Gyr and Z(A+B) = 2.37 in quadrature, 1.91 linear. Report the f_x assumption as such: ω_m(2.4) ≥ 0.161 at H0 = 73.5.
2. Report U1 with both systematics conventions in the verdict line. State that the sub-test reading and the quadrature convention were chosen after seeing the data.
3. Quote U2 as a range across selections: neutral 2.2–2.9σ (headline 3.1σ; ladder-friendly floor about 0.7–2.0σ). Apply the same added-systematic rule to SN II and the kilonova, and use REVIEW_1's stellar-library CC covariance. Replace the "clocks only" scan-edge line with the upper limit (H0 ≤ 71.2, 95%).
4. Rephrase the interpretation as "≥ 1 direct local measurement family is biased, or non-FLRW local physics acts". Drop "favours a distance-network systematic" unless a mechanism is identified.
5. In the O1/O2 addendum, remove the MCP masers from O2 before comparing with a ruler set that contains SD26's re-analysis of the same galaxies.
6. Credit Krishnan+21, Sousa-Neto+26 and arXiv:2510.26355. Note that Banik+26's own reading of their ages favours a local void, which is a non-FLRW member of "world (i)".

---

## Summary

- **U1 (WEAKENED).** t0 should be 12.75 ± 0.18 Gyr, not 12.67, because A was normalised to an extrapolated H(z = 0) node rather than the ladder's cosmographic H0 (+0.5%). The MSTO Z becomes 2.4 in quadrature and 1.9 added linearly. "Not decisive" is robust. "Disfavoured" depends on the systematics convention and on an optimistic 0.23 Gyr isochrone systematic.
- **U2 numbers (WEAKENED).** They reproduce exactly and the statistics are sound (Monte Carlo-calibrated 3.0σ; a marginal clock likelihood would give 3.6σ). Input choices dominate: 0.7–3.8σ across defensible selections, 2.2–2.9σ for a neutral one. The time-delay class and the MSTO systematic are the levers.
- **U2 interpretation (WEAKENED, overstated).** A 2–3σ disagreement between two families of direct measurements; no FLRW model fixes it. It does not identify the ladder as the biased side.
- **Novelty (CONFIRMED, narrowly).** The specific combination appears new. The argument and the conclusion have prior art that is not credited.
