# rk-5 results: checkpoint 2 (2026-12-15)

## Score against the goal

**Checkpoint 2 (2026-12-15, night): (a), (b) and (c) are all still unmet.** Each statement below is labelled with its strength.

- **(b), no.**
  - EDE, the best-studied single model, fails the pre-registered B-criterion once SPT-3G is included (Q_DMAP = 2.71σ; §5g).
  - Every other class in SOLUTION_SPACE.md is killed or limited.
  - The only model that fits the five named datasets in principle is the CGK scaling world (prior art). It predicts t0 = 12.67 Gyr and a true H0 of 73.5, and both are disfavoured at about 2.4–3σ (§5h).
- **(c), not decisive.**
  - U1, the universal clock test (corrected per REVIEW_U2): t0(H0DN) = 12.76 ± 0.19 Gyr. The oldest-star MSTO clocks sit Z = 2.4 above it with systematics in quadrature and 1.9 with systematics added linearly. That is not decisive under any reading.
  - U2 (post hoc) combines the clocks with every anchor-independent ruler. It gives H0 ≈ 69.3–70.3 for *any* FLRW model, 2.3–3.0σ from the distance network for neutral input choices. The full defensible range is 0.7–3.8σ, and the time-delay input is the main lever.
- **(a), not identified.** The data say that at least one family of direct local measurements is biased, or that non-FLRW local physics acts. They do not say which side, so (a) is unmet. Directive 1 closed further audit of the SH0ES ladder.

**Adversarial review:** results/review_u2/REVIEW.md. It reproduced all numbers; its corrections are applied (PLAN.md, "REVIEW_U2").

**Challenger 2:** results/challenger2/CHALLENGE.md; summary in PLAN.md, "Challenger 2".
- **Why nothing decides now.** By scale symmetry, only absolute standards can separate the two worlds: c×Δt rulers, microphysical clocks, and early-universe densities. The ladder-free value sits midway between the worlds, so even a perfect measurement of it would reject either one at only about 3.5σ.
- **No hidden common mode** in the local measurements reaches the 5–6% needed.
- **Same-galaxy test.** In galaxies that have both a c×t distance and a ladder distance, the c×t classes disagree with each other: SN II EPM gives 0.92 ± 0.04, the other methods 1.10 ± 0.07.
- **What decides, and when.** The decisive data are LSST lensed SNe Ia, about 2029–2030. The cheapest step now is spectral-modelling distances for SNe II in at least 6 ladder hosts.
- **Score.** (a), (b) and (c) are unmet with public data as of December 2026.

**Headline figure:** figures/absolute_scale_triangle.png.

### Checkpoint 1 summary (kept)

Five pre-registered kill tests were run on real public data, and every gap in the map that a quick test could reach was closed. Together they reduced the solution space to two single-cause routes, and both fail the brief's own 2σ standard.

## 1. The fact everything is tested against

Inverse distance ladder (rk-4 C9; DESI DR2 BAO + Pantheon+, free-form flat-FLRW H(z), r_d = 147.09 Mpc):
- M_B(geometry) = −19.425 ± 0.015;
- M_B(calibrators, SH0ES R22) = −19.253 ± 0.029;
- ΔM_B = 0.172 ± 0.033 (5.2σ).

Equivalently, the ladder needs r_d = 135.9 ± 2.0 Mpc.

## 2. What the kill tests removed

| Route that could remove ΔM_B | Test | Result |
|---|---|---|
| Changes to the expansion history, or Hubble-flow SN systematics, at z > 0.023 that leave the calibrators unchanged (local void, late ΔH(z), low-z Hubble-flow offset) | K2: M_B from SNe at z > z_min only, z_min = 0.023 to 0.40 | ΔM_B = 0.172–0.181, **≥ 5.2σ at every z_min**. The joint GLS with the full covariance (REVIEW_1) gives 0.180 ± 0.034. Killed. *Scope, corrected after REVIEW_1:* a void is killed by construction, since it moves neither side. K2 does **not** test physics that changes luminosities inside the calibrator volume (class L5); T1 tests that. |
| SN population difference via host mass | K3: Hubble flow matched to the calibrator mass range; mass split | 0.154 ± 0.034 (4.6σ); split 0.033 mag. Matching the full mass distribution (REVIEW_1) gives 0.178 ± 0.034. Killed. *Caveat:* m_b_corr already contains the mass step and the BS21 corrections, so the flat Hubble-flow M across mass bins is partly built in. |
| Photometric zero-point offset between legacy and modern surveys (Nájera+ 2026) | G6: calibrators against Hubble flow **within** each photometric system | **Corrected (code/g6_gls.py, joint GLS with the full covariance):** combined within-system Δ = 0.199 ± 0.050 (4.0σ), per-system 0.15–0.30, homogeneity χ² = 3.9/6. Killed. The first version weighted calibrators by peculiar-velocity-dominated errors and had no power (REVIEW_1). SOUSA Hubble-flow M is about −19.61, a ≈ 2σ outlier, so "legacy and modern agree to 0.03" is withdrawn. |
| Residual standardisation error (colour/dust, stretch, mass step) | G7: covariate shift | **Weakened (REVIEW_1).** The regression is nearly circular, because α, β, γ and the bias corrections were fitted on these same SNe. The defensible statement is a lever-arm bound: calibrator and Hubble-flow mean c and x1 differ by ≤ 0.11, so 0.17 mag would need δβ ≈ 10. The binned arm was underpowered (a design flaw, recorded). |
| Progenitor-age / local-sSFR mismatch | G7b (**post hoc**, two-mode stretch model) | **Original withdrawn (REVIEW_1). Corrected in code/g7b_agemix.py:** mixture likelihood with the Nicolas+21 Table 2 fiducial parameters, 2000 Monte Carlo draws. Young fraction: calibrators 0.68 (0.51–0.82); Hubble flow at z > 0.295, which is where BAO fixes M_IDL, 0.77. **The term relevant to ΔM_B is −0.013 ± 0.031 mag (0.163 step), i.e. no help.** It is +0.051 ± 0.032 only against Pantheon+ Hubble-flow SNe at z < 0.15, which set neither M_IDL nor the SH0ES intercept; against the SH0ES Hubble-flow sample it is +0.004 ± 0.030. REVIEW_1's "≈ 0.06 mag" therefore does not carry over to the inverse-ladder comparison. |

**Not ours (cited).** The following routes are already excluded in the literature, as listed in SOLUTION_SPACE.md §2:
- **ΔN_eff, SIDR, WZDR, varying m_e, modified recombination, ΛsCDM, iDM-DE, free reionization:** each ≥ 4σ in H0
  World Cup II (arXiv:2607.13283).
- **CMB-side and BAO-side systematics:** Planck, ACT and SPT agree; DESI agrees with SDSS.
- **CDDR violation:** wrong sign (§4 of the map).

## 3. What survives, and how badly

1. **Early-time physics that shrinks r_d to ≈ 136 Mpc** (EDE family; the scaling symmetry).
   - Best published joint fit: EDE at Q_DMAP = 2.51σ (World Cup II; not yet reproduced here).
   - Independently, every member of this class predicts t_U = A/H0 with A ≤ 0.955 ± 0.009 (K1, model-independent). At
     the ladder H0 that is 12.65–12.78 Gyr, 2.3–3.4σ below the oldest stars (2.27–2.44σ for the conservative pair GC-III
     and SH0ES R22).
   - Both numbers exceed the brief's 2σ bar, but neither is decisive. Allowing a 30% non-diluting component at
     z = 2.4 brings the age arm down to 1.2–2.0σ.
2. **An "invisible" calibrator-specific offset of 0.17 mag.** After K2, K3, G6 and G7 it would have to be uncorrelated
   with redshift, host mass, colour, stretch and photometric system. H0DN (arXiv:2510.23823) reports that replacing SNe Ia with galaxy-based
   indicators changes H0 by < 0.1 km/s/Mpc, at twice the uncertainty. So it cannot be SN-Ia-specific. It would have to sit in the primary distance scale, which
   rk-4 found consistent across three geometric anchors (DR4 zp −1.4 ± 6.4 µas) and three stellar indicators.

3. **A time-like transition in SN luminosity (L5)** inside the calibrator volume. K2 cannot see it (REVIEW_1). T1 allows it only at D_t ≈ 50–60 Mpc, disfavoured there at 2–2.6σ (§5c).

**Consequence (reworded after REVIEW_1).** Each surviving single-cause class is *disfavoured at about 2–3σ*, not excluded:
- early-time physics: by the ages (about 2.0–3.0σ) and by the CMB (EDE Q_DMAP about 3.1σ with SPT-3G D1, §6);
- a calibrator-specific offset: by the anchor and indicator consistency, not statistically;
- L5: at 2–2.6σ.

The SN age-mix term does not help: −0.01 ± 0.03 mag against the SNe that fix M_IDL (G7b corrected). The cheapest world is still two-cause: modest early-time physics giving H0 ≈ 70–71, plus a ≈ 0.05–0.09 mag offset on the ladder side, of the size of the CCHP−SH0ES difference. This is an inference, not a demonstration.

## 4. Next angle (directive 5: a different method, not more of the same)

Make route 1's exclusion rigorous with real likelihoods. The plan:
1. Run CAMB EarlyQuintessence (axion-like EDE) with Planck 2018 lite + ACT DR6 lite + SPT-3G D1 (where obtainable) +
   DESI DR2 + Pantheon+ + the ladder.
2. Add the K1 age likelihood.
3. Report the global fit and Q_DMAP, with and without ages.

Pre-registration:
- **Success for (c)** ("no single cause"): EDE + ages gives Q_DMAP ≥ 3σ, or the ages arm alone exceeds 2σ at the EDE
  best fit with the ladder.
- **Kill** (EDE survives as a (b) candidate): Q_DMAP < 2σ including ages, and no dataset above 2σ.

## 5. New diagnostics after checkpoint 1 (2026-12-15, afternoon)

**5a. The scale triangle.** The paper on prior art is Bernal, Verde, Jimenez et al. 2021, "cosmic triangles", arXiv:2102.05066. This is an update, not a new idea.

Late-time data fix two dimensionless ratios:
- r_d·h = X ≈ 100.8 Mpc (BAO);
- H0·t0 = A ≈ 0.951 ± 0.010 (BAO + SN shape, ρ ≥ 0 beyond z = 2.4).

So r_d/t0 = X/(9.778 A) ≈ 10.84 Mpc/Gyr, whatever H0 or r_d is. There are three absolute scales and two closure relations, so each pair of scales can be tested:

| Pair | What it tests | Result |
|---|---|---|
| CMB r_d (147.1) and GC-III ages (t_U = 13.57 ± 0.27) | r_d(ages) = 147.1 ± 3.4 Mpc | **agree to 0.0σ** |
| Ladder H0 and CMB r_d | ΔM_B | 5.2σ |
| Ladder H0 and ages | A = 1.013 vs 0.951 | 2.3–3.2σ |

The two scales built on physics other than the ladder agree with each other, and the local distance scale is the odd one out. An early-time solution has to accept that the stellar clock is biased by the same ~7% as the sound horizon. That costs 2.3–3.2σ (K1; REVIEW_1 says about 2.0–3.0σ once Monte Carlo errors and free curvature are included).

**5b. Uniform shift** (code/shift_shape.py). Calibrator M (per SN, N = 43) and Hubble-flow M (0.023 < z < 0.15, N = 496) have the same shape:
- scatter: MAD 0.120 vs 0.125;
- KS test after subtracting medians: p = 0.88;
- median shift: 0.130 mag;
- no trend of calibrator M with host distance from 7 to 80 Mpc: +0.022 ± 0.021 mag/mag.

The offset is a pure shift of the whole population, not a tail of odd objects or a selection cut. It behaves like a scale or zero-point effect (the distance scale, r_d, or a uniform calibrator–Hubble-flow luminosity difference).

**5c. T1: time-like luminosity transition** (pre-registered in PLAN.md; code/t1_transition.py). **Inconclusive, not killed.**
- Allowed window: D_t ≈ 50–60 Mpc only.
- Δχ² relative to a method offset: 6.8 with nominal peculiar-velocity errors, 3.7 with doubled errors.
- Non-calibrator SNe nearer than D_t show no step: 0.04 ± 0.03, against the 0.172 needed.
- Credit: the location matches the ~50 Mpc transition of Perivolaropoulos & Skara (arXiv:2208.11169).

**5d. Literature found since checkpoint 1** (checked on arXiv):
- **Pantos & Perivolaropoulos, arXiv:2601.00650.** A meta-analysis of 88 sound-horizon-free measurements gives H0 = 69.37 ± 0.34. They frame the tension as the ladder against all other methods; this is prior art for any "break-point localisation".
- **Poulin, Smith, Calderón & Simon, PRD 113, 063519 (arXiv:2505.08051).**
  - Without SH0ES, the EDE profile likelihood gives f_EDE = 0.09 ± 0.03 and H0 = 71.0 ± 1.1, with about 2σ residual tension with SH0ES.
  - Data: Planck ℓ < 1000 + ACT DR6 + lensing + Pantheon+ + DESI DR2. No SPT, no ages.
- **Wang & Piao, arXiv:2511.16606.** EDE + w0wa with Planck+ACT+SPT+DESI+Pantheon+SH0ES.
- **Toda & Seto, arXiv:2508.09025.** Bayesian f_EDE < 0.014 with ACT DR6 + DESI DR2; the prior-volume effects matter.
- **Ladder-free geometric H0.**
  - SN II tailored EPM: 74.9 ± 1.9 (stat), arXiv:2411.04968.
  - TDCOSMO 2025: 71.6 +3.9/−3.3, arXiv:2506.03023.

**5e. REVIEW_1 fixes in numbers** (helper scripts; outputs in results/):
- **K1 Monte Carlo** (code/k1_mc.py, 500 mocks):
  - Laplace errors are accurate: σ_A = 0.0094 from the mocks vs 0.0095 Laplace. REVIEW_1's 16% underestimate does not reproduce; it came from 60 mocks.
  - With Ω_k free, σ_A = 0.0107.
  - Ages-only significance against the ladder: **1.98–3.04σ** over GC-III/GC-IV × R22/H0DN × formation-delay shift 0/−0.1 Gyr.
  - The conservative pair, GC-III vs R22, gives 2.27–2.32σ.
  - Class assumption restated: the K1 bound excludes dark-sector energy exchange at z > 2.4.
- **Cosmic chronometers** (code/cc_model_cov.py): with the systematic covariance built from the model, H0_CC = 68.2 ± 3.9, or 68.5 ± 6.1 with the stellar-library term. That replaces 66.8 ± 4.0 and 64.7 ± 6.0. CC adds ≤ 0.07σ to K1.
- **Prior art** for the age argument: Jimenez et al. 2019 (arXiv:1902.07081); Valcin et al. 2021 (arXiv:2102.04486); Bernal et al. 2021 (arXiv:2102.05066); Vagnozzi et al. 2022 (arXiv:2105.10421).

**5f. Independent challenger (PATHWAYS_CHALLENGE.md) and the tail closure.**
- **Localisation verdict.** No public-data test runnable in a few hours localises the 0.17 mag.
  - Rulers calibrated in ladder units only return r_d in ladder units.
  - Equality-scale and CMB-lensing H0 are invariant under the Cyr-Racine–Ge–Knox scaling, so they cannot break the early-time scaling branch.
  - Only stellar clocks and c×t rulers (masers, SN II EPM, time delays) can break it, and they disagree. Clocks give 68.5 ± 1.5; rulers give 71.5–73.2. The split is 1.3–2.4σ, driven by SN II EPM.
- **Most valuable missing measurement.** Tailored-EPM distances to ≥ 6 Cepheid or TRGB hosts at ≤ 4% each. An anchor-free EPM/ladder ratio of 1.00 ± 0.025 would exclude a "local scale 8% short" at ≥ 3σ. It needs the TARDIS SN II emulator, whose public availability is unverified, and days of modelling.
- **Tail closure** (code/tail_closure.py; results/tail_closure_*.txt). Θ = [D_M(z*) − D_M(2.33)]/r_d, from θ* + DESI at z = 2.33: Θ_obs = 55.30–55.36 ± ~0.6.
  - **Non-diluting fraction at z = 2.33:** f_x < 0.140–0.152 at 3σ, and f_x < 0.114–0.123 at 2σ. This holds whether r_*/r_d is taken from Planck ΛCDM, our ΛCDM fit or our EDE + ladder fit (0.9816–0.9823). It holds with a 0.3–0.5% systematic on r_*/r_d.
  - **Energy exchange:** ε = 0.1 is excluded at about 4σ (Θ = 58.4).
  - **Consequence for K1:** the "f_x = 0.3 → 1.2–2.0σ" escape is closed. K1 stands at ≈ 2.0–2.3σ (GC-III vs R22) to 3.0σ (GC-IV vs H0DN). It is robust, not decisive.
  - **Against the challenger's own success rule** ("3σ bound below 0.15 in every variant"): marginal. One variant gives 0.152.
- **The target depends on the late-time model.** ΔM_B = 0.172 (free-form H(z)) splits into:
  - 0.133, calibrators vs Hubble flow, in ΛCDM geometry;
  - +0.013, low-z vs high-z SNe;
  - +0.026, the free form following individual DESI points.

  In ΛCDM geometry the ladder needs r_d = 137.5–138.2 Mpc, not 135.9. Exclusions are quoted at both ends.
- **Perivolaropoulos & Stamou 2026 (arXiv:2604.12587)** find a ≈ 0.19 mag step at 20 Mpc *within* the ladder fit. It **raises** H0 by about 2%, from 73.4 to 74.8, so it is not a tension-resolving L5 step. T1's rejection of a tension-resolving step at 20 Mpc (Δχ² ≈ 31) does not conflict with it.


### 5g. EDE (n = 3) against the pre-registered B-criterion, and where goal (b) now stands (2026-12-15, evening)

**EDE (real likelihoods; reproduces World Cup II's 2.5σ class).** SPA-cut + SPT-3G D1 + DESI DR2 + Pantheon+, with M_B profiled.
- Best fit without the ladder: χ² = 1966.69 (f = 0.057).
- Lowest χ² with the ladder: 1974.03, at f = 0.12 (profile), H0 = 71.90, M_B = −19.303 (ladder pull 1.85σ).
- **Q_DMAP = 2.71σ: fails (b).** BAO, SN shape and BBN ω_b pass. With ages added, Q ≈ 3.1σ.
- Without SPT-3G, the same profile point gives Q ≈ 2.05σ (fit still converging). This matches Poulin et al. 2025 (~2σ; arXiv:2505.08051).
- SPT-3G is what moves EDE from ~2σ to 2.7σ, consistent with arXiv:2507.23355.

**The only known candidate that meets (b) on the five named datasets is prior art: the CGK scaling symmetry** as realised by Cooray & Melchiorri (arXiv:2611.38373, Nov 2026), with a mirror dark sector and shifts in α and m_e.
- Dimensionless observables are invariant, so in the exact limit Q_DMAP ≈ 0 by construction, SPT included.
- BBN needs α about 2.4% lower if the mirror sector is present then.
- Its falsifiable prediction is a younger Universe. Any FLRW model that reaches the distance-network H0 has t0 = A/H0 = **12.67 ± 0.20 Gyr** (A from rk-5 K1, H0DN 73.50 ± 0.81). That is 2.4σ below the oldest globular clusters (13.61 ± 0.34) and the oldest field stars (13.80 ± 0.45; arXiv:2607.00764), and 2.8–2.9σ with a 0.2 Gyr formation delay.
- **Whether the Hubble tension is solved therefore reduces to one question: are the absolute stellar clocks right to about 7%?**
- U1 (PLAN.md) is pre-registered to answer it with every physically distinct clock class, and to check whether the classes agree with one another.
- T2, the ZTF test of the 55 Mpc transition, could not be run: DR2 has no standardisable SNe below z = 0.015 (PLAN.md).

### 5h. The universal clock test (U1) and the ladder-free absolute scale (U2) (2026-12-15, night)

**U1, pre-registered (PLAN.md).**
- Every FLRW model that keeps the DESI DR2 + Pantheon+ expansion shape and reproduces the distance network (H0DN 73.50 ± 0.81) has t0 = A/H0 = **12.67 ± 0.20 Gyr**, whatever its early-universe physics.
- Clocks agent compilation: results/clocks/, 98 rows, all checked against arXiv.
  - **Turnoff ages:** oldest GCs 13.61 ± 0.34; field stars 13.80 ± 0.43. These sit Z = 2.4σ above that age (2.9σ with a 0.2 Gyr formation delay).
  - **Other methods:** white-dwarf cooling (12.93 ± 0.54), eclipsing binaries, asteroseismology and U/Th dating all agree with 12.67 within 1σ.
  - **Same-cluster check:** modern white-dwarf and turnoff ages of the oldest clusters agree, so the clocks are not obviously systematics-limited.
- **Verdict by the pre-registered rules: disfavoured (2 ≤ Z < 4), not decisive. Goal (c) is not reached.**
- **DES-Y5 sensitivity:** with DES-Y5 SNe instead of Pantheon+, A = 0.934 ± 0.010, t0 = 12.42 Gyr, and Z rises to 2.9–3.1. The pre-registered Pantheon+ value is the conservative choice.
- **Tail escape route:** extra time above z = 2.4 would need a negative energy density of about −0.6 ρ_m, which moves the CMB distance by 11–21%. That route is closed.

**U2, post hoc (not pre-registered).**
- **Inputs:** the clocks plus every anchor-independent ruler the rulers agent compiled (results/rulers/, 41 rows):
  - masers, 71.6 ± 4.0;
  - strong-lensing time delays, 70.2 ± 1.8;
  - GW sirens;
  - SZ + X-ray;
  - SARM + kilonova EPM;
  - cosmic chronometers.
- **Combination:** a profile over a free H0, with t0 = A/H0, valid for any FLRW model.
- **Result: H0 = 69.1 ± 1.1**, with χ² = 1.65 for 9 inputs.
  - Tension with the distance network: **3.1σ**.
  - Tension with the CMB-ΛCDM fit: 0.7σ.
- **With SN II tailored EPM** (74.9 ± 2.7, systematic set equal to statistical): H0 = 70.0 ± 1.1, 2.6σ from the distance network.
- **Leave-one-out:** the tension never falls below 2.4σ, or 1.9σ with SN II.

**What this means for the goal.**
- Every new-physics explanation inside FLRW works by making the *true* H0 equal 73.5. The ladder-independent absolute data, rulers and clocks together, place it at 69–70. They disfavour every such explanation at 2.6–3.4σ, whatever its mechanism: EDE, scaling or mirror worlds, varying constants, late dark energy.
- The same data agree with CMB-ΛCDM and with one another.
- **Corrected after REVIEW_U2:** the data show a 2–3σ disagreement between two families of direct local measurements that no FLRW model can remove. They do **not** show which side is biased. U1 becomes t0 = 12.76 ± 0.19 Gyr (ladder-equivalent A_eff = 0.959 ± 0.009), with Z = 2.4 in quadrature and 1.9 added linearly. U2 is 2.3–3.0σ for neutral input choices and 0.7–3.8σ across all defensible ones. Prior art: Krishnan+21, Sousa-Neto+26, arXiv:2510.26355, and Pantos & Perivolaropoulos 2026 (ladder-independent average 69.37 ± 0.34).
- The main counter-evidence is SN II tailored EPM, whose systematic budget is unquantified. In the three galaxies where it shares a host with the ladder, its distances are shorter than TRGB distances (0.85 ± 0.03) but match Cepheid distances (0.97 ± 0.06).

**Prior art credited:**
- clock bounds on H0: Jimenez+19, Bernal+21, Boylan-Kolchin & Weisz 21, Vagnozzi+22, Cimatti & Moresco 23 (arXiv:2302.07899), Tomasetti+26, Banik+26 (2607.00764);
- the scaling-world age problem: Cooray & Melchiorri 26 (2611.38373);
- model-independent sirens + lenses: Xiong+ (2606.03634), Qi & Zhang (2612.15168).

What this project adds is two things: a single, shape-free A valid for every FLRW model, and the joint ruler + clock profile. I found no prior paper that combines them.

### 5i. T3: SBF-distance kill test of the SN-only transition L5t (2026-12-16; pre-registered in PLAN.md, commit 7d6bc7d)

**Verdict, as pre-registered: INCONCLUSIVE. L5t is neither killed nor revived.**

- **Data:**
  - 26 Pantheon+ SNe Ia (35 survey rows) in 23 early-type hosts that have IR SBF distances. Jensen+21 supplies the SBF distances; Garnavich+23 supplies the SN list and the Fornax values.
  - D_SBF spans 18–95 Mpc, with 16 hosts nearer than 55 Mpc and 7 farther.
  - The SBF zero point is a free nuisance, so only the step within SBF hosts counts.
- **Joint fit (T1 calibrators + z-based non-calibrators + SBF rows):** min Δχ²(B−A) = **5.53** at D_t = 55 Mpc with nominal PV, and **1.27** with doubled PV. T1 alone gave 6.8 and 3.7, so adding the SBF hosts does not sharpen the test.
- **SBF hosts alone:** the step at 55 Mpc is **0.082 ± 0.090**. It lies 0.9σ from zero and 0.4σ from the T1 model-B step (0.118 ± 0.024), so it cannot tell them apart.
  - The pre-registered covariance is conservative: the SBF-only χ² is 16.4 for 34 dof, because the released Pantheon+ covariance carries a PV-like term on some z < 0.01 rows.
- **Sensitivities (not used for the verdict):**
  - Diagonal-plus-blocks covariance: 9.6 (nominal PV) and 6.0 (doubled PV); SBF step 0.02 ± 0.06.
  - Fornax ACS values: 6.9 and 3.0.
  - NGC 1316 removed: 5.2 and 0.8.
  - D ≤ 80 Mpc: 5.6 and 1.4.
  - None of these meets the kill rule at both PV scales.
- **By-product (not pre-registered):** the SBF-calibrated SNe give M_B = −19.19 ± 0.05, while the Cepheid calibrators give −19.25. The difference is s − δ = 0.058 ± 0.05, so the IR-SBF zero point and the Cepheid scale agree to within about 1σ. This is consistent with Garnavich+23.
- **What it means:**
  - L5t has now had three tests: T1 inconclusive, T2 not run because it failed its power gate, and T3 inconclusive.
  - Per directive 5 I am parking it. The decisive data would be roughly 3× more SN-host SBF distances inside 100 Mpc (JWST/NIRCam SBF), or ZTF DR2.5+ volume-limited samples.
  - Even if L5t were confirmed, it would make the ladder side biased (world i). That is still only an (a)-type candidate, and it would need a physical mechanism.
- Code: code/t3_sbf.py. Outputs: results/t3_sbf*.csv and results/t3_sbf.json.

## Reproduce

```
python rk-5/code/age_factor.py      # A = H0 t0 with the tail bound
python rk-5/code/age_squeeze.py     # K1 (+ cosmic chronometers)
python rk-5/code/kill_tests.py      # K2, K3
python rk-5/code/survey_offsets.py  # G6
python rk-5/code/g7_covariates.py   # G7
```

Data:
- DESI DR2 BAO and Pantheon+, in rk-4/data;
- CC from gitlab.com/mmoresco/CCcovariance, in rk-5/data/cc.

Outputs are in rk-5/results/.
