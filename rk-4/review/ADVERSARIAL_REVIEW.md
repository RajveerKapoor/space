# Adversarial review of rk-4 claims C1–C10

Referee review dated 2026-12-15. I re-ran the code and checked the claims independently.
Scratch scripts are in `/tmp/claude-0/s/917648213917/scratchpad/review/` (`c1.py`, `map3.py`, `corr.py`, `c6.py`, `c6b.py`, `gaia.py`, `c4.py`, `prior.py`, `inv.py`, `xcov.py`, `c10.py`, `greedy.py`, `nir.py`). Nothing under `/home/user/space` was modified apart from this file.
Data integrity: all ten entries in `data/SHA256SUMS` verify OK.

I reviewed the revised CLAIMS.md, which has the new C6 and C7. C7 now rests on `nir_check.py` and C6 cites the JWST TRGB variant.

| Claim | Verdict |
|---|---|
| C1 reproduction | CONFIRMED-WITH-CAVEATS |
| C2 DR4 − EDR3 offset | WEAKENED |
| C3 DR4 cluster test | WEAKENED |
| C4 DR4 MW anchor | CONFIRMED-WITH-CAVEATS (conclusion holds; the range is too narrow and one label is wrong) |
| C5 distance prior | CONFIRMED-WITH-CAVEATS |
| C6 NGC 5584 influence | CONFIRMED-WITH-CAVEATS |
| C7 achromatic anomaly (revised) | WEAKENED |
| C8 finite-sample robustness | CONFIRMED-WITH-CAVEATS |
| C9 inverse ladder | CONFIRMED-WITH-CAVEATS (the M_B result holds; the H0 value depends on node placement) |
| C10 tension budget | REFUTED as worded (the sentence "no combination ... below 3 sigma" is contradicted by the project's own table) |

---

## C1 — Reproduction. CONFIRMED-WITH-CAVEATS

**What I checked**
- The GLS on the public R22 system (3492 rows) gives H0 = **73.0428 ± 1.0071**, χ² = 3552.8, and M_B = −19.2529 ± 0.0289. This matches R22.
- I reran the R21 EDR3 calibration on the 65 unflagged stars with the default 10 µas zp prior. It gives M1 = **−5.9187 ± 0.0220**, zp = **−14.4 ± 5.0 µas**, matching the claim.

**Problems**
1. The reproduction depends on the Gaussian zp prior of 10 µas (`mwcal.py:23`, default `zp_prior=0.010`). Without the prior the same fit gives M1 = −5.936 ± 0.024 and zp = −19.3 ± 5.8. CLAIMS.md should say the prior was used, and cite where R21 uses it.
2. The quoted numbers are not the reference used downstream. `dr4_variants.py:14` (REF) uses the **61-star** subset, the stars with a DR4 5-parameter parallax: M1 = −5.9157 ± 0.0235, zp = −14.0 ± 5.2. This is correct as a like-for-like reference, but C1 quotes the 65-star numbers.
3. The R22 MW row (y[3208] = −5.9034) is on the R22 slope and metallicity terms (b = −3.299, Z = −0.217). The pipeline uses the R21 values (b = −3.26, Z = −0.17). See C4 for the consequence.
4. `data/shoes/lstsq_results.txt` lists M_B = −19.2381, while the GLS gives −19.2529. This file is not used anywhere.

## C2 — DR4 debiased − L21-corrected EDR3 = −11.9 ± 2.7 µas. WEAKENED

**What I checked** (`gaia.py`)
- R21's `plx_EDR3` equals plx3 − zp3 (median difference 0.0001 mas). This confirms the L21 sign convention.
- The DR4 sign convention, p4 = plx4 − tentative_parallax_bias, is consistent with it. The opposite sign would give a −129 µas offset.
- Weighted mean of DR4 − EDR3 over 61 stars: **−11.9 ± 2.8 µas**, χ² = 73.6/60, so the scaled error is **±3.1**.
- The difference depends on magnitude: G < 8 gives −13.2 ± 5.2, G 8–9 gives −16.1 ± 4.6, G 9–13 gives −6.2 ± 4.7.

**Problems**
1. **This is not an independent confirmation.** For these stars `tentative_parallax_bias` runs from −46 to −66 µas (median −59), against −21 µas for L21. Raw DR4 − raw DR3 is −46.5 µas (median). The −11.9 is therefore a difference between two bias models applied to data that largely overlap: DR4 contains the EDR3 epochs, so the errors are correlated as well.
2. **The "confirmation" depends on which DR4 zero point you believe.** If the DR4 field self-calibration is right (C3: zp = −11.5, DR4 parallaxes too large), the L21-corrected EDR3 parallaxes are too large by about 23 µas. If the cluster test is right (DR4 too small by 4.9), they are too large by about 7 ± 5 µas. R21's −14 ± 6 lies in between, so the result is consistent with R21 but does not confirm it sharply.
3. "Parallaxes of the 74 R21 Cepheids" is misleading. Only 61 are used. Nine are flagged, and four (AP Pup, AP Sgr, R Mus, RV Sco) have only NSS-acceleration solutions and no gaia_source parallax. That is a selection on binarity.
4. The DR4 column semantics (release 2026-12-02) cannot be checked against documentation here. The sign is only internally consistent.

## C3 — Cluster test −4.9 ± 3.4 µas; field zp −11.5 ± 4.2 disagrees at ~3σ. WEAKENED

**What I checked**
- Cluster weighted mean: −4.87 ± 2.46 µas with χ² = 30.5/16, scaled to **±3.39**. The claim uses the scaled error correctly.
- The sign convention in `dr4_variants.py:35` (zc = +4.9 µas in fit convention) is correct.
- Faint field residual: **+10.7 ± 2.9 µas** (DR4, zp = 0, G ≥ 9). This reproduces the claim.

**Problems**
1. **The ~3σ discrepancy is overstated.** The DR4 field fit has χ²/dof = 93.5/59 = **1.58** even after inflating errors ×1.1 (`dr4_variants.py:31`). Scaling the field zp error by √1.58 gives ±5.2, and the disagreement falls to **2.6σ** (3.05σ unscaled).
2. **The EDR3 analogue does not reproduce.** I get **+13.6 ± 4.6 µas** for the faint G ≥ 9 stars in the EDR3 zp = 0 fit, not +6.0 ± 4.6. No script in `code/` computes this number.
3. **The cluster offset depends on the subset:**
   - all: −4.9 ± 3.4
   - without V340 Nor: −3.5 ± 2.8. V340 Nor has D = −55 ± 15 µas, a 3.7σ outlier, and its cluster NGC 6067 moves by +20 µas between R22b and the DR4 membership.
   - Gold sample: −7.8 ± 3.3
   - G > 8: −3.2 ± 4.2
   - G < 8: −12.3 ± 5.8
4. **Cluster Cepheids at G > 9 show no faint excess** (−4.1 ± 3.9, N = 6). Field faint Cepheids show +10.7 ± 2.9, which is a 3σ difference at the same G. So the field anomaly may not be a Gaia magnitude term at all. A PL, photometry or metallicity-gradient effect for distant field Cepheids would also explain it.
   - Fitting each half of the field sample alone: G < 9 gives zp = +2.7 ± 7.3, and G ≥ 9 gives +19.8 ± 14.6 with ρ = 0.98.
   - "Driven by faint field Cepheids" is fair. Treating the cause as a parallax bias is not established.
5. The cluster members (G ≈ 15–17) have mean tentative bias of −44 to −63 µas, almost the same as the Cepheids. The test therefore validates only the differential bright-versus-faint bias, not the global DR4 offset. This matters for C2.

## C4 — DR4 anchor shifts +0.0016 / −0.041 / +0.012; three-anchor H0 72.37–73.20; DR4 does not remove the tension. CONFIRMED-WITH-CAVEATS

**What I checked:** I reran the variants (`c4.py`). ΔM is −0.0409 (zp free), +0.0016 ("pinned") and +0.0123 (cluster Cepheids), as claimed. Whatever variant is used, the DR4 data raise or barely change H0, so the conclusion "DR4 does not remove the tension" holds.

**Problems**
1. **The label "zp pinned by cluster test" is wrong** (`tension_budget.py:25`, `dr4_variants.py:35-39`). The fit combines, by inverse variance, the cluster prior (+4.9 ± 3.4) with the field data (−11.5 ± 4.2), which disagree at about 3σ, and lands on zp = −1.6 µas. If zp is actually **fixed** at the cluster value, ΔM = **+0.029** with R21 b,Z or **+0.0385** with R22 b,Z, giving 3-anchor H0 = **73.47–73.69**.
2. **b,Z convention mismatch.** The R22 row is defined with the R22 b and Z, but ΔM is computed with the R21 values (`mwcal.py:23` defaults). With the R22 values:
   - zp = 0: +0.0178 instead of +0.0084
   - "pinned": +0.0071 instead of +0.0016
   - zp free: −0.0412 instead of −0.0409

   That is up to 0.01 mag, about 0.15 km/s/Mpc.
3. **The cluster-Cepheid variant mixes samples.** Already in EDR3, the cluster Cepheids (R22b, M1 = −5.8977) and the field REF (−5.9157) differ by +0.018 mag. The DR4 cluster − EDR3 cluster difference is only −0.006.
4. **The DR4 M1 errors are underestimated**: χ²/dof is 1.58–1.65 with k = 1.1. For example, eM1 = 0.0103 for zp = 0 should be about 0.013.
5. **The honest DR4 three-anchor range is about 72.2–73.7**, not 72.37–73.20.

## C5 — Prior shifts −0.071 / −0.052 / −0.040 / −0.019. CONFIRMED-WITH-CAVEATS

**What I checked**
- The Jacobians in `prior_test.py:16` are correct for integration in ln π: flat-π gives +ln π; flat-μ (P ∝ 1/π) gives 0; volume (P ∝ d²·|dd/dπ| = π⁻⁴) gives −3 ln π.
- The prior normalisation is constant, so it does not bias M1.
- I reran `pinned_zp_test()`: EDR3 −0.0518, DR4 −0.0188, matching the CSV. The −0.28 km/s/Mpc conversion is consistent with dH0/dM ≈ 14.7.

**Problems**
1. **`pinned_zp_test()` (`prior_test.py:67`) is never called from `__main__` (`prior_test.py:48`).** The six "pinned" rows in `results/prior_test.csv` are not produced by `python prior_test.py`. This is a reproducibility gap.
2. **"Pinned" again means a prior that lets zp float.** The DR4 zp moves from −0.5 to −3.9 µas under the volume prior. With zp truly **fixed** at +4.9 µas, the volume − flat-π shift is only **−0.0043**, which actually strengthens the qualitative claim.
3. **The "~2.8×" shrinkage is not like-for-like.** It compares EDR3 with an 8.7 µas zp prior against DR4 with a 3.4 µas prior, so part of the shrinkage comes from the tighter prior, not from DR4 precision.
4. **The method dependence is as large as the claimed residual effect.** The hierarchical flat-π M1 differs from the `mwcal` (linearised) fit by 0.011–0.016 mag:
   - EDR3, zp free: −5.9191 vs −5.9349
   - DR4, zp free: −5.9452 vs −5.9566

   This is comparable to the claimed −0.019.
5. No selection function is used, so the "volume prior" here is not the full physical model under debate. The claim should be framed as a toy-model decomposition.

## C6 — NGC 5584 influence z = −3.89, p = 0.003 with look-elsewhere. CONFIRMED-WITH-CAVEATS

**What I checked** (`c6.py`, `c6b.py`, `map3.py`, `corr.py`)
1. **Influence statistic and variance formula.** I wrote every host's deletion statistic as an exact linear map z = W y and checked it against the null model:
   - W L = 2×10⁻¹² (the statistics do not depend on the parameters).
   - diag(W C Wᵀ) = 1.0000 for all 37 hosts. This confirms Var(d) = Var_reduced − Var_full for the efficient GLS estimator.
   - The off-diagonal correlations of the z_j are between −0.14 and +0.01.
   - z₂₆ = **−3.889**, ΔH0 = **−0.678**. Both reproduce.
2. **Look-elsewhere effect.** The exact probability under N(0, W C Wᵀ), from 4×10⁶ draws:
   - P(min z ≤ −3.889) = **0.0019** (one-sided)
   - P(max |z| ≥ 3.889) = **0.0038** (two-sided)

   The 400 mocks contain 1 and 2 such events respectively. The 95% interval on the quoted p from 1/400 is [0.0001, 0.014]. The mocks do include the 37-host look-elsewhere effect. They do **not** include the post-hoc choice of a one-sided test, the other statistics examined (REML, Σz², greedy deletion), or the other unit types searched (77 calibrator light curves, 277 flow SNe). An honest global figure is about 2.9σ or less.
3. **Host map.** I verified it independently of the Cepheid-distance match. R22 rows 3178–3181 reproduce the four Pantheon+ light curves of 2007af (surveys 57, 56, 5, 64) to ≤ 0.0023 mag after the +0.007 offset, and CEPH_DIST = 31.7708. Index 26 = NGC 5584 is correct.
4. **Light-curve correlations.** In R22 C, the four 2007af light curves have mean correlation 0.55 (Pantheon+: 0.57). Other multi-light-curve SNe range from 0.24 to 0.84, so 2007af is **not** anomalously under-correlated. Its effective error σ_eff = 0.078 is 9% below its best single light curve (0.086).

   The result is still moderately sensitive to the SN error model:
   - Adding a common 0.0039 mag² term to the block, so that σ_eff = 0.10: deletion z = **−3.32**, mean-shift z = **3.02**.
   - Fitting each single light curve alone: shift z = 1.98, 3.69, 3.18, 2.42.
   - The R22 calibrator SN variances are 0.58× the Pantheon+ ones (median). Pantheon+ gives σ_eff = 0.096 for 2007af.
   - My attempt to force intra-SN correlation ≥ 0.8 made C non-positive-definite, so it is not usable.
5. **Removal mode does not matter:**
   - whole host: z = −3.89
   - SN rows only: z = −3.55, ΔH0 = −0.60
   - Cepheid rows only: z = −3.98
   - mean shift: +3.64, with δ = 0.337 ± 0.093 (reproduced)

**Problems**
- **"The other 36 hosts ... sum z² = 43.0, mock p = 0.21" is mislabelled.** 43.05 is the sum over all 37 hosts (exact p = 0.23). The other 36 give **27.9, p = 0.83**.
- **The JWST Cepheid distance in `results/n5584_distances.csv` (31.813 ± 0.020) is not an independent distance.** 2307.15806 reports a JWST − HST intercept difference of 0.02 ± 0.03 mag for the same Cepheids with the same calibration. It tests crowding and photometry only.
- **The TRGB variant matters.** The JWST TRGB variant (31.95 ± 0.08) is 1.9σ from the Cepheid distance and only 1.2σ from the SN-implied distance. If it is adopted, the anomaly drops to about 1.3σ. It is also a single-host absolute comparison and should be referred to Li+24's sample-mean TRGB − Cepheid difference (0.01 ± 0.04 ± 0.04).
- **Arithmetic slip.** The "SN-implied" entry should read 31.772 + 0.337 = **32.109**, not 32.09.
- **Confirmed:** 2007af is the faintest of the 42 calibrator SNe (M_B = −18.973 vs median −19.282).

## C7 (revised) — "The anomaly is achromatic, so it is NOT a dust-standardization error". WEAKENED

**What I checked** (`nir.py`)
- The deviations reproduce: B +0.316, J +0.314, H +0.231, relative to scatter in the other SNe of 0.134, 0.152 and 0.160. That corresponds to z = **2.35, 2.05, 1.43**.
- The Cepheid distances are the same. Galbany's μ_Ceph equals Pantheon+ CEPH_DIST to within 0.002, and 31.772 for NGC 5584 is the Cepheid-only R22 distance.

**Problems**
1. **Dust is only weakly disfavoured.** Residual dust needed to make the B excess is A_V ≈ 0.24–0.26 for R_V = 3.1–4.6. That predicts J ≈ +0.07–0.08 and B−J ≈ +0.23–0.25. The observed J excess of +0.31 ± 0.15 is 1.5–1.6σ from that prediction, and the observed B−J of +0.002 ± 0.14 is 1.7–1.8σ away. "NOT a dust error" should become "dust-only disfavoured at about 1.5–2σ".
2. **The B and J deviations are not independent.** They share the μ_Ceph error (±0.052 mag), and corr(M_B, M_J) among the other SNe is 0.54. Two "0.3 mag faint" results are not two pieces of evidence.
3. **Standardized B is compared with unstandardized NIR.** B is SALT2-standardized for stretch and colour, while the NIR peaks are raw. Galbany+23 state in their abstract that stretch and reddening corrections are still needed in the NIR. 2007af has x1 = −0.48.
4. **The docstring is wrong about corrections.** `nir_check.py:4` says the NIR magnitudes are corrected for MW extinction and K-terms. In the table, M_J = m_J − μ_Ceph exactly, so the A^MW and K columns are not applied. Applying them changes the J deviation by +0.013 to +0.018. Small, but the docstring is false.
5. **Bad input row.** The 2013dy row of `data/nir/galbany2023_tab_cal.tex` is internally inconsistent: M_J − (m_J − μ) = −0.894 and M_H − (m_H − μ) = −1.367. It is the brightest "other" SN in J and is included in the comparison. Without it: J dev 0.300 ± 0.143, H 0.212 ± 0.147, B−J 0.013 ± 0.135.
6. **Wrong extinction ratio (negligible effect).** `nir_check.py:42` uses A_H/A_V = 0.17 for R_V = 3.6. CCM gives 0.194, so the ratio should increase with R_V, not decrease. The effect is 0.009 mag. A_J/A_V of 0.28 is fine (CCM: 0.282 for R_V = 3.1, 0.299 for 3.6).

Net: the remaining alternatives (a distance error of about 0.2–0.3 mag, or an intrinsically faint SN) are reasonable, but excluding dust is not established.

## C8 — Greedy deletion 7/37, 12/37, 27/37; LCs 60/77; flow >150/277; mocks. CONFIRMED-WITH-CAVEATS

**What I checked**
- All the step counts in the logs are verified.
- Greedy deletion is only an upper bound on the minimum number of hosts. A swap local search minimising the tension directly gives a minimum of **3.19σ with 6 hosts** and 2.95σ with 7, so "7" holds (local search, not exhaustive).
- Against the 60 mocks, p = 0 / 0.017 / 0.033 / 0.05 at k = 1–3 / 4–12 / 13–14 / 15.
- The excess beyond the first deletion (k15 − k1 = 3.03 against a mock median of 2.60) has p = **0.15**. So, as claimed, the whole excess comes from NGC 5584.

**Problems**
- Reaching H0 ≤ 67.4 needs **61** calibrator light curves, not 60 (step 60 gives 67.407).
- Sixty mocks give a p-value resolution of 0.017, so the "p ≤ 0.05 at every k" claim rests on 3 of 60 at k = 15.
- The Planck reference here is 67.4 ± 0.5 (`robustness.py:24`), but 67.36 ± 0.54 in C10 (`tension_budget.py:45`).

## C9 — Inverse ladder M_B = −19.425 ± 0.016, H0 = 67.56 ± 0.67, ΔM_B = 0.165 ± 0.033 (5.0σ). CONFIRMED-WITH-CAVEATS

**What I checked** (`inv.py`, `xcov.py`). Reproduced: M_B = **−19.4250 ± 0.0152**, H0 = **67.561 ± 0.659**.
- **BAO.** The file uses DV/DM/DH_over_rs and the code maps them correctly. DV/r_d = (z (DM/r_d)² (DH/r_d))^(1/3) is correct, and the covariance order matches the file (Lyα is DH then DM).
- **Distance integral.** The trapezoid DM agrees with `quad` to 10⁻⁴ Mpc at z = 1.
- **SN sample.** Calibrators are excluded and zHD > 0.023 is applied (`inverse_ladder.py:28`).
- **Luminosity distance.** d_L = (1+zHEL)·DM(zHD) is correct. Using zHD in place of zHEL changes M_B by 0.0005.
- **M_B robust to nodes:** −19.4236 to −19.4253 across node sets.
- **System offset sign.** `tension_budget.py:42` (MB − SYS_OFFSET) has the correct sign.
- **Arithmetic.** ΔM_B = 0.1651 ± 0.0329 and required r_d = 136.3 ± 2.1 reproduce.

**Problems**
1. **H0 depends on the nodes.** Dense low-z nodes (0, 0.05, 0.10, 0.15, …) give **67.86 ± 1.02**; coarse nodes give 67.82 ± 0.61. The quoted ±0.67 is too small, and any H0-based comparison inherits this. ΛCDM gives 68.73 ± 0.46 versus 67.56 for free H(z), a 1.2 km/s/Mpc model dependence. Use M_B for comparisons.
2. **The SH0ES − Pantheon+ offset of 0.007 is the median per light curve** (range −0.055 to +0.010). The GLS-weighted value that actually shifts M_B is **0.0036**, so ΔM_B = 0.1615, still about 4.9σ.
3. **SN-systematic cross-covariance.** The covariance between SH0ES and inverse-ladder M_B through the Pantheon+ STAT+SYS cross block (calibrators × Hubble flow) is −2.2×10⁻⁵ (corr −0.07). The significance moves from 5.02σ to 4.92σ. Negligible, but it should be stated.
4. **"Model-independent" overstates it.** The method assumes flat geometry, distance duality and a Planck ΛCDM r_d. It uses only Pantheon+, with no DES-5YR or Union3 cross-check of the high-z M_B.

## C10 — Tension budget and "No combination ... below 3 sigma". REFUTED as worded

**What I checked** (`c10.py`)
- All rows of `results/tension_budget.csv` reproduce. The headline is 72.41 ± 1.08, with 4.19 / 4.56 / 3.58 / 3.82σ.
- Anchor handling is correct: rows 3207 and 3208 have no off-diagonal covariance, so replacing y[3208] and C[3208,3208] is exact. Leaving the HST-parallax row 3207 unchanged is appropriate.
- Freeing the NGC 5584 SN offset (U[:,26] appended) is the mean-shift model.
- Adding s² U Uᵀ only to calibrator SN rows models a host-level SN-versus-Cepheid mismatch. That is a sensible nuisance term: Hubble-flow SNe have no Cepheid partner, and their intrinsic scatter is already in C.
- The reference values are verified against arXiv abstracts: SPT+ACT+Planck 67.19 ± 0.38 (2506.20707), and ACT DR6 with DESI DR2 68.43 ± 0.27 (2503.14452). Check the "P-ACT-LB + DESI DR2" label for double-counted BAO.

**Problems**
1. **The project's own table contradicts the final sentence.** The row "DR4 zp free + 5584 freed + s = 0.075" gives **2.977σ** against P-ACT + DESI DR2, below 3σ. CLAIMS.md rounds it to "3.0" and then states that nothing goes below 3σ.
2. **Adding the project's own C5 volume-prior shift breaks the claim further.** Adding −0.040 mag (DR4, zp free) to the most permissive combination gives H0 = **71.17 ± 1.09**:
   - **2.44σ** vs P-ACT + DESI DR2
   - **2.82σ** vs the inverse ladder
   - 3.14σ vs Planck
   - 3.45σ vs SPT+ACT+Planck
3. **s_host = 0.075 double-counts NGC 5584.** With the NGC 5584 SN offset freed, the REML profile peaks at **s ≈ 0.02**, and ΔlnL at 0.075 is −0.66. Even before freeing, the mock p of ŝ was 22/400 = 0.055. Using both (`tension_budget.py:52-55`) inflates σ_H0 from 0.97 to 1.08 and lowers every tension by about 0.3σ. That is conservative, but inconsistent.
4. **"DR4 anchor (cluster-pinned)" is not pinned** (see C4). Truly fixing zp at the cluster value would raise H0 by about 0.4–0.6.
5. **The tension against the inverse ladder in H0 depends on the nodes.** With the dense-node inverse ladder (67.86 ± 1.02), the headline falls **3.82 → 3.06σ** and the most permissive combination to **2.62σ**. The node-robust metric is ΔM_B: 4.18σ for the headline combination.

---

## Minor bugs and reproducibility

- **`host_scatter.py:99`.** The "MB" column of `results/host_scatter_fits.csv` is actually q[41], the PL slope offset b_W (value −0.0135), not M_B. Not used in the claims.
- **`mwcal.py:6`.** The docstring says 0.4 ln10; the code (`mwcal.py:13`) correctly uses 0.2 ln10.
- **`results/prior_test.csv`.** The pinned rows are not produced by the script entry point (see C5).
- **`code/host_robust.py`** (Student-t host offsets) is new and not cited in CLAIMS.md. Its output `results/host_robust_t.csv` does not exist yet.
- **`results/n5584_distances.csv`.** The SN-implied row should be 32.11 (see C6).

## Required fixes, in priority order

1. **C10: delete or rewrite "No combination ... below 3 sigma".**
   - The project's own table has 2.98σ, and adding the C5 prior gives 2.4σ.
   - Re-estimate s_host with NGC 5584 freed (≈ 0.02).
   - Report the inverse-ladder comparison in ΔM_B, not node-dependent H0.
2. **C7: downgrade to "NIR mildly favours an achromatic offset; dust-only disfavoured at about 1.5–2σ".**
   - Fix the `nir_check.py:4` docstring.
   - Handle the inconsistent 2013dy row.
   - Use standardized NIR magnitudes.
   - Account for the shared μ_Ceph error between bands.
3. **C4 / C10: fix the anchor variants.**
   - Rename "zp pinned by cluster test" to something like "cluster prior combined with field data".
   - Add a truly fixed-zp variant: ΔM = +0.029 / +0.039, H0 ≈ 73.5–73.7.
   - Compute ΔM with the R22 b and Z.
   - Scale the DR4 errors by √(χ²/dof).
   - Widen the stated H0 range to about 72.2–73.7.
4. **C6: correct the statistics and the independence claims.**
   - Quote the exact look-elsewhere p (0.0019 one-sided, 0.0038 two-sided) and say the test is one-sided.
   - Fix the Σz² attribution: the other 36 hosts give 27.9, p = 0.83.
   - State the sensitivity to the SN error model (z between 3.0 and 3.9).
   - Describe the JWST Cepheid result as a differential photometry check, not an independent distance.
   - Give the TRGB-variant consequence: about 1.3σ.
5. **C2: remove "independent confirmation".**
   - State the dependence on the −59 µas DR4 tentative bias.
   - Give the implied EDR3 over-correction range of 7–23 µas.
   - Use ±3.1 and say "61 of 74".
6. **C3: correct the significance and the reproduction.**
   - Use the χ²-scaled field error: 2.6σ.
   - Report the cluster-subset range (−3.2 to −7.8) and the V340 Nor outlier.
   - Reproduce or retract the EDR3 "+6.0 ± 4.6" (I get +13.6 ± 4.6).
   - Note that cluster Cepheids at G > 9 show no faint excess.
7. **C9: qualify the method and the numbers.**
   - Replace "model-independent" with "flat, r_d-calibrated, agnostic about late-time H(z)".
   - Report the H0 node dependence.
   - Use the GLS-weighted 0.0036 offset.
   - Add the SN-compilation caveat.
8. **C5: make it reproducible and qualify it.**
   - Call `pinned_zp_test()` from `__main__`.
   - Report the 0.011–0.016 mag method dependence.
   - Note that there is no selection function and that "pinned" lets zp float.
9. **C1 / C8 / minor.**
   - C1: say the R21 reproduction uses the 10 µas zp prior and that downstream uses the 61-star REF.
   - C8: "61/77" light curves, and use one Planck reference throughout.
   - Fix the `host_scatter.py:99` label and the `mwcal.py:6` docstring.
