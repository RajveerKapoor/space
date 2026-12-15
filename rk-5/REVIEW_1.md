# rk-5 referee report 1 (adversarial), 2026-12-15

All five scripts reproduce exactly. Independent checks were written from scratch: a joint GLS fit (BAO + Hubble flow + calibrators via CEPH_DIST, full covariance), mocks, a curvature fit, a stretch-mixture fit and a CC refit. Literature inputs were checked against arXiv.

## Verdicts

| Claim | Verdict |
|---|---|
| 1. K2 (ΔM_B at any z_min) | **CONFIRMED WITH CAVEATS** (the scope is overstated) |
| 2a. K3 host mass | **CONFIRMED WITH CAVEATS** |
| 2b. G6 per-survey | **CONFIRMED**, but the implementation is wrong. Fixing it makes the result stronger. |
| 2c. G7 covariate shift | **WEAKENED** as a test. The conclusion survives through a lever-arm argument. |
| 2d. G7b age mix | **REFUTED quantitatively** (≤ 0.02 mag is wrong by ~3×) and irreproducible |
| 3. K1 age squeeze | **CONFIRMED WITH CAVEATS**: the maths is sound, but the significance is overstated, the CC arm is biased and one class assumption is wrong |
| 4. Synthesis | **WEAKENED**: it rests on two numbers barely above 2σ and omits a surviving single-cause class |

## 1. K2

**Full joint fit.** The released covariance contains the Cepheid host-distance term (same-SN rows correlated at 0.73; same host, different SN at 0.58). The GLS calibrator magnitude is M_cal = −19.249 ± 0.030 (R22: −19.253 ± 0.027). The joint fit with all cross-covariances gives ΔM = **0.180 ± 0.034 (5.3σ)**. Ignoring the correlations is slightly conservative.

**Robustness (joint fit).**

| Variant | ΔM |
|---|---|
| Drop BGS D_V(0.295) | 0.192 ± 0.036 |
| 23 nodes | 0.191 |
| 6 nodes | 0.179 |
| z_min = 0.4 (collapsed / dense / no BGS) | 0.170 / 0.195 / 0.183 (4.9–5.2σ) |
| z_min = 0.7 | 0.176–0.190 (≈4.4σ) |
| Ω_k free (Ω_k = 0.02 ± 0.08) | 0.172 |

Noisy mocks show the Laplace σ(M_B) is ≈7% too small (0.0162 vs 0.0152).

**Caveats.**
1. **K2 kills voids by construction, not by measurement.** A void moves neither M_cal nor the BAO, and M_IDL is always set by SNe at z ≥ 0.3 (BAO starts at 0.295). The z_min scan only checks the interpolation. Add prior art: Kenworthy+19, Benevento+20, Camarena & Marra 2020.
2. **"Any physics … confined to z < z_min" is false as written.** Physics at z ≲ 0.01 that changes luminosities inside the calibrator volume is invisible to K2, because z_min ≥ 0.023: this is map class L5, an M_B/G_eff transition. Such physics *is* a ΔM_B. Restrict the claim to expansion and kinematic effects and Hubble-flow-only systematics.
3. **The documents disagree:** SOLUTION_SPACE has 0.169, 5.1σ, r_d = 136.1; RESULTS and rk-4 give 0.172, 5.2σ, 135.9. M_cal is ± 0.029 against R22's ± 0.027.

## 2. K3 / G6 / G7 / G7b

### Bug affecting G6 and G7

For calibrators, `m_b_corr_err_DIAG` is dominated by the peculiar-velocity term (2011fe: 1.516 mag, of which 1.496 is VPEC; covariance diagonal 0.178). Weighting by it gives the nearest calibrators almost no weight and inflates the per-system Δ_s errors 1.5–2.4×. With rk-5's errors, 5 of 7 systems were within 1.6σ of zero, so G6 had no power to separate 0 from 0.17.

**Proper GLS** (joint fit, full covariance, one M_HF and one Δ_s per group):

| Grouping | Per-system Δ_s | Combined | Homogeneity |
|---|---|---|---|
| rk-5 groups | 0.15–0.31 (2.1–4.0σ each) | **0.199 ± 0.050 (4.0σ)** | χ² = 3.9/6 |
| One group per IDSURVEY (13 systems) | — | 0.199 ± 0.050 | χ² = 9.9/12 |

The per-IDSURVEY grouping matters because "CfA" merges six IDSURVEYs, "LOSS" merges 51 and 57, and "LOWZ" is a heterogeneous compilation. None of these is one photometric system.

**G6 conclusion stands**, with corrections. "Legacy and modern M_HF agree to 0.03" ignores SOUSA (−19.58 to −19.61, ≈2σ). "Six legacy systems" omits CNIa0.02 (4 rows, meets the ≥ 3 rule). Legacy M_HF relies on extrapolating H(z) to z ≈ 0.03, so it is degenerate with a local ΔH (Nájera+26): G6 and K2 each assume away the other's cause, and "legacy zero-point + local ΔH" is untested. Check R22/Brout+22 for same-survey variants and cite them as prior art.

### K3

Matching on mass bins (5 bins, full covariance) gives ΔM = **0.178 ± 0.034 (5.2σ)**. However, `m_b_corr` already includes the mass step and the BS21 dust model, whose bias corrections depend on host mass. The flat M_HF across mass bins (−19.405 to −19.434) is therefore partly by construction, and K3 tests only the residual. State this.

### G7

The regression is nearly circular: Pantheon+ fitted α, β, γ and the bias corrections to these same SNe, so residual slopes are ≈ 0 by construction (c 0.05 ± 0.08, x1 0.004 ± 0.006, step 0.008 ± 0.011), and "+0.0014 ± 0.0020" has spurious precision. The weighting bug also distorts dx1: −0.10 weighted, versus −0.04 per SN against all Hubble-flow SNe and +0.11 against z < 0.15.

**The defensible, non-circular statement is a lever-arm bound.** Per-SN calibrator means are c = −0.006 and x1 = −0.007. Hubble-flow SNe at z < 0.15 have c = −0.007 and x1 = −0.113. Producing 0.17 mag would need δβ ≈ 10 or δα ≈ 1.5.

### G7b

**No script exists in rk-4 or rk-5.** The parameters do not match Nicolas+21 (arXiv:2005.09441) Table 2:

| Fit | μ1 | μ2 | a | Old-mode mean |
|---|---|---|---|---|
| Fiducial | 0.37 ± 0.05 | −1.22 ± 0.16 | 0.51 ± 0.09 | **−0.41** |
| SNfactory only | 0.41 | — | — | −0.52 |

The rk-5 values (0.33 / −0.58) match no row. Worse, the mean-x1 mapping discards the shape: calibrator σ(x1) is 0.70 against 1.06, and x1 < −1 occurs in 9% of calibrators against 23% of the Hubble flow.

**Maximum-likelihood mixture fit** with the published parameters:

| Sample | f_young |
|---|---|
| Calibrators | 0.72–0.78 (± 0.11–0.15) |
| Hubble flow, z < 0.15 | 0.35–0.43 (± 0.05) |
| **Difference** | **Δf = +0.34 to +0.37** (3× rk-5's +0.12) |

With Rigault+20's step of 0.163 mag this gives **≈ +0.057 ± 0.03 mag**: a third of ΔM_B, with the sign that helps.

"Matched x1 ⇒ matched ages" is invalid: the high-stretch mode is shared by young and old SNe, and the local-sSFR step is measured *after* x1 standardisation. Rigault+15/20 made this argument first and must be credited.

## 3. K1

**Correct:**
- **Tail bound.** ∫_{2.4}^∞ (1+z)⁻¹ (3.4/(1+z))^{3/2} dz = 2/3.
- **A negative Λ or closed curvature at z > 2.4.** At fixed E(2.4), such a term raises the matter term, so the bound still holds. This case was pre-registered but never reported.
- **Interpolation bias.** Noiseless ΛCDM and w0wa mocks give |ΔA_low| ≤ 0.0004 and an E(2.4) bias ≤ 0.15%. Negligible.
- **Age inputs.** Verified against the abstracts:
  - GC-III: 13.57 (+0.16/−0.14) ± 0.23;
  - GC-IV (arXiv:2603.04872): 13.81 ± 0.25 ± 0.23 (metal-poor subsample, same group, not independent of GC-III);
  - Banik: 13.80 (+0.20/−0.16) ± 0.4, plus 0.2;
  - Tomasetti: 13.8 ± 1.0 ± 1.3.

**Problems:**
1. **Assumption 3 fails for a class the definition includes.** Dark-sector interactions at z > 2.4 can transfer energy (e.g. vacuum → DM), so w ≥ 0 components scale more slowly than (1+z)³ and the bound fails. Either state the assumption on the total density, ρ_tot(z) ≥ (1−f_x) ρ_tot(2.4) ((1+z)/3.4)³, or exclude energy exchange.
2. **The error propagation is optimistic.** Over 60 noisy-mock refits, the scatter in A_max is 0.0113, against a mean Laplace σ of 0.0097 (+16%). With Ω_k free, σ_A = 0.0112 while A is unchanged at 0.955. Together these move GC-III/R22 from 2.27σ to ≈2.2σ.
3. **The CC arm is biased low by Peelle's Pertinent Puzzle.** Fully correlated fractional systematics are scaled by the *measured* H_i. Scaling them by the model instead gives:

   | Covariance | rk-5 H0_CC (best-fit nodes) | Model-scaled H0_CC |
   |---|---|---|
   | IMF + SPS | 67.0 | 68.2 ± 3.9 |
   | + stellar library | 65.1 | 68.5 ± 6.1 |

   The stellar-library shift is an artefact; CC contributes ≈ 0σ, not 0.2σ.
4. **The significance range is cherry-picked.** The "2.3–3.4σ" upper end is ages + CC with f_x = 0.06 and H0DN, while the headline A is quoted at f_x ≤ 0.10. Corrected:
   - ages alone at f_x ≤ 0.10 give 2.27–3.0σ;
   - Tomasetti (0.7σ) is left out of the range;
   - rk-5's own table gives **1.98σ** for GC-III/R22 with a 0.1 Gyr shorter formation delay.

   So "both numbers exceed the brief's 2σ bar" is not robust. The "limited (≈2.5σ)" label also breaks the map's own definition, which says limited means ≥ 2.5σ.
5. **Prior art is missing:** Jimenez+19 (arXiv:1902.07081) and Valcin+21 (arXiv:2102.04486). Both already derived an H0 free of early-universe physics from stellar ages plus the late-time Ω_m.

## 4. Synthesis

**"No single-cause class within 2σ" rests on two numbers that are each only ≈2–2.5σ.** One is EDE at Q_DMAP = 2.51σ. It is taken from a *summary* of World Cup II and has not been reproduced; NEDE's H0-shift is 2.2σ. The other is K1 at ≈2.0–2.3σ. "Disfavoured at ≈2–2.5σ each" is accurate. "Excluded" is not.

**A surviving single cause is missing: L5**, a luminosity or G_eff transition at z_t ≲ 0.01, with anchors and calibrator hosts inside and the Hubble flow outside. It escapes K2, G6, K3 and G7, and H0DN's galaxy-indicator test (calibrated in the same local volume). The map labels L5 "contested" and the synthesis then drops it. Route 2 should read "anything acting on the < 40 Mpc volume", not "a systematic in the primary distance scale".

**The second cause need not be "invisible".** The corrected G7b gives ≈0.06 mag from the progenitor-age mix, which is a candidate for the second cause in the two-cause world. H0DN's galaxy-indicator route, with doubled uncertainty, excludes a 0.17 mag SN-only effect at roughly 3–4σ but a 0.06 mag one only at ≈1–1.5σ (my estimate; the range depends on the inter-route correlation).

**Checked and not found to matter:** the r_d prior (0.004 mag), Ω_k (< 0.001 mag), BGS (dropping it *raises* ΔM), bias corrections (calibrators −0.004 vs −0.013 for the z < 0.15 Hubble flow), and peculiar velocities (removed by K2).

The cited papers (Efstathiou 2021, Camarena & Marra 2021, Nájera+26, Banik+26, Cooray & Melchiorri 2026, Tomasetti+25) are credited accurately.

## Required fixes (ranked)

1. **G6/G7 weighting:** replace the VPEC-dominated `err_DIAG` weights with a joint GLS fit on the released covariance (it already holds the Cepheid term and handles duplicate rows); report G6 per IDSURVEY. Expected: Δ = 0.199 ± 0.050.
2. **G7b:** commit a script; use Nicolas+21 Table 2 with a mixture likelihood and propagate parameter errors; replace "≤ 0.02 mag" with ≈0.06 ± 0.03; drop "matched x1 ⇒ matched ages"; credit Rigault+15/20.
3. **K1 significance:** quote ages alone at f_x ≤ 0.1, with MC σ_A, Ω_k marginalised and the formation-delay range (≈2.0–3.0σ). Fix the "limited" labels. Restate assumption 3 on total density (or exclude interactions). Report the negative-Λ case. Cite Jimenez+19 and Valcin+21.
4. **CC:** scale the covariance by the model, not the data (H0_CC ≈ 68.2 ± 3.9); drop "adds 0.2σ".
5. **Synthesis and K2 scope:** narrow K2 to expansion/Hubble-flow effects. Add L5 as a surviving, contested single cause, or test it. Reword "no single cause" to "each surviving class ≈2–2.5σ, one unreproduced". Add the ≈0.06 mag age-mix term. Flag the untested legacy-zero-point + local-ΔH pair.
6. **G7/K3:** replace the circular regression with the lever-arm bound; state that `m_b_corr` already contains the mass step and BS21 corrections.
7. **Housekeeping:** reconcile 0.169/5.1σ/136.1 with 0.172/5.2σ/135.9 and the M_cal error (0.027 vs 0.029); count CNIa0.02; report SOUSA; add prior art (Kenworthy+19, Benevento+20, Camarena & Marra 2020, R22/Brout+22 same-survey variants, if present).
