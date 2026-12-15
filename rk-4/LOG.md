# RK-4 research log

Every step of the RK-4 investigation is recorded here in the order it was done, including dead ends, bugs and
null results. All work was done on 2026-12-15 (UTC). H0 is in km/s/Mpc throughout.

## 0. Goal and starting point

- **Brief (from the project owner, "Project AION"):** an autonomous, original contribution on the Hubble tension
  and the limits of cosmological inference: something new and consequential, not a reproduction and not another
  phenomenological dark-energy model. Negative results are to be reported as such.
- **Choice of problem.** A new theory would be one more model in a crowded field. What *is* new in December
  2026 is data: Gaia DR4 was released on 2026-12-02. That makes possible the first DR4 recalibration of the SH0ES
  Milky Way (MW) Cepheid anchor, together with a test of the January–March 2026 dispute over distance priors
  (Högås & Mörtsell 2601.22215, who find H0 = 70.6, vs Stiskalek, Riess et al. 2603.09880). The second line is
  a finite-sample robustness audit of the SH0ES ladder itself: how much data must be removed, and which data,
  before the tension goes away, and is that more or less than chance would give. The third is a tension budget
  that uses only 2025–26 data, with an inverse distance ladder that assumes no dark-energy model.
- **Ground rules.** Reproduce the published numbers first. Treat every surprise as a possible bug. Report
  every variant, not just the favourable ones.

## 1. Data access

- Gaia DR4 through the ESA TAP service (`gea.esac.esa.int/tap-server/tap/sync`). ARI Heidelberg's TAP
  returned HTTP 500, so ESA was used throughout.
- VizieR (CDS and the CfA mirror) was down, so the tables were taken from the arXiv LaTeX sources instead:
  R21 Table 1 (2012.08534) and R22b Tables 1–2 (2208.01045). Names were resolved with Sesame on the CfA
  mirror.
- The GitHub API is blocked, but raw.githubusercontent.com works, and media.githubusercontent.com serves
  the git-LFS files. Sources:
  - the SH0ES R22 linear system (y, L, C; C is 48 MB on LFS);
  - Pantheon+SH0ES.dat with its STAT+SYS covariance (33 MB);
  - DESI DR2 BAO in the Gaussian compression distributed with Cobaya.
  The two large covariance files are not committed: `data/fetch_public_data.sh` re-downloads them and
  `data/SHA256SUMS` pins them.
- Python packages: numpy, scipy, pandas, astropy, matplotlib, emcee and gaiadr3_zeropoint (Lindegren+21).

## 2. Reproductions (must match before anything new)

- **SH0ES R22.** A GLS fit of the public system (3492 rows × 47 parameters) gives H0 = 73.043 ± 1.007,
  χ² = 3552.8 for 3445 dof, matching R22's 73.04 ± 1.01. Fits restricted to one anchor:
  - MW only: 74.97 ± 1.52;
  - NGC 4258 only: 73.31;
  - LMC only: 73.47;
  - without the MW: 73.10 ± 1.17.

  Row 3208 is the MW Gaia anchor (M_H^W = −5.9034 ± 0.025). dq46/dy3208 = 0.44, so a 0.01 mag shift in
  the MW zero-point moves H0 by 0.15.
- **R21 MW calibration (EDR3, 65 Cepheids).** The parallax-space likelihood with b = −3.26, Z = −0.17,
  σ_int = 0.06, EDR3 errors × 1.1 and a 10 µas prior on the offset gives M1 = −5.919 ± 0.022 and
  zp = −14.4 ± 5.0 µas. The arXiv source of R21 has −5.915 ± 0.022 and −14 ± 6; the published table has
  −5.903. With zp fixed at 0: −5.868 (R21: −5.865). Recomputing everything from a fresh DR3 query with the
  L21 correction gives the same numbers.

## 3. Gaia DR4 cross-match — and a bug

- All 74 R21 Cepheids were matched in DR4: DR3 → DR4 through `dr3_neighbourhood`, with sky separation
  < 0.03″ and |ΔG| < 0.26 checked. X Pup has no "probable match" row, but its DR4 source_id is the same as
  its DR3 one, so it was accepted.
- **Bug (caught, fixed).** In an early run, X Pup's missing match put a NaN into the ID column. pandas then
  turned the 19-digit source_ids into float64, which rounds them. A follow-up query script
  (`gaia_fetch2.py`) then fetched neighbouring sources for U Aql, VY Car and KK Cen. Fix: every ID column
  is now read as a string and every match is checked against separation and magnitude. The buggy script and
  its outputs were deleted; none of them feed any result. Lesson: never let Gaia IDs touch a float.
- DR4 parallax errors are about half those of DR3. Ten stars have non-single-star (NSS) astrometry: an
  orbit, an acceleration or a VIM solution. DR4's `tentative_parallax_bias` for these Cepheids is between
  −44 and −65 µas.

## 4. DR4 vs EDR3 parallaxes and the MW anchor

- **DR4 (debiased) − EDR3 (L21-corrected): −11.9 ± 2.7 µas** (61 stars). This independently confirms the
  offset R21 fitted to EDR3 (−14 ± 6). A linear term in parallax is 1.7σ.
  **[Revised, §10]** Not independent: it is the difference of two bias models on overlapping data, and the scaled error is ±3.1.
- DR4 field fits (61 stars) span M1 from −5.967 to −5.907, depending on how the offset is handled:

  | Offset treatment | M1 | zp (µas) | χ²/dof |
  |---|---|---|---|
  | zp prior 10 µas | −5.949 | −9.8 | 93/59 |
  | zp free | −5.957 ± 0.021 | −11.5 ± 4.2 | — |
  | zp fixed 0 | −5.907 ± 0.010 | 0 | — |

  χ²/dof = 1.6 means the DR4 errors for bright Cepheids are underestimated even after scaling by 1.1.
  Scaling by 1.3 or raising σ_int to 0.08 changes M1 by less than 0.002.
- Residuals at zp = 0: the 16 faint stars (G 9–12) sit +10.7 ± 2.9 µas above the PL prediction. EDR3 shows
  the same pattern (+6.0 ± 4.6), so it is a property of this sample, not of DR4. **[Revised, §10]** The EDR3 value is
  +13.6 ± 4.6; +6.0 was not reproducible. These faint stars are
  what pull the self-calibrated zp negative.
- **Cluster test (R22b method, own DR4 membership).** 17 clusters. Membership: cone of radius
  min(size, 30′), G 10–18, RUWE < 1.4, 5- or 6-parameter solutions, a proper-motion cut and a 3σ parallax
  clip. Results:
  - The DR4 cluster means agree with R22b's EDR3 means to −0.3 µas on average, with 12 µas scatter. Four
    clusters recovered far fewer members than R22b (NGC 5662: 48 vs 259) — a caveat.
  - **Cepheid (debiased) − cluster = −4.9 ± 3.4 µas** (χ² = 30.5/16). For single-star solutions: −4.7. For
    G > 8: −3.2. For G < 8: −12.3 ± 5.8. V340 Nor is an outlier at −55.
  - The same computation on EDR3 gives +4.7 ± 8.7 µas (R22b: +8 ± 5).

  So the DR4 bias model leaves no significant bright-star offset for Cepheids. The field self-calibrated zp
  (−11.5 ± 4.2) disagrees with the cluster test at about 3σ. The pull comes from the PL model and the
  sample, not from Gaia. **[Revised, §10]** 2.6σ once the field error is scaled by its χ²/dof.
- **Cluster-Cepheid calibration.**

  | Data | Offset | M1 | χ²/dof |
  |---|---|---|---|
  | DR4 | zp = 0 | −5.9034 ± 0.017 | 26.6/16 |
  | DR4 | zp free | −5.931 ± 0.043 | — |
  | EDR3 (R22b table) | zp = 0 | −5.898 | — (R22b: −5.890) |

- Every DR4 variant is in `results/mw_anchor_dr4_variants.csv` and figure 1. The anchor shift relative to
  the EDR3 calibration is −0.052 to +0.012 mag, apart from deliberately extreme subsets (G ≥ 9 only, at
  +0.106). The three-anchor H0 therefore lies between 72.28 and 73.23. **DR4 neither removes nor
  strengthens the tension.** **[Revised, §10]** With a truly fixed cluster zp and the R22 b, Z the range is 72.4–73.6.

## 5. The distance-prior dispute

- Hierarchical marginal likelihood with a latent true parallax for each star, integrated on a grid, under
  three priors: flat in parallax, flat in distance modulus, and uniform in volume (∝ π⁻⁴).
- Shift in M1 (volume prior minus flat prior):

  | | EDR3 | DR4 |
  |---|---|---|
  | zp = 0 | −0.012 | −0.004 |
  | zp free | −0.071 (zp runs to −31 µas) | −0.040 |
  | zp prior from the cluster test (zp still floats) | −0.052 | **−0.019 (−0.28 in H0)** |
  | zp fixed at the cluster value | — | −0.004 |

- **Conclusion.** Most of the Högås & Mörtsell shift is a degeneracy between the prior and a free zp, and
  it grows with the noise volume. With DR4 precision and the offset fixed externally, it is 2.8 times
  smaller and cannot move H0 by more than about 0.3. **[Revised, §10]** The 2.8× comparison was not like-for-like and is
  dropped. With zp truly fixed the shift is −0.004. This is a toy model with no selection function. This supports the direction of Stiskalek, Riess et al.
  (who model selection explicitly) using a different argument: data precision plus an external zp.

## 6. Robustness of the ladder: exact deletion, influence, mocks

- **Exact fast deletion.** Removing a set S of rows from the GLS fit is the same as giving each removed row
  its own free parameter, so H and b can be updated in closed form. Parameters left without data are
  dropped. Checked against direct masked refits: no N4258 Cepheids gives 73.15; no MW Gaia row gives
  73.35 ± 1.14.
- **Greedy adversarial deletion** (at each step, remove the unit that lowers H0 most). Tension is measured
  against Planck, 67.4 ± 0.5:

  | Unit removed | Tension < 3σ after | < 2σ after | H0 reaches 67.4 after |
  |---|---|---|---|
  | Hosts (Cepheids + SNe of a galaxy) | 7 of 37 | 12 | 27 |
  | Calibrator SN light curves | — | — | 61 of 77 (corrected from 60) |
  | Hubble-flow SNe | — | — | not reached: 150 of 277 still leave 1.5σ |

- **Host names.** The R22 parameter order is not published with the matrices. Indices were mapped to
  galaxies by fitting Cepheid-only host distances (all SN rows removed) and matching them to Pantheon+
  `CEPH_DIST`, subject to the number of light curves per host. All 37 match to 0.001 mag. An earlier
  attempt matched the full-fit distances instead; those include the SN pull and the matching was ambiguous.
  The order is alphabetical, except that NGC 976 comes second to last. Saved as
  `data/shoes/host_index_map.csv`.
- **Mock null for greedy deletion.** 60 mocks, y = L q̂ + chol(C) z. The real curve lies above the mock 95%
  band at every k ≤ 15 (p ≤ 0.05; at k = 1–3 no mock does as well). Almost all of the excess comes from the
  first host removed. After that, the real curve's increments are typical of the mocks.
- **Leave-one-host-out influence**, standardized exactly: for an efficient GLS estimator,
  Var(d) = Var(no host) − Var(all). **NGC 5584 (SN 2007af): ΔH0 = −0.678 ± 0.174, z = −3.89.** No other
  host has |z| > 2.5. In 400 mocks, the most negative z among 37 hosts is ≤ −3.89 in p = 0.003, so the
  look-elsewhere effect is included. The other 36 hosts are consistent with C: Σz² = 43.0, mock p = 0.21.
  **[Revised, §10]** 43.0 is the sum over all 37 hosts. The other 36 give 27.9 (p = 0.83). The exact p is 0.0019, one-sided.
- **Mean-shift test.** Add one free offset to the SN rows of a host: for NGC 5584, μ_SN − μ_Ceph =
  +0.337 ± 0.093 mag (3.6σ). SN 2007af is the faintest of the 42 calibrator SNe after standardization
  (M_B = −18.97; median −19.28).
- **Is it the Cepheids or the SN?** NGC 5584's Cepheid distance has been checked independently several times:
  - JWST Cepheids, JWST − HST = 0.02 ± 0.03 (2307.15806). This checks the photometry and is not an independent distance;
  - JWST TRGB (2401.04776, 2408.00065);
  - an independent HST reanalysis, 31.810 ± 0.047 vs SH0ES 31.786 (2102.12489);
  - HST TRGB, 31.76 ± 0.04 ± 0.12 (1506.03089).

  At first this looked as if the anomaly must sit in the supernova. The next two items refine that.
- **A hypothesis, tested and withdrawn (dust).**
  - SN 2007af has A_V = 0.39 ± 0.06 (Simon+07) and a light echo.
  - NGC 5584 is the one SH0ES host with a measured extinction law: R_V = 3.6 (+1.0/−0.6) (2503.09702).
  - Its SALT2 colour is near the calibrator median.

  So I first proposed that SALT2 mis-standardizes its dust. **Test:** the near-infrared peak magnitudes of the 19
  Cepheid-calibrated SNe of Galbany+23 (2209.02546, Table 2; `code/nir_check.py`). Relative to the other
  calibrators, 2007af is fainter by:
  - +0.32 mag in B (Pantheon+);
  - +0.31 mag in J;
  - +0.23 mag in H.

  Host dust can account for only about 0.1 mag in J and H. The anomaly is almost achromatic, so a dust-law error
  (which is strongly chromatic) is ruled out as the main cause. The hypothesis is withdrawn.
  **[Revised, §10]** "Ruled out" was too strong. The distance-free colour test disfavours dust alone at only 1.5–1.9σ.
  Dust is not established and not excluded.
- **Distance revisited.** The JWST TRGB analysis of NGC 5584 (Li+24, 2408.00065, Table 3) has two Sobel peaks of
  nearly equal height:
  - the brighter gives μ = 31.80 ± 0.11;
  - with smoothing 0.10 the result is 31.95 ± 0.08 (Anand+24 also report the secondary edge).

  The SN asks for μ ≈ 32.11 ± 0.09 (32.09 in the first version was an arithmetic slip). Against this, JWST Cepheids give 31.813 ± 0.020 and an independent HST
  reanalysis gives 31.81 ± 0.05. Two explanations remain: a distance error of about 0.2–0.3 mag (disfavoured by the
  Cepheids, not excluded by the TRGB) or an intrinsically under-luminous SN. All values are in
  `results/n5584_distances.csv`.
- **Host variance component.** Add a common N(0, s²) offset to each host's SN rows and fit by REML using
  Woodbury: s = 0.075 mag, ΔlnL = 1.76 relative to s = 0, mock p = 0.055. The effect on H0 is small (−0.06),
  but its error grows from 1.01 to 1.11.

- **Robust ladder.** Student-t host offsets for the SN rows (EM as a Gaussian scale mixture; `code/host_robust.py`,
  `results/host_robust_t.csv`). For s = 0.05–0.10 mag and ν = 1–8, NGC 5584 always gets the lowest weight
  (w = 0.06–0.71; the next-lowest host has w ≥ 0.31). H0 = 72.67–72.97, a change of −0.07 to −0.37. Hard removal
  (−0.61) is the extreme end of the range.

## 7. Inverse ladder without a dark-energy model

- Input: DESI DR2 BAO (13 points) and Pantheon+ (z > 0.023, calibrators excluded, full STAT+SYS
  covariance). H(z) is piecewise linear on 11 nodes between z = 0 and 2.4, assuming flatness and distance
  duality. The data fix only the combination M_B + 5 log10(r_d / 147.09 Mpc).
- **With r_d = 147.09 ± 0.26 (Planck ΛCDM): H0 = 67.56 ± 0.67 and M_B = −19.425 ± 0.016.** ΛCDM gives
  68.73 ± 0.46. Raising zmin to 0.05 gives 67.25 ± 1.09.
- SH0ES M_B on the Pantheon+ system: y_SH0ES − m_b_corr = +0.007 (median over 77 light curves), so
  M_B = −19.260 ± 0.029. **ΔM_B = 0.165 ± 0.033 (5.0σ). If SH0ES is right, r_d must be 136.3 ± 2.1 Mpc.**
  **[Revised, §10]** With the GLS-weighted offset (0.0036): ΔM_B = 0.169 ± 0.033 (5.1σ; 5.0σ with the SN cross-covariance),
  r_d = 136.1 ± 2.0. H0 depends on node placement (67.8–70.4), but M_B does not (−19.4236 to −19.4263).

## 8. Tension budget

- Every combination of: anchor (EDR3; DR4 with the cluster-pinned zp; DR4 self-calibrated; DR4 cluster
  Cepheids) × NGC 5584 SN offset free or not × host variance component on or off. All are in
  `results/tension_budget.csv` and figure 4.
- Preferred: DR4 anchor with the cluster-pinned zp, 2007af offset free, host scatter. **H0 = 72.41 ± 1.08.**
  Tension:
  - 4.2σ vs Planck 2018;
  - 4.6σ vs SPT + ACT + Planck;
  - 3.6σ vs P-ACT-LB + DESI DR2;
  - 3.8σ vs the inverse ladder.

  The required r_d is 137.5 ± 2.2 Mpc.
- Most permissive combination: 71.80 ± 1.10, between 3.0σ and 3.6σ. **None of the data-driven corrections
  found here, alone or together, takes the tension below 3σ.**
- **[Revised, §10]** **This section is superseded.** The last sentence was refuted by the review: the table above already had
  2.98σ. The rebuilt budget is in §10.

## 9. Adversarial review

See `review/ADVERSARIAL_REVIEW.md`. Fixes made in response are listed in §10.

## 10. Changes after review

An independent adversarial review re-ran the code (`review/ADVERSARIAL_REVIEW.md`). Verdicts: C1, C4, C5, C6, C8 and
C9 confirmed with caveats; C2, C3 and C7 weakened; **C10 refuted as worded**. Every requested fix was made, as follows.
One point in the review is itself wrong, noted under C9.

- **C10, the tension budget (refuted).** "No combination below 3σ" is withdrawn. `code/tension_budget.py` was rewritten:
  - 6 MW anchors (below) × volume prior off/on (shift from `prior_test.py`) × SN 2007af {as is, Student-t host
    offsets (s = 0.075, ν = 4), offset freed} = 33 combinations;
  - the host scatter s is re-estimated by REML for every combination: 0.075 with 2007af as is, 0.030 with it freed.
    This removes the double counting the review found;
  - the inverse ladder is compared in M_B (node-independent), with an extra 0.0015 mag node systematic.

  Results (`results/tension_budget.csv`, figure 4):
  - H0 = 71.33–73.61;
  - minimum tension: Planck 2018 3.43σ, SPT+ACT+Planck 3.79σ, inverse ladder (M_B) 3.45σ, P-ACT-LB+DESI DR2 **2.74σ**;
  - 3 of 33 combinations fall below 3σ. All are against P-ACT-LB+DESI DR2 and all stack the self-calibrated DR4 zp with
    the toy volume prior (2.99 as is, 2.89 Student-t, 2.74 freed);
  - no single correction goes below 3σ (lowest: 3.35σ, the volume prior on EDR3);
  - preferred specification (DR4 field + cluster zp prior with the disagreement inflated, Student-t, no volume
    prior): **H0 = 73.05 ± 1.20; 4.3σ (Planck), 4.7σ (SPT+ACT+Planck), 3.8σ (P-ACT-LB+DESI DR2), 4.4σ (inverse ladder, M_B).**
- **C4, the anchor (relabelled, extended).** `code/anchor_v2.py` uses the R22 b and Z (which define the R22 MW row) and
  scales the DR4 errors by √(χ²/dof). The "zp pinned by cluster test" variant was a prior that lets zp float. It is
  renamed "combined" and gets a PDG scale factor for the 2.6σ field-versus-cluster disagreement. A truly fixed-zp
  variant was added. ΔM:

  | Variant | ΔM |
  |---|---|
  | zp free | −0.041 ± 0.026 |
  | combined | +0.007 ± 0.059 |
  | zp fixed at cluster value | +0.039 ± 0.020 |
  | zp fixed 0 | +0.018 ± 0.014 |
  | cluster Cepheids | +0.020 ± 0.022 |

  H0 with each anchor (2007af as is) ranges from 72.42 to 73.61.
- **C7, NIR (downgraded).** `code/nir_check.py` was rewritten:
  - the docstring was false (no MW or K corrections were applied); they now are;
  - 2013dy is excluded (its table row is inconsistent by −0.89 mag in J and −1.37 mag in H);
  - the CCM ratios are A_J/A_V = 0.282/0.299 and A_H/A_V = 0.190/0.194 for R_V = 3.1/3.6;
  - the test is now the distance-free colour deviation, which removes the shared μ_Ceph error.

  Result: B−J = +0.00 ± 0.13 and B−H = +0.08 ± 0.12, against dust predictions of +0.24 and +0.27. Dust alone is
  disfavoured at 1.5–1.9σ, not excluded. Caveat: B is standardized, NIR is not.
- **C6, host influence (statistics corrected).**
  - Exact p = 0.0019 (one-sided, chosen post hoc) or 0.0038 (two-sided); global significance about 2.9σ or less.
  - Σz² = 43.0 is over all 37 hosts; the other 36 give 27.9 (p = 0.83).
  - z = −3.0 to −3.9 under SN error-model variations.
  - JWST Cepheids relabelled as a photometry check.
  - The TRGB variant 31.95 would reduce the anomaly to about 1.3σ.
  - The SN-implied μ is 32.11, not 32.09 (`results/n5584_distances.csv`).
- **C2.** "Independent confirmation" removed; the result depends on the −59 µas DR4 tentative bias; the error is ±3.1;
  61 of 74 stars.
- **C3.**
  - 2.6σ, not 3σ.
  - Cluster-subset range −3.2 to −7.8 µas; V340 Nor is a 3.7σ outlier, without which −3.5 ± 2.8.
  - Cluster Cepheids at G > 9 show no faint excess (−4.1 ± 3.9), so the faint-field residual may not be a Gaia effect.
  - The EDR3 faint residual is +13.6 ± 4.6 (recomputed; the first version's +6.0 was not reproducible).
- **C5.**
  - `python code/prior_test.py` now writes every row: the pinned-zp test, plus a new truly fixed-zp test, −0.004.
  - "Pinned" rows are relabelled "zp prior".
  - The 2.8× shrinkage claim is dropped.
  - The reviewer's 0.011–0.016 mag method dependence and the absence of a selection function are stated.
- **C9.**
  - "Model-independent" becomes "flat, r_d-calibrated, agnostic about late-time H(z)".
  - The GLS-weighted SH0ES−Pantheon+ offset is 0.0036 (I recomputed it: Σw = 1.000 over the 77 light curves).
  - **The review applied this offset with the wrong sign.** M_B(R22) − 0.0036 = −19.2565 lies further from −19.425
    than −19.260 does, so ΔM_B = 0.169 ± 0.033 (5.1σ; 5.0σ with the cross-covariance), not 0.1615.
  - H0 node dependence (67.8–70.4) is reported; M_B is node-robust.
- **C1, C8, minor.**
  - C1 states the 10 µas zp prior and the 61-star reference.
  - C8: 61 of 77 light curves to reach 67.4, not 60.
  - `host_scatter.py` column relabelled bW_offset (it is q[41], not M_B).
  - `mwcal.py` docstring corrected (0.2 ln10).
  - `make_figures.py` figure 4 rebuilt for the new budget.
- **Not done.**
  - Standardized NIR magnitudes (stretch-corrected J/H) were not available in the table used.
  - A selection-function model for the prior test was not built.
  - The DR4 column semantics could not be checked against documentation.

## 11. Follow-up investigations (after the review)

Three open questions were left by RK-4. Each was tested once, with a stated hypothesis.

- **Is the faint-field Cepheid excess a Wesenheit reddening-law error?** (`code/faint_excess.py`)
  - *Hypothesis.* The cluster test never uses photometry, so a magnitude-space cause is allowed by it. A wrong
    Wesenheit coefficient R would bias reddened (distant, faint) Cepheids. It would also bias the MW anchor against the
    much less reddened extragalactic Cepheids.
  - *Test.* Add terms to the parallax-space likelihood (R22 b, Z): ΔR·(F555W−F814W), a colour-excess term, a G-linear
    parallax offset, an F160W-linear photometric term.
  - *Result.* No reddening signal. With zp fixed at the cluster value, ΔR = +0.020 ± 0.029 (DR4) and +0.029 ± 0.037
    (EDR3). The colour-excess term is +0.004 ± 0.032. **Hypothesis rejected.**
  - What fits best with the cluster zp is a brightness term, +0.028 ± 0.010 mag per F160W mag (DR4; EDR3 +0.052 ± 0.014).
    It is still worse than a free constant zp (χ² 104.9 vs 96.0, same number of parameters). A photometric
    non-linearity of that size (≈0.07 mag/dex) is excluded by the WFC3-IR count-rate calibration (≈0.008 mag/dex). The
    cluster Cepheids, whose distances come from cluster parallaxes, show at most +0.013 ± 0.013 (DR4) or +0.028 ± 0.014 (EDR3).
  - The excess stays unexplained. It may be a fluctuation shared by EDR3 and DR4 (the same stars, overlapping epochs),
    found after the split at G = 9 was chosen by looking at the residuals.
- **Which DR4 zero point do the other geometric anchors require?** (`code/anchor_consistency.py`)
  - Fit R22 without the MW rows and predict the MW zero point. N4258 + LMC predict ΔM = +0.012 ± 0.028 relative to the
    EDR3 row, i.e. DR4 field zp = **−1.4 ± 6.4 µas** (N4258 alone −10.6 ± 10.1, LMC alone +1.6 ± 8.0).
  - Three nearly independent estimates of the DR4 Cepheid zp therefore exist:
    - field self-calibration −11.5 ± 5.2 (main fit, §3; scaled). With R22 b, Z held fixed it is −13.8 ± 5.2;
    - cluster test +4.9 ± 3.4;
    - anchors −1.4 ± 6.4.

    Their weighted mean is −0.2 ± 2.6 µas (χ² = 7.0 for 2 dof), or −0.8 ± 2.6 (χ² = 9.1) with the −13.8 variant.
    The field value is the outlier: 2.5σ (2.9σ for the variant) from the other two combined, +3.5 ± 3.0.
  - This is close to trusting the DR4 tentative bias as published (zp = 0; ΔM = +0.018, H0 ≈ 73.2 in the budget).
- **Is the NGC 5584 anomaly in the distance or in the supernova?** (`code/n5584_resolve.py`)
  - Two more independent distances were found:
    - CCHP TRGB, HST plus archival JWST F090W: 31.845 ± 0.047 (Freedman+25, 2408.06153);
    - SH0ES JWST JAGB: the median of the method variants is 31.85, range 31.74–31.95 (Li+24, 2401.04777, read
      from their figure; not tabulated).
  - The SN-implied distance is 32.109 ± 0.076 (SN part of the error only). It is excluded as the galaxy's distance by
    the CCHP TRGB at 5.6σ and by the Cepheids at 6.5σ.
  - The SN is too faint by 0.26 ± 0.09 (2.9σ) against TRGB, 0.26 ± 0.11 (2.3σ) against JAGB, and 0.34 ± 0.09 (3.6σ)
    against the Cepheids. Only the fainter Li+24 TRGB variant reduces this to 1.4σ, and CCHP's own TRGB from the same
    JWST images does not support that variant.
  - **Conclusion:** the anomaly is in SN 2007af itself (intrinsically faint, or residual dust), not in the distance to
    NGC 5584. At most about 0.07 mag of it can be a Cepheid–TRGB offset for this host, consistent with CCHP's
    sample-mean offset of −0.025 ± 0.021.
- **Is SN 2007af's weight an artifact of its four light curves?**
  - In the R22 covariance, single-light-curve calibrators have errors as small as 0.084. The common component shared by
    duplicate light curves of the same SN is 0.065–0.08. So the intrinsic scatter (about 0.07) is treated as fully
    shared within each SN.
  - SN 2007af (σ_eff = 0.078) is weighted consistently with that model. The 2005df / 2005df_ANU pair is already
    correlated (0.54). **No covariance bookkeeping error.**
  - The REML host scatter (0.075 with 2007af, 0.030 without) is the data's own verdict that this model fits every
    calibrator except 2007af.
- **Attribution (missed earlier).** Freedman et al. (2025, CCHP; 2408.06153, Figs. of M_B) already noted that SN 2007af
  is the faintest and highest-weight SH0ES calibrator and that removing it lowers H0 by 0.6. RK-4's contribution is:
  - the exact, look-elsewhere-calibrated significance;
  - the mean-shift, NIR and distance tests;
  - the conclusion that the anomaly is in the SN.

  The identification itself is theirs.

## 12. Certified (exhaustive) host-deletion robustness

**Why.** C8's "7 of 37 hosts" came from greedy deletion, and the review's swap search confirmed it, but both are
heuristics. A certificate needs every subset evaluated exactly. There are 55.4 M subsets of ≤ 8 hosts, each an
exact GLS refit of a 3492-row system with a dense covariance.

**Structure that makes it feasible** (`code/certified_deletion.py`):
- The R22 covariance couples Cepheids of *different* SN hosts (and NGC 4258) through a single global rank-1 mode,
  C_cross = u uᵀ. The fit leaves residuals of 1e-10 against entries of up to 2.6e-3. The mode is mostly linear in
  the Cepheid metallicity (u ≈ 0.079 [O/H] + 0.012; rms residual 0.0027 vs rms u 0.014), so it looks like a
  metallicity-scale systematic.
- The only other cross-group term is a constant 1e-4 between the LMC ground and LMC HST samples, inside the anchor
  block.
- The SN block (calibrators + Hubble flow) is uncorrelated with every other row, and the MW rows and priors are
  diagonal.
- Writing C = B + u uᵀ and moving u into the model as a nuisance η ~ N(0, 1) makes B block-diagonal by host.
  Deleting host j then:
  - subtracts its Cepheid information exactly;
  - removes its SN light curves from the SN block by an exact downdate, H −= (PA)_Sᵀ P_SS⁻¹ (PA)_S;
  - drops μ_j.
- **Validation:** agrees with the direct refit (`robustness.solve_without`) to 6.5e-10 in H0 and σ(H0) on 40 random
  subsets of 1–8 hosts.
- **Throughput:** about 27,000 exact refits per second on 4 cores.

**Results** (`results/certified_deletion.csv`, `results/deletion_crossing_sets.csv`, `results/deletion_local_search.csv`)

The minima below are exact over every subset of ≤ 8 hosts (55.4 M exact refits).

| Reference | < 3σ needs | < 2σ needs |
|---|---|---|
| Planck (67.4 ± 0.5) | **exactly 7** (best 6-set 3.187; 6 of 10.3 M 7-sets cross, best 2.947) | **9–12** (no 8-set: best 2.710; swap search 2.109 at 11, 1.948 at 12) |
| SPT+ACT+Planck | **exactly 8** (best 7-set 3.244; 1 of 38.6 M 8-sets crosses, 2.995) | > 8 |
| P-ACT-LB+DESI DR2 | **exactly 4** (best 3-set 3.228; 1 of 66 k 4-sets crosses, 2.961) | **exactly 8** (2 of 38.6 M 8-sets) |

- The greedy H0-minimising path (NGC 5584, 3254, 5468, 3370, 1015, 3972, 1448, 3447) is the exact optimum for every
  k ≤ 8.
- **Every crossing subset of ≤ 8 hosts contains NGC 5584.** A scan restricted to subsets containing it reproduces the
  full-scan counts exactly (1, 6, 8, 357, 1, 2). Keep NGC 5584, and no deletion of up to 8 hosts brings the tension
  below 3σ against any reference.
- All six Planck-crossing 7-sets are NGC 5584 + 3254 + 3370 + 5468 + three of {1015, 1448, 2442, 3447, 3972}.
- The mock calibration (C8) is unchanged: beyond NGC 5584, the adversarial curve is what a homogeneous Gaussian
  ladder gives (p = 0.15).

**This closes the SH0ES audit** (decision of 15 Dec 2026). Further ladder-robustness work cannot identify the cause of
the tension, so the work moves to the solution space as a whole (rk-5).
