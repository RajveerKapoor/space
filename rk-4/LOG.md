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
- DR4 field fits (61 stars) span M1 from −5.967 to −5.907, depending on how the offset is handled:

  | Offset treatment | M1 | zp (µas) | χ²/dof |
  |---|---|---|---|
  | zp prior 10 µas | −5.949 | −9.8 | 93/59 |
  | zp free | −5.957 ± 0.021 | −11.5 ± 4.2 | — |
  | zp fixed 0 | −5.907 ± 0.010 | 0 | — |

  χ²/dof = 1.6 means the DR4 errors for bright Cepheids are underestimated even after scaling by 1.1.
  Scaling by 1.3 or raising σ_int to 0.08 changes M1 by less than 0.002.
- Residuals at zp = 0: the 16 faint stars (G 9–12) sit +10.7 ± 2.9 µas above the PL prediction. EDR3 shows
  the same pattern (+6.0 ± 4.6), so it is a property of this sample, not of DR4. These faint stars are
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
  sample, not from Gaia.
- **Cluster-Cepheid calibration.**

  | Data | Offset | M1 | χ²/dof |
  |---|---|---|---|
  | DR4 | zp = 0 | −5.9034 ± 0.017 | 26.6/16 |
  | DR4 | zp free | −5.931 ± 0.043 | — |
  | EDR3 (R22b table) | zp = 0 | −5.898 | — (R22b: −5.890) |

- Every DR4 variant is in `results/mw_anchor_dr4_variants.csv` and figure 1. The anchor shift relative to
  the EDR3 calibration is −0.052 to +0.012 mag, apart from deliberately extreme subsets (G ≥ 9 only, at
  +0.106). The three-anchor H0 therefore lies between 72.28 and 73.23. **DR4 neither removes nor
  strengthens the tension.**

## 5. The distance-prior dispute

- Hierarchical marginal likelihood with a latent true parallax for each star, integrated on a grid, under
  three priors: flat in parallax, flat in distance modulus, and uniform in volume (∝ π⁻⁴).
- Shift in M1 (volume prior minus flat prior):

  | | EDR3 | DR4 |
  |---|---|---|
  | zp = 0 | −0.012 | −0.004 |
  | zp free | −0.071 (zp runs to −31 µas) | −0.040 |
  | zp pinned by the cluster test | −0.052 | **−0.019 (−0.28 in H0)** |

- **Conclusion.** Most of the Högås & Mörtsell shift is a degeneracy between the prior and a free zp, and
  it grows with the noise volume. With DR4 precision and the offset fixed externally, it is 2.8 times
  smaller and cannot move H0 by more than about 0.3. This supports the direction of Stiskalek, Riess et al.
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
  | Calibrator SN light curves | — | — | 60 of 77 |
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
- **Mean-shift test.** Add one free offset to the SN rows of a host: for NGC 5584, μ_SN − μ_Ceph =
  +0.337 ± 0.093 mag (3.6σ). SN 2007af is the faintest of the 43 calibrator SNe after standardization
  (M_B = −18.97; median −19.28).
- **Is it the Cepheids or the SN?** NGC 5584's Cepheid distance has been checked independently several times:
  - JWST Cepheids, JWST − HST = 0.02 ± 0.03 (2307.15806);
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
- **Distance revisited.** The JWST TRGB analysis of NGC 5584 (Li+24, 2408.00065, Table 3) has two Sobel peaks of
  nearly equal height:
  - the brighter gives μ = 31.80 ± 0.11;
  - with smoothing 0.10 the result is 31.95 ± 0.08 (Anand+24 also report the secondary edge).

  The SN asks for μ ≈ 32.09 ± 0.09. Against this, JWST Cepheids give 31.813 ± 0.020 and an independent HST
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

## 9. Adversarial review

See `review/ADVERSARIAL_REVIEW.md`. Fixes made in response are listed in §10.

## 10. Changes after review

(filled in below once the review is done)
