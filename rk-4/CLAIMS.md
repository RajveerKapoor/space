# rk-4 claims register (revised after adversarial review)

All numbers are reproducible from `rk-4/code/*.py` with the data in `rk-4/data/` and land in `rk-4/results/`.
H0 in km/s/Mpc. "R22" = Riess et al. 2022 SH0ES linear system (y = Lq + e, Cov C; 3492 rows, 47 params).
The review that tested the first version is `review/ADVERSARIAL_REVIEW.md`. Each claim below states its review verdict
and what was changed. LOG.md §10 lists every change.

C1  Reproduction. [review: confirmed with caveats]
    GLS on the public R22 system gives H0 = 73.043 +- 1.007 (R22: 73.04 +- 1.01).
    R21 MW-Cepheid EDR3 calibration reproduced with R21's Gaussian zp prior (10 uas): 65 stars, M1 = -5.919 +- 0.022,
    zp = -14.4 +- 5.0 uas (R21: -5.915, -14 +- 6). Without the zp prior: -5.936 +- 0.024, zp = -19.3 +- 5.8.
    The DR4 comparisons use the 61 stars that have a DR4 5-parameter parallax: M1 = -5.9157 +- 0.0235, zp = -14.0 +- 5.2 (R21 b, Z),
    or M1 = -5.9213 +- 0.0235 with the R22 slope and metallicity terms (b = -3.299, Z = -0.217), which define the R22 MW row.
    (code/shoes.py, code/mwcal.py, code/dr4_variants.py, code/anchor_v2.py)

C2  Gaia DR4 (released 2026-12-02) parallaxes of 61 of the 74 R21 Cepheids. [review: weakened; reworded]
    Debiased DR4 - L21-corrected EDR3 = -11.9 +- 3.1 uas (error scaled by sqrt(chi2/dof) = sqrt(73.6/60)).
    This is consistent with R21's fitted EDR3 offset (-14 +- 6) but is NOT an independent confirmation: it is the difference of two
    bias models (DR4 tentative bias, median -59 uas for these stars, vs L21, about -21 uas) applied to overlapping data.
    Depending on which DR4 zero point is right (C3), the L21-corrected EDR3 parallaxes are too large by about 7 to 23 uas.
    13 stars are dropped: 9 flagged, and 4 (AP Pup, AP Sgr, R Mus, RV Sco) have only DR4 non-single-star solutions.
    (code/gaia_fetch.py, code/dr4_variants.py, results/mw_anchor_dr4_variants.csv)

C3  DR4 cluster test (17 cluster Cepheids, R22b clusters, own DR4 membership). [review: weakened; corrected]
    Cepheid(debiased) - cluster mean = -4.9 +- 3.4 uas (scaled). The subset range is -3.2 to -7.8 uas; without the 3.7-sigma outlier
    V340 Nor it is -3.5 +- 2.8. The field self-calibrated zp (-11.5 +- 4.2, or +-5.2 once scaled by its chi2/dof of 1.58) disagrees
    with the cluster value at 2.6 sigma (3.05 sigma unscaled).
    The field disagreement is driven by faint (G >= 9) field Cepheids, which sit +10.7 +- 2.9 uas above the PL prediction in DR4.
    EDR3 shows the same feature, larger: +13.6 +- 4.6 uas. The first version said +6.0 +- 4.6, a number no script reproduced.
    Cluster Cepheids at G > 9 show no such excess (-4.1 +- 3.9, N = 6). The faint-field excess may therefore not be a Gaia
    magnitude term (PL, photometry or metallicity-gradient effects in distant field Cepheids would also produce it).
    The cluster stars and the Cepheids carry almost the same DR4 tentative bias, so the test checks the bright-versus-faint
    bias difference, not the global DR4 offset.
    (code/cluster_dr4.py, code/cluster_cepheids_dr4.py, code/cluster_offset.py)

C4  DR4 MW anchor. [review: confirmed with caveats; variants relabelled and extended]
    ΔM of the R22 MW zero point relative to EDR3, with the R22 b and Z and errors scaled by sqrt(chi2/dof) (code/anchor_v2.py):
      DR4 field, zp free (self-calibrated)                 -0.041 +- 0.026
      DR4 field + cluster-test zp prior (combined; PDG scale factor for the 2.6-sigma disagreement)   +0.007 +- 0.059
      DR4 field, zp fixed at the cluster value (+4.9 uas)   +0.039 +- 0.020
      DR4 field, zp fixed at 0 (trust the tentative bias)   +0.018 +- 0.014
      DR4 cluster Cepheids                                   +0.020 +- 0.022 (mixes samples: in EDR3 cluster and field differ by +0.018)
    The first version's "zp pinned by cluster test" was the combined prior fit, not a fixed zp; it is relabelled.
    The H0 range across anchors, with SN 2007af as is and the REML host-scatter term, is 72.42 (zp free) to 73.61 (zp fixed at cluster).
    DR4 does not remove the tension: only the self-calibrated zp, which disagrees with the cluster test, lowers H0.
    (code/anchor_v2.py, results/mw_anchor_v2.csv, results/tension_budget.csv)

C5  Distance-prior debate (Hogas & Mortsell 2026 vs Stiskalek, Riess+ 2026). [review: confirmed with caveats]
    This is a toy decomposition with no selection function. Volume-prior minus flat-parallax-prior shift in M1:
      EDR3 zp free -0.071; EDR3 zp prior -4.7 +- 8.7 uas -0.052; DR4 zp free -0.040; DR4 zp prior +4.9 +- 3.4 -0.019;
      DR4 zp fixed at +4.9 -0.004; zp = 0: EDR3 -0.012, DR4 -0.004.
    Most of the shift comes from the prior x free-zp degeneracy: it is about 0.004 mag whenever zp is fixed.
    The earlier "~2.8x shrinkage" compared an 8.7 uas prior with a 3.4 uas prior, so it was not like-for-like. It is dropped.
    The review found that this hierarchical flat-pi M1 differs from the linearised mwcal fit by 0.011-0.016 mag, as large as the
    residual shift, so only the zp-degeneracy conclusion is robust.
    (code/prior_test.py, results/prior_test.csv; `python prior_test.py` now writes every row)

C6  Host influence: NGC 5584 (SN 2007af). [review: confirmed with caveats; statistics corrected]
    Deleting NGC 5584 lowers H0 by 0.678 +- 0.174 (z = -3.89). Mean-shift test: mu_SN - mu_Ceph = +0.337 +- 0.093 mag (3.6 sigma).
    Exact look-elsewhere probability over the 37 hosts under the R22 covariance (review, 4e6 draws): 0.0019 one-sided,
    0.0038 two-sided (400 mocks gave 0.003). The one-sided direction was chosen after seeing the data, and other statistics
    (REML, sum z^2, greedy deletion) and unit types (light curves, flow SNe) were also searched, so a fair global figure is about 2.9 sigma or less.
    Sum of z^2 over all 37 hosts = 43.0 (p = 0.23). Over the other 36 hosts = 27.9 (p = 0.83): they are consistent with C.
    Sensitivity to the SN error model: z = -3.0 to -3.9 (e.g. sigma_eff = 0.10 for 2007af gives deletion z = -3.32, shift z = 3.02).
    Removal mode does not matter: whole host -3.89, SN rows only -3.55, Cepheid rows only -3.98.
    NGC 5584 distances (results/n5584_distances.csv): an independent HST Cepheid reanalysis (31.81 +- 0.05) and the brighter of two JWST TRGB
    Sobel peaks (31.80 +- 0.11) agree with the R22 Cepheid distance (31.772 +- 0.052). JWST Cepheid photometry (31.813) is a differential
    check of the HST photometry, not an independent distance. The other JWST TRGB variant (31.95 +- 0.08, Li+24) would cut the anomaly
    to about 1.3 sigma, but CCHP's TRGB from the same JWST images gives 31.845 +- 0.047 (see C13). The SN-implied distance is 32.11.
    SN 2007af is the faintest of the 42 calibrator SNe (M_B = -18.97 vs median -19.28); Freedman+25 noted this first.
    (code/host_scatter.py, code/host_mismatch.py, results/host_influence.csv, results/host_mismatch.csv, results/host_scatter_mocks.csv)

C7  NIR test of the dust explanation. [review: weakened; downgraded]
    Relative to the other Cepheid-calibrated SNe of Galbany+23 (2013dy excluded: its table row is internally inconsistent),
    2007af is fainter by +0.31 (B, Pantheon+ standardized; scatter 0.14), +0.31 (J; 0.14) and +0.22 (H; 0.15) mag (MW extinction and
    K-corrections applied). These share the Cepheid-distance error and are not independent. The distance-free colour
    deviations are B-J = +0.00 +- 0.13 and B-H = +0.08 +- 0.12. Residual dust that explains the B excess predicts +0.24 to +0.25 (B-J) and
    +0.27 (B-H) for R_V = 3.1-3.6, so dust alone is disfavoured at only 1.5-1.9 sigma.
    Caveat: B is SALT2-standardized and the NIR peaks are not. The first version's "NOT a dust error" is withdrawn.
    Remaining explanations, none excluded: a 0.2-0.3 mag distance error, an intrinsically faint SN, or dust after all.
    (code/nir_check.py, results/nir_2007af_check.csv)

C7b Robust (Student-t host offsets, EM; s = 0.05-0.10, nu = 1-8). [not in the reviewed version]
    NGC 5584 always gets the lowest weight (0.06-0.71; the next lowest is >= 0.31). H0 = 72.67-72.97, so it changes by -0.07 to -0.37.
    Hard removal (-0.61) is the extreme end. (code/host_robust.py, results/host_robust_t.csv)

C8  Finite-sample robustness. [review: confirmed with caveats]
    CERTIFIED by exhaustive exact refits of all 55.4 M subsets of <= 8 hosts (code/certified_deletion.py; LOG section 12):
    exactly 7/37 hosts to bring the tension with Planck 2018 (67.4 +- 0.5) below 3 sigma; exactly 8 vs SPT+ACT+Planck; exactly 4 vs
    P-ACT-LB+DESI DR2 (exactly 8 for < 2 sigma). Below 2 sigma vs Planck needs 9-12 (exhaustive lower bound, swap-search upper bound).
    Every crossing subset of <= 8 hosts contains NGC 5584; greedy is the exact optimum for every k <= 8. 27/37 (greedy) to reach 67.4.
    Calibrator light curves: 61/77 to reach 67.4. Hubble-flow SNe: >150/277 still leaves >1.5 sigma.
    Against 60 mocks the real curve exceeds the null at every k (p <= 0.05, resolution 0.017), and the excess comes from the first deletion
    (NGC 5584): beyond it, p = 0.15.
    (code/robustness.py, code/robustness_mocks.py, results/greedy_*.log, results/host_deletion_mocks_s1.csv)

C9  Inverse ladder: flat, r_d-calibrated, agnostic about late-time H(z). [review: confirmed with caveats]
    Piecewise-linear H(z) (11 nodes), DESI DR2 BAO + Pantheon+ (STAT+SYS) + r_d = 147.09 +- 0.26. It assumes flatness, distance duality,
    the Planck LCDM r_d and Pantheon+ alone (no DES-5YR / Union3 cross-check).
    M_B = -19.425 +- 0.015, robust to node placement (-19.4236 to -19.4263).
    H0 = 67.56 +- 0.66 depends on the nodes (67.82-70.37; LCDM 68.73), so comparisons use M_B.
    SH0ES M_B on the Pantheon+ system = -19.2565 +- 0.029, using the GLS-weighted SH0ES-Pantheon+ offset of 0.0036 mag.
    Delta M_B = 0.169 +- 0.033: 5.1 sigma, or 5.0 sigma including the SN-systematic cross-covariance. Required r_d = 136.1 +- 2.0 Mpc.
    The review's "0.1615" applied the offset with the wrong sign: M_B(R22) - 0.0036 = -19.2565 is further from -19.425, not closer.
    (code/inverse_ladder.py, results/inverse_ladder.csv)

C10 Tension budget. [review: REFUTED as worded; rebuilt]
    The first version said "no combination ... takes the tension below 3 sigma". Its own table had 2.98 sigma, so that sentence is withdrawn.
    Rebuilt budget (code/tension_budget.py, results/tension_budget.csv, figures/fig4_tension_budget.png): 33 combinations =
    6 MW anchors (C4) x volume prior (C5) off/on x SN 2007af {as is, Student-t, offset freed}. The host scatter is re-estimated by REML for
    each combination: s = 0.075 with 2007af as is and 0.030 with it freed, which removes the double counting the review found.
    The inverse ladder is compared in M_B.
      H0 range: 71.33-73.61.
      Minimum tension over all 33: Planck 2018 3.43 sigma; SPT+ACT+Planck 3.79; inverse ladder (M_B) 3.45; P-ACT-LB+DESI DR2 2.74.
      3 of 33 combinations fall below 3 sigma, all against P-ACT-LB+DESI DR2 and all stacking DR4 zp free + volume prior
      (2.99 as is, 2.89 Student-t, 2.74 freed).
      Preferred specification (all DR4 information with the disagreement inflated; Student-t; no volume prior):
      H0 = 73.05 +- 1.20; 4.3 sigma vs Planck, 4.7 vs SPT+ACT+Planck, 3.8 vs P-ACT-LB+DESI DR2, 4.4 vs the inverse ladder in M_B.
    Statement that survives: no single correction found here brings the tension below 3 sigma against any reference (lowest single
    correction: 3.35 sigma, the volume prior on EDR3, vs P-ACT-LB+DESI DR2). Below 3 sigma needs at least two permissive choices
    stacked, and only against P-ACT-LB+DESI DR2: the self-calibrated DR4 zp (which disagrees with the cluster test at 2.6 sigma) plus the
    toy volume prior gives 2.99, and down-weighting SN 2007af as well gives 2.89-2.74.

C11 Faint-field Cepheid excess: not a reddening-law error. [follow-up; not reviewed]
    Wesenheit coefficient error dR = +0.020 +- 0.029 (DR4, zp fixed at cluster value), +0.029 +- 0.037 (EDR3); colour-excess term +0.004 +- 0.032.
    A brightness term (+0.028 +- 0.010 mag/mag) fits better than reddening but worse than a constant zp, and a photometric
    non-linearity of that size is excluded by the WFC3-IR count-rate calibration. The excess remains unexplained.
    (code/faint_excess.py, results/faint_excess_*.csv)

C12 DR4 Cepheid zero point from the other geometric anchors: -1.4 +- 6.4 uas (N4258 + LMC predict the MW row). [follow-up]
    Three estimates: field -11.5 +- 5.2 (main fit; -13.8 with R22 b, Z held fixed), cluster +4.9 +- 3.4, anchors -1.4 +- 6.4; weighted mean -0.2 +- 2.6 uas (chi2 7.0/2; -0.8 +- 2.6, chi2 9.1/2 with the -13.8 variant). The field value is the outlier, 2.5-2.9 sigma from the other two combined (+3.5 +- 3.0).
    This favours the published DR4 tentative bias (zp ~ 0; H0 ~ 73.2 in the tension budget).
    (code/anchor_consistency.py, results/anchor_consistency_zp.csv)

C13 The NGC 5584 anomaly is in SN 2007af, not in the distance. [follow-up]
    SN-implied mu = 32.109 +- 0.076 is excluded as the galaxy's distance by CCHP TRGB (31.845 +- 0.047, Freedman+25) at 5.6 sigma
    and by the Cepheids at 6.5 sigma. The SN is too faint by 0.26 +- 0.09 (TRGB), 0.26 +- 0.11 (JAGB, Li+24) and 0.34 +- 0.09 (Cepheids).
    The R22 covariance treats intrinsic SN scatter (~0.07) as shared by duplicate light curves, so 2007af's weight is consistent
    with the error model. Prior work: Freedman+25 already identified 2007af as the faintest, highest-weight calibrator (-0.6 in H0).
    (code/n5584_resolve.py, results/n5584_resolve.csv, results/n5584_distances.csv)
