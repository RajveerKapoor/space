# rk-4 claims register (for adversarial review)

All numbers are reproducible from `rk-4/code/*.py` with the data in `rk-4/data/` and land in `rk-4/results/`.
H0 in km/s/Mpc. "R22" = Riess et al. 2022 SH0ES linear system (y = Lq + e, Cov C; 3492 rows, 47 params).

C1  Reproduction. GLS on the public R22 system gives H0 = 73.043 +- 1.007 (R22: 73.04 +- 1.01).
    R21 MW-Cepheid EDR3 calibration reproduced: M1 = -5.919 +- 0.022, zp = -14.4 +- 5.0 uas (R21 arXiv source: -5.915, -14 +- 6).
    (code/shoes.py, code/mwcal.py, code/dr4_variants.py)

C2  Gaia DR4 (released 2026-12-02) parallaxes of the 74 R21 Cepheids: debiased DR4 - L21-corrected EDR3 =
    -11.9 +- 2.7 uas (61 stars) -- independent confirmation of the R21 fitted EDR3 offset (-14 +- 6).
    (code/gaia_fetch.py, results/mw_anchor_dr4_variants.csv)

C3  DR4 cluster test (17 cluster Cepheids, R22b clusters, own DR4 membership): Cepheid(debiased) - cluster mean =
    -4.9 +- 3.4 uas, consistent with zero; the field self-calibrated zp (-11.5 +- 4.2) disagrees with it at ~3 sigma,
    driven by faint (G 9-12) field Cepheids that sit +10.7 +- 2.9 uas above the PL prediction (also in EDR3: +6.0 +- 4.6).
    (code/cluster_dr4.py, code/cluster_cepheids_dr4.py, code/cluster_offset.py)

C4  DR4 MW anchor: shift of the R22 MW zero-point is +0.0016 (field, zp pinned by cluster test), -0.041 (field, zp free),
    +0.012 (cluster Cepheids, zp 0) mag; three-anchor H0 range 72.37-73.20. DR4 does not remove the tension.

C5  Distance-prior debate (Hogas & Mortsell 2026 vs Stiskalek, Riess+ 2026): the volume-prior minus flat-parallax-prior
    shift in M1 is -0.071 (EDR3, zp free), -0.052 (EDR3, zp pinned), -0.040 (DR4, zp free), -0.019 (DR4, zp pinned by
    cluster test, = -0.28 km/s/Mpc).  Most of the H&M shift is a prior x free-zp degeneracy; DR4 + external zp shrinks it ~2.8x.
    (code/prior_test.py, results/prior_test.csv)

C6  Host influence. Deleting NGC 5584 (SN 2007af) lowers H0 by 0.678 +- 0.174 (z = -3.89); mean-shift test:
    mu_SN - mu_Ceph = +0.337 +- 0.093 mag (3.6 sigma). In 400 mocks drawn from the R22 covariance, min z <= -3.89 in
    p = 0.003 (look-elsewhere over 37 hosts included). The other 36 hosts are consistent with C (sum z^2 = 43.0, mock p = 0.21).
    NGC 5584's Cepheid distance is supported by JWST Cepheids (31.813 +- 0.020), an independent HST reanalysis (31.81 +- 0.05)
    and the brighter of two JWST TRGB Sobel peaks (31.80 +- 0.11), but the other JWST TRGB variant gives 31.95 +- 0.08 (Li+24),
    so a distance ~0.15-0.2 mag larger is not excluded (results/n5584_distances.csv). SN 2007af is the faintest calibrator
    (M_B = -18.97 vs median -19.28).
    (code/host_scatter.py, code/host_mismatch.py, results/host_influence.csv, results/host_mismatch.csv, results/host_scatter_mocks.csv)

C7  The anomaly is achromatic, so it is NOT a dust-standardization error (an earlier dust hypothesis is withdrawn).
    Relative to the other Cepheid-calibrated SNe of Galbany+23 (NIR peak magnitudes), 2007af is fainter by +0.32 (B, Pantheon+),
    +0.31 (J) and +0.23 (H) mag; host dust (A_V = 0.39) can account for only ~0.1 mag in J/H. Remaining explanations:
    a ~0.2-0.3 mag error in the NGC 5584 distance, or an intrinsically under-luminous SN. (code/nir_check.py, results/nir_2007af_check.csv)

C7b Robust (Student-t host offsets, EM; s = 0.05-0.10, nu = 1-8): NGC 5584 always gets the lowest weight (0.06-0.71; next
    lowest >= 0.31); H0 = 72.67-72.97 (-0.07 to -0.37). Hard removal (-0.61) is the extreme end. (code/host_robust.py)

C8  Finite-sample robustness. Greedy adversarial deletion: 7/37 hosts to bring tension with Planck (67.4 +- 0.5) below 3 sigma,
    12/37 below 2 sigma, 27/37 to reach 67.4. Calibrator light curves: 60/77. Hubble-flow SNe: >150/277 still leaves >1.5 sigma.
    Against 60 mocks the real curve exceeds the null at every k (p <= 0.05), with the excess set by the first deletion (NGC 5584).
    (code/robustness.py, code/robustness_mocks.py, results/greedy_*.log, results/host_deletion_mocks_s1.csv)

C9  Inverse ladder, model-independent H(z) (piecewise linear, 11 nodes), DESI DR2 BAO + Pantheon+ (STAT+SYS) + r_d = 147.09 +- 0.26:
    H0 = 67.56 +- 0.67, M_B = -19.425 +- 0.016. SH0ES M_B (Pantheon+ system) = -19.260 +- 0.029: Delta M_B = 0.165 +- 0.033 (5.0 sigma);
    required r_d = 136.3 +- 2.1 Mpc. (code/inverse_ladder.py, results/inverse_ladder.csv)

C10 Tension budget: combining DR4 anchor (cluster-pinned), NGC 5584 SN offset freed, and a host variance component
    (REML s = 0.075 mag): H0 = 72.41 +- 1.08; 4.2 sigma vs Planck 2018, 4.6 vs SPT+ACT+Planck, 3.6 vs P-ACT-LB+DESI DR2,
    3.8 vs the inverse ladder. Most permissive combination (DR4 zp free + above): 71.80 +- 1.10, 3.0-3.6 sigma.
    No combination of the data-driven corrections found here takes the tension below 3 sigma.
    (code/tension_budget.py, results/tension_budget.csv)
