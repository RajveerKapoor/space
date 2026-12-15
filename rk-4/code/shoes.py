"""The SH0ES R22 distance ladder as a linear system y = L q + e, Cov(e) = C (Riess et al. 2022 data release).

Parameter 46 is 5 log10 H0. Row 3208 is the MW Cepheid zero point M_H^W from Gaia EDR3 (R21, -5.9034 +- 0.025);
row 3207 is the HST-parallax MW constraint (-5.804 +- 0.082).
"""
import numpy as np
from astropy.io import fits

P = "/home/user/space/rk-4/data/shoes/"
NAMES = {37: "dmu_N4258", 38: "M_H^W", 39: "dmu_LMC", 40: "mu_M31", 41: "b_W-(-3.285)", 42: "M_B", 43: "Z_W",
         44: "unused", 45: "zp_ground_LMC", 46: "5logH0"}
ROWS = dict(sn_host_ceph=(0, 2150), n4258_ceph=(2150, 2593), m31_ceph=(2593, 2648), lmc_ground_ceph=(2648, 3061),
            lmc_hst_ceph=(3061, 3130), sn_calib=(3130, 3207), mw_hst_plx=(3207, 3208), mw_gaia=(3208, 3209),
            priors=(3209, 3215), sn_flow=(3215, 3492))


class ShoesSystem:
    def __init__(self):
        self.y = fits.getdata(P + "ally_shoes_ceph_topantheonwt6.0_112221.fits").astype(float)
        self.L = fits.getdata(P + "alll_shoes_ceph_topantheonwt6.0_112221.fits").astype(float).T
        self.C = fits.getdata(P + "allc_shoes_ceph_topantheonwt6.0_112221.fits").astype(float)
        self.Ci = np.linalg.inv(self.C)

    def solve(self, y=None, mask=None, C=None):
        y = self.y if y is None else y
        if mask is None and C is None:
            Ci, L = self.Ci, self.L
        else:
            m = np.ones(len(y), bool) if mask is None else mask
            CC = (self.C if C is None else C)[np.ix_(m, m)]
            Ci, L, y = np.linalg.inv(CC), self.L[m], y[m]
        A = L.T @ Ci @ L
        Ai = np.linalg.pinv(A)
        q = Ai @ L.T @ Ci @ y
        r = y - L @ q
        return q, Ai, float(r @ Ci @ r)

    @staticmethod
    def h0(q, Ai):
        H = 10 ** (q[46] / 5)
        return H, H * np.log(10) / 5 * np.sqrt(Ai[46, 46])

    def h0_with_mw(self, M_mw, sig_mw=None, only_mw=False):
        y = self.y.copy(); y[3208] = M_mw
        C = None
        if sig_mw is not None:
            C = self.C.copy(); C[3208, 3208] = sig_mw ** 2
        mask = None
        if only_mw:
            mask = np.ones(len(y), bool)
            for k in ("n4258_ceph", "lmc_ground_ceph", "lmc_hst_ceph"):
                a, b = ROWS[k]; mask[a:b] = False
        if C is not None and mask is None:
            mask = np.ones(len(y), bool)
        q, Ai, chi2 = self.solve(y=y, mask=mask, C=C)
        return self.h0(q, Ai)
