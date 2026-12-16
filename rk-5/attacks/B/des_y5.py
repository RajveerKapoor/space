"""DES-Y5 SN variant for Attack B (PREREG section 1). Drop-in replacement for cmb_pipeline.chi2_sn.

DES-SN5YR Hubble diagram: MU is given for an assumed absolute magnitude, so a free offset dM is profiled
analytically. The covariance is covsys_000 + diag(MUERR_FINAL^2), as in Cobaya's DESy5 likelihood and in
rk-5/code/age_factor_desy5.py.

Ladder with DES-Y5: the SH0ES M_B prior is on the Pantheon+ magnitude scale and cannot be applied to the DES-Y5 offset.
With this variant the ladder therefore enters as a Gaussian H0 prior N(73.04, 1.04) (SH0ES R22, H0 World Cup
convention). This is stated in RESULT.md whenever the variant is used.

Data: DES-SN5YR_HD.csv and covsys_000.txt from CobayaSampler/sn_data (DESY5/), fetched by
rk-5/code/fetch_cobaya_data.py into /home/user/cosmo_packages/data/sn_data/DESY5/. Not available in this container
until that fetch is approved.
"""
import numpy as np
import pandas as pd

DDIR = "/home/user/cosmo_packages/data/sn_data/DESY5/"
H0_LADDER = (73.04, 1.04)


class DESY5:
    def __init__(self, ddir=DDIR):
        d = pd.read_csv(ddir + "DES-SN5YR_HD.csv")
        with open(ddir + "covsys_000.txt") as fh:
            n = int(fh.readline())
        C = np.loadtxt(ddir + "covsys_000.txt", skiprows=1).reshape(n, n) + np.diag(d.MUERR_FINAL.values ** 2)
        self.z, self.zhel, self.mu = d.zHD.values, d.zHEL.values, d.MU.values
        self.Ci = np.linalg.inv(C)
        self.one = np.ones(len(self.z))
        self.F = self.one @ self.Ci @ self.one

    def chi2(self, bg):
        """bg: object with comoving_radial_distance(z) in Mpc (CAMB results or mfede_fit.Bg). Returns (chi2, dM)."""
        dl = (1 + self.zhel) * bg.comoving_radial_distance(self.z)
        r0 = self.mu - (5 * np.log10(dl) + 25)
        b = self.one @ self.Ci @ r0
        return float(r0 @ self.Ci @ r0 - b ** 2 / self.F), float(b / self.F)

    @staticmethod
    def ladder_chi2(H0):
        return ((H0 - H0_LADDER[0]) / H0_LADDER[1]) ** 2
