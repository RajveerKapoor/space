"""Robustness of the dimensionless age factor A = H0 t0 to the SN sample: DES-SN5YR (DES-Y5) instead of Pantheon+.

Same free-form piecewise-linear H(z) as rk-4 inverse_ladder.Model, DESI DR2 BAO unchanged.
DES-Y5 Hubble diagram: MU (with an assumed M, so we fit an offset dM that absorbs it), covariance
= covsys_000 (systematics, from CobayaSampler/sn_data DESY5) + diag(MUERR_FINAL^2), as in Cobaya's DESy5 likelihood.
A = A_low(z<2.4) + tail (same tail bounds as age_factor.py).
Usage: python -I age_factor_desy5.py <dir with DES-SN5YR_HD.csv and covsys_000.txt>
"""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "/home/user/space/rk-4/code")
sys.path.insert(0, "/home/user/space/rk-5/code")
from inverse_ladder import Model, load_bao
from scipy.linalg import cholesky
from age_factor import a_low, GYR


class ModelDES(Model):
    def __init__(self, ddir, nodes=(0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4), zmin=0.0):
        self.nodes = np.array(nodes, float)
        self.bao, cb = load_bao()
        d = pd.read_csv(ddir + "/DES-SN5YR_HD.csv")
        with open(ddir + "/covsys_000.txt") as fh:
            n = int(fh.readline())
        cs = np.loadtxt(ddir + "/covsys_000.txt", skiprows=1).reshape(n, n) + np.diag(d.MUERR_FINAL.values ** 2)
        sel = d.zHD.values > zmin
        i = np.flatnonzero(sel)
        d = d.iloc[i].reset_index(drop=True)
        cs = cs[np.ix_(i, i)]
        self.sn = pd.DataFrame(dict(zHD=d.zHD.values, zHEL=d.zHEL.values, m_b_corr=d.MU.values))
        self.Wb = cholesky(np.linalg.inv(cb))
        self.Ws = cholesky(np.linalg.inv(cs))
        self.zg = np.linspace(0, 2.5, 5001)
        self.lcdm = False


def run(m, label, rng_seed=1):
    th, cov, chi2, dof = m.fit()
    rng = np.random.default_rng(rng_seed)
    S = rng.multivariate_normal(th, cov, 4000)
    vals = np.array([a_low(m, s) for s in S])
    Al, Ee = vals[:, 0], vals[:, 1]
    Alc = Al + (2 / 3) / (Ee * np.sqrt(1 - 0.06))
    Amax = Al + (2 / 3) / (Ee * np.sqrt(1 - 0.10))
    r = dict(sample=label, nsn=len(m.sn), chi2=chi2, dof=dof, A_low=Al.mean(), eA_low=Al.std(), E24=Ee.mean(),
             A_lcdm=Alc.mean(), eA=Alc.std(), A_max=Amax.mean(), eA_max=Amax.std(),
             t0_H0DN=np.mean(Alc * GYR / 73.50))
    print(json.dumps(r))
    return r


if __name__ == "__main__":
    ddir = sys.argv[1]
    rows = [run(ModelDES(ddir), "DES-Y5 (all)"), run(ModelDES(ddir, zmin=0.1), "DES-Y5 (z>0.1)")]
    pd.DataFrame(rows).to_csv("/home/user/space/rk-5/results/age_factor_sn/age_factor_desy5.csv", index=False)
