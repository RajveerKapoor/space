"""Model-independent inverse distance ladder: DESI DR2 BAO + Pantheon+ SNe with a free-form expansion history.

H(z) is piecewise linear between nodes (no dark-energy model); flat geometry and distance duality assumed.
The data fix only the combination invariant under  H -> lam H, r_d -> r_d/lam, M_B -> M_B + 5 log10 lam:
    I = M_B + 5 log10(r_d / 147.09 Mpc).
We fit with r_d fixed at 147.09 Mpc (any value would do) and report M_B(r_d) = I - 5 log10(r_d/147.09),
H0(r_d) and r_d required by a given M_B.
"""
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.linalg import cho_factor, cho_solve, cholesky

C = 299792.458
D = "/home/user/space/rk-4/data/"
RD0 = 147.09


def load_bao():
    m = pd.read_csv(D + "bao/desi_gaussian_bao_ALL_GCcomb_mean.txt", sep=r"\s+", comment="#", names=["z", "v", "q"])
    cov = np.loadtxt(D + "bao/desi_gaussian_bao_ALL_GCcomb_cov.txt")
    return m, cov


def load_sn(zmin=0.023, zmax=10):
    d = pd.read_csv(D + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
    n = int(open(D + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
    cov = np.loadtxt(D + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(n, n)
    sel = (d.zHD > zmin) & (d.zHD < zmax) & (d.IS_CALIBRATOR == 0)
    i = np.flatnonzero(sel.values)
    return d.iloc[i].reset_index(drop=True), cov[np.ix_(i, i)]


class Model:
    def __init__(self, nodes=(0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4), zmin=0.023, lcdm=False):
        self.nodes = np.array(nodes, float)
        self.bao, cb = load_bao()
        self.sn, cs = load_sn(zmin)
        self.Wb = cholesky(np.linalg.inv(cb))
        self.Ws = cholesky(np.linalg.inv(cs))
        self.zg = np.linspace(0, 2.5, 5001)
        self.lcdm = lcdm

    def H(self, th, z):
        if self.lcdm:
            H0, Om = th[0], th[1]
            return H0 * np.sqrt(Om * (1 + z) ** 3 + 1 - Om)
        return np.interp(z, self.nodes, th[: len(self.nodes)])

    def DM(self, th, z):
        hg = self.H(th, self.zg)
        I = np.concatenate([[0], np.cumsum(0.5 * (1 / hg[1:] + 1 / hg[:-1]) * np.diff(self.zg))]) * C
        return np.interp(z, self.zg, I)

    def resid(self, th):
        MB = th[-1]
        b = self.bao
        dm = self.DM(th, b.z.values) / RD0
        dh = C / self.H(th, b.z.values) / RD0
        dv = (b.z.values * dm ** 2 * dh) ** (1 / 3)
        pred = np.where(b.q == "DM_over_rs", dm, np.where(b.q == "DH_over_rs", dh, dv))
        rb = self.Wb @ (b.v.values - pred)
        s = self.sn
        dl = (1 + s.zHEL.values) * self.DM(th, s.zHD.values)
        rs = self.Ws @ (s.m_b_corr.values - (MB + 5 * np.log10(dl) + 25))
        return np.concatenate([rb, rs])

    def fit(self):
        th0 = [68.0, 0.31, -19.4] if self.lcdm else list(68 * np.sqrt(0.31 * (1 + self.nodes) ** 3 + 0.69)) + [-19.4]
        r = least_squares(self.resid, th0, method="lm", x_scale="jac")
        J = r.jac
        cov = np.linalg.inv(J.T @ J)
        return r.x, cov, float(np.sum(r.fun ** 2)), len(r.fun) - len(r.x)


def summary(lcdm=False, zmin=0.023):
    m = Model(lcdm=lcdm, zmin=zmin)
    th, cov, chi2, dof = m.fit()
    MB, eMB = th[-1], np.sqrt(cov[-1, -1])
    H0, eH0 = th[0], np.sqrt(cov[0, 0])
    return dict(model="LCDM" if lcdm else "free H(z)", zmin=zmin, MB_at_rd147=MB, eMB=eMB, H0_at_rd147=H0, eH0=eH0,
                chi2=chi2, dof=dof, nSN=len(m.sn), extra=(th[1] if lcdm else np.nan), rho_H0_MB=cov[0, -1] / np.sqrt(cov[0, 0] * cov[-1, -1]))


if __name__ == "__main__":
    rows = [summary(lcdm=True), summary(lcdm=False), summary(lcdm=False, zmin=0.01), summary(lcdm=False, zmin=0.05)]
    df = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    print(df.round(4).to_string())
    df.to_csv("/home/user/space/rk-4/results/inverse_ladder.csv", index=False)
