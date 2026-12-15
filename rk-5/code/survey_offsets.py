"""G6 kill test: is the M_B mismatch a cross-survey SN photometric offset (legacy low-z vs modern surveys)?

Raised by Najera, Banik & Desmond 2026 (arXiv:2610.23657): Delta M_legacy = 0.065 +- 0.039 relative to DES.

Inverse ladder (DESI DR2 BAO, r_d = 147.09, free-form H(z)) with one M_B per survey group, so H(z) is shared.
Calibrator M_B per survey group is M_i = m_b_corr_i - CEPH_DIST_i (Pantheon+ rows, R22 Cepheid host distances).
Errors combine the SN diagonal error with an approximate 0.05 mag host-distance error.

For a group observing both calibrators and Hubble-flow SNe, Delta_s = M_cal,s - M_HF,s compares the two within one
photometric system, so any cross-survey zero-point offset cancels.
Pre-registered (PLAN.md, G6 addendum):
  KILL if Delta_s ~ 0.17 (consistent within 2 sigma) in every legacy system with >= 3 calibrators;
  SUPPORT if Delta_s is consistent with 0 in at least one system, and the systems disagree at >= 3 sigma.
"""
import sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.linalg import cholesky

sys.path.insert(0, "/home/user/space/rk-4/code")
import inverse_ladder as il

# Pantheon+ IDSURVEY -> group (names per the Pantheon+ release notes; tentative where marked)
GROUPS = {1: "SDSS", 4: "SNLS", 5: "CSP", 10: "DES", 15: "PS1", 150: "Foundation", 56: "SOUSA", 51: "LOSS", 57: "LOSS",
          61: "CfA", 62: "CfA", 63: "CfA", 64: "CfA", 65: "CfA", 66: "CfA", 50: "LOWZ", 18: "CNIa0.02",
          100: "HST", 101: "HST", 106: "HST"}


def load():
    d = pd.read_csv(il.D + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
    n = int(open(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
    cov = np.loadtxt(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(n, n)
    d["grp"] = d.IDSURVEY.map(GROUPS).fillna("other")
    return d, cov


class PerSurvey(il.Model):
    def __init__(self, d, cov, zmin=0.023):
        self.bao, cb = il.load_bao()
        sel = (d.zHD > zmin) & (d.IS_CALIBRATOR == 0)
        i = np.flatnonzero(sel.values)
        self.sn = d.iloc[i].reset_index(drop=True)
        self.Ws = cholesky(np.linalg.inv(cov[np.ix_(i, i)]))
        self.Wb = cholesky(np.linalg.inv(cb))
        self.nodes = np.array((0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4), float)
        self.zg = np.linspace(0, 2.5, 5001)
        self.lcdm = False
        self.groups = sorted(self.sn.grp.unique())
        self.gi = self.sn.grp.map({g: k for k, g in enumerate(self.groups)}).values

    def resid(self, th):
        nn = len(self.nodes)
        Ms = th[nn:]
        b = self.bao
        dm = self.DM(th, b.z.values) / il.RD0
        dh = il.C / self.H(th, b.z.values) / il.RD0
        dv = (b.z.values * dm ** 2 * dh) ** (1 / 3)
        pred = np.where(b.q == "DM_over_rs", dm, np.where(b.q == "DH_over_rs", dh, dv))
        rb = self.Wb @ (b.v.values - pred)
        s = self.sn
        dl = (1 + s.zHEL.values) * self.DM(th, s.zHD.values)
        rs = self.Ws @ (s.m_b_corr.values - (Ms[self.gi] + 5 * np.log10(dl) + 25))
        return np.concatenate([rb, rs])

    def fit(self):
        th0 = list(68 * np.sqrt(0.31 * (1 + self.nodes) ** 3 + 0.69)) + [-19.4] * len(self.groups)
        r = least_squares(self.resid, th0, method="trf", x_scale="jac")
        cov = np.linalg.pinv(r.jac.T @ r.jac)
        return r.x, cov


def main():
    d, cov = load()
    m = PerSurvey(d, cov)
    th, C = m.fit()
    nn = len(m.nodes)
    hf = pd.DataFrame(dict(grp=m.groups, M_HF=th[nn:], eM_HF=np.sqrt(np.diag(C))[nn:],
                           n_HF=[int((m.sn.grp == g).sum()) for g in m.groups],
                           zmed_HF=[m.sn.zHD[m.sn.grp == g].median() for g in m.groups]))
    c = d[d.IS_CALIBRATOR == 1].copy()
    c["M"] = c.m_b_corr - c.CEPH_DIST
    c["e"] = np.hypot(c.m_b_corr_err_DIAG, 0.05)
    rows = []
    for g, s in c.groupby("grp"):
        w = 1 / s.e ** 2
        rows.append(dict(grp=g, n_cal=len(s), M_cal=float((s.M * w).sum() / w.sum()), eM_cal=float(1 / np.sqrt(w.sum()))))
    cal = pd.DataFrame(rows)
    w = 1 / c.e ** 2
    print(f"all calibrator rows (approx, no GLS): M_cal = {(c.M * w).sum() / w.sum():.3f} +- {1 / np.sqrt(w.sum()):.3f}  (R22 GLS: -19.253 +- 0.029)")
    out = hf.merge(cal, on="grp", how="outer")
    out["Delta"] = out.M_cal - out.M_HF
    out["eDelta"] = np.hypot(out.eM_cal, out.eM_HF)
    out["nsig"] = out.Delta / out.eDelta
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))
    out.to_csv("/home/user/space/rk-5/results/survey_offsets.csv", index=False)


if __name__ == "__main__":
    main()
