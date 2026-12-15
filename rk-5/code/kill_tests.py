"""Pre-registered kill tests K2 (local void / low-z M_B step) and K3 (SN host population). See rk-5/PLAN.md.

Both use the rk-4 model-independent inverse ladder: DESI DR2 BAO + Pantheon+ SNe, free-form piecewise-linear H(z),
flat geometry and distance duality. r_d is fixed at 147.09 Mpc, so M_B(IDL) is the SN absolute magnitude implied by
BAO geometry with the standard sound horizon.

Calibrator side (SH0ES R22): M_cal = -19.253 +- 0.029. Then dM = M_cal - M_IDL; the ladder value 73 needs dM = 0.
K2: SNe restricted to z > z_min. Low-z nodes collapse to H(0) plus the first node >= z_min, which leaves one free
    offset D_M(z_min). Physics confined to z < z_min cannot change M_IDL, and it cannot change M_cal either.
K3: Hubble-flow SNe restricted by host stellar mass (calibrator range, or a split at log M = 10).
"""
import sys
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.linalg import cholesky

sys.path.insert(0, "/home/user/space/rk-4/code")
import inverse_ladder as il

M_CAL, E_CAL = -19.253, 0.029
BASE_NODES = (0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4)


class Sub(il.Model):
    def __init__(self, zmin=0.023, mask_fn=None, nodes=None):
        self.bao, cb = il.load_bao()
        d = pd.read_csv(il.D + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
        n = int(open(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
        cov = np.loadtxt(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(n, n)
        sel = (d.zHD > zmin) & (d.IS_CALIBRATOR == 0)
        if mask_fn is not None:
            sel &= mask_fn(d)
        i = np.flatnonzero(sel.values)
        self.sn = d.iloc[i].reset_index(drop=True)
        cs = cov[np.ix_(i, i)]
        if nodes is None:
            nodes = [0.0] + [x for x in BASE_NODES[1:] if x >= max(zmin, 0.1) - 1e-9]
        self.nodes = np.array(nodes, float)
        self.Wb = cholesky(np.linalg.inv(cb))
        self.Ws = cholesky(np.linalg.inv(cs))
        self.zg = np.linspace(0, 2.5, 5001)
        self.lcdm = False

    def fit(self):
        th0 = list(68 * np.sqrt(0.31 * (1 + self.nodes) ** 3 + 0.69)) + [-19.4]
        r = least_squares(self.resid, th0, method="trf", x_scale="jac")
        J = r.jac
        cov = np.linalg.pinv(J.T @ J)
        return r.x, cov, float(np.sum(r.fun ** 2)), len(r.fun) - len(r.x)


def row(label, m):
    th, cov, chi2, dof = m.fit()
    MB, eMB = th[-1], np.sqrt(cov[-1, -1])
    dM = M_CAL - MB
    e = np.hypot(eMB, E_CAL)
    return dict(test=label, nSN=len(m.sn), M_IDL=MB, eM_IDL=eMB, dM=dM, e_dM=e, nsig=dM / e, chi2=chi2, dof=dof,
                rd_needed=il.RD0 * 10 ** (-dM / 5), nodes=" ".join(f"{x:g}" for x in m.nodes))


def main():
    rows = []
    for zmin in (0.023, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30, 0.40):
        rows.append(row(f"K2 zmin={zmin}", Sub(zmin=zmin)))
    lo, hi = 9.28, 10.85  # 10th-90th percentile of calibrator host log M (Pantheon+ HOST_LOGMASS)
    rows.append(row("K3 host logM in cal 10-90% [9.28,10.85]", Sub(mask_fn=lambda d: (d.HOST_LOGMASS >= lo) & (d.HOST_LOGMASS <= hi))))
    rows.append(row("K3 host logM >= 10", Sub(mask_fn=lambda d: d.HOST_LOGMASS >= 10)))
    rows.append(row("K3 host logM < 10", Sub(mask_fn=lambda d: (d.HOST_LOGMASS < 10) & (d.HOST_LOGMASS > 5))))
    df = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(df.round(4).to_string(index=False))
    df.to_csv("/home/user/space/rk-5/results/kill_tests_K2_K3.csv", index=False)


if __name__ == "__main__":
    main()
