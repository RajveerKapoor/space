"""T1 (pre-registered in PLAN.md): time-transition in SN Ia luminosity (class L5, time-like).

Model A: one M for non-calibrators plus a free calibrator offset delta (the "method offset" null).
Model B(D_t): M = M0 + Delta*[D < D_t] for every row, with no method offset. D is the Cepheid distance for
calibrators and the inverse-ladder distance for non-calibrators.
Both are linear GLS fits with the released Pantheon+SH0ES STAT+SYS covariance. The geometry for non-calibrators is
the K2 inverse-ladder best fit (DESI DR2 BAO + Pantheon+ z>0.023, r_d = 147.09).
"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "/home/user/space/rk-5/code")
sys.path.insert(0, "/home/user/space/rk-4/code")
import inverse_ladder as il
from kill_tests import Sub

OUT = "/home/user/space/rk-5/results/"


def gls(y, X, Cinv):
    F = X.T @ Cinv @ X
    b = np.linalg.solve(F, X.T @ Cinv @ y)
    r = y - X @ b
    return b, np.linalg.inv(F), float(r @ Cinv @ r)


def main(pv_scale=1.0, zlo=0.003, zhi=0.15):
    m = Sub(zmin=0.023)
    th, _, _, _ = m.fit()
    d = pd.read_csv(il.D + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
    n = int(open(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
    cov = np.loadtxt(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(n, n)
    cal = (d.IS_CALIBRATOR == 1).values
    nc = (~cal) & (d.zHD > zlo).values & (d.zHD < zhi).values
    idx = np.flatnonzero(cal | nc)
    s = d.iloc[idx].reset_index(drop=True)
    C = cov[np.ix_(idx, idx)].copy()
    isc = (s.IS_CALIBRATOR == 1).values
    if pv_scale != 1.0:
        add = (pv_scale ** 2 - 1) * s.m_b_corr_err_VPEC.values ** 2
        C[np.diag_indices_from(C)] += np.where(isc, 0.0, add)
    Cinv = np.linalg.inv(C)
    DMz = m.DM(th, s.zHD.values)
    mu = np.where(isc, s.CEPH_DIST.values, 5 * np.log10((1 + s.zHEL.values) * DMz) + 25)
    Dist = np.where(isc, 10 ** ((s.CEPH_DIST.values - 25) / 5), DMz)
    y = s.m_b_corr.values - mu
    one = np.ones(len(y))
    bA, cA, chiA = gls(y, np.c_[one, isc.astype(float)], Cinv)
    rows = []
    # Non-calibrator-only subset (for the direct step on the redshift Hubble diagram)
    j = np.flatnonzero(~isc)
    Cn_inv = np.linalg.inv(C[np.ix_(j, j)])
    for Dt in np.r_[np.arange(10, 100, 2.5), np.arange(100, 301, 10)]:
        after = (Dist < Dt).astype(float)
        bB, cB, chiB = gls(y, np.c_[one, after], Cinv)
        nn = int(after[j].sum())
        if 3 <= nn <= len(j) - 3:
            bn, cn, _ = gls(y[j], np.c_[one[j], after[j]], Cn_inv)
            dn, edn = bn[1], np.sqrt(cn[1, 1])
        else:
            dn = edn = np.nan
        rows.append(dict(D_t=Dt, n_cal_after=int(after[isc].sum()), n_nc_after=nn, Delta_B=bB[1], eDelta_B=np.sqrt(cB[1, 1]),
                         dchi2_B_minus_A=chiB - chiA, Delta_nc=dn, eDelta_nc=edn,
                         nc_pull_vs_0172=(0.172 - dn) / edn if edn == edn else np.nan))
    df = pd.DataFrame(rows)
    tag = f"pv{pv_scale:g}"
    df.to_csv(OUT + f"t1_transition_{tag}.csv", index=False)
    print(f"[{tag}] rows: {len(y)} ({isc.sum()} calibrator rows, {len(j)} non-cal rows {zlo}<z<{zhi})")
    print(f"Model A: M_nc = {bA[0]:.4f} +- {np.sqrt(cA[0,0]):.4f}, calibrator offset delta = {bA[1]:.4f} +- {np.sqrt(cA[1,1]):.4f}, chi2 = {chiA:.2f}")
    print("Calibrator max distance (Mpc):", round(Dist[isc].max(), 1))
    pd.set_option("display.width", 200)
    print(df.round(3).to_string(index=False))
    best = df.loc[df.dchi2_B_minus_A.idxmin()]
    print(f"min dchi2(B-A) = {best.dchi2_B_minus_A:.2f} at D_t = {best.D_t} Mpc (Delta_B = {best.Delta_B:.3f} +- {best.eDelta_B:.3f})")
    verdict = "KILLED" if df.dchi2_B_minus_A.min() >= 9 else ("SURVIVES" if df.dchi2_B_minus_A.min() < 4 else "INCONCLUSIVE")
    print("T1 verdict:", verdict)
    return df


if __name__ == "__main__":
    main(1.0)
    main(2.0)
