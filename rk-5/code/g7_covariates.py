"""G7: standardisation covariate shift between calibrators and Hubble-flow SNe (pre-registered in PLAN.md)."""
import sys
import numpy as np, pandas as pd

sys.path.insert(0, "/home/user/space/rk-5/code")
from kill_tests import Sub, M_CAL

m = Sub()
th, cov, chi2, dof = m.fit()
MB = th[-1]
s = m.sn.copy()
dl = (1 + s.zHEL.values) * m.DM(th, s.zHD.values)
s["r"] = s.m_b_corr.values - (MB + 5 * np.log10(dl) + 25)  # HF residual about the geometric (BAO) model
s["e"] = s.m_b_corr_err_DIAG
s["step"] = (s.HOST_LOGMASS >= 10).astype(float)
X = np.column_stack([np.ones(len(s)), s.c, s.x1, s.step])
W = 1 / s.e.values ** 2
A = X.T @ (X * W[:, None])
beta = np.linalg.solve(A, X.T @ (W * s.r.values))
eb = np.sqrt(np.diag(np.linalg.inv(A)) * max(1.0, np.sum(W * (s.r.values - X @ beta) ** 2) / (len(s) - 4)))

d = pd.read_csv("/home/user/space/rk-4/data/sn/Pantheon+SH0ES.dat", sep=r"\s+")
cal = d[d.IS_CALIBRATOR == 1].copy()
cal["step"] = (cal.HOST_LOGMASS >= 10).astype(float)
cal["M"] = cal.m_b_corr - cal.CEPH_DIST
cal["e"] = np.hypot(cal.m_b_corr_err_DIAG, 0.05)
wc = 1 / cal.e ** 2
diff = np.array([np.average(cal[k], weights=wc) - np.average(s[k], weights=W) for k in ("c", "x1", "step")])
shift = beta[1:] @ diff
eshift = np.sqrt(np.sum((eb[1:] * diff) ** 2))
print(f"M_IDL = {MB:.4f}")
print("HF residual slopes: c {:+.3f}+-{:.3f}, x1 {:+.4f}+-{:.4f}, mass step {:+.3f}+-{:.3f}".format(beta[1], eb[1], beta[2], eb[2], beta[3], eb[3]))
print("cal - HF covariate means (weighted): dc {:+.4f}, dx1 {:+.4f}, dstep {:+.3f}".format(*diff))
print(f"predicted calibrator shift from covariates: {shift:+.4f} +- {eshift:.4f} mag  (needed: 0.172)")

rows = []
for k, edges in (("c", [-0.4, -0.06, 0.0, 0.06, 0.4]), ("x1", [-4, -0.7, 0.0, 0.7, 4]), ("HOST_LOGMASS", [5, 9.7, 10.3, 10.7, 13])):
    for lo, hi in zip(edges[:-1], edges[1:]):
        hs = s[(s[k] >= lo) & (s[k] < hi)]
        cs = cal[(cal[k] >= lo) & (cal[k] < hi)]
        if len(cs) < 3:
            continue
        w = 1 / hs.e ** 2
        Mhf = MB + np.average(hs.r, weights=w)
        eMhf = np.hypot(1 / np.sqrt(w.sum()) * np.sqrt(max(1, np.sum(w * (hs.r - np.average(hs.r, weights=w)) ** 2) / (len(hs) - 1))), 0.016)
        wcs = 1 / cs.e ** 2
        Mc = np.average(cs.M, weights=wcs)
        eMc = 1 / np.sqrt(wcs.sum())
        D = Mc - Mhf
        rows.append(dict(var=k, bin=f"[{lo},{hi})", n_HF=len(hs), n_cal=len(cs), M_HF=Mhf, M_cal=Mc, Delta=D, eDelta=np.hypot(eMhf, eMc),
                         nsig=D / np.hypot(eMhf, eMc)))
df = pd.DataFrame(rows)
pd.set_option("display.width", 200)
print(df.round(3).to_string(index=False))
df.to_csv("/home/user/space/rk-5/results/g7_covariate_bins.csv", index=False)
pd.DataFrame([dict(slope_c=beta[1], e_c=eb[1], slope_x1=beta[2], e_x1=eb[2], step=beta[3], e_step=eb[3], dc=diff[0], dx1=diff[1],
                   dstep=diff[2], pred_shift=shift, e_pred_shift=eshift)]).to_csv("/home/user/space/rk-5/results/g7_covariate_shift.csv", index=False)
