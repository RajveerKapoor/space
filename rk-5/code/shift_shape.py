"""Uniform-shift diagnostic: is the calibrator offset a shift of the whole SN M distribution, or a tail?

Calibrator M = m_b_corr - CEPH_DIST (rows averaged per SN). Hubble-flow M = m_b_corr - mu_IDL(z), where mu_IDL comes
from the K2 inverse-ladder geometry (DESI DR2 BAO + Pantheon+, r_d = 147.09). Compares location, scale, skew and the
shape after removing medians (KS), and checks for a trend of calibrator M with host distance.
"""
import sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, "/home/user/space/rk-5/code")
from kill_tests import Sub

m = Sub(); th, cov, chi2, dof = m.fit()
s = m.sn.copy(); dl = (1 + s.zHEL.values) * m.DM(th, s.zHD.values); s["M"] = s.m_b_corr.values - 5 * np.log10(dl) - 25
d = pd.read_csv("/home/user/space/rk-4/data/sn/Pantheon+SH0ES.dat", sep=r"\s+")
c = d[d.IS_CALIBRATOR == 1].copy(); c["M"] = c.m_b_corr - c.CEPH_DIST
cu = c.groupby("CID").agg(M=("M", "mean"), host_mu=("CEPH_DIST", "first")).reset_index()
hf = s[(s.zHD > 0.023) & (s.zHD < 0.15)]
rows = []
for n, x in [("calibrators (per SN)", cu.M), ("HF 0.023<z<0.15", hf.M), ("HF all", s.M)]:
    x = np.asarray(x)
    rows.append(dict(sample=n, N=len(x), mean=x.mean(), median=np.median(x), sd=x.std(), mad=1.4826 * np.median(abs(x - np.median(x))), skew=stats.skew(x)))
df = pd.DataFrame(rows); print(df.round(3).to_string(index=False))
ks = stats.ks_2samp(cu.M - np.median(cu.M), hf.M - np.median(hf.M))
r = stats.linregress(cu.host_mu, cu.M)
out = dict(median_shift=float(np.median(cu.M) - np.median(hf.M)), ks_D=float(ks.statistic), ks_p=float(ks.pvalue),
           slope_M_vs_mu=float(r.slope), slope_err=float(r.stderr), slope_p=float(r.pvalue))
print(out)
df.to_csv("/home/user/space/rk-5/results/shift_shape.csv", index=False)
pd.Series(out).to_csv("/home/user/space/rk-5/results/shift_shape_tests.csv")
