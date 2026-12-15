"""Is SN 2007af also anomalous in the near-infrared?  (test of the dust hypothesis, claim C7)

Input: Galbany et al. 2023 (arXiv:2209.02546) Table 2, NIR peak magnitudes of the Cepheid-calibrated SNe Ia.
The tabulated M_J, M_H equal m - mu_Ceph exactly: no MW-extinction, K-correction, stretch or host-dust correction is
applied (we add the tabulated A^MW and K terms ourselves; they change 2007af's deviation by < 0.02 mag).
The 2013dy row is internally inconsistent (M - (m - mu) = -0.89 in J, -1.37 in H), so 2013dy is excluded.
mu_Ceph is the R22 Cepheid distance, identical (to 0.002 mag) to Pantheon+ CEPH_DIST, so the B and J deviations share
the distance error.  The colour of the deviation, dev_B - dev_J, does not depend on the distance: that is the test.
Dust that explains the B excess predicts dev_B - dev_J = dev_B (1 - A_J/A_B).  CCM89: A_J/A_V = 0.282 (R_V 3.1),
0.299 (3.6); A_B/A_V = 1.324 (3.1), 1.278 (3.6).  Caveat: B is SALT2-standardized for stretch, NIR peaks are not.
"""
import re, numpy as np, pandas as pd

rows = []
for l in open("/home/user/space/rk-4/data/nir/galbany2023_tab_cal.tex"):
    if l.startswith("%") or l.count("&") < 10:
        continue
    c = [x.strip() for x in l.split("\\\\")[0].split("&")]
    sn = re.sub(r"\$\^\\dagger\$", "", c[0]).strip()
    if sn == "SN name":
        continue
    def val(s):
        m = re.match(r"(\$-\$)?([\d.]+)\s*\((\d+)\)", s)
        if not m:
            return np.nan, np.nan
        return float(m.group(2)) * (-1 if m.group(1) else 1), int(m.group(3)) / 1000
    def num(s):
        s = s.replace("$-$", "-").replace("$\\cdots$", "nan").strip()
        try:
            return float(s)
        except ValueError:
            return np.nan
    mu, _ = val(c[2]); mJ, _ = val(c[3]); mH, _ = val(c[4])
    rows.append(dict(SN=sn, host=c[1], mu=mu, mJ=mJ, mH=mH, AJ=num(c[7]), AH=num(c[8]), KJ=num(c[9]), KH=num(c[10])))
nir = pd.DataFrame(rows)
nir["MJ"] = nir.mJ - nir.AJ - nir.KJ.fillna(0) - nir.mu
nir["MH"] = nir.mH - nir.AH - nir.KH.fillna(0) - nir.mu
p = pd.read_csv("/home/user/space/rk-4/data/sn/Pantheon+SH0ES.dat", sep=r"\s+")
p = p[p.IS_CALIBRATOR == 1].assign(SNb=lambda d: d.CID.str.replace("_comb", ""))
opt = p.groupby("SNb").apply(lambda d: (d.m_b_corr - d.CEPH_DIST).mean(), include_groups=False).rename("MB")
nir = nir.merge(opt, left_on="SN", right_index=True, how="left")
nir["BmJ"] = nir.MB - nir.MJ
nir["BmH"] = nir.MB - nir.MH

oth = nir[(nir.SN != "2007af") & (nir.SN != "2013dy")]
x = nir[nir.SN == "2007af"].iloc[0]
out = []
for col in ["MB", "MJ", "MH", "BmJ", "BmH"]:
    o = oth[col].dropna()
    d = x[col] - o.mean(); sd = o.std(ddof=1)
    out.append(dict(quantity=col, n_others=len(o), dev_2007af=d, scatter_others=sd, z=d / sd))
res = pd.DataFrame(out).set_index("quantity")
dB = res.loc["MB", "dev_2007af"]
for rv, aj, ah, ab in [(3.1, 0.282, 0.190, 1.324), (3.6, 0.299, 0.194, 1.278)]:
    for q, ax in [("BmJ", aj), ("BmH", ah)]:
        pred = dB * (1 - ax / ab)
        res.loc[q, f"dust_pred_RV{rv}"] = pred
        res.loc[q, f"z_vs_dust_RV{rv}"] = (res.loc[q, "dev_2007af"] - pred) / res.loc[q, "scatter_others"]
print(nir[["SN", "host", "mu", "MB", "MJ", "MH"]].round(3).to_string())
print(res.round(3).to_string())
res.to_csv("/home/user/space/rk-4/results/nir_2007af_check.csv")
