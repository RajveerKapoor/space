"""Is SN 2007af also anomalous in the near-infrared?  (test of the dust hypothesis, C7)

NIR peak absolute magnitudes of the 19 Cepheid-calibrated SNe Ia of Galbany et al. 2023 (arXiv:2209.02546, Table 2;
mu_Ceph from R22, NIR photometry corrected for MW extinction and K-terms, *not* for host extinction).
Compare the deviation of 2007af from the other calibrators in J and H with its optical deviation (Pantheon+
m_b_corr - CEPH_DIST) for the same SNe.  Host dust: A_V = 0.39 +- 0.06 (Simon+07) -> A_J, A_H for R_V = 3.1 / 3.6
(Fitzpatrick-99-like ratios A_J/A_V ~ 0.28, A_H/A_V ~ 0.18).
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
        m = re.match(r"(\$-\$)?([\d.]+)\s*\((\d+)\)", s.replace(" ", " "))
        if not m:
            return np.nan, np.nan
        v = float(m.group(2)) * (-1 if m.group(1) else 1)
        return v, int(m.group(3)) / 1000
    MJ, eMJ = val(c[5]); MH, eMH = val(c[6])
    rows.append(dict(SN=sn, host=c[1], MJ=MJ, eMJ=eMJ, MH=MH, eMH=eMH))
nir = pd.DataFrame(rows)
p = pd.read_csv("/home/user/space/rk-4/data/sn/Pantheon+SH0ES.dat", sep=r"\s+")
p = p[p.IS_CALIBRATOR == 1].assign(SNb=lambda d: d.CID.str.replace("_comb", ""))
opt = p.groupby("SNb").apply(lambda d: (d.m_b_corr - d.CEPH_DIST).mean(), include_groups=False).rename("MB")
nir = nir.merge(opt, left_on="SN", right_index=True, how="left")

def dev(col, ecol=None, sig_int=0.0):
    o = nir[nir.SN != "2007af"].dropna(subset=[col])
    w = 1 / ((o[ecol] if ecol else 0) ** 2 + sig_int ** 2) if ecol or sig_int else np.ones(len(o))
    mu = np.sum(w * o[col]) / np.sum(w)
    sd = np.std(o[col], ddof=1)
    x = nir.loc[nir.SN == "2007af", col].values[0]
    return x - mu, sd, len(o)

out = []
for col, ecol, A in [("MB", None, None), ("MJ", "eMJ", (0.28, 0.28)), ("MH", "eMH", (0.18, 0.17))]:
    d, sd, n = dev(col, ecol, sig_int=0.12 if ecol else 0.0)
    r = dict(band=col, n_others=n, dev_2007af=d, scatter_others=sd, z=d / sd)
    if A:
        r["dev_after_host_dust_RV3.1"] = d - 0.39 * A[0]
        r["dev_after_host_dust_RV3.6"] = d - 0.39 * A[1]
    out.append(r)
res = pd.DataFrame(out)
print(nir.round(3).to_string())
print(res.round(3).to_string())
res.to_csv("/home/user/space/rk-4/results/nir_2007af_check.csv", index=False)
