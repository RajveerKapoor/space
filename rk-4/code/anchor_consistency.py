"""Third estimate of the DR4 Cepheid parallax zero point: the one the other geometric anchors require.

Fit the R22 system without the two MW rows (3207 HST parallaxes, 3208 Gaia), predict the MW row (M_H^W), and convert the
required shift of the MW zero point into the DR4 field zp through the slope dM1/dzp of the DR4 field fit (R22 b, Z).
"""
import numpy as np, pandas as pd
from shoes import ShoesSystem, ROWS
from faint_excess import prep, fit, ZC
from mwcal import load

S = ShoesSystem(); l = S.L[3208]
REF_EDR3 = -5.9213  # EDR3 61-star reference with R22 b, Z (anchor_v2.py)
out = []
for lab, drop in [("N4258 + LMC", []), ("N4258 only", ["lmc_ground_ceph", "lmc_hst_ceph"]), ("LMC only", ["n4258_ceph"])]:
    m = np.ones(len(S.y), bool); m[3207] = m[3208] = False
    for k in drop:
        a, b = ROWS[k]; m[a:b] = False
    q, Ai, _ = S.solve(mask=m)
    out.append(dict(anchors=lab, M_mw_pred=l @ q, e=np.sqrt(l @ Ai @ l), dM_vs_EDR3row=l @ q - S.y[3208]))
df = load(); df["p4"] = df.plx4 - df.zp4
base = df[df.flag.isna() & df.p4.notna()]
d4 = prep(base, base.p4, base.eplx4)
zs = np.array([-0.020, -0.010, 0.0, ZC, 0.010])
M1 = np.array([fit(d4, zp=z)[0]["M1"] for z in zs])
slope, icpt = np.polyfit(zs * 1e3, M1, 1)  # mag per uas
for o in out:
    need = REF_EDR3 + o["dM_vs_EDR3row"]
    o["zp_implied_uas"] = (need - icpt) / slope
    o["e_zp_uas"] = o["e"] / slope
    print(f"{o['anchors']:12s} predicted MW row {o['M_mw_pred']:.4f} +- {o['e']:.4f}; dM vs EDR3 row {o['dM_vs_EDR3row']:+.4f}; "
          f"implied DR4 zp {o['zp_implied_uas']:+.1f} +- {o['e_zp_uas']:.1f} uas")
print(f"dM1/dzp = {slope*1e3:.2f} mmag/uas")
pd.DataFrame(out).to_csv("/home/user/space/rk-4/results/anchor_consistency_zp.csv", index=False)
