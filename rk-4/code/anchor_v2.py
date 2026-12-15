"""MW anchor variants for the tension budget (post-review): R22 slope/metallicity terms, chi2-scaled errors.

dM = M1(variant) - M1(EDR3 reference), both fitted with the R22 b = -3.2985, Z = -0.2166 that define the R22 MW row
(y[3208] = -5.9034).  Errors are scaled by sqrt(chi2/dof) when > 1.  The 'combined' variant (field data + cluster-test
prior on zp) gets an extra PDG-style scale factor because its two inputs disagree.
"""
import numpy as np, pandas as pd
from mwcal import load, fit

B22, Z22 = -3.2985, -0.2166
ZC, EZC = 0.0049, 0.0034      # cluster test, fit convention (zp = -(Cepheid - cluster)), mas


def variants():
    df = load(); df["p4"] = df.plx4 - df.zp4
    base = df[df.flag.isna() & df.p4.notna()]
    cl = pd.read_csv("/home/user/space/rk-4/data/cepheids/clusters_dr4.csv")
    kw = dict(b=B22, Z=Z22)
    ref = fit(base, base.plx_EDR3, base.e_plx_EDR3, **kw)
    out = {}

    def scaled(o):
        return o["eM1"] * np.sqrt(max(1.0, o["chi2"] / o["dof"]))

    o = fit(base, base.p4, base.eplx4, k=1.1, zp_prior=None, **kw)
    out["DR4 field, zp free"] = (o["M1"] - ref["M1"], scaled(o), "zp free")
    o = fit(base, base.p4 + ZC, base.eplx4, k=1.1, zp_prior=EZC, **kw)
    # PDG scale for the field-vs-cluster disagreement on zp (field zp free: see above)
    of = fit(base, base.p4, base.eplx4, k=1.1, zp_prior=None, **kw)
    zf, ezf = of["zp"], of["ezp"] * np.sqrt(of["chi2"] / of["dof"])
    chi = (zf - ZC * 1e3) ** 2 / (ezf ** 2 + (EZC * 1e3) ** 2)
    out["DR4 field + cluster-test zp prior (combined)"] = (o["M1"] - ref["M1"], scaled(o) * np.sqrt(max(1, chi)), "zp prior")
    o = fit(base, base.p4 + ZC, base.eplx4, k=1.1, zp_fixed=0, **kw)
    o2 = fit(base, base.p4 + ZC + EZC, base.eplx4, k=1.1, zp_fixed=0, **kw)
    out["DR4 field, zp fixed at cluster value"] = (o["M1"] - ref["M1"], np.hypot(scaled(o), o2["M1"] - o["M1"]), "zp fixed +4.9")
    o = fit(base, base.p4, base.eplx4, k=1.1, zp_fixed=0, **kw)
    out["DR4 field, zp fixed 0"] = (o["M1"] - ref["M1"], scaled(o), "zp fixed 0")
    e5 = np.sqrt(cl.e_stat4 ** 2 + 0.005 ** 2)
    o = fit(cl, cl.plx4, e5, zp_fixed=0, **kw)
    out["DR4 cluster Cepheids"] = (o["M1"] - ref["M1"], scaled(o), "cluster")
    return ref, out


if __name__ == "__main__":
    ref, out = variants()
    print("EDR3 reference (R22 b,Z): M1 = %.4f +- %.4f" % (ref["M1"], ref["eM1"]))
    rows = [dict(anchor=k, dM=v[0], sigma=v[1], mode=v[2]) for k, v in out.items()]
    df = pd.DataFrame(rows); print(df.round(4).to_string())
    df.to_csv("/home/user/space/rk-4/results/mw_anchor_v2.csv", index=False)
