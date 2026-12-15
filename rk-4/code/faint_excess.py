"""What drives the faint-field excess in the Gaia DR4 MW Cepheid PL fit?  (RK-4 follow-up, claim C3)

In DR4, the 16 field Cepheids with G >= 9 have parallaxes +10.7 +- 2.9 uas above the PL prediction (EDR3: +13.6 +- 4.6).
The 6 cluster Cepheids with G > 9 show no excess in the PL-free Cepheid-vs-cluster test.  Since that test never uses
photometry, a magnitude-space (photometric/PL) cause is allowed by it while a Gaia parallax cause is not.

Competing descriptions of the field residuals, each added to the R21 parallax-space likelihood (R22 b, Z):
  dR   : Wesenheit reddening coefficient error.  W_used = W_true + dR * C, C = F555W - F814W, of which only the
         colour-excess part E = C - C0(logP) differs between MW and extragalactic Cepheids.
  gE   : a term linear in the colour excess E (same as dR*E with the intrinsic part removed).
  kG   : a Gaia parallax offset linear in G (magnitude-dependent parallax bias).
  kpi  : a parallax offset linear in parallax (scale error).
  gH   : a photometric term linear in F160W (count-rate non-linearity residual).
  gFe  : metallicity term free.
Intrinsic colour C0 = 0.497 + 0.256 logP (Tammann, Sandage & Reindl 2003, V-I), used only to form E.
"""
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from mwcal import load

LN = 0.2 * np.log(10)
B22, Z22 = -3.2985, -0.2166
ZC = 0.0049  # cluster-test zp (mas, fit convention: zp>0 means debiased Cepheid parallaxes too small)


def prep(df, plx, eplx, k=1.1):
    d = df.assign(_p=np.asarray(plx, float), _e=k * np.asarray(eplx, float)).dropna(subset=["_p", "_e", "mHW"]).copy()
    d["C"] = d.F555W - d.F814W
    d["E"] = d.C - (0.497 + 0.256 * d.logP)
    d["lp"] = d.logP - 1
    return d


def fit(d, mag_terms=(), plx_terms=(), zp=None, b=B22, Z=Z22, sig_int=0.06):
    """mag_terms: columns X with m -> m - beta X;  plx_terms: columns Y with pi_obs + kappa Y.  zp None = free."""
    m, s, lp, fe, p, e = d.mHW.values, d.e_mHW.values, d.lp.values, d.FeH.fillna(0).values, d._p.values, d._e.values
    X = [d[c].values for c in mag_terms]; Y = [d[c].values for c in plx_terms]
    nz = 1 if zp is None else 0

    def model(t):
        mm = m - sum(t[1 + nz + i] * X[i] for i in range(len(X)))
        M = t[0] + b * lp + Z * fe
        pp = 10 ** (-0.2 * (mm - M - 10))
        off = (t[1] if zp is None else zp) + sum(t[1 + nz + len(X) + j] * Y[j] for j in range(len(Y)))
        return pp, off

    t = np.r_[-5.9, [0.0] * nz, [0.0] * (len(X) + len(Y))]
    for _ in range(6):
        pp, _o = model(t)
        sig = np.sqrt(e ** 2 + (LN * pp) ** 2 * (s ** 2 + sig_int ** 2))
        res = lambda u: (p - model(u)[0] + model(u)[1]) / sig
        sol = least_squares(res, t, method="lm", xtol=1e-12, ftol=1e-12); t = sol.x
    cov = np.linalg.inv(sol.jac.T @ sol.jac)
    chi2 = float(np.sum(res(t) ** 2)); dof = len(p) - len(t)
    names = ["M1"] + (["zp"] if zp is None else []) + list(mag_terms) + list(plx_terms)
    out = dict(N=len(p), chi2=chi2, dof=dof)
    for i, n in enumerate(names):
        out[n] = t[i]; out["e_" + n] = np.sqrt(cov[i, i])
    pp, off = model(t)
    return out, pd.Series((p - pp + off) * 1e3, index=d.index)  # residual in uas


def fmt(o, keys):
    return "  ".join(f"{k}={o[k]:+.4f}±{o['e_'+k]:.4f}" for k in keys if k in o) + f"  chi2={o['chi2']:.1f}/{o['dof']}"


if __name__ == "__main__":
    df = load(); df["p4"] = df.plx4 - df.zp4
    base = df[df.flag.isna() & df.p4.notna()]
    d4 = prep(base, base.p4, base.eplx4)
    d3 = prep(base, base.plx_EDR3, base.e_plx_EDR3, k=1.0)
    for lab, d in [("DR4", d4), ("EDR3", d3)]:
        print(f"\n=== {lab} field, N={len(d)} ===")
        print(d[["g4", "E", "C", "F160W", "FeH", "logP", "_p"]].corr().round(2).loc[["g4", "E", "F160W", "_p"], ["g4", "E", "F160W", "FeH", "logP", "_p"]])
        rows = []
        specs = [("zp free", {}, None), ("zp fixed cluster", {}, ZC),
                 ("zp free + gE", dict(mag_terms=("E",)), None), ("zp cluster + gE", dict(mag_terms=("E",)), ZC),
                 ("zp free + dR(C)", dict(mag_terms=("C",)), None), ("zp cluster + dR(C)", dict(mag_terms=("C",)), ZC),
                 ("zp free + kG", dict(plx_terms=("g9",)), None), ("zp cluster + kG", dict(plx_terms=("g9",)), ZC),
                 ("zp free + gH", dict(mag_terms=("H6",)), None), ("zp cluster + gH", dict(mag_terms=("H6",)), ZC),
                 ("zp cluster + gE + kG", dict(mag_terms=("E",), plx_terms=("g9",)), ZC)]
        d = d.assign(g9=d.g4 - 9, H6=d.F160W - 6)
        for name, kw, zp in specs:
            o, r = fit(d, zp=zp, **kw)
            o["spec"] = name; o["data"] = lab; rows.append(o)
            print(f"{name:24s} " + fmt(o, ["M1", "zp", "E", "C", "g9", "H6", "_p"]))
        pd.DataFrame(rows).to_csv(f"/home/user/space/rk-4/results/faint_excess_{lab}.csv", index=False)

    # Cluster Cepheids: the same photometric terms, but distances from the DR4 (or R22b EDR3) cluster parallaxes,
    # which never use the Cepheid's own Gaia parallax.  A photometric (magnitude-space) cause must show up here too.
    import re
    cl = pd.read_csv("/home/user/space/rk-4/data/cepheids/clusters_dr4.csv")
    ph = {}
    for l in open("/home/user/space/rk-4/data/cepheids/riess2022b_table2_photometry.tex"):
        c = [x.strip() for x in l.split("&")]
        if len(c) >= 10 and re.match(r"^[A-Z0-9]+-[A-Z]+$", c[0]):
            ph[c[0]] = dict(F555W=float(c[2]), F814W=float(c[4]), F160W=float(c[6]))
    cl = cl.join(pd.DataFrame(ph).T, on="cepheid")
    cl = cl.assign(_p=cl.plx4, _e=np.sqrt(cl.e_stat4 ** 2 + 0.005 ** 2), C=cl.F555W - cl.F814W, lp=cl.logP - 1)
    cl = cl.assign(E=cl.C - (0.497 + 0.256 * cl.logP), H6=cl.F160W - 6)
    rows = []
    for lab, d in [("DR4 cluster plx", cl), ("EDR3 cluster plx (R22b)", cl.assign(_p=cl.plx22, _e=cl.e_tot22))]:
        for name, kw in [("zp 0", {}), ("zp 0 + gH", dict(mag_terms=("H6",))), ("zp 0 + gE", dict(mag_terms=("E",)))]:
            o, _ = fit(d, zp=0.0, **kw); o.update(spec=name, data=lab); rows.append(o)
            print(f"{lab:24s} {name:12s} " + fmt(o, ["M1", "E", "H6"]))
    pd.DataFrame(rows).to_csv("/home/user/space/rk-4/results/faint_excess_clusters.csv", index=False)
