"""Milky Way Cepheid calibration of the Leavitt law from Gaia parallaxes (Riess et al. 2021 method).

Model:  M_i = M1 + b (logP_i - 1) + Z [Fe/H]_i
        pi_phot,i = 10^(-0.2 (mHW_i - M_i - 10))   [mas]
        chi2 = sum (pi_obs,i - pi_phot,i + zp)^2 / s_i^2  (+ (zp/zp_prior)^2)
        s_i^2 = (k sigma_pi,i)^2 + (0.2 ln10 pi_phot,i)^2 (sigma_mHW,i^2 + sig_int^2)
zp is a residual parallax offset (mas) after the catalogue's own offset correction; zp<0 means the
corrected parallaxes are too large.  Errors from the inverse Hessian at the minimum (s_i iterated).
"""
import numpy as np, pandas as pd
from scipy.optimize import least_squares

LN = 0.2 * np.log(10)
D = "/home/user/space/rk-4/data/cepheids/"


def load():
    c = pd.read_csv(D + "riess2021_mw_cepheids.csv")
    g = pd.read_csv(D + "mw_cepheids_gaia.csv", dtype={"dr3_id": str, "dr4_id": str, "dr3_id_simbad": str})
    return c.merge(g, on="name", how="left")


def fit(df, plx, eplx, b=-3.26, Z=-0.17, zp_prior=0.010, free_bZ=False, sig_int=0.06, k=1.0,
        zp_fixed=None, feh="FeH", return_resid=False):
    d = df.assign(_p=np.asarray(plx, float), _e=np.asarray(eplx, float)).dropna(subset=["_p", "_e", "mHW", "logP"])
    m, s, lp, fe = d.mHW.values, d.e_mHW.values, d.logP.values - 1, d[feh].fillna(0).values
    p, e = d._p.values, k * d._e.values

    def model(th):
        M1, zp = th[0], (th[1] if zp_fixed is None else zp_fixed)
        bb, ZZ = (th[2], th[3]) if free_bZ else (b, Z)
        M = M1 + bb * lp + ZZ * fe
        return 10 ** (-0.2 * (m - M - 10)), zp

    th = [-5.9] + ([0.0] if zp_fixed is None else []) + ([b, Z] if free_bZ else [])
    for _ in range(6):  # iterate the parallax-dependent weights
        pp, _z = model(th)
        sig = np.sqrt(e ** 2 + (LN * pp) ** 2 * (s ** 2 + sig_int ** 2))

        def res(t):
            pp, zp = model(t)
            r = (p - pp + zp) / sig
            if zp_fixed is None and zp_prior is not None:
                r = np.append(r, zp / zp_prior)
            return r
        sol = least_squares(res, th, method="lm", xtol=1e-12, ftol=1e-12)
        th = sol.x
    J = sol.jac
    cov = np.linalg.inv(J.T @ J)
    chi2 = float(np.sum(res(th)[: len(p)] ** 2))
    out = dict(M1=th[0], eM1=np.sqrt(cov[0, 0]), N=len(p), chi2=chi2, dof=len(p) - len(th))
    if zp_fixed is None:
        out.update(zp=th[1] * 1e3, ezp=np.sqrt(cov[1, 1]) * 1e3, rho=cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1]))
    if free_bZ:
        out.update(b=th[-2], eb=np.sqrt(cov[-2, -2]), Z=th[-1], eZ=np.sqrt(cov[-1, -1]))
    if return_resid:
        pp, zp = model(th)
        d = d.assign(pi_phot=pp, resid=(d._p - pp + zp), sig=sig, z=(d._p - pp + zp) / sig)
        return out, d
    return out


def fmt(o):
    s = f"M1={o['M1']:.4f}±{o['eM1']:.4f}"
    if "zp" in o:
        s += f"  zp={o['zp']:+.1f}±{o['ezp']:.1f} µas (rho {o['rho']:+.2f})"
    if "b" in o:
        s += f"  b={o['b']:.3f}±{o['eb']:.3f} Z={o['Z']:.3f}±{o['eZ']:.3f}"
    return s + f"  chi2={o['chi2']:.1f}/{o['dof']} N={o['N']}"
