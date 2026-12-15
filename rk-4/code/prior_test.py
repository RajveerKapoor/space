"""Does the distance prior matter? Hierarchical (latent true parallax) calibration of the MW Cepheid zero point
under three priors, with Gaia EDR3 and Gaia DR4 parallaxes.

  p(pi_obs, m_i | M1, zp) = Int dpi  P(pi) N(pi_obs + zp | pi, s_G) N(m_i | M_i + 10 - 5 log10 pi, s_m)
  priors P(pi):  'flat_pi' (∝ 1),  'flat_mu' (∝ 1/pi, flat in distance modulus),  'volume' (∝ pi^-4, uniform in space)
No selection function is applied: this is a toy decomposition that isolates the prior x zp interplay, not the full\nphysical model of Hogas & Mortsell 2026 or Stiskalek, Riess et al. 2026.  'zp prior' rows let zp float within the prior.
Expectation if the shift is a prior-volume artifact: |M(volume) - M(flat_pi)| shrinks roughly as the per-star
fractional distance variance, i.e. substantially from EDR3 to DR4.
"""
import numpy as np, pandas as pd
from scipy.optimize import minimize
from mwcal import load

GRID = np.linspace(np.log(0.03), np.log(4.0), 6000)  # log-parallax grid (mas)
PI = np.exp(GRID)
LOGPRIOR = {"flat_pi": GRID * 1.0, "flat_mu": GRID * 0.0, "volume": -3.0 * GRID}  # log P(pi) + log|dpi/dlnpi|


def loglike(theta, d, prior, zp_fixed=None, b=-3.26, Z=-0.17, sig_int=0.06):
    M1 = theta[0]
    zp = theta[1] if zp_fixed is None else zp_fixed
    M = M1 + b * (d.logP.values - 1) + Z * d.FeH.fillna(0).values
    sm = np.sqrt(d.e_mHW.values ** 2 + sig_int ** 2)
    sg = d._e.values
    mu_m = (M + 10)[:, None] - 5 * np.log10(PI)[None, :]
    lg = -0.5 * ((d._p.values[:, None] + zp - PI[None, :]) / sg[:, None]) ** 2 - np.log(sg)[:, None]
    lm = -0.5 * ((d.mHW.values[:, None] - mu_m) / sm[:, None]) ** 2 - np.log(sm)[:, None]
    lp = LOGPRIOR[prior][None, :]
    a = lg + lm + lp
    amax = a.max(axis=1, keepdims=True)
    # normalise the prior over the grid (same for all stars)
    lpn = np.log(np.trapezoid(np.exp(LOGPRIOR[prior] - LOGPRIOR[prior].max()), GRID)) + LOGPRIOR[prior].max()
    return np.sum(np.log(np.trapezoid(np.exp(a - amax), GRID, axis=1)) + amax[:, 0] - lpn)


def best(d, prior, zp_fixed=None, zp_prior=None, **kw):
    f = lambda t: -(loglike(t, d, prior, zp_fixed=zp_fixed, **kw)
                    - (0 if (zp_prior is None or zp_fixed is not None) else 0.5 * (t[1] / zp_prior) ** 2))
    x0 = [-5.9] if zp_fixed is not None else [-5.9, -0.01]
    r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
    # curvature for M1 error
    h = 1e-3
    x = r.x.copy(); st = np.zeros(len(x)); st[0] = h; fp = f(x + st); fm = f(x - st)
    e = 1 / np.sqrt(max((fp + fm - 2 * r.fun) / h ** 2, 1e-12))
    return r.x, e


def main():
    df = load(); df["p4"] = df.plx4 - df.zp4
    b = df[df.flag.isna() & df.p4.notna()].copy()
    out = []
    for lab, p, e in [("EDR3", b.plx_EDR3, b.e_plx_EDR3), ("DR4", b.p4, 1.1 * b.eplx4)]:
        d = b.assign(_p=p.values, _e=e.values)
        for zpmode in ["zp=0", "zp free"]:
            res = {}
            for prior in ["flat_pi", "flat_mu", "volume"]:
                x, eM = best(d, prior, zp_fixed=(0.0 if zpmode == "zp=0" else None))
                res[prior] = x
                out.append(dict(data=lab, zp_mode=zpmode, prior=prior, M1=x[0], eM1=eM,
                                zp=(x[1] * 1e3 if len(x) > 1 else 0.0)))
                print(f"{lab:5s} {zpmode:8s} {prior:8s} M1={x[0]:.4f}±{eM:.4f}" + (f" zp={x[1]*1e3:+.1f} µas" if len(x) > 1 else ""), flush=True)
            print(f"      shift volume - flat_pi = {res['volume'][0]-res['flat_pi'][0]:+.4f} mag;"
                  f" flat_mu - flat_pi = {res['flat_mu'][0]-res['flat_pi'][0]:+.4f}", flush=True)
    out = pd.DataFrame(out)
    out = pd.concat([out, pinned_zp_test(), fixed_cluster_zp_test()], ignore_index=True)
    out.to_csv("/home/user/space/rk-4/results/prior_test.csv", index=False)


def fixed_cluster_zp_test():
    """Prior shift with zp FIXED at the DR4 cluster value (+4.9 µas, fit convention)."""
    df = load(); df["p4"] = df.plx4 - df.zp4
    b = df[df.flag.isna() & df.p4.notna()].copy()
    d = b.assign(_p=(b.p4 + 0.0049).values, _e=(1.1 * b.eplx4).values)
    rows = []
    for prior in ["flat_pi", "flat_mu", "volume"]:
        x, eM = best(d, prior, zp_fixed=0.0)
        rows.append(dict(data="DR4", zp_mode="zp fixed +4.9", prior=prior, M1=x[0], eM1=eM, zp=4.9))
        print(f"DR4   zp fixed +4.9 {prior:8s} M1={x[0]:.4f}", flush=True)
    return pd.DataFrame(rows)


def pinned_zp_test():
    """Prior shift when the bright-star offset is constrained externally (Cepheid - cluster test)."""
    df = load(); df["p4"] = df.plx4 - df.zp4
    b = df[df.flag.isna() & df.p4.notna()].copy()
    rows = []
    # DR4: zp ~ N(+4.9, 3.4) µas (fit convention, from cluster_offset.py); EDR3: zp ~ N(-4.7, 8.7) from the EDR3 cluster test
    for lab, p, e, zc, ez in [("EDR3", b.plx_EDR3, b.e_plx_EDR3, -0.0047, 0.0087), ("DR4", b.p4, 1.1 * b.eplx4, 0.0049, 0.0034)]:
        d = b.assign(_p=(p + zc).values, _e=e.values)  # shift so the prior is centred on zero
        for prior in ["flat_pi", "flat_mu", "volume"]:
            x, eM = best(d, prior, zp_prior=ez)
            rows.append(dict(data=lab, zp_mode=f"zp prior {zc*1e3:+.1f}±{ez*1e3:.1f}", prior=prior, M1=x[0], eM1=eM, zp=(x[1] + zc) * 1e3))
            print(f"{lab:5s} pinned-zp {prior:8s} M1={x[0]:.4f} zp={(x[1]+zc)*1e3:+.1f} µas", flush=True)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    main()
