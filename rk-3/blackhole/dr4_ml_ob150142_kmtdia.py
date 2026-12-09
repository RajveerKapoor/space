"""OGLE-2015-BLG-0142 / KMT-2016-BLG-1369: parallax fit with our own KMTNet difference imaging (2015-2017) + Gaia G.

Datasets (no OGLE photometry):
  * Gaia DR4 G epoch photometry, without the two transits of 2018 Oct 1 (HJD 2458395.6) that are outliers in both
    the photometry and the astrometry (KMTNet review, S. Dong, Dec 2026; reproduced in dr4_ml_astro_outliers.py);
  * KMTNet CTIO, SAAO and SSO I-band difference photometry from the image stamps (kmt_dia.py), 2015 commissioning
    season (the rise) + 2016 (the decline) + 2017 (baseline); frames with FWHM > 7 pixels dropped.
Environment: SPLIT2015=1 gives each site's 2015 frames their own source and blend fluxes.
Model: point-source point-lens with annual parallax (dr4_ml_fit.Event); per-dataset source and blend fluxes; errors
rescaled per dataset; emcee. The astrometric Einstein radius is then refitted from the Gaia epoch astrometry along
each trajectory, with and without the two suspect transits (dr4_ml_astro), giving the lens-mass posterior.

usage: python dr4_ml_ob150142_kmtdia.py DIA_DIR ASTRO_CSV OUT_PREFIX [nstep]
"""
import os
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import dr4_ml_astro as A
import dr4_ml_fit as M
from dr4_ml_multi import Multi

SID = 4042386316815947648
T_SUSPECT = 2458395.6 - 2455197.5


def load_dia(path, fwhm_max=7.0, clip=5.0):
    """Quality cuts: seeing, transparency (photometric scale), local noise and kernel fit, relative to the site median."""
    d = pd.read_csv(path)
    d = d[np.isfinite(d.delta_flux) & (d.error > 0) & (d.fwhm_pix < fwhm_max)]
    season = (d.bjd_tdb > 2457388.5).astype(int)            # 2015 frames are from another part of the detector
    keep = np.zeros(len(d), bool)
    for sv in (0, 1):
        m = (season == sv).values
        g = d[m]
        keep[m] = ((g.scale > 0.6 * g.scale.median()) & (g.sig_pix < 1.6 * g.sig_pix.median())
                   & (g.kernel_chi2 < 1.5 * g.kernel_chi2.median())).values
    d = d[keep]
    t = d.bjd_tdb.values - 2455197.5
    return t, d.delta_flux.values, d.error.values


def datasets(dia_dir, pysis_dir=None, split=False):
    """Gaia G (without the 2018 Oct 1 transits) + KMTNet: our difference photometry for all seasons (optionally with
    2015 split off), or KMTNet's pySIS photometry for 2016 plus our difference photometry for the 2015 rise."""
    tg, fg, eg = M.load(SID)
    keep = np.abs(tg - T_SUSPECT) > 1.0
    sets = [("Gaia", tg[keep], fg[keep], eg[keep], True)]
    for code, site in (("KMTC", "CTIO"), ("KMTS", "SAAO"), ("KMTA", "SSO")):
        t, f, e = load_dia(os.path.join(dia_dir, f"KMT_{site}_I_dia.csv"))
        y15 = t < 2457388.5 - 2455197.5                  # before 2016 Jan 1
        if pysis_dir:
            from dr4_ml_multi import load_kmt
            sets.append((f"pySIS_{site}_2016", *load_kmt(os.path.join(pysis_dir, f"{code}22_I.pysis")), False))
            sets.append((f"KMT_{site}_2015", t[y15], f[y15], e[y15], False))
        elif split:
            sets.append((f"KMT_{site}_2015", t[y15], f[y15], e[y15], False))
            sets.append((f"KMT_{site}_2016-17", t[~y15], f[~y15], e[~y15], False))
        else:
            sets.append((f"KMT_{site}", t, f, e, False))
    return sets


def main(dia_dir, astro_csv, prefix, nstep=4000, nwalk=40):
    row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[SID]
    t0par = row.paczynski2_tmax
    sets = datasets(dia_dir, os.environ.get("PYSIS_DIR"), os.environ.get("SPLIT2015", "0") == "1")
    print("datasets:", [(s[0], len(s[1])) for s in sets], flush=True)
    J = Multi(SID, sets, t0par)
    # first pass: robust starting solutions, then clip 5-sigma outliers per dataset and refit
    sols = []
    for u0s in (0.08, -0.08, 0.2, -0.2):
        for pn0, pe0 in ((0, 0), (-0.05, 0.03), (0.05, -0.03), (-0.05, -0.03), (0.05, 0.03)):
            for tE in (180, 230, 300):
                try:
                    sols.append(least_squares(J.resid, [t0par, u0s, np.log(tE), pn0, pe0], loss="soft_l1",
                                              bounds=([t0par - 100, -2, 2, -2, -2], [t0par + 100, 2, 7, 2, 2])))
                except Exception:  # noqa: BLE001
                    pass
    sols.sort(key=lambda r: r.cost)
    best = sols[0]
    parts = J.parts(best.x)
    clean = []
    for s, p in zip(sets, parts):
        r = p[3]; sc = 1.4826 * np.median(np.abs(r))
        ok = np.abs(r) < 5 * max(sc, 1e-9)
        clean.append((s[0], s[1][ok], s[2][ok], s[3][ok], s[4]))
        print(f"  {s[0]}: clipped {np.sum(~ok)} of {len(ok)}", flush=True)
    J = Multi(SID, clean, t0par)
    sols = []
    for r0 in sols_init(best.x):
        try:
            sols.append(least_squares(J.resid, r0, bounds=([t0par - 100, -2, 2, -2, -2], [t0par + 100, 2, 7, 2, 2])))
        except Exception:  # noqa: BLE001
            pass
    sols.sort(key=lambda r: r.cost)
    seen = []
    for r in sols:
        key = (np.sign(r.x[1]), round(np.hypot(r.x[3], r.x[4]), 3))
        if key in seen:
            continue
        seen.append(key)
        print(f"  chi2 {2 * r.cost:.1f}: t0 {r.x[0]:.2f} u0 {r.x[1]:+.4f} tE {np.exp(r.x[2]):.1f} "
              f"piE (N,E) ({r.x[3]:+.4f}, {r.x[4]:+.4f}) |piE| {np.hypot(r.x[3], r.x[4]):.4f}", flush=True)
        if len(seen) >= 6:
            break
    best = sols[0]
    parts = J.parts(best.x)
    scales = [np.sqrt((p[3] ** 2).sum() / max(1, len(p[3]) - 4)) for p in parts]
    for s, p, k in zip(clean, parts, scales):
        print(f"  {s[0]}: n={len(p[3])} chi2={(p[3] ** 2).sum():.1f} scale={k:.2f} "
              f"fs={p[1]:.4g} fb={p[2]:.4g}", flush=True)
    J2 = Multi(SID, [(s[0], s[1], s[2], s[3] * k, s[4]) for s, k in zip(clean, scales)], t0par)
    rng = np.random.default_rng(5)
    # walkers around both u0 signs if the other sign is competitive (delta chi2 < 25 after rescaling)
    starts = [best.x]
    alt = [r for r in sols if np.sign(r.x[1]) != np.sign(best.x[1])]
    if alt and 2 * (alt[0].cost - best.cost) / np.mean(np.array(scales) ** 2) < 25:
        starts.append(alt[0].x)
        print(f"  the other u0 sign is within delta chi2 {2 * (alt[0].cost - best.cost) / np.mean(np.array(scales) ** 2):.1f}"
              " (rescaled); sampled too", flush=True)
    out = {}
    for k, x0 in enumerate(starts):
        p0 = []
        while len(p0) < nwalk:
            p = x0 + rng.normal(0, [0.2, 0.002, 0.005, 0.003, 0.003])
            if np.isfinite(J2.lnprob(p)):
                p0.append(p)
        S = emcee.EnsembleSampler(nwalk, 5, J2.lnprob)
        S.run_mcmc(np.array(p0), nstep, progress=False, skip_initial_state_check=True)
        ch = S.get_chain(discard=nstep // 2, thin=5, flat=True)
        lp = S.get_log_prob(discard=nstep // 2, thin=5, flat=True)
        out[k] = (ch, lp)
        np.save(f"{prefix}_chain{k}.npy", ch)
    ch = np.concatenate([out[k][0] for k in out])
    q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(4)
    piE = np.hypot(ch[:, 3], ch[:, 4])
    print(f"tE {q(np.exp(ch[:, 2]))}\nu0 {q(ch[:, 1])}\n|piE| {q(piE)}\npiE_N {q(ch[:, 3])}\npiE_E {q(ch[:, 4])}", flush=True)
    # Gaia blend fraction
    gi = 0; fsg = []
    for k in rng.choice(len(ch), 400, replace=False):
        pp = J2.parts(ch[k]); fsg.append(pp[gi][1] / (pp[gi][1] + pp[gi][2]))
    print(f"Gaia source fraction {q(np.array(fsg))}", flush=True)
    # astrometric theta_E along each trajectory, with and without the suspect transits
    tr = A.load_transits(astro_csv)
    e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
    proto = lambda t: M.Event(SID, t, np.ones_like(t), np.ones_like(t), t0par, False)
    sus = np.abs(tr.t.values - T_SUSPECT) < 1.0
    for label, sel in (("all transits", np.ones(len(tr), bool)), ("without the 2018-10-01 transits", ~sus)):
        th, pi = [], []
        for conv in ((-1, 1), (-1, -1), (1, 1), (1, -1)):
            for k in rng.choice(len(ch), 150, replace=False):
                X = A.design(tr, A.shift_dir(tr, proto, ch[k], conv))[sel]
                c, cov, chi = A.wls(X, tr.w.values[sel], e[sel])
                th.append((conv, c[5], np.sqrt(cov[5, 5]) * np.sqrt(max(1.0, chi / (sel.sum() - 6))), chi))
                pi.append(np.hypot(ch[k, 3], ch[k, 4]))
        T = pd.DataFrame(th, columns=["conv", "theta", "sig", "chi2"]); T["piE"] = pi
        # each convention weighted by its likelihood (chi2), as photometry cannot tell them apart
        wts = T.groupby("conv").chi2.median(); wts = np.exp(-0.5 * (wts - wts.min())); wts /= wts.sum()
        samples, piS = [], []
        for conv, g in T.groupby("conv"):
            n = int(round(wts[conv] * 2000))
            idx = rng.choice(len(g), n)
            samples.append(rng.normal(g.theta.values[idx], g.sig.values[idx])); piS.append(g.piE.values[idx])
        th_s = np.concatenate(samples); pi_s = np.concatenate(piS)
        Mass = np.where(th_s > 0, th_s / (8.144 * pi_s), 0)
        print(f"\ntheta_E ({label}): {q(th_s)} mas; convention weights {dict((str(k), round(v, 2)) for k, v in wts.items())}")
        print(f"  M {q(Mass)} Msun; P(M>3) = {np.mean(Mass > 3):.2f}; P(M>1.4) = {np.mean(Mass > 1.4):.2f}; "
              f"95% upper limit {np.percentile(Mass, 95):.2f} Msun", flush=True)
        np.save(f"{prefix}_mass_{'all' if 'all' in label else 'clean'}.npy", np.vstack([th_s, pi_s, Mass]))


def sols_init(x):
    out = [x]
    for du in (-1,):
        y = x.copy(); y[1] = -y[1]; out.append(y)
    for dp in ((0.01, 0.0), (-0.01, 0.0), (0.0, 0.01), (0.0, -0.01)):
        y = x.copy(); y[3] += dp[0]; y[4] += dp[1]; out.append(y)
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], int(a[3]) if len(a) > 3 else 4000)
