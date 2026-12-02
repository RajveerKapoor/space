"""OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 / Gaia DR4 4042386316815947648: full multi-survey parallax fit.

Datasets: OGLE-IV EWS I (2010 - 2015-11-04: baseline and rise), Gaia DR4 G (peak and 2016-17 decline),
KMTNet 2016 pySIS I from CTIO, SAAO and SSO (difference fluxes: the baseline term of these sets is left free,
including negative values). One shared trajectory (t0, u0, ln tE, pi_E,N, pi_E,E; geocentric, t0par fixed),
per-dataset source/blend fluxes, per-dataset error rescaling, emcee posterior; then theta_E from the Gaia epoch
astrometry for each posterior trajectory (dr4_ml_astro) and the lens mass.
KMTNet 2016 data are public and usable for publication under the KMTNet data policy; OGLE EWS data are
"for informative purposes" (contact OGLE before publication). Neither is redistributed here.

usage: python dr4_ml_ob150142.py ogle_phot.dat kmt_dir epoch_astrometry.csv out_prefix
"""
import os
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import dr4_ml_astro as A
import dr4_ml_fit as M

SID = 4042386316815947648


BLEND_FLOOR = float(os.environ.get("BLEND_FLOOR", "0.25"))  # allowed negative blend, as a fraction of baseline
NOBLEND = os.environ.get("NOBLEND_OG", "0") == "1"           # force fs = 1 for OGLE and Gaia


class Multi:
    def __init__(self, sets, t0par):
        # sets: list of (name, t, f, e, constrain_blend)
        self.names = [s[0] for s in sets]
        self.ev = [M.Event(SID, s[1], s[2], s[3], t0par, not (NOBLEND and s[4])) for s in sets]
        self.cb = [s[4] for s in sets]

    def parts(self, p):
        out = []
        for ev in self.ev:
            Amp = ev.mag(p)
            fs, fb = ev.fluxes(Amp)
            out.append((Amp, fs, fb, (ev.f - fs * Amp - fb) / ev.fe))
        return out

    def resid(self, p):
        return np.concatenate([x[3] for x in self.parts(p)])

    def lnprob(self, p):
        t0, u0, ltE, pn, pe = p
        if not (-1 < ltE < 8 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 3):
            return -np.inf
        tot = 0.0
        for (Amp, fs, fb, r), cb in zip(self.parts(p), self.cb):
            if fs <= 0:
                return -np.inf
            if cb and (fs + fb <= 0 or fb < -BLEND_FLOOR * (fs + fb)):
                return -np.inf
            tot += (r ** 2).sum()
        return -0.5 * tot


def load_kmt(path):
    d = np.loadtxt(path)
    # KMTNet pySIS "Delta_flux" grows as the star fades (corr. with mag = +0.66 to +0.97 for this event), i.e. it is
    # stored with the opposite sign to the flux; flip it so that magnification increases the flux.
    t, df, e, fw = d[:, 0] + 2450000 - 2455197.5, -d[:, 1], d[:, 2], d[:, 5]
    ok = np.isfinite(df) & (e > 0) & (fw < np.percentile(fw, 90))
    return t[ok], df[ok], e[ok]


def main(ogle_file, kmt_dir, astro_csv, prefix, nwalk=32, nstep=3000):
    row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[SID]
    t0par = row.paczynski2_tmax
    o = np.loadtxt(ogle_file)
    fo = 10 ** (-0.4 * (o[:, 1] - 18))
    sets = [("OGLE", o[:, 0] - 2455197.5, fo, fo * o[:, 2] * np.log(10) / 2.5, True)]
    tg, fg, eg = M.load(SID)
    sets.append(("Gaia", tg, fg, eg, True))
    for site in ("KMTC22_I", "KMTS22_I", "KMTA22_I"):
        f = os.path.join(kmt_dir, site + ".pysis")
        if os.path.exists(f):
            t, df, e = load_kmt(f)
            sets.append((site, t, df, e, False))
    J = Multi(sets, t0par)
    print("datasets:", [(s[0], len(s[1])) for s in sets], flush=True)
    sols = []
    for u0s in (0.08, -0.08, 0.2, -0.2):
        for pn0, pe0 in ((0, 0), (-0.08, 0.04), (0.08, -0.04), (0.1, 0.1), (-0.1, -0.1), (0.2, -0.1), (-0.2, 0.1)):
            try:
                r = least_squares(J.resid, [t0par, u0s, np.log(210), pn0, pe0],
                                  bounds=([t0par - 300, -3, -1, -3, -3], [t0par + 300, 3, 8, 3, 3]))
                sols.append(r)
            except Exception:  # noqa: BLE001
                pass
    sols.sort(key=lambda r: r.cost)
    seen = []
    for r in sols:
        key = (np.sign(r.x[1]), round(np.hypot(r.x[3], r.x[4]), 2))
        if key in seen:
            continue
        seen.append(key)
        print(f"  chi2 {2*r.cost:.1f}: t0 {r.x[0]:.1f} u0 {r.x[1]:+.4f} tE {np.exp(r.x[2]):.1f} "
              f"piE ({r.x[3]:+.4f}, {r.x[4]:+.4f}) |piE| {np.hypot(r.x[3], r.x[4]):.4f}")
        if len(seen) >= 5:
            break
    best = sols[0]
    parts = J.parts(best.x)
    scales = [np.sqrt((p[3] ** 2).sum() / max(1, len(p[3]) - 4)) for p in parts]
    for (nm, *_), p, s in zip(sets, parts, scales):
        extra = "" if nm.startswith("KMT") else f" fs={p[1]/(p[1]+p[2]):.3f}"
        print(f"  {nm}: n={len(p[3])} chi2={(p[3]**2).sum():.1f} scale={s:.2f}{extra}")
    J2 = Multi([(s[0], s[1], s[2], s[3] * k, s[4]) for s, k in zip(sets, scales)], t0par)
    rng = np.random.default_rng(2)
    print("lnprob at best fit:", J2.lnprob(best.x), flush=True)
    p0, tries = [], 0
    while len(p0) < nwalk and tries < 50000:
        tries += 1
        p = best.x + rng.normal(0, [0.3, 0.002, 0.005, 0.005, 0.005])
        if np.isfinite(J2.lnprob(p)):
            p0.append(p)
    if len(p0) < nwalk:
        raise SystemExit(f"could not initialise walkers ({len(p0)} valid of {tries} tries)")
    print("walkers initialised", flush=True)
    S = emcee.EnsembleSampler(nwalk, 5, J2.lnprob)
    S.run_mcmc(np.array(p0), nstep, progress=False, skip_initial_state_check=True)
    ch = S.get_chain(discard=nstep // 2, thin=5, flat=True)
    np.save(prefix + "_chain.npy", ch)
    q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(4)
    piE = np.hypot(ch[:, 3], ch[:, 4])
    fsO = []
    for k in rng.choice(len(ch), 500, replace=False):
        pp = J2.parts(ch[k])
        fsO.append(pp[0][1] / (pp[0][1] + pp[0][2]))
    print(f"tE {q(np.exp(ch[:,2]))}\nu0 {q(ch[:,1])}\npiE_N {q(ch[:,3])}\npiE_E {q(ch[:,4])}\n|piE| {q(piE)}\n"
          f"OGLE source fraction fs {q(np.array(fsO))}")
    # theta_E from Gaia epoch astrometry along each trajectory, both perpendicular conventions
    tr = A.load_transits(astro_csv)
    e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
    y = tr.w.values
    proto = lambda t: M.Event(SID, t, np.ones_like(t), np.ones_like(t), t0par, False)
    th, pi = [], []
    for conv in ((-1, 1), (-1, -1)):
        for k in rng.choice(len(ch), 400, replace=False):
            p = ch[k]
            X = A.design(tr, A.shift_dir(tr, proto, p, conv))
            c, cov, chi = A.wls(X, y, e)
            s = np.sqrt(cov[5, 5]) * np.sqrt(max(1.0, chi / (len(tr) - 6)))
            th.append(rng.normal(c[5], s))
            pi.append(np.hypot(p[3], p[4]))
    th, pi = np.array(th), np.array(pi)
    Mo = np.where(th > 0, th / (8.144 * pi), 0)
    thg = np.clip(rng.normal(row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, len(pi)), 1e-3, None)
    Mg = thg / (8.144 * pi)
    print(f"theta_E (own astrometric refit) {q(th)}")
    print(f"M with own theta_E {q(Mo)}  P(M>3)={np.mean(Mo>3):.2f} P(M>2)={np.mean(Mo>2):.2f} P(M>1.4)={np.mean(Mo>1.4):.3f}")
    print(f"M with Gaia L3 theta_E {q(Mg)}  P(M>3)={np.mean(Mg>3):.2f} P(M>2)={np.mean(Mg>2):.2f} P(M>1.4)={np.mean(Mg>1.4):.3f}")
    np.save(prefix + "_mass.npy", np.vstack([th, pi, Mo, thg, Mg]))


if __name__ == "__main__":
    main(*sys.argv[1:5])
