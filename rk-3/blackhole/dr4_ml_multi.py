"""Generic multi-survey microlensing-parallax fit (Gaia DR4 G + KMTNet pySIS I [+ OGLE EWS I]) and lens mass.

Same model as dr4_ml_ob150142.py, for any event:
  * KMTNet event page (https://kmtnet.kasi.re.kr/~ulens/event/<year>/view.php?event=KMT-...) is parsed for its
    pySIS I-band files, which are downloaded to kmt_dir/<event>/. pySIS Delta_flux is stored with inverted sign
    (it grows as the star fades); it is flipped, its baseline left free, and the worst-seeing 10 % dropped.
  * Gaia G epoch photometry from the dr4_ml_fit cache; optional OGLE EWS phot.dat.
  * Shared trajectory, per-dataset fluxes and error rescaling, emcee; theta_E from Gaia Level 3 and, if an
    epoch-astrometry file is given, from an independent refit (dr4_ml_astro).
Environment: BLEND_FLOOR (allowed negative blend fraction for OGLE/Gaia, default 0.5), NOBLEND_OG=1 to force fs = 1.

usage: python dr4_ml_multi.py source_id KMT-YYYY-BLG-NNNN kmt_dir out_prefix [ogle_phot.dat|none] [astrometry.csv]
"""
import os
import re
import subprocess
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import dr4_ml_astro as A
import dr4_ml_fit as M

BLEND_FLOOR = float(os.environ.get("BLEND_FLOOR", "0.5"))
NOBLEND = os.environ.get("NOBLEND_OG", "0") == "1"


class Multi:
    def __init__(self, sid, sets, t0par):
        self.ev = [M.Event(sid, s[1], s[2], s[3], t0par, not (NOBLEND and s[4])) for s in sets]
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


def kmt_files(event, kmt_dir):
    year = event.split("-")[1]
    d = os.path.join(kmt_dir, event)
    os.makedirs(d, exist_ok=True)
    page = subprocess.run(["curl", "-s", "-m", "120",
                           f"https://kmtnet.kasi.re.kr/~ulens/event/{year}/view.php?event={event}"],
                          capture_output=True, text=True).stdout
    links = sorted(set(re.findall(r"data/[A-Z0-9]+/pysis/KMT[ACS]\d+_I\.pysis", page)))
    files = []
    for ln in links:
        f = os.path.join(d, os.path.basename(ln))
        if not os.path.exists(f) or os.path.getsize(f) < 500:
            subprocess.run(["curl", "-s", "-m", "300", "-o", f, f"https://kmtnet.kasi.re.kr/~ulens/event/{year}/{ln}"])
        files.append(f)
    return files


def load_kmt(path):
    d = np.loadtxt(path)
    if d.ndim != 2 or len(d) < 20:
        return None
    t, df, e, fw = d[:, 0] + 2450000 - 2455197.5, -d[:, 1], d[:, 2], d[:, 5]
    ok = np.isfinite(df) & (e > 0) & (fw < np.percentile(fw, 90))
    return t[ok], df[ok], e[ok]


def main(sid, event, kmt_dir, prefix, ogle_file="none", astro_csv=None, nwalk=32, nstep=3000):
    sid = int(sid)
    row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[sid]
    t0par = row.paczynski2_tmax
    M.fetch_phot([sid])
    sets = []
    if ogle_file and ogle_file != "none":
        o = np.loadtxt(ogle_file)
        fo = 10 ** (-0.4 * (o[:, 1] - 18))
        sets.append(("OGLE", o[:, 0] - 2455197.5, fo, fo * o[:, 2] * np.log(10) / 2.5, True))
    tg, fg, eg = M.load(sid)
    sets.append(("Gaia", tg, fg, eg, True))
    for f in kmt_files(event, kmt_dir):
        k = load_kmt(f)
        if k is not None:
            sets.append((os.path.basename(f), *k, False))
    print("datasets:", [(s[0], len(s[1])) for s in sets], flush=True)
    J = Multi(sid, sets, t0par)
    sols = []
    for u0s in (0.05, -0.05, 0.2, -0.2, 0.6, -0.6):
        for pn0, pe0 in ((0, 0), (0.05, 0.05), (-0.05, 0.05), (0.05, -0.05), (-0.05, -0.05), (0.3, 0.3), (-0.3, -0.3)):
            for tEs in (row.paczynski2_te, 2 * row.paczynski2_te):
                try:
                    sols.append(least_squares(J.resid, [t0par, u0s, np.log(max(tEs, 2)), pn0, pe0],
                                              bounds=([t0par - 300, -3, -1, -3, -3], [t0par + 300, 3, 8, 3, 3])))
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
              f"|piE| {np.hypot(r.x[3], r.x[4]):.4f}", flush=True)
        if len(seen) >= 5:
            break
    best = sols[0]
    parts = J.parts(best.x)
    scales = [np.sqrt((p[3] ** 2).sum() / max(1, len(p[3]) - 4)) for p in parts]
    for s, p, k in zip(sets, parts, scales):
        extra = f" fs={p[1]/(p[1]+p[2]):.3f}" if s[4] else ""
        print(f"  {s[0]}: n={len(p[3])} chi2={(p[3]**2).sum():.1f} scale={k:.2f}{extra}", flush=True)
    J2 = Multi(sid, [(s[0], s[1], s[2], s[3] * k, s[4]) for s, k in zip(sets, scales)], t0par)
    rng = np.random.default_rng(4)
    p0, tries = [], 0
    while len(p0) < nwalk and tries < 50000:
        tries += 1
        p = best.x + rng.normal(0, [0.3, 0.002, 0.005, 0.005, 0.005])
        if np.isfinite(J2.lnprob(p)):
            p0.append(p)
    if len(p0) < nwalk:
        raise SystemExit("could not initialise walkers (best fit violates the blend floor?)")
    S = emcee.EnsembleSampler(nwalk, 5, J2.lnprob)
    S.run_mcmc(np.array(p0), nstep, progress=False, skip_initial_state_check=True)
    ch = S.get_chain(discard=nstep // 2, thin=5, flat=True)
    np.save(prefix + "_chain.npy", ch)
    q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(4)
    piE = np.hypot(ch[:, 3], ch[:, 4])
    fs_g = []
    gi = [s[0] for s in sets].index("Gaia")
    for k in rng.choice(len(ch), 400, replace=False):
        pp = J2.parts(ch[k])
        fs_g.append(pp[gi][1] / (pp[gi][1] + pp[gi][2]))
    print(f"tE {q(np.exp(ch[:,2]))}\nu0 {q(ch[:,1])}\n|piE| {q(piE)}\nGaia source fraction fs {q(np.array(fs_g))}")
    thg = np.clip(rng.normal(row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, len(piE)), 1e-3, None)
    Mg = thg / (8.144 * piE)
    print(f"M with Gaia L3 theta_E ({row.paczynski3_einstein_radius:.2f}+-{row.paczynski3_einstein_radius_error:.2f}) "
          f"{q(Mg)}  P(M>3)={np.mean(Mg>3):.2f} P(M>1.4)={np.mean(Mg>1.4):.3f}", flush=True)
    if astro_csv and os.path.exists(astro_csv):
        tr = A.load_transits(astro_csv)
        e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
        proto = lambda t: M.Event(sid, t, np.ones_like(t), np.ones_like(t), t0par, False)
        th, pi = [], []
        for conv in ((-1, 1), (-1, -1)):
            for k in rng.choice(len(ch), 300, replace=False):
                X = A.design(tr, A.shift_dir(tr, proto, ch[k], conv))
                c, cov, chi = A.wls(X, tr.w.values, e)
                th.append(rng.normal(c[5], np.sqrt(cov[5, 5]) * np.sqrt(max(1.0, chi / (len(tr) - 6)))))
                pi.append(np.hypot(ch[k, 3], ch[k, 4]))
        th, pi = np.array(th), np.array(pi)
        Mo = np.where(th > 0, th / (8.144 * pi), 0)
        print(f"theta_E (own astrometric refit) {q(th)}\nM with own theta_E {q(Mo)}  P(M>3)={np.mean(Mo>3):.2f} "
              f"P(M>1.4)={np.mean(Mo>1.4):.3f}", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], a[1], a[2], a[3], a[4] if len(a) > 4 else "none", a[5] if len(a) > 5 else None)
