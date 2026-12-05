"""Joint OGLE (I) + Gaia DR4 (G) microlensing-parallax fit, then theta_E from Gaia epoch astrometry and the mass.

Shared parameters: t0, u0, ln tE, pi_E,N, pi_E,E (geocentric formalism, t0par fixed). Each dataset has its own
source and blend flux (solved linearly). Errors are first rescaled per dataset so that its reduced chi2 = 1 at the
best fit. OGLE EWS photometry (HJD, I, err) is converted to flux with an arbitrary zero point; HJD - 2455197.5 is
used as Gaia time (the HJD/BJD-TCB difference, ~1 min, is irrelevant for tE ~ 240 d). The OGLE EWS data are public
"for informative purposes"; they are read from the scratch area and not redistributed here.

usage: python dr4_ml_joint.py ogle_phot.dat source_id chain_out.npy [blend|noblend]
"""
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import dr4_ml_fit as M


class Joint:
    def __init__(self, sid, sets, t0par, blend=True):
        self.ev = [M.Event(sid, t, f, e, t0par, blend) for t, f, e in sets]

    def resid(self, p):
        out = []
        for ev in self.ev:
            A = ev.mag(p)
            fs, fb = ev.fluxes(A)
            out.append((ev.f - fs * A - fb) / ev.fe)
        return np.concatenate(out)

    def chi2s(self, p):
        res = []
        for ev in self.ev:
            A = ev.mag(p)
            fs, fb = ev.fluxes(A)
            res.append(((((ev.f - fs * A - fb) / ev.fe) ** 2).sum(), fs, fb))
        return res

    def lnprob(self, p):
        t0, u0, ltE, pn, pe = p
        if not (-1 < ltE < 8 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 3):
            return -np.inf
        tot = 0.0
        for c, fs, fb in self.chi2s(p):
            if fs <= 0 or fs + fb <= 0 or fb < -0.25 * (fs + fb):
                return -np.inf
            tot += c
        return -0.5 * tot


def main(ogle_file, sid, chain_out, mode="blend", nwalk=40, nstep=6000):
    o = np.loadtxt(ogle_file)
    to, Io, eo = o[:, 0] - 2455197.5, o[:, 1], o[:, 2]
    fo = 10 ** (-0.4 * (Io - 18))
    efo = fo * eo * np.log(10) / 2.5
    tg, fg, eg = M.load(sid)
    row = pd.read_csv(M.ML_TABLE).set_index("source_id").loc[sid]
    t0par = row.paczynski2_tmax
    blend = mode == "blend"
    sets = [(to, fo, efo), (tg, fg, eg)]
    J = Joint(sid, sets, t0par, blend)
    best = None
    for u0s in (0.1, -0.1, 0.05, -0.05):
        for pn0, pe0 in ((0, 0), (-0.08, 0.04), (0.08, -0.04), (0.1, 0.1), (-0.1, -0.1), (0.2, -0.2), (-0.2, 0.2)):
            try:
                r = least_squares(J.resid, [t0par, u0s, np.log(row.paczynski2_te), pn0, pe0],
                                  bounds=([t0par - 300, -3, -1, -3, -3], [t0par + 300, 3, 8, 3, 3]))
            except Exception:  # noqa: BLE001
                continue
            if best is None or r.cost < best.cost:
                best = r
    # local minima listing for u0 > 0 and u0 < 0
    for sgn in (1, -1):
        bs = None
        for pn0, pe0 in ((0, 0), (-0.08, 0.04), (0.08, -0.04), (0.1, 0.1), (-0.1, -0.1)):
            r = least_squares(J.resid, [t0par, sgn * 0.1, np.log(row.paczynski2_te), pn0, pe0],
                              bounds=([t0par - 300, 0 if sgn > 0 else -3, -1, -3, -3],
                                      [t0par + 300, 3 if sgn > 0 else 0, 8, 3, 3]))
            if bs is None or r.cost < bs.cost:
                bs = r
        print(f"u0 {'>' if sgn > 0 else '<'} 0: chi2 = {2*bs.cost:.1f}  t0 = {bs.x[0]:.1f} u0 = {bs.x[1]:+.4f} "
              f"tE = {np.exp(bs.x[2]):.1f} piE = ({bs.x[3]:+.4f}, {bs.x[4]:+.4f}) |piE| = {np.hypot(bs.x[3], bs.x[4]):.4f}")
    cs = J.chi2s(best.x)
    scales = [np.sqrt(c / (len(ev.t) - 4)) for (c, _, _), ev in zip(cs, J.ev)]
    print(f"best chi2 per set (OGLE, Gaia): {[round(c[0],1) for c in cs]}; n = {[len(ev.t) for ev in J.ev]}; "
          f"error scales {np.round(scales, 2)}; fs fractions {[round(c[1]/(c[1]+c[2]),3) for c in cs]}")
    sets2 = [(t, f, e * s) for (t, f, e), s in zip(sets, scales)]
    J2 = Joint(sid, sets2, t0par, blend)
    rng = np.random.default_rng(7)
    p0 = []
    while len(p0) < nwalk:
        p = best.x + rng.normal(0, [0.5, 0.003, 0.01, 0.01, 0.01])
        if np.isfinite(J2.lnprob(p)):
            p0.append(p)
    S = emcee.EnsembleSampler(nwalk, 5, J2.lnprob)
    S.run_mcmc(np.array(p0), nstep, progress=False, skip_initial_state_check=True)
    ch = S.get_chain(discard=nstep // 2, thin=5, flat=True)
    np.save(chain_out, ch)
    q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(4)
    piE = np.hypot(ch[:, 3], ch[:, 4])
    print(f"mode {mode}: tE {q(np.exp(ch[:,2]))}  u0 {q(ch[:,1])}  t0 {q(ch[:,0])}")
    print(f"   piE_N {q(ch[:,3])}  piE_E {q(ch[:,4])}  |piE| {q(piE)}")
    th = np.clip(rng.normal(row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, len(piE)), 1e-3, None)
    Mass = th / (8.144 * piE)
    print(f"   M with Gaia L3 theta_E: {q(Mass)}  P(M>3)={np.mean(Mass>3):.2f} P(M>1.4)={np.mean(Mass>1.4):.3f}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else "blend")
