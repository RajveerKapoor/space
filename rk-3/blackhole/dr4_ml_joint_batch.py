"""Batch joint OGLE + Gaia microlensing-parallax fits for Gaia DR4 events that OGLE EWS also caught.

For each (source_id, OGLE event): download OGLE EWS photometry (ftp.astrouw.edu.pl, cached in the scratch area),
Gaia epoch photometry (dr4_ml_fit.fetch_phot), fit the shared trajectory (dr4_ml_joint.Joint) with free and with
no blending, run a short emcee chain (errors rescaled per dataset), and combine |pi_E| with Gaia's Level-3 theta_E
into a lens-mass posterior. Chains are saved for the astrometric theta_E refit (dr4_ml_astro.py).

usage: python dr4_ml_joint_batch.py matches_csv ogle_dir chain_dir out_csv [source_id ...]
"""
import os
import subprocess
import sys

import emcee
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import dr4_ml_fit as M
from dr4_ml_joint import Joint


def ogle_phot(ogle, odir):
    y, n = ogle.split("-BLG-")
    f = os.path.join(odir, f"{y}_blg-{n}.dat")
    if not os.path.exists(f) or os.path.getsize(f) < 1000:
        subprocess.run(["curl", "-s", "-m", "300", "-o", f,
                        f"https://ftp.astrouw.edu.pl/ogle/ogle4/ews/{y}/blg-{n}/phot.dat"])
    try:
        d = np.loadtxt(f)
        return d if d.ndim == 2 and len(d) > 20 else None
    except Exception:  # noqa: BLE001
        return None


def fit_one(sid, ogle, row, odir, cdir, nwalk=32, nstep=3000):
    o = ogle_phot(ogle, odir)
    if o is None:
        return [dict(source_id=sid, ogle=ogle, error="no OGLE photometry")]
    to, fo = o[:, 0] - 2455197.5, 10 ** (-0.4 * (o[:, 1] - 18))
    efo = fo * o[:, 2] * np.log(10) / 2.5
    tg, fg, eg = M.load(sid)
    t0par = row.paczynski2_tmax
    out = []
    for blend in (True, False):
        J = Joint(sid, [(to, fo, efo), (tg, fg, eg)], t0par, blend)
        best = None
        for u0s in (0.05, -0.05, 0.3, -0.3, 0.8, -0.8):
            for pn0, pe0 in ((0, 0), (0.1, 0.05), (-0.1, 0.05), (0.1, -0.05), (-0.1, -0.05), (0.4, 0.4), (-0.4, -0.4)):
                try:
                    r = least_squares(J.resid, [t0par, u0s, np.log(max(row.paczynski2_te, 2)), pn0, pe0],
                                      bounds=([t0par - 300, -3, -1, -3, -3], [t0par + 300, 3, 8, 3, 3]))
                except Exception:  # noqa: BLE001
                    continue
                if best is None or r.cost < best.cost:
                    best = r
        cs = J.chi2s(best.x)
        scales = [np.sqrt(max(c[0], 1) / max(1, len(ev.t) - 4)) for c, ev in zip(cs, J.ev)]
        J2 = Joint(sid, [(to, fo, efo * scales[0]), (tg, fg, eg * scales[1])], t0par, blend)
        rng = np.random.default_rng(5)
        p0, tries = [], 0
        while len(p0) < nwalk and tries < 20000:
            tries += 1
            p = best.x + rng.normal(0, [0.5, 0.003, 0.01, 0.01, 0.01])
            if np.isfinite(J2.lnprob(p)):
                p0.append(p)
        if len(p0) < nwalk:
            out.append(dict(source_id=sid, ogle=ogle, blend=blend, error="could not initialise walkers"))
            continue
        S = emcee.EnsembleSampler(nwalk, 5, J2.lnprob)
        S.run_mcmc(np.array(p0), nstep, progress=False, skip_initial_state_check=True)
        ch = S.get_chain(discard=nstep // 2, thin=5, flat=True)
        np.save(os.path.join(cdir, f"joint_{sid}_{'blend' if blend else 'noblend'}.npy"), ch)
        piE = np.hypot(ch[:, 3], ch[:, 4])
        th = np.clip(rng.normal(row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, len(piE)), 1e-3, None)
        Mass = th / (8.144 * piE)
        q = lambda x, p: float(np.percentile(x, p))
        out.append(dict(source_id=sid, ogle=ogle, blend=blend, n_ogle=len(to), n_gaia=len(tg),
                        chi2=2 * best.cost, scale_ogle=scales[0], scale_gaia=scales[1],
                        fs_ogle=cs[0][1] / (cs[0][1] + cs[0][2]), fs_gaia=cs[1][1] / (cs[1][1] + cs[1][2]),
                        tE=q(np.exp(ch[:, 2]), 50), u0=q(ch[:, 1], 50), piE_16=q(piE, 16), piE_50=q(piE, 50),
                        piE_84=q(piE, 84), piE_977=q(piE, 97.7), thetaE=row.paczynski3_einstein_radius,
                        thetaE_err=row.paczynski3_einstein_radius_error, M_023=q(Mass, 2.3), M_16=q(Mass, 16),
                        M_50=q(Mass, 50), M_84=q(Mass, 84), P_M_gt3=float(np.mean(Mass > 3)),
                        P_M_gt14=float(np.mean(Mass > 1.4))))
    return out


def main(matches, odir, cdir, out, ids=None):
    m = pd.read_csv(matches)
    ml = pd.read_csv(M.ML_TABLE).set_index("source_id")
    if ids:
        m = m[m.source_id.isin(ids)]
    os.makedirs(odir, exist_ok=True)
    os.makedirs(cdir, exist_ok=True)
    for _ in range(3):
        M.fetch_phot([s for s in m.source_id if not os.path.exists(os.path.join(M.CACHE, f"{s}.csv"))])
    rows = []
    for _, r in m.iterrows():
        sid = int(r.source_id)
        if not os.path.exists(os.path.join(M.CACHE, f"{sid}.csv")):
            rows.append(dict(source_id=sid, ogle=r.ogle, error="no Gaia photometry"))
            continue
        try:
            res = fit_one(sid, r.ogle, ml.loc[sid], odir, cdir)
        except Exception as e:  # noqa: BLE001
            res = [dict(source_id=sid, ogle=r.ogle, error=str(e)[:200])]
        rows += res
        for x in res:
            print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in x.items()}, flush=True)
        pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], [int(x) for x in sys.argv[5:]] or None)
