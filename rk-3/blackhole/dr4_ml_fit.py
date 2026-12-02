"""Isolated black-hole search: microlensing parallax fits to Gaia DR4 epoch photometry.

Gaia DR4's vari_microlensing gives, for 1,276 events, the angular Einstein radius theta_E from a fit to the epoch
astrometry (Level 3). The lens mass is M = theta_E / (kappa pi_E), kappa = 8.144 mas / Msun. Gaia's own lens-mass
sample required a "finite" microlensing parallax (pi_E / sigma > 1), and the catalogue's Level-2 pi_E errors are
zero for most rows (a DR4 known issue). Events whose pi_E is consistent with zero are the most interesting for
black holes: an upper limit on pi_E plus a measured theta_E gives a LOWER limit on the lens mass.

This script refits each event's G-band epoch photometry (DataLink EPOCH_PHOTOMETRY) with a point-source point-lens
model with annual parallax (geocentric formalism, Gould 2004) and free blending, samples the posterior with emcee,
and combines pi_E with theta_E ~ N(theta_E, sigma) into a lens-mass posterior.

usage: python dr4_ml_fit.py [--both] out_csv source_id [source_id ...]
Event positions come from the source_id (HEALPix level-12 pixel; ~0.9 arcmin, ample for the parallax projection).
"""
import io
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import emcee
import numpy as np
import pandas as pd
from astropy.coordinates import ICRS, get_body_barycentric
from astropy.time import Time
from astropy_healpix import HEALPix
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "work", "gaia", "dr4_epoch_phot")
ML_TABLE = os.environ.get("ML_TABLE", os.path.join(HERE, "..", "results", "blackhole", "dr4", "vari_microlensing.csv"))
DL = "https://gea.esac.esa.int/data-server/data"
JD0 = 2455197.5
KAPPA = 8.144


def _get(sid, tries=5):
    for k in range(tries):
        r = subprocess.run(["curl", "-s", "-m", "600", DL, "--data-urlencode", "RETRIEVAL_TYPE=EPOCH_PHOTOMETRY",
                            "--data-urlencode", f"ID=Gaia DR4 {sid}", "--data-urlencode", "FORMAT=csv",
                            "--data-urlencode", "DATA_STRUCTURE=DATAMODEL_STANDARD",
                            "--data-urlencode", "VALID_DATA=false"], capture_output=True)
        if r.stdout and not r.stdout.lstrip().startswith(b"<"):
            try:
                return pd.read_csv(io.BytesIO(r.stdout))
            except Exception:  # noqa: BLE001
                pass
        time.sleep(5 * (k + 1))
    return None


def fetch_phot(ids, workers=4):
    os.makedirs(CACHE, exist_ok=True)

    def one(sid):
        f = os.path.join(CACHE, f"{sid}.csv")
        if not os.path.exists(f):
            d = _get(sid)
            if d is not None:
                d.to_csv(f, index=False)

    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(one, ids))


def radec(sid):
    c = HEALPix(nside=2 ** 12, order="nested", frame=ICRS()).healpix_to_skycoord(int(sid) // 34359738368)
    return c.ra.rad, c.dec.rad


def sun_projection(t, ra, dec):
    """Sun's position relative to the observer (Earth ~ Gaia), projected on the sky: (north, east) in AU."""
    tt = Time(t + JD0, format="jd", scale="tcb")
    e = get_body_barycentric("earth", tt).xyz.to_value("AU")
    s = get_body_barycentric("sun", tt).xyz.to_value("AU")
    v = s - e  # observer -> Sun
    n_hat = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    e_hat = np.array([-np.sin(ra), np.cos(ra), 0.0])
    return n_hat @ v, e_hat @ v


class Event:
    def __init__(self, sid, t, f, fe, t0par, blend=True):
        self.sid, self.t, self.f, self.fe, self.t0par, self.blend = sid, t, f, fe, t0par, blend
        ra, dec = radec(sid)
        sn, se = sun_projection(t, ra, dec)
        tg = np.array([t0par - 1, t0par, t0par + 1])
        gn, ge = sun_projection(tg, ra, dec)
        dn, de = (gn[2] - gn[0]) / 2, (ge[2] - ge[0]) / 2  # d/dt at t0par
        self.dsn = sn - gn[1] - (t - t0par) * dn
        self.dse = se - ge[1] - (t - t0par) * de
        self.w = 1 / fe ** 2

    def mag(self, p):
        t0, u0, ltE, pn, pe = p
        tE = np.exp(ltE)
        tau = (self.t - t0) / tE + pn * self.dsn + pe * self.dse
        beta = u0 + pn * self.dse - pe * self.dsn
        u = np.sqrt(tau ** 2 + beta ** 2)
        return (u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4))

    def fluxes(self, A):
        if not self.blend:  # Gaia Level-2 convention: all baseline light from the source
            return np.array([(self.w * self.f * A).sum() / (self.w * A * A).sum(), 0.0])
        X = np.vstack([A, np.ones_like(A)]).T
        Xw = X * np.sqrt(self.w)[:, None]
        coef, *_ = np.linalg.lstsq(Xw, self.f * np.sqrt(self.w), rcond=None)
        return coef

    def chi2(self, p):
        A = self.mag(p)
        fs, fb = self.fluxes(A)
        return (((self.f - fs * A - fb) / self.fe) ** 2).sum(), fs, fb

    def lnprob(self, p):
        t0, u0, ltE, pn, pe = p
        if not (-1 < ltE < 8 and abs(pn) < 3 and abs(pe) < 3 and abs(u0) < 3):
            return -np.inf
        c, fs, fb = self.chi2(p)
        if fs <= 0 or fs + fb <= 0 or fb < -0.25 * (fs + fb):  # no strongly negative blend flux
            return -np.inf
        return -0.5 * c


def load(sid):
    d = pd.read_csv(os.path.join(CACHE, f"{sid}.csv"))
    d = d[d.g_flux.notna() & d.g_flux_error.notna() & (d.g_flux > 0) & (d.g_flux_error > 0)]
    return d.g_obs_time.values, d.g_flux.values, d.g_flux_error.values


def fit(sid, row, nwalk=32, nstep=3000, seed=0, blend=True):
    t, f, fe = load(sid)
    t0g, tEg, u0g = row.paczynski2_tmax, max(row.paczynski2_te, 1), row.paczynski2_u0
    ev = Event(sid, t, f, fe, t0g, blend)
    # outlier clip relative to a first no-parallax fit
    best = None
    for u0s in (u0g, -u0g, 0.1, -0.1, 0.5, -0.5):
        for pn0, pe0 in ((0, 0), (0.2, 0.2), (-0.2, 0.2), (0.2, -0.2), (-0.2, -0.2)):
            x0 = [t0g, u0s, np.log(tEg), pn0, pe0]
            try:
                r = least_squares(lambda p: (lambda c: np.sqrt(max(c, 0)))(ev.chi2(p)[0]) * np.ones(1)
                                  if False else (ev.f - (lambda A, c: c[0] * A + c[1])(ev.mag(p), ev.fluxes(ev.mag(p)))) / ev.fe,
                                  x0, bounds=([t0g - 200, -3, -1, -3, -3], [t0g + 200, 3, 8, 3, 3]))
            except Exception:  # noqa: BLE001
                continue
            if best is None or r.cost < best.cost:
                best = r
    res = (ev.f - (lambda A, c: c[0] * A + c[1])(ev.mag(best.x), ev.fluxes(ev.mag(best.x)))) / ev.fe
    keep = np.abs(res) < 5 * max(1.0, np.std(res))
    ev = Event(sid, t[keep], f[keep], fe[keep], t0g, blend)
    # MCMC
    rng = np.random.default_rng(seed)
    p0 = []
    scale = np.array([1, 0.01, 0.02, 0.02, 0.02])
    while len(p0) < nwalk:  # every walker must start at a distinct, valid point
        p = best.x + rng.normal(0, scale)
        if np.isfinite(ev.lnprob(p)):
            p0.append(p)
        else:
            scale = scale * 0.7
            if scale[0] < 1e-6:
                p0.append(best.x + rng.normal(0, 1e-6, 5))
    s = emcee.EnsembleSampler(nwalk, 5, ev.lnprob)
    s.run_mcmc(np.array(p0), nstep, progress=False, skip_initial_state_check=True)
    ch = s.get_chain(discard=nstep // 2, thin=5, flat=True)
    lp = s.get_log_prob(discard=nstep // 2, thin=5, flat=True)
    if os.environ.get("ML_CHAIN_DIR"):  # keep the chain for the astrometric theta_E refit
        np.save(os.path.join(os.environ["ML_CHAIN_DIR"], f"chain_{sid}_{'blend' if blend else 'noblend'}.npy"), ch)
    piE = np.hypot(ch[:, 3], ch[:, 4])
    tE = np.exp(ch[:, 2])
    pbest = ch[np.argmax(lp)]
    c2, fsb, fbb = ev.chi2(pbest)
    th = np.clip(rng.normal(row.paczynski3_einstein_radius, row.paczynski3_einstein_radius_error, len(piE)), 1e-3, None)
    M = th / (KAPPA * piE)
    q = lambda x, p: float(np.percentile(x, p))
    return dict(source_id=sid, blend=blend, n=len(ev.t), n_clipped=int((~keep).sum()), chi2=c2, red_chi2=c2 / max(1, len(ev.t) - 7),
                tE_50=q(tE, 50), u0_50=q(ch[:, 1], 50), t0_50=q(ch[:, 0], 50),
                piE_16=q(piE, 16), piE_50=q(piE, 50), piE_84=q(piE, 84), piE_95=q(piE, 95), piE_977=q(piE, 97.7),
                fs_best=fsb / (fsb + fbb), thetaE=row.paczynski3_einstein_radius,
                thetaE_err=row.paczynski3_einstein_radius_error,
                M_023=q(M, 2.3), M_16=q(M, 16), M_50=q(M, 50), M_84=q(M, 84),
                piE_gaia=float(np.hypot(row.paczynski2_parallax_north, row.paczynski2_parallax_east)),
                tE_gaia=row.paczynski2_te)


def main(out, ids, modes=(True,)):
    ml = pd.read_csv(ML_TABLE).set_index("source_id")
    for _ in range(3):  # DataLink drops requests under load; retry the missing ones
        fetch_phot([i for i in ids if not os.path.exists(os.path.join(CACHE, f"{i}.csv"))])
    rows = []
    for sid in ids:
        if not os.path.exists(os.path.join(CACHE, f"{sid}.csv")):
            rows.append(dict(source_id=sid, error="no photometry"))
            continue
        for b in modes:
            try:
                rows.append(fit(sid, ml.loc[sid], blend=b))
            except Exception as e:  # noqa: BLE001
                rows.append(dict(source_id=sid, blend=b, error=str(e)[:200]))
            print(pd.DataFrame([rows[-1]]).round(4).to_string(index=False), flush=True)
    pd.DataFrame(rows).to_csv(out, index=False)


if __name__ == "__main__":
    args = sys.argv[1:]
    modes = (True,)
    if args and args[0] == "--both":  # fit with free blending and with Gaia's no-blending convention
        modes = (True, False)
        args = args[1:]
    main(args[0], [int(x) for x in args[1:]], modes)
