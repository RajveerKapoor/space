"""Refine a candidate's linear ephemeris with every QLP sector in the cache, including out-of-sample sectors.

The transit shape is held to the in-sample MCMC posterior (rp/rs, b and stellar density from work/fit/tic*_rho.json,
quadratic limb darkening 0.25/0.35 as in fit.py); P, T0 and a depth scale are fitted with emcee to the QLP raw
(SAP) flux, detrended per orbit with a wotan biweight (window 0.75 d) after masking the predicted transits.
Exposure times are taken from each file's cadence (10 min in Cycle 3, 200 s from Cycle 5).

Usage: python refine_ephemeris.py TIC P0 T0_0_BTJD CACHE_DIR FIT_DIR OUT_JSON
"""
import sys, json, glob
from pathlib import Path
import numpy as np
import batman, emcee
from astropy.io import fits
from wotan import flatten

G = 6.674e-8; DAY = 86400.0


def load(cache, tic, P0, T00, dur_d):
    segs = []
    for f in sorted(glob.glob(str(Path(cache) / f"hlsp_qlp_tess_ffi_s*-{tic:016d}_tess_v01_llc.fits"))):
        d = fits.open(f)[1].data
        t, fl, q = np.array(d["TIME"], float), np.array(d["SAP_FLUX"], float), np.array(d["QUALITY"])
        ok = np.isfinite(t) & np.isfinite(fl) & (q == 0) & (fl > 0)
        t, fl = t[ok], fl[ok] / np.nanmedian(fl[ok])
        ph = ((t - T00 + 0.5 * P0) % P0) - 0.5 * P0
        intr = np.abs(ph) < 1.5 * dur_d + 0.15            # generous mask: the old ephemeris is uncertain by ~0.06 d
        # trend from out-of-transit points only, interpolated across the masked transits (wotan returns NaN there)
        tr_oot = flatten(t[~intr], fl[~intr], method="biweight", window_length=0.75, return_trend=True)[1]
        okt = np.isfinite(tr_oot)
        trend = np.interp(t, t[~intr][okt], tr_oot[okt])
        good = np.isfinite(trend) & (np.abs(t[:, None] - t[~intr][okt][None, ::50]).min(axis=1) < 1.0)
        y = fl[good] / trend[good]; tt = t[good]
        cad = np.median(np.diff(tt))
        keep = np.abs(ph[good]) < 0.5                       # only +-0.5 d around each predicted transit
        y, tt = y[keep], tt[keep]
        oot = np.abs(ph[good][keep]) > 1.5 * dur_d + 0.15
        sig = 1.4826 * np.median(np.abs(y[oot] - np.median(y[oot])))
        y = y - np.median(y[oot]) + 1
        segs.append(dict(sector=int(Path(f).name.split("_s")[1][:4]), t=tt, y=y, e=np.full(tt.size, sig), cad=cad))
    return segs


def main(tic, P0, T00, cache, fitdir, out):
    tic = int(tic); P0, T00 = float(P0), float(T00)
    res = json.loads((Path(fitdir) / f"tic{tic}_rho.json").read_text())
    ch = np.load(Path(fitdir) / f"tic{tic}_rho_chain.npy")
    k0, b0, rho0 = np.median(ch[:, 2]), np.median(ch[:, 3]), np.median(ch[:, 4])
    a0 = (G * rho0 * 1.41 * (P0 * DAY) ** 2 / (3 * np.pi)) ** (1 / 3)
    dur_d = P0 / np.pi * np.arcsin(np.sqrt((1 + k0) ** 2 - b0 ** 2) / a0)
    segs = load(cache, tic, P0, T00, dur_d)
    print("sectors:", [(s["sector"], s["t"].size, round(s["cad"] * 1440, 1), round(s["e"][0] * 1e6)) for s in segs])
    tmid = np.mean([s["t"].mean() for s in segs])
    nref = round((tmid - T00) / P0); Tref0 = T00 + nref * P0       # reference epoch near the data's centre
    mods = []
    for s in segs:
        p = batman.TransitParams(); p.t0 = 0.0; p.per = P0; p.rp = k0; p.a = a0; p.inc = np.degrees(np.arccos(b0 / a0))
        p.ecc = 0.0; p.w = 90.0; p.limb_dark = "quadratic"; p.u = [0.25, 0.35]
        mods.append(p)

    def lc(theta, s, p):
        P, Tref, scale = theta
        ph = ((s["t"] - Tref + 0.5 * P) % P) - 0.5 * P
        p.per = P; p.a = (G * rho0 * 1.41 * (P * DAY) ** 2 / (3 * np.pi)) ** (1 / 3)
        m = batman.TransitModel(p, ph, supersample_factor=7, exp_time=s["cad"]).light_curve(p)
        return 1 - scale * (1 - m)

    def lnp(theta):
        P, Tref, scale = theta
        if not (0.2 < scale < 3 and abs(P - P0) < 0.002 and abs(Tref - Tref0) < 0.2):
            return -np.inf
        return -0.5 * sum(np.sum(((s["y"] - lc(theta, s, p)) / s["e"]) ** 2) for s, p in zip(segs, mods))

    # coarse grid in Tref, then emcee
    grid = Tref0 + np.linspace(-0.15, 0.15, 301)
    best = max(((lnp((P0, g, 1.0)), g) for g in grid))[1]
    nw = 24; p0 = np.array([P0, best, 1.0]) + np.array([2e-5, 2e-3, 0.05]) * np.random.default_rng(1).normal(size=(nw, 3))
    sam = emcee.EnsembleSampler(nw, 3, lnp); sam.run_mcmc(p0, 4000, progress=False)
    flat = sam.get_chain(discard=1500, thin=5, flat=True)
    q = lambda x: np.percentile(x, [15.87, 50, 84.13])
    P, Tr, sc = q(flat[:, 0]), q(flat[:, 1]), q(flat[:, 2])
    chi_null = -0.5 * sum(np.sum(((s["y"] - 1) / s["e"]) ** 2) for s in segs)
    dchi2 = 2 * (lnp((P[1], Tr[1], sc[1])) - chi_null)
    out_d = dict(tic=tic, P=P.tolist(), Tref_btjd=Tr.tolist(), depth_scale=sc.tolist(), dchi2_vs_flat=float(dchi2),
                 sectors=[s["sector"] for s in segs], shape=dict(k=float(k0), b=float(b0), rho=float(rho0)),
                 prior_P=P0, prior_T0=T00)
    np.save(Path(out).with_suffix(".npy"), flat)
    Path(out).write_text(json.dumps(out_d, indent=1))
    print(json.dumps(out_d, indent=1))
    # per-sector-group depth check: does each data set show the transit at the refined ephemeris?
    for s, p in zip(segs, mods):
        ph = ((s["t"] - Tr[1] + 0.5 * P[1]) % P[1]) - 0.5 * P[1]
        intr = np.abs(ph) < 0.4 * dur_d; oot = (np.abs(ph) > 1.2 * dur_d)
        d = np.mean(s["y"][oot]) - np.mean(s["y"][intr]); e = s["e"][0] * np.sqrt(1 / intr.sum() + 1 / oot.sum())
        print(f"  S{s['sector']}: depth {d * 1e6:7.0f} +- {e * 1e6:5.0f} ppm ({d / e:4.1f} sigma, {intr.sum()} in-transit points)")


if __name__ == "__main__":
    main(*sys.argv[1:7])
