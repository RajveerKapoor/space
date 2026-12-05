"""Refine a candidate's linear ephemeris with every QLP sector in the cache, including out-of-sample sectors.

QLP raw (SAP) flux of every cached sector is detrended with a wotan biweight (0.75 d) fitted out of transit and
interpolated across the masked transits. A box of 0.8 x T14 (T14 from the in-sample MCMC posterior) is scanned over
a grid of period and epoch; each grid point's free-depth delta chi-square, divided by 2 for red noise, gives the
posterior. Transit predictions sample this grid (paper_planets/ephemerides.py, code/nextastro_windows.py).

Usage: python refine_ephemeris.py TIC P0 T0_0_BTJD CACHE_DIR FIT_DIR OUT_JSON
       (writes OUT_JSON plus OUT_grid.npy and OUT_grid.json next to it)
"""
import sys, json, glob
from pathlib import Path
import numpy as np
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
    """Box-model (P, epoch) grid posterior over all cached QLP sectors. A free-period MCMC was tried first and is not
    used: the likelihood has a family of near-equal solutions, which a grid captures and an MCMC does not mix over."""
    tic = int(tic); P0, T00 = float(P0), float(T00)
    ch = np.load(Path(fitdir) / f"tic{tic}_rho_chain.npy")
    k0, b0, rho0 = np.median(ch[:, 2]), np.median(ch[:, 3]), np.median(ch[:, 4])
    a0 = (G * rho0 * 1.41 * (P0 * DAY) ** 2 / (3 * np.pi)) ** (1 / 3)
    dur_d = P0 / np.pi * np.arcsin(np.sqrt((1 + k0) ** 2 - b0 ** 2) / a0)
    segs = load(cache, tic, P0, T00, dur_d)
    print("sectors:", [(s["sector"], s["t"].size, round(s["cad"] * 1440, 1), round(s["e"][0] * 1e6)) for s in segs])
    t = np.concatenate([s["t"] for s in segs]); y = np.concatenate([s["y"] for s in segs])
    w = 1 / np.concatenate([s["e"] for s in segs]) ** 2
    Tref0 = T00 + round((np.mean(t) - T00) / P0) * P0; half = 0.4 * dur_d            # box = 0.8 T14
    Ps = P0 + np.arange(-8e-4, 8e-4 + 1e-9, 2e-6); dTs = np.arange(-0.15, 0.15 + 1e-9, 0.001)
    D = np.zeros((Ps.size, dTs.size))                                                 # delta chi2 of a free-depth box
    for i, P in enumerate(Ps):
        ph = ((t - Tref0 + 0.5 * P) % P) - 0.5 * P
        o = np.argsort(ph); phs = ph[o]
        cw = np.concatenate([[0], np.cumsum(w[o])]); cy = np.concatenate([[0], np.cumsum((1 - y[o]) * w[o])])
        lo, hi = np.searchsorted(phs, dTs - half), np.searchsorted(phs, dTs + half)
        sw, sy = cw[hi] - cw[lo], cy[hi] - cy[lo]
        d = np.where(sw > 0, sy / np.maximum(sw, 1e-30), 0); D[i] = np.where(d > 0, d * d * sw, 0)
    L = np.exp((D - D.max()) / 4.0); L /= L.sum()                                      # noise scale 2 for red noise
    PP, TT = np.meshgrid(Ps, Tref0 + dTs, indexing="ij")
    idx = np.random.default_rng(2).choice(L.size, 20000, p=L.ravel())
    q = lambda x: np.percentile(x, [15.87, 50, 84.13])
    Pq, Tq = q(PP.ravel()[idx]), q(TT.ravel()[idx])
    i0 = np.argmin(abs(Ps - P0)); j0 = np.argmin(abs(dTs - ((T00 + round((Tref0 - T00) / P0) * P0) - Tref0)))
    summary = dict(tic=tic, P=Pq.tolist(), Tref_btjd=Tq.tolist(), dchi2_max=float(D.max()), dchi2_at_prior=float(D[i0, j0]),
                   sectors=[s["sector"] for s in segs], noise_scale=2.0, prior=dict(P=P0, T0=T00))
    out = Path(out)
    np.save(out.with_name(out.stem + "_grid.npy"), D)
    out.with_name(out.stem + "_grid.json").write_text(json.dumps(dict(Ps=Ps.tolist(), dTs=dTs.tolist(), Tref0=Tref0)))
    out.write_text(json.dumps(summary, indent=1)); print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:7])
