"""Which star dims?  Multi-source fit of per-sector difference images at fixed Gaia positions.

For each sector: per-pixel light curves from the TESS-SPOC target-pixel file; for every predicted transit a
straight-line baseline is fitted to pixels' flux 0.75-3 durations from the centre and the mean in-transit
deficit (|dt| < duration/2) is taken; deficits are averaged over transits -> difference image D.  The noise image
comes from the same measurement at 200 random out-of-transit times.  The median image is fitted with Gaussian
PSFs at the (proper-motion-corrected) Gaia positions of the target and neighbours within 90 arcsec and
G < G_target + 6, giving each star's flux F_k and a common PSF width; then D is fitted linearly with the same PSFs,
giving the flux each star loses, A_k.  The fractional dip of star k is A_k / F_k.  Sectors are combined with
inverse-variance weights.
Usage: python pixfit.py TIC P T0 DUR_H OUT_PREFIX SECTOR [SECTOR ...]
"""
import sys, io, json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent))
from pixvet import tp_file

ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"


def gaia_field(ra, dec, rad=90):
    q = (f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag, bp_rp FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad/3600}))")
    r = requests.post(ARI, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=120)
    g = pd.read_csv(io.StringIO(r.text))
    g["sep"] = np.hypot((g.ra - ra) * np.cos(np.radians(dec)), g.dec - dec) * 3600
    return g.sort_values("sep").reset_index(drop=True)


def diff_image(t, cube, P, T0, dur, rng):
    n = np.round((t - T0) / P); dt = t - (T0 + n * P)
    cad = np.median(np.diff(t))
    def deficit(center, ref_mask=None):
        win = np.abs(t - center) < 3 * dur
        intr = win & (np.abs(t - center) < dur / 2); oot = win & (np.abs(t - center) > 0.75 * dur)
        if intr.sum() < max(1, int(0.5 * dur / cad)) or oot.sum() < 6:
            return None
        x = t[oot] - center
        A = np.vstack([np.ones(x.size), x]).T
        coef, *_ = np.linalg.lstsq(A, cube[oot].reshape(oot.sum(), -1), rcond=None)
        base = coef[0].reshape(cube.shape[1:])            # baseline at the centre (in-transit mean ~ centre)
        xi = t[intr] - center
        pred = (np.vstack([np.ones(xi.size), xi]).T @ coef).reshape(intr.sum(), *cube.shape[1:])
        return np.mean(pred - cube[intr], 0)
    trs = [deficit(T0 + k * P) for k in np.unique(n[np.abs(dt) < dur / 2])]
    trs = [d for d in trs if d is not None]
    if not trs:
        return None, None, 0
    D = np.mean(trs, 0)
    # noise from random off-transit centres, averaged in groups of len(trs)
    rand = []
    for _ in range(400):
        c = rng.uniform(t.min() + 3 * dur, t.max() - 3 * dur)
        if np.min(np.abs(((c - T0 + P / 2) % P) - P / 2)) < 2 * dur:
            continue
        d = deficit(c)
        if d is not None:
            rand.append(d)
        if len(rand) >= 200:
            break
    rand = np.array(rand)
    E = np.std(rand, 0) / np.sqrt(len(trs))
    return D, E, len(trs)


def main():
    tic, P, T0, dur_h, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    sectors = [int(s) for s in sys.argv[6:]]
    dur = dur_h / 24; rng = np.random.default_rng(1)
    rows = []; field = None
    for s in sectors:
        try:
            fn = tp_file(tic, s)
        except Exception as exc:
            rows.append(dict(sector=s, error=repr(exc)[:100])); continue
        with fits.open(fn) as h:
            d = h[1].data; t = d["TIME"].astype(float); cube = d["FLUX"].astype(float); q = d["QUALITY"]
            wcs = WCS(h[2].header); ra0, de0 = h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]
        ok = np.isfinite(t) & (q == 0) & np.isfinite(cube.reshape(len(t), -1)).all(1)
        t, cube = t[ok], cube[ok]
        if field is None:
            field = gaia_field(ra0, de0, 120)
            pmr = field.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(field.dec)); pmd = field.pmdec.fillna(0) / 3.6e6
            sep2000 = np.hypot((field.ra - 16 * pmr - ra0) * np.cos(np.radians(de0)), field.dec - 16 * pmd - de0) * 3600
            cand = field[(sep2000 < 4) & (field.phot_g_mean_mag < 18)]
            tgt = (cand if len(cand) else field).sort_values("phot_g_mean_mag").iloc[0]
            g0 = tgt.phot_g_mean_mag
            field = field[(field.phot_g_mean_mag < g0 + 4.5)].reset_index(drop=True)
            field["sep"] = np.hypot((field.ra - tgt.ra) * np.cos(np.radians(tgt.dec)), field.dec - tgt.dec) * 3600
        D, E, ntr = diff_image(t, cube, P, T0, dur, rng)
        if D is None:
            rows.append(dict(sector=s, error="no usable transits")); continue
        # positions at the observation epoch (Gaia DR3 epoch 2016.0)
        yr = 2014.0 + (np.median(t) + 2457000 - 2456658.5) / 365.25
        dra = (field.pmra.fillna(0) / 3.6e6) * (yr - 2016.0) / np.cos(np.radians(field.dec))
        dde = (field.pmdec.fillna(0) / 3.6e6) * (yr - 2016.0)
        px = np.array(wcs.world_to_pixel_values(field.ra + dra, field.dec + dde)).T
        ny, nx = D.shape; yy, xx = np.mgrid[0:ny, 0:nx]
        inside = (px[:, 0] > -2) & (px[:, 0] < nx + 1) & (px[:, 1] > -2) & (px[:, 1] < ny + 1)
        idx = np.flatnonzero(inside)
        img = np.median(cube, 0)

        def psfs(sig, dx=0.0, dy=0.0):
            return np.array([np.exp(-((xx - px[i, 0] - dx) ** 2 + (yy - px[i, 1] - dy) ** 2) / (2 * sig**2)).ravel() for i in idx])

        def resid(p):
            sig, dx, dy, bkg = p[:4]
            M = psfs(sig, dx, dy).T
            amp, *_ = np.linalg.lstsq(M, img.ravel() - bkg, rcond=None)
            return M @ amp + bkg - img.ravel()
        fit = least_squares(resid, [0.9, 0.0, 0.0, np.percentile(img, 10)], bounds=([0.4, -1, -1, -np.inf], [2.5, 1, 1, np.inf]))
        sig, dx, dy, bkg = fit.x
        M = psfs(sig, dx, dy).T
        F, *_ = np.linalg.lstsq(M, img.ravel() - bkg, rcond=None)
        w = 1 / np.clip(E.ravel(), 1e-6, None) ** 2
        Mw = np.hstack([M, np.ones((M.shape[0], 1))]) * np.sqrt(w)[:, None]
        cov = np.linalg.pinv(Mw.T @ Mw)
        Acoef = cov @ (Mw.T @ (D.ravel() * np.sqrt(w)))
        A, Aerr = Acoef[:-1], np.sqrt(np.diag(cov))[:-1]
        for j, i in enumerate(idx):
            rows.append(dict(sector=s, n_transits=ntr, source_id=int(field.source_id[i]), sep=float(field.sep[i]),
                             G=float(field.phot_g_mean_mag[i]), flux=float(F[j]), lost=float(A[j]), lost_err=float(Aerr[j]),
                             frac_dip=float(A[j] / F[j]) if F[j] > 0 else np.nan,
                             frac_dip_err=float(Aerr[j] / F[j]) if F[j] > 0 else np.nan, psf_sigma=float(sig),
                             chi2_red=float(np.sum(((D.ravel() - np.hstack([M, np.ones((M.shape[0], 1))]) @ Acoef) ** 2) * w) / (D.size - len(Acoef)))))
    res = pd.DataFrame(rows); res.to_csv(out + ".csv", index=False)
    r = res.dropna(subset=["frac_dip_err"]) if "frac_dip_err" in res else res.iloc[0:0]
    r = r[(r.frac_dip_err > 0) & np.isfinite(r.frac_dip_err)]
    comb = []
    for sid, g in r.groupby("source_id"):
        wgt = 1 / g.frac_dip_err**2
        m = np.sum(wgt * g.frac_dip) / np.sum(wgt); e = 1 / np.sqrt(np.sum(wgt))
        # also in units of the flux the star must lose to produce the observed total dip
        comb.append(dict(source_id=sid, sep=g.sep.iloc[0], G=g.G.iloc[0], n_sectors=len(g), frac_dip=m, frac_dip_err=e,
                         snr=m / e, lost_total=float(np.sum(g.lost / g.lost_err**2) / np.sum(1 / g.lost_err**2)),
                         lost_total_err=float(1 / np.sqrt(np.sum(1 / g.lost_err**2)))))
    comb = pd.DataFrame(comb).sort_values("sep")
    comb.to_csv(out + "_combined.csv", index=False)
    pd.set_option("display.width", 200)
    print(comb.to_string(index=False))


if __name__ == "__main__":
    main()
