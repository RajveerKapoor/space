"""Locate the source of a dip on the sky.

Per sector: difference image D and noise realisations from random off-transit times (pixfit.diff_image);
PSF width from a Gaussian fit to the median image; then a single Gaussian of that width, free position, free
amplitude and constant is fitted to D.  The position uncertainty is the scatter of refits after adding each noise
realisation to the best-fit model.  Pixel offsets are converted to arcsec east/north of the target (Gaia position
at the observation epoch) and sectors are combined with inverse-variance weights.  Gaia neighbours are listed
with their offsets for comparison.
Usage: python locate.py TIC P T0 DUR_H OUT_PREFIX SECTOR [SECTOR ...]"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).parent))
from pixvet import tp_file
from pixfit import gaia_field


def diff_with_noise(t, cube, P, T0, dur, rng, nrand=150):
    cad = np.median(np.diff(t))

    def deficit(center):
        win = np.abs(t - center) < 3 * dur
        intr = win & (np.abs(t - center) < dur / 2); oot = win & (np.abs(t - center) > 0.75 * dur)
        if intr.sum() < max(1, int(0.5 * dur / cad)) or oot.sum() < 6:
            return None
        x = t[oot] - center
        A = np.vstack([np.ones(x.size), x]).T
        coef, *_ = np.linalg.lstsq(A, cube[oot].reshape(oot.sum(), -1), rcond=None)
        xi = t[intr] - center
        pred = (np.vstack([np.ones(xi.size), xi]).T @ coef).reshape(intr.sum(), *cube.shape[1:])
        return np.mean(pred - cube[intr], 0)
    n = np.round((t - T0) / P); dt = t - (T0 + n * P)
    trs = [d for d in (deficit(T0 + k * P) for k in np.unique(n[np.abs(dt) < dur / 2])) if d is not None]
    if not trs:
        return None, None
    rand = []
    tries = 0
    while len(rand) < nrand * len(trs) and tries < 20 * nrand * len(trs):
        tries += 1
        c = rng.uniform(t.min() + 3 * dur, t.max() - 3 * dur)
        if np.min(np.abs(((c - T0 + P / 2) % P) - P / 2)) < 2 * dur:
            continue
        d = deficit(c)
        if d is not None:
            rand.append(d)
    rand = np.array(rand)
    k = len(trs)
    noise = np.array([rand[i * k:(i + 1) * k].mean(0) for i in range(len(rand) // k)])
    noise -= noise.mean(0)
    return np.mean(trs, 0), noise


def g2(p, xx, yy, s):
    x, y, a, b = p
    return a * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s**2)) + b


def main():
    tic, P, T0, dur_h, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    sectors = [int(s) for s in sys.argv[6:]]
    dur = dur_h / 24; rng = np.random.default_rng(7)
    rows = []; field = None
    for s in sectors:
        try:
            fn = tp_file(tic, s)
        except Exception as exc:
            print("S", s, exc); continue
        with fits.open(fn) as h:
            d = h[1].data; t = d["TIME"].astype(float); cube = d["FLUX"].astype(float); q = d["QUALITY"]
            wcs = WCS(h[2].header); ra0, de0 = h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]
        ok = np.isfinite(t) & (q == 0) & np.isfinite(cube.reshape(len(t), -1)).all(1)
        t, cube = t[ok], cube[ok]
        if field is None:
            field = gaia_field(ra0, de0, 90)
            # the TIC/TP position is at epoch J2000; move Gaia (J2016) positions back by proper motion to match
            pmr = field.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(field.dec)); pmd = field.pmdec.fillna(0) / 3.6e6
            sep2000 = np.hypot((field.ra - 16 * pmr - ra0) * np.cos(np.radians(de0)), field.dec - 16 * pmd - de0) * 3600
            cand = field[(sep2000 < 4) & (field.phot_g_mean_mag < 18)]
            tgt = (cand if len(cand) else field).sort_values("phot_g_mean_mag").iloc[0]
            g0 = tgt.phot_g_mean_mag
            field = field[field.phot_g_mean_mag < g0 + 7].reset_index(drop=True)
            field["sep"] = np.hypot((field.ra - tgt.ra) * np.cos(np.radians(tgt.dec)), field.dec - tgt.dec) * 3600
        D, noise = diff_with_noise(t, cube, P, T0, dur, rng)
        if D is None:
            print("S", s, "no usable transits"); continue
        yr = 2014.0 + (np.median(t) + 2457000 - 2456658.5) / 365.25
        tra = tgt.ra + (tgt.pmra / 3.6e6) * (yr - 2016) / np.cos(np.radians(tgt.dec)); tde = tgt.dec + (tgt.pmdec / 3.6e6) * (yr - 2016)
        tx, ty = map(float, wcs.world_to_pixel_values(tra, tde))
        img = np.median(cube, 0); ny, nx = img.shape; yy, xx = np.mgrid[0:ny, 0:nx]
        fo = least_squares(lambda p: (g2(p[:4], xx, yy, p[4]) - img).ravel(), [tx, ty, img.max(), np.percentile(img, 10), 0.8],
                           bounds=([tx - 2, ty - 2, 0, -np.inf, 0.3], [tx + 2, ty + 2, np.inf, np.inf, 2.5]))
        sig = fo.x[4]
        fit = lambda img_: least_squares(lambda p: (g2(p, xx, yy, sig) - img_).ravel(), [tx, ty, max(img_.max(), 1e-3), 0.0],
                                         bounds=([tx - 2.5, ty - 2.5, 0, -np.inf], [tx + 2.5, ty + 2.5, np.inf, np.inf])).x
        best = fit(D)
        model = g2(best, xx, yy, sig)
        sims = np.array([fit(model + nz) for nz in noise[:100]])
        ex, ey = np.std(sims[:, 0]), np.std(sims[:, 1])
        # pixel -> sky offsets (arcsec, east and north) from the target
        r1, d1 = wcs.pixel_to_world_values(best[0], best[1])
        de = (r1 - tra) * np.cos(np.radians(tde)) * 3600; dn = (d1 - tde) * 3600
        J = np.array([[(np.array(wcs.pixel_to_world_values(tx + 1, ty)) - np.array(wcs.pixel_to_world_values(tx, ty)))],
                      [(np.array(wcs.pixel_to_world_values(tx, ty + 1)) - np.array(wcs.pixel_to_world_values(tx, ty)))]]).reshape(2, 2)
        J[:, 0] *= np.cos(np.radians(tde)) * 3600; J[:, 1] *= 3600
        cov = J.T @ np.diag([ex**2, ey**2]) @ J
        amp_snr = best[2] / np.std(sims[:, 2])
        rows.append(dict(sector=s, east=de, north=dn, err_east=np.sqrt(cov[0, 0]), err_north=np.sqrt(cov[1, 1]),
                         amp_snr=amp_snr, psf_sigma_px=sig))
        print(f"S{s}: source {de:+6.1f} E {dn:+6.1f} N arcsec (+- {np.sqrt(cov[0,0]):.1f}, {np.sqrt(cov[1,1]):.1f}), amplitude SNR {amp_snr:.1f}")
    r = pd.DataFrame(rows); r.to_csv(out + ".csv", index=False)
    good = r[(r.amp_snr > 2) & (r.err_east < 30) & (r.err_north < 30)]
    if len(good):
        we, wn = 1 / good.err_east**2, 1 / good.err_north**2
        me, mn = np.sum(we * good.east) / np.sum(we), np.sum(wn * good.north) / np.sum(wn)
        se, sn = 1 / np.sqrt(np.sum(we)), 1 / np.sqrt(np.sum(wn))
        print(f"combined ({len(good)} sectors with amplitude SNR > 2): {me:+.1f} +- {se:.1f} E, {mn:+.1f} +- {sn:.1f} N arcsec; "
              f"offset from target {np.hypot(me, mn):.1f} arcsec")
        field["east"] = (field.ra - tgt.ra) * np.cos(np.radians(tgt.dec)) * 3600
        field["north"] = (field.dec - tgt.dec) * 3600
        field["chi2_vs_dip_source"] = ((field.east - me) / se) ** 2 + ((field.north - mn) / sn) ** 2
        print(field[["source_id", "sep", "phot_g_mean_mag", "east", "north", "chi2_vs_dip_source"]].head(10).round(2).to_string(index=False))
        field.to_csv(out + "_field.csv", index=False)


if __name__ == "__main__":
    main()
