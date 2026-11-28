"""Pixel-level check of where a transit-like dip comes from.

For each requested sector, the TESS-SPOC target-pixel file is downloaded from MAST, every pixel is
detrended locally around each predicted transit (linear fit to flanking data), and the mean in-transit
deficit per pixel gives a difference image.  A Gaussian fitted to the difference image locates the source of
the dip; its offset from the target and from Gaia neighbours (ARI Heidelberg mirror) is reported.
Usage: python pixvet.py TIC P T0 DUR_H OUT_PREFIX SECTOR [SECTOR ...]
"""
import io, sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CACHE = Path(__file__).resolve().parent.parent / "work" / "tp_cache"


def tp_file(tic, sector):
    d = f"{tic:016d}"; path = "/".join(d[i:i + 4] for i in range(0, 16, 4))
    url = (f"https://archive.stsci.edu/hlsps/tess-spoc/s{sector:04d}/target/{path}/"
           f"hlsp_tess-spoc_tess_phot_{d}-s{sector:04d}_tess_v1_tp.fits")
    CACHE.mkdir(parents=True, exist_ok=True); fn = CACHE / url.split("/")[-1]
    if not fn.exists():
        r = requests.get(url, timeout=300); r.raise_for_status(); fn.write_bytes(r.content)
    return fn


def gaia_neighbours(ra, dec, radius_arcsec=150):
    q = (f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {radius_arcsec/3600}))")
    r = requests.post("https://gaia.ari.uni-heidelberg.de/tap/sync", timeout=120,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    g = pd.read_csv(io.StringIO(r.text))
    g["sep_arcsec"] = np.hypot((g.ra - ra) * np.cos(np.radians(dec)), g.dec - dec) * 3600
    return g.sort_values("sep_arcsec")


def gauss2d(p, xx, yy):
    x, y, a, s, b = p
    return a * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * s**2)) + b


def main():
    tic, P, T0, dur_h, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    sectors = [int(s) for s in sys.argv[6:]]
    dur = dur_h / 24
    res, imgs = [], []
    nb = None
    for s in sectors:
        try:
            fn = tp_file(tic, s)
        except Exception as exc:
            res.append(dict(sector=s, error=repr(exc))); continue
        with fits.open(fn) as h:
            d = h[1].data; t = d["TIME"].astype(float); cube = d["FLUX"].astype(float); q = d["QUALITY"]
            wcs = WCS(h[2].header); ap = h[2].data; ra0, de0 = h[0].header["RA_OBJ"], h[0].header["DEC_OBJ"]
        ok = np.isfinite(t) & (q == 0) & np.isfinite(cube.reshape(len(t), -1)).all(1)
        t, cube = t[ok], cube[ok]
        if nb is None:
            nb = gaia_neighbours(ra0, de0)
        n = np.round((t - T0) / P); dt = t - (T0 + n * P)
        diffs, wts = [], []
        for k in np.unique(n[np.abs(dt) < dur / 2]):
            win = (n == k) & (np.abs(dt) < 3 * dur)
            intr = win & (np.abs(dt) < 0.4 * dur); oot = win & (np.abs(dt) > 0.75 * dur)
            if intr.sum() < 3 or oot.sum() < 8:
                continue
            A = np.vstack([np.ones(oot.sum()), dt[oot]]).T
            coef, *_ = np.linalg.lstsq(A, cube[oot].reshape(oot.sum(), -1), rcond=None)
            pred = (np.vstack([np.ones(intr.sum()), dt[intr]]).T @ coef).reshape(intr.sum(), *cube.shape[1:])
            diffs.append(np.mean(pred - cube[intr], 0)); wts.append(intr.sum())
        if not diffs:
            res.append(dict(sector=s, error="no usable transits")); continue
        diff = np.average(diffs, axis=0, weights=wts)
        # noise image: scatter of the per-transit difference images
        derr = np.std(diffs, axis=0) / np.sqrt(len(diffs)) if len(diffs) > 2 else np.full(diff.shape, np.nan)
        oimg = np.median(cube, 0)
        ny, nx = diff.shape; yy, xx = np.mgrid[0:ny, 0:nx]
        tx, ty = map(float, wcs.world_to_pixel_values(ra0, de0))
        i0 = np.unravel_index(np.argmax(diff), diff.shape)
        fit = least_squares(lambda p: (gauss2d(p, xx, yy) - diff).ravel(), [i0[1], i0[0], diff.max(), 0.9, 0],
                            bounds=([-1, -1, 0, 0.4, -np.inf], [nx, ny, np.inf, 3, np.inf]))
        fx, fy = fit.x[:2]
        fra, fde = wcs.pixel_to_world_values(fx, fy)
        off = np.hypot((fra - ra0) * np.cos(np.radians(de0)), fde - de0) * 3600
        npx = [wcs.world_to_pixel_values(r, dd) for r, dd in zip(nb.ra, nb.dec)]
        nb_off = [np.hypot((fra - r) * np.cos(np.radians(de0)), fde - dd) * 3600 for r, dd in zip(nb.ra, nb.dec)]
        closest = int(np.argmin(nb_off))
        snr_img = diff / derr if np.isfinite(derr).all() else diff
        res.append(dict(sector=s, n_transits=len(diffs), src_x=float(fx), src_y=float(fy), tgt_x=float(tx), tgt_y=float(ty),
                        offset_target_arcsec=float(off), closest_gaia=int(nb.source_id.iloc[closest]),
                        closest_gaia_offset_arcsec=float(nb_off[closest]), closest_gaia_sep_from_target=float(nb.sep_arcsec.iloc[closest]),
                        peak_pixel_snr=float(np.nanmax(snr_img)), target_pixel_snr=float(snr_img[int(round(ty)), int(round(tx))])
                        if 0 <= round(ty) < ny and 0 <= round(tx) < nx else np.nan))
        imgs.append((s, oimg, diff, snr_img, (tx, ty), (fx, fy), npx, nb.phot_g_mean_mag.to_numpy(), ap))
    if imgs:
        fig, axs = plt.subplots(3, len(imgs), figsize=(4 * len(imgs), 11.5), squeeze=False)
        g0 = nb.phot_g_mean_mag.iloc[0]
        for j, (s, oimg, diff, snr_img, (tx, ty), (fx, fy), npx, gm, ap) in enumerate(imgs):
            for i, (img, ttl) in enumerate(((oimg, f"S{s} median flux"), (diff, "out - in (difference)"), (snr_img, "difference / error"))):
                a = axs[i, j]; a.imshow(img, origin="lower", cmap="viridis")
                a.contour((ap & 2) > 0, levels=[0.5], colors="orange", linewidths=1)
                for (x, y), g in zip(npx, gm):
                    if g < g0 + 5 and -0.5 < x < img.shape[1] - 0.5 and -0.5 < y < img.shape[0] - 0.5:
                        a.plot(x, y, "wx", ms=6, mew=1.5)
                a.plot(tx, ty, "r*", ms=13)
                if i > 0:
                    a.plot(fx, fy, "o", mfc="none", mec="magenta", ms=15, mew=2)
                a.set_title(ttl, fontsize=9)
        fig.suptitle(f"TIC {tic}: red star = target, white x = Gaia sources within 5 mag, magenta = dip source")
        fig.tight_layout(); fig.savefig(out + ".png", dpi=80)
    if nb is not None:
        nb.head(25).to_csv(out + "_gaia.csv", index=False)
    pd.DataFrame(res).to_csv(out + ".csv", index=False)
    print(pd.DataFrame(res).to_string())


if __name__ == "__main__":
    main()
