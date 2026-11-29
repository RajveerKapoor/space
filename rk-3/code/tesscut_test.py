"""Out-of-sample transit test with our own photometry on TESScut full-frame-image cutouts.

For sectors whose pixels the search never used, a 15x15 cutout is downloaded from MAST TESScut, a target
aperture is built from the pixels around the (proper-motion-corrected) target position that are brighter than
the local background by a threshold, the background is the median of the faintest 30% of pixels per cadence,
and the aperture light curve is detrended with the predicted transit windows masked.  The depth at each
predicted time is calibrated against random off-transit boxes, as in independent.py.
Usage: python tesscut_test.py TIC RA DEC PMRA PMDEC P T0 DUR_H OUT_PREFIX SECTOR [SECTOR ...]
(RA/Dec are Gaia DR3 J2016 coordinates, PM in mas/yr; sigma_P can be given with --sigma-p)"""
import io, sys, zipfile, json
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from wotan import flatten
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CACHE = Path(__file__).resolve().parent.parent / "work" / "tesscut_cache"


def cutout(ra, dec, sector, size=15):
    CACHE.mkdir(parents=True, exist_ok=True)
    fn = CACHE / f"cut_{ra:.5f}_{dec:.5f}_s{sector:04d}_{size}.fits"
    if not fn.exists():
        url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra}&dec={dec}&y={size}&x={size}&sector={sector}"
        r = requests.get(url, timeout=600); r.raise_for_status()
        z = zipfile.ZipFile(io.BytesIO(r.content))
        name = [n for n in z.namelist() if n.endswith(".fits")][0]
        fn.write_bytes(z.read(name))
    return fn


def photometry(fn, ra, dec):
    with fits.open(fn) as h:
        d = h[1].data; t = d["TIME"].astype(float); cube = d["FLUX"].astype(float); q = d["QUALITY"]
        wcs = WCS(h[2].header)
    # pixels off the detector (CCD edge) are NaN in every cadence: drop them instead of every cadence
    good_pix = np.isfinite(cube).mean(0) > 0.9
    ok = np.isfinite(t) & (q == 0) & np.isfinite(cube[:, good_pix]).all(1)
    t, cube = t[ok], cube[ok]
    cube[:, ~good_pix] = np.nan
    ny, nx = cube.shape[1:]
    tx, ty = map(float, wcs.world_to_pixel_values(ra, dec))
    flat = cube.reshape(len(t), -1)[:, good_pix.ravel()]
    bkg = np.median(np.sort(flat, axis=1)[:, : max(1, int(0.3 * flat.shape[1]))], axis=1)
    sub = cube - bkg[:, None, None]
    med = np.median(sub, 0)
    yy, xx = np.mgrid[0:ny, 0:nx]
    r = np.hypot(xx - tx, yy - ty)
    # optimal aperture: pixels within 3 px ranked by median flux; keep the N that minimises the 1-hour
    # robust scatter of the detrended light curve
    cand = np.flatnonzero((r.ravel() < 3.0) & good_pix.ravel())
    order = cand[np.argsort(med.ravel()[cand])[::-1]]
    cad = np.median(np.diff(t)); nbin = max(1, int(round((1 / 24) / cad)))
    best, best_ap = np.inf, None
    for N in range(1, min(25, order.size) + 1):
        lc = sub.reshape(len(t), -1)[:, order[:N]].sum(1)
        if np.median(lc) <= 0:
            continue
        x = lc / np.median(lc)
        tr = flatten(t, x, method="biweight", window_length=0.5, break_tolerance=0.4)
        resid = (tr - 1)[np.isfinite(tr)]
        m = resid.size // nbin * nbin
        binned = resid[:m].reshape(-1, nbin).mean(1)
        sc = 1.4826 * np.median(np.abs(binned - np.median(binned)))
        if sc < best:
            best, best_ap = sc, order[:N]
    ap = np.zeros(ny * nx, bool); ap[best_ap] = True; ap = ap.reshape(ny, nx)
    lc = sub[:, ap].sum(1)
    return t, lc / np.median(lc), ap, med, (tx, ty)


def run(tic, ra, dec, pmra, pmdec, P, T0, dur_h, out, sectors, sig_p=0.0, plot=True):
    """Return per-event DataFrame for the given sectors (see module docstring)."""
    dur = dur_h / 24; rng = np.random.default_rng(tic % 2**31)
    rows, panels = [], []
    for s in sectors:
        try:
            fn = cutout(ra, dec, s)
        except Exception as exc:
            rows.append(dict(sector=s, error=repr(exc)[:150])); continue
        with fits.open(fn) as h:
            tmid_sector = np.nanmedian(h[1].data["TIME"])
        yr = 2014.0 + (tmid_sector + 2457000 - 2456658.5) / 365.25
        ra_e = ra + pmra / 3.6e6 * (yr - 2016) / np.cos(np.radians(dec)); dec_e = dec + pmdec / 3.6e6 * (yr - 2016)
        with fits.open(fn) as h:
            w0 = WCS(h[2].header); img0 = np.nanmedian(h[1].data["FLUX"], 0)
        px0, py0 = map(lambda v: int(round(float(v))), w0.world_to_pixel_values(ra_e, dec_e))
        if not (0 <= px0 < img0.shape[1] and 0 <= py0 < img0.shape[0]) or img0[py0, px0] == 0:
            rows.append(dict(sector=s, note="target off-detector (CCD gap/edge) in this sector")); continue
        t, f, ap, med, (tx, ty) = photometry(fn, ra_e, dec_e)
        cad = np.median(np.diff(t))
        n = np.round((t - T0) / P); dt = t - (T0 + n * P)
        mask = np.abs(dt) < 0.75 * dur + 3 * sig_p * np.abs(n)
        tr = flatten(t[~mask], f[~mask], method="biweight", window_length=max(0.5, 3 * dur), return_trend=True, break_tolerance=0.4)[1]
        good = np.isfinite(tr)
        y = f / np.interp(t, t[~mask][good], tr[good]) - 1
        clip = y < 5 * 1.4826 * np.median(np.abs(y[~mask]))
        t, y, mask, n, dt = t[clip], y[clip], mask[clip], n[clip], dt[clip]
        boxes = []
        for _ in range(500):
            c = rng.uniform(t.min() + dur, t.max() - dur); m = np.abs(t - c) < dur / 2
            if m.sum() >= 0.6 * dur / cad and not mask[m].any():
                boxes.append(-np.mean(y[m]))
        boxes = np.array(boxes); bs = 1.4826 * np.median(np.abs(boxes - np.median(boxes)))
        for k in np.unique(n[np.abs(dt) < dur / 2]):
            tm = T0 + k * P; m = np.abs(t - tm) < dur / 2; cover = m.sum() * cad / dur
            if cover < 0.6:
                continue
            depth = -np.mean(y[m])
            rows.append(dict(sector=s, cycle=int(k), tmid=tm, timing_sigma_d=sig_p * abs(k), coverage=cover,
                             depth_ppm=depth * 1e6, box_sigma_ppm=bs * 1e6, rank=float(np.mean(boxes >= depth)),
                             aperture_px=int(ap.sum())))
            panels.append((s, tm, t, y))
        if not any(r.get("sector") == s and "cycle" in r for r in rows):
            rows.append(dict(sector=s, note="no predicted transit with >= 60% coverage"))
    res = pd.DataFrame(rows); res.to_csv(out + ".csv", index=False)
    if plot and panels:
        fig, axs = plt.subplots(1, len(panels), figsize=(4 * len(panels), 3.2), squeeze=False)
        for ax, (s, tm, t, y) in zip(axs.flat, panels):
            m = np.abs(t - tm) < 5 * dur
            ax.plot((t[m] - tm) * 24, y[m] * 1e3, ".", ms=2, color="0.6")
            b = np.linspace(-5 * dur_h, 5 * dur_h, 31); ii = np.digitize((t[m] - tm) * 24, b)
            ax.plot([((t[m] - tm) * 24)[ii == i].mean() for i in range(1, 31) if np.sum(ii == i) > 2],
                    [y[m][ii == i].mean() * 1e3 for i in range(1, 31) if np.sum(ii == i) > 2], "o-", color="C3")
            ax.axvspan(-dur_h / 2, dur_h / 2, color="C3", alpha=0.15); ax.set_title(f"TESScut S{s} {tm:.2f}", fontsize=9)
        fig.tight_layout(); fig.savefig(out + ".png", dpi=90)
    return res


def summarize(res):
    r = res.dropna(subset=["depth_ppm"]) if "depth_ppm" in res else res.iloc[0:0]
    if not len(r):
        return dict(n=0)
    w = 1 / r.box_sigma_ppm**2; m = float(np.sum(w * r.depth_ppm) / np.sum(w)); e = float(1 / np.sqrt(np.sum(w)))
    chi2 = float(np.sum(((r.depth_ppm - m) / r.box_sigma_ppm) ** 2))
    return dict(n=len(r), depth=m, err=e, snr=m / e, chi2=chi2, dof=len(r) - 1)


def main():
    a = sys.argv
    tic, ra, dec, pmra, pmdec, P, T0, dur_h, out = int(a[1]), float(a[2]), float(a[3]), float(a[4]), float(a[5]), float(a[6]), float(a[7]), float(a[8]), a[9]
    sig_p = float(a[a.index("--sigma-p") + 1]) if "--sigma-p" in a else 0.0
    sectors = [int(s) for s in a[10:] if s.isdigit() and int(s) < 200 and a[a.index(s) - 1] != "--sigma-p"]
    res = run(tic, ra, dec, pmra, pmdec, P, T0, dur_h, out, sectors, sig_p)
    sm = summarize(res)
    if sm["n"]:
        print(f"TIC {tic}: {sm['n']} predicted events, mean depth {sm['depth']:.0f} +- {sm['err']:.0f} ppm "
              f"({sm['snr']:.1f} sigma), chi2 {sm['chi2']:.1f} for {sm['dof']} dof")
    print(res.round(3).to_string())


if __name__ == "__main__":
    main()
