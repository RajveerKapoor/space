"""Difference-imaging photometry of KMTNet image stamps of KMT-2016-BLG-1369 = OGLE-2015-BLG-0142.

Stamps: 300x300-pixel cutouts (0.4"/pixel) of field BLG22 from KMTC (CTIO), KMTS (SAAO) and KMTA (SSO), 2015-2017,
supplied by KMTNet (C.-U. Lee, Dec 2026). Each site is reduced on its own:
  1. read the I-band stamps; mask saturated and dead pixels; FWHM from the image autocorrelation; sky = median;
  2. align every stamp to a template by FFT cross-correlation with a sub-pixel peak, shift with cubic splines;
  3. reference image = median of the best-seeing, low-sky frames of the reference season, each scaled to the first;
  4. for each frame, a delta-function convolution kernel (KSIZE x KSIZE) plus a constant background that turns the
     reference into the frame (Bramich 2008), solved over a box around the target with the target masked and
     iterative 4-sigma clipping;
  5. the target's difference flux by PSF fitting at the target position. PSF = empirical reference PSF convolved
     with the frame's kernel; dividing by the kernel sum (the photometric scale) puts every frame in reference
     units. The error comes from the difference image's scatter around the target.
The target position is found from the difference images of the most magnified frames.
Output per site (CSV): bjd_tdb, jd_mid, delta_flux (reference units; positive = brighter), error, fwhm_pix, sky,
scale, kernel_chi2, ...

usage: python kmt_dia.py OUT_DIR SITE STAMP_DIR [STAMP_DIR ...]   (SITE = CTIO, SAAO or SSO)
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from scipy import ndimage
from scipy.signal import fftconvolve

SITES = {"CTIO": (-30.1674, -70.8048, 2198), "SAAO": (-32.3797, 20.8107, 1798), "SSO": (-31.2733, 149.0614, 1165)}
TARGET = SkyCoord("17h56m35.58s", "-33d56m22.6s")
KSIZE = 15                      # kernel width (pixels)
BOX = 60                        # half-size of the kernel-fit box around the target (pixels)
MASK_R = 10                     # mask radius around the stamp centre in the kernel fit (the source can be ~7 px off-centre)
SAT = 50000.0


def read(path):
    h = fits.getheader(path)
    d = fits.getdata(path).astype(np.float64)
    bad = (d >= SAT) | (d <= 0)
    bad = ndimage.binary_dilation(bad, iterations=2)
    jd = float(h["JD"]) + float(h["EXPTIME"]) / 2 / 86400
    return d, bad, dict(file=os.path.basename(path), jd_mid=jd, exptime=float(h["EXPTIME"]),
                        filt=str(h["FILTER"]).strip(), airmass=float(h.get("SECZ") or np.nan))


def fwhm_acf(d, bad):
    """FWHM (pixels) from the autocorrelation of the sky-subtracted image (for a Gaussian PSF the ACF is sqrt(2) wider)."""
    x = np.where(bad, np.median(d), d) - np.median(d)
    x = np.clip(x, -5 * np.std(x), np.percentile(x, 99.9))
    f = np.fft.rfft2(x); acf = np.fft.irfft2(f * np.conj(f), s=x.shape); acf = np.fft.fftshift(acf)
    c = np.array(acf.shape) // 2
    prof = acf[c[0], c[1] - 15:c[1] + 16]
    prof = prof - np.median(acf[c[0], :20])
    peak = 0.5 * (prof[14] + prof[16])                       # skip the zero-lag noise spike
    half = peak / 2
    r = np.arange(1, 15)
    v = 0.5 * (prof[15 + r] + prof[15 - r])
    k = np.argmax(v < half)
    if k == 0:
        return np.nan
    rr = r[k - 1] + (v[k - 1] - half) / (v[k - 1] - v[k])     # half-width of the ACF at half maximum
    return 2 * rr / np.sqrt(2)


def shift_of(img, tmpl):
    a = img - np.median(img); b = tmpl - np.median(tmpl)
    a = np.clip(a, -3 * a.std(), np.percentile(a, 99.5)); b = np.clip(b, -3 * b.std(), np.percentile(b, 99.5))
    cc = np.fft.irfft2(np.fft.rfft2(a) * np.conj(np.fft.rfft2(b)), s=a.shape)
    cc = np.fft.fftshift(cc); c = np.array(cc.shape) // 2
    win = cc[c[0] - 20:c[0] + 21, c[1] - 20:c[1] + 21]
    iy, ix = np.unravel_index(np.argmax(win), win.shape)
    def sub(m1, m0, p1):
        den = m1 - 2 * m0 + p1
        return 0.0 if den == 0 else 0.5 * (m1 - p1) / den
    if 0 < iy < win.shape[0] - 1 and 0 < ix < win.shape[1] - 1:
        dy = iy - 20 + sub(win[iy - 1, ix], win[iy, ix], win[iy + 1, ix])
        dx = ix - 20 + sub(win[iy, ix - 1], win[iy, ix], win[iy, ix + 1])
    else:
        dy, dx = iy - 20, ix - 20
    return dy, dx                                              # img(x) ~ tmpl(x - (dy, dx))


def align(d, bad, dy, dx):
    a = ndimage.shift(d, (-dy, -dx), order=3, mode="nearest")
    b = ndimage.shift(bad.astype(float), (-dy, -dx), order=1, mode="constant", cval=1) > 0.05
    return a, b


def emp_psf(R, Rbad, size=25, nmax=25):
    """Median-stacked empirical PSF from bright, unsaturated, relatively isolated stars in the reference."""
    sky = np.median(R); sig = 1.4826 * np.median(np.abs(R - sky))
    mx = ndimage.maximum_filter(R, size=7)
    pk = np.argwhere((R == mx) & (R > sky + 30 * sig))
    h = size // 2; stamps = []
    order = np.argsort(-R[pk[:, 0], pk[:, 1]])
    for y, x in pk[order]:
        if y < h + 2 or x < h + 2 or y > R.shape[0] - h - 3 or x > R.shape[1] - h - 3:
            continue
        cut = R[y - h:y + h + 1, x - h:x + h + 1] - sky
        if Rbad[y - h:y + h + 1, x - h:x + h + 1].any():
            continue
        # isolation: no other peak brighter than 30 % of this one within 8 pixels
        near = pk[(np.abs(pk[:, 0] - y) <= 8) & (np.abs(pk[:, 1] - x) <= 8)]
        if any((yy, xx) != (y, x) and R[yy, xx] - sky > 0.3 * (R[y, x] - sky) for yy, xx in near):
            continue
        cy, cx = ndimage.center_of_mass(np.clip(cut[h - 3:h + 4, h - 3:h + 4], 0, None))
        cut = ndimage.shift(cut, (3 - cy, 3 - cx), order=3, mode="nearest")
        stamps.append(cut / cut[h - 6:h + 7, h - 6:h + 7].sum())
        if len(stamps) >= nmax:
            break
    psf = np.median(np.array(stamps), axis=0)
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    psf[np.hypot(yy, xx) > h] = 0
    psf = np.clip(psf, 0, None)
    return psf / psf.sum(), len(stamps)


def kernel_fit(R, I, mask, ks=KSIZE, niter=3):
    """Delta-function kernel K (ks x ks) and constant background b with I ~ R (x) K + b over unmasked pixels."""
    h = ks // 2
    ny, nx = I.shape
    ys, xs = np.mgrid[h:ny - h, h:nx - h]
    use = ~mask[h:ny - h, h:nx - h]
    cols = []
    for dy in range(-h, h + 1):
        for dx in range(-h, h + 1):
            cols.append(R[h + dy:ny - h + dy, h + dx:nx - h + dx][use])
    A = np.vstack(cols + [np.ones(use.sum())]).T
    y = I[h:ny - h, h:nx - h][use]
    w = np.ones_like(y)
    for _ in range(niter):
        Aw = A * w[:, None]
        N = A.T @ Aw + 1e-9 * np.eye(A.shape[1])               # normal equations (fast; well conditioned here)
        coef = np.linalg.solve(N, Aw.T @ y)
        r = y - A @ coef
        var = np.clip(A @ coef - coef[-1], 0, None) / 1.5 + np.median(np.abs(r)) ** 2 * 2.2   # rough Poisson + floor
        z = r / np.sqrt(var)
        s = 1.4826 * np.median(np.abs(z))
        w = (np.abs(z) < 4 * s) / var
    K = coef[:-1].reshape(ks, ks)
    chi2 = float(np.sum(w * r ** 2) / max(1, (w > 0).sum() - ks * ks - 1))
    return K, coef[-1], chi2


def convolve_ref(R, K):
    """R (x) K with the same correlation convention as kernel_fit (I(y,x) = sum K[dy,dx] R(y+dy, x+dx))."""
    return fftconvolve(R, K[::-1, ::-1], mode="same")


def psf_phot(D, psf, ty, tx, sig_pix, rad=None):
    """Linear fit D = a * P(shifted to (ty, tx)) + c within a radius; returns a, error."""
    h = psf.shape[0] // 2
    iy, ix = int(round(ty)), int(round(tx))
    P = ndimage.shift(psf, (ty - iy, tx - ix), order=3, mode="constant")
    cut = D[iy - h:iy + h + 1, ix - h:ix + h + 1]
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    rad = rad or h
    m = np.hypot(yy - (ty - iy), xx - (tx - ix)) <= rad
    X = np.vstack([P[m], np.ones(m.sum())]).T
    coef, *_ = np.linalg.lstsq(X, cut[m], rcond=None)
    cov = np.linalg.inv(X.T @ X) * sig_pix ** 2
    return coef[0], np.sqrt(cov[0, 0])


def locate_target(cuts, scale, jd, H, rmax=12):
    """Peak of (median difference image while magnified) - (median at baseline), within rmax of the stamp centre."""
    t = Time(jd, format="jd").datetime
    hi = np.array([(x.year == 2016 and (2, 15) <= (x.month, x.day) <= (5, 15)) for x in t])
    lo = np.array([x.year == 2017 for x in t])
    norm = cuts / scale[:, None, None]
    st = np.median(norm[hi], axis=0) - np.median(norm[lo], axis=0)
    sm = ndimage.gaussian_filter(st, 1.0)
    yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
    sm[np.hypot(yy, xx) > rmax] = -np.inf
    py, px = np.unravel_index(np.argmax(sm), sm.shape)
    cut = np.clip(st[py - 2:py + 3, px - 2:px + 3], 0, None)
    wy, wx = ndimage.center_of_mass(cut)
    print(f"  locator: {hi.sum()} magnified and {lo.sum()} baseline frames; peak {st[py, px]:.0f}, "
          f"rms {np.std(st[np.hypot(yy, xx) > rmax + 3]):.0f}", flush=True)
    return py - 2 + wy, px - 2 + wx


def main(out_dir, site, *stamp_dirs):
    os.makedirs(out_dir, exist_ok=True)
    files = sorted(f for d in stamp_dirs for f in glob.glob(os.path.join(d, "*.fits")))
    print(f"{site}: {len(files)} stamps", flush=True)
    frames = []
    for f in files:
        d, bad, meta = read(f)
        if meta["filt"] != "I":
            continue
        meta["fwhm"] = fwhm_acf(d, bad); meta["sky"] = float(np.median(d)); meta["path"] = f
        frames.append(meta)
    fr = pd.DataFrame(frames)
    print(f"  I-band frames: {len(fr)}; FWHM (pix) percentiles {np.nanpercentile(fr.fwhm, [5, 50, 95]).round(2)}", flush=True)
    # reference season: the latest year present (closest to baseline)
    yrs = Time(fr.jd_mid.values, format="jd").datetime
    fr["year"] = [t.year for t in yrs]
    ref_year = fr.year.max()
    cand = fr[(fr.year == ref_year) & fr.fwhm.notna()]
    cand = cand[cand.sky < cand.sky.quantile(0.5)].sort_values("fwhm").head(15)
    tmpl, tbad, _ = read(cand.path.iloc[0])
    stack = []
    for p in cand.path:
        d, bad, _ = read(p)
        dy, dx = shift_of(d, tmpl)
        a, b = align(d, bad, dy, dx)
        stack.append((a, b))
    # scale each to the first (robust linear fit on unmasked pixels)
    base, bmask = stack[0]
    scaled = []
    for a, b in stack:
        m = ~(b | bmask)
        A_ = np.vstack([a[m], np.ones(m.sum())]).T
        c, *_ = np.linalg.lstsq(A_, base[m], rcond=None)
        scaled.append(np.where(b, np.nan, a * c[0] + c[1]))
    R = np.nanmedian(np.array(scaled), axis=0)
    Rbad = ~np.isfinite(R)
    R = np.where(Rbad, np.nanmedian(R), R)
    psf, nstar = emp_psf(R, Rbad)
    fits.writeto(os.path.join(out_dir, f"{site}_reference.fits"), R.astype(np.float32), overwrite=True)
    print(f"  reference: {len(cand)} frames of {ref_year}, FWHM {cand.fwhm.min():.2f}-{cand.fwhm.max():.2f} pix; "
          f"PSF from {nstar} stars", flush=True)
    cy, cx = np.array(R.shape) / 2.0 - 0.5                 # stamps are centred on the event
    # pass 1: kernels and difference cutouts
    rows, cuts = [], []
    H = 20
    for _, m in fr.iterrows():
        if not np.isfinite(m.fwhm) or m.fwhm > 8.0:
            continue
        if len(rows) % 250 == 0:
            print(f"    ... {len(rows)} frames done", flush=True)
        d, bad, _ = read(m.path)
        try:
            dy, dx = shift_of(d, tmpl)
        except Exception:  # noqa: BLE001
            continue
        if abs(dy) > 15 or abs(dx) > 15:
            continue
        I, Ibad = align(d, bad, dy, dx)
        y0, y1, x0, x1 = int(cy) - BOX, int(cy) + BOX + 1, int(cx) - BOX, int(cx) + BOX + 1
        Rb, Ib = R[y0:y1, x0:x1], I[y0:y1, x0:x1]
        mb = (Ibad | Rbad)[y0:y1, x0:x1].copy()
        yy, xx = np.mgrid[y0:y1, x0:x1]
        mb |= np.hypot(yy - cy, xx - cx) < MASK_R
        K, bkg, chi2 = kernel_fit(Rb, Ib, mb)
        Dfull = Ib - (convolve_ref(Rb, K) + bkg)
        sc = K.sum()
        c0y, c0x = int(cy) - y0, int(cx) - x0
        cut = Dfull[c0y - H:c0y + H + 1, c0x - H:c0x + H + 1]
        ann = np.hypot(*np.mgrid[-H:H + 1, -H:H + 1])
        ring = cut[(ann > 8) & (ann < H)]
        sig = 1.4826 * np.median(np.abs(ring - np.median(ring)))
        rows.append(dict(file=m.file, jd_mid=m.jd_mid, fwhm_pix=m.fwhm, sky=m.sky, airmass=m.airmass, exptime=m.exptime,
                         dy=dy, dx=dx, scale=sc, kernel_chi2=chi2, sig_pix=sig))
        cuts.append((cut, K))
    lc = pd.DataFrame(rows)
    print(f"  kernels solved for {len(lc)} frames", flush=True)
    np.savez_compressed(os.path.join(out_dir, f"{site}_cuts.npz"), cuts=np.array([c[0] for c in cuts], np.float32),
                        kernels=np.array([c[1] for c in cuts], np.float32), psf=psf, jd=lc.jd_mid.values,
                        scale=lc.scale.values, sig=lc.sig_pix.values)
    ty, tx = locate_target(np.array([c[0] for c in cuts]), lc.scale.values, lc.jd_mid.values, H)
    print(f"  target found at ({ty - H:+.2f}, {tx - H:+.2f}) pix from the stamp centre", flush=True)
    # pass 2: PSF photometry
    fl, er = [], []
    for (cut, K), s, sig in zip(cuts, lc.scale, lc.sig_pix):
        P = fftconvolve(psf, K[::-1, ::-1], mode="same")
        P = P / P.sum()
        a, e = psf_phot(cut, P, ty, tx, sig, rad=4)
        fl.append(a / s); er.append(e / s)          # reference units
    lc["delta_flux"] = fl; lc["error"] = er
    loc = EarthLocation(lat=SITES[site][0] * u.deg, lon=SITES[site][1] * u.deg, height=SITES[site][2] * u.m)
    t = Time(lc.jd_mid.values, format="jd", scale="utc", location=loc)
    lc["bjd_tdb"] = (t.tdb + t.light_travel_time(TARGET, "barycentric")).jd
    lc["target_dy"], lc["target_dx"] = ty - H, tx - H
    lc = lc.sort_values("bjd_tdb")
    out = os.path.join(out_dir, f"KMT_{site}_I_dia.csv")
    lc.to_csv(out, index=False)
    print(f"  wrote {out}: {len(lc)} points", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], *sys.argv[3:])
