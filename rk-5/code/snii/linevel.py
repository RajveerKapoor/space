"""Absorption-minimum velocities of P-Cygni lines (Hbeta, Halpha, Fe II 5169) in observed or model spectra.

Method (same for data and models, so the comparison is like-for-like):
- smooth the spectrum with a Gaussian of 600 km/s FWHM in velocity space;
- in the window v in [v_lo, v_hi] blueward of the rest wavelength, take the wavelength of minimum flux;
- refine by fitting a parabola to the points within +-1500 km/s of that minimum;
- velocity: relativistic Doppler, v = c * ((1 - x^2) / (1 + x^2)) with x = lambda_min / lambda_rest.
"""
import numpy as np

C = 299792.458
LINES = {"Hb": 4861.33, "Ha": 6562.80, "FeII5169": 5169.03}


def smooth(lam, f, fwhm_kms=600.0):
    lnl = np.log(lam)
    grid = np.arange(lnl[0], lnl[-1], 1e-4)
    fg = np.interp(grid, lnl, f)
    sig = fwhm_kms / C / 2.3548 / 1e-4
    k = np.arange(-int(4 * sig) - 1, int(4 * sig) + 2)
    w = np.exp(-0.5 * (k / sig) ** 2); w /= w.sum()
    fs = np.convolve(fg, w, mode="same")
    return np.exp(grid), fs


def vmin(lam, f, line, v_lo=2000.0, v_hi=25000.0, z=0.0):
    lam = np.asarray(lam, float) / (1 + z); f = np.asarray(f, float)
    o = np.argsort(lam); lam, f = lam[o], f[o]
    l0 = LINES[line]
    ls, fs = smooth(lam, f)
    lmin_w = l0 * np.sqrt((1 - v_hi / C) / (1 + v_hi / C)); lmax_w = l0 * np.sqrt((1 - v_lo / C) / (1 + v_lo / C))
    m = (ls > lmin_w) & (ls < lmax_w)
    if m.sum() < 5:
        return np.nan
    i = np.argmin(fs[m]); lm = ls[m][i]
    mm = np.abs(ls - lm) / lm * C < 1500.0
    if mm.sum() >= 5:
        p = np.polyfit(ls[mm] - lm, fs[mm], 2)
        if p[0] > 0:
            lm = lm - p[1] / (2 * p[0])
    x = lm / l0
    return C * (1 - x * x) / (1 + x * x)
