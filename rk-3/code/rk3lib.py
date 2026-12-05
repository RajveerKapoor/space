"""Shared routines for the RK-3 habitable-zone transit search."""
import numpy as np
from numba import njit, prange

# Kopparapu et al. (2014, ApJL 787, L29) habitable-zone coefficients (1 Earth mass)
HZ = {
    "recent_venus":   (1.776, 2.136e-4, 2.533e-8, -1.332e-11, -3.097e-15),
    "runaway_gh":     (1.107, 1.332e-4, 1.580e-8, -8.308e-12, -1.931e-15),
    "max_gh":         (0.356, 6.171e-5, 1.698e-9, -3.198e-12, -5.575e-16),
    "early_mars":     (0.320, 5.547e-5, 1.526e-9, -2.874e-12, -5.011e-16),
}
RSUN_AU = 0.00465047


def seff(teff, limit):
    s, a, b, c, d = HZ[limit]
    t = np.clip(teff, 2600, 7200) - 5780.0
    return s + a * t + b * t**2 + c * t**3 + d * t**4


def lum(teff, rad):
    return rad**2 * (teff / 5772.0) ** 4


def mass_from_radius(rad):
    """Rough M-dwarf mass from radius (inverse of Mann et al. 2015/2019 trends; ~10%)."""
    return np.clip(0.0 + 1.03 * rad - 0.03, 0.08, 0.7)


def period_at_flux(teff, rad, mass, s):
    a = np.sqrt(lum(teff, rad) / s)
    return 365.25 * np.sqrt(a**3 / mass), a


def hz_periods(teff, rad, mass):
    return {k: period_at_flux(teff, rad, mass, seff(teff, k))[0] for k in HZ}


def t14_central(period, rad, mass):
    """Central-transit duration [d] for a circular orbit."""
    a = (mass * (period / 365.25) ** 2) ** (1 / 3) / RSUN_AU  # in stellar... in R_sun
    return period / np.pi * np.arcsin(np.minimum(1.0, rad / a))


def insolation(period, teff, rad, mass):
    a = (mass * (period / 365.25) ** 2) ** (1 / 3)
    return lum(teff, rad) / a**2


@njit(cache=True)
def _running_median_like(x):
    return np.median(x)


def detrend(t, f, e, window):
    """Biweight detrending (wotan) applied per contiguous segment; returns relative flux - 1."""
    from wotan import flatten
    flat = flatten(t, f, method="biweight", window_length=window, edge_cutoff=0.0, break_tolerance=0.4,
                   return_trend=False)
    return flat - 1.0


@njit(parallel=True, cache=True)
def bls_snr(t, y, w, freqs, dur_frac, nbin_min):
    """Weighted box search.

    t, y, w : time, detrended flux (zero mean), weights 1/sigma^2
    freqs   : trial frequencies [1/d]
    dur_frac: array (nfreq, ndur) of trial durations in phase units for each frequency
    Returns best SNR, depth, phase of transit start, duration (phase) for each frequency.
    SNR = -sum(w*y)/sqrt(sum(w)) over in-transit points (positive for dips).
    """
    nf = freqs.size
    nd = dur_frac.shape[1]
    out_snr = np.zeros(nf); out_dep = np.zeros(nf); out_ph = np.zeros(nf); out_q = np.zeros(nf)
    for i in prange(nf):
        f = freqs[i]
        qmin = dur_frac[i, 0]
        nb = max(nbin_min, int(np.ceil(2.5 / qmin)))
        mmax = max(1, int(round(dur_frac[i, nd - 1] * nb)))
        sw = np.zeros(nb + mmax); swy = np.zeros(nb + mmax)
        for k in range(t.size):
            ph = t[k] * f
            ph -= np.floor(ph)
            b = int(ph * nb)
            if b >= nb:
                b = nb - 1
            sw[b] += w[k]; swy[b] += w[k] * y[k]
        for b in range(mmax):          # wrap-around padding instead of modulo in the inner loop
            sw[nb + b] = sw[b]; swy[nb + b] = swy[b]
        best = 0.0; bdep = 0.0; bph = 0.0; bq = 0.0
        for j in range(nd):
            m = max(1, int(round(dur_frac[i, j] * nb)))
            cw = 0.0; cwy = 0.0
            for b in range(m):
                cw += sw[b]; cwy += swy[b]
            for b in range(nb):
                if cw > 0.0:
                    s = -cwy / np.sqrt(cw)
                    if s > best:
                        best = s; bdep = -cwy / cw; bph = b / nb; bq = m / nb
                cw += sw[b + m] - sw[b]
                cwy += swy[b + m] - swy[b]
        out_snr[i] = best; out_dep[i] = bdep; out_ph[i] = bph; out_q[i] = bq
    return out_snr, out_dep, out_ph, out_q


def freq_grid(pmin, pmax, tbase, rad, mass, oversample=2.0):
    """Frequency grid with phase drift over the baseline below (0.5*T14)/oversample."""
    freqs = []
    f = 1.0 / pmax
    fmax = 1.0 / pmin
    while f < fmax:
        p = 1.0 / f
        dur = t14_central(p, rad, mass)
        df = 0.5 * dur * f / (oversample * tbase)
        freqs.append(f)
        f += df
    return np.array(freqs)
