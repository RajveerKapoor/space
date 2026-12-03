"""Every fully observable transit of the RK-3 candidates from the NextAstro network sites, 2026-12-03 to 2027-06-30.

Sites and coordinates are NextAstro's public observatory list (sky.nextastro.org/arbiter/observatories/public/choices):
aro1/aro2 (New Mexico), mrc2 (California), eco1-3 / lcs1 / ssco1-2 (Victoria, Australia). Apertures are not public.

A window counts if the whole block (T14 + 2 x 1-sigma timing + 2 x 20 min baseline) has the Sun below -12 deg and
the target above 30 deg. Ephemerides: posterior (paper_planets/ephemerides.py) for the nine HZ candidates, the
four-sector grid posterior for TIC 30438054 (refine_ephemeris.py, noise scale 2), the search ephemeris for TIC 79490453
and the candidate-folder prediction for TIC 334984451. SNR per transit uses obsplan.py's noise model (photons,
scintillation and a red-noise floor of 500 ppm below 1 m, 250 ppm at >= 1 m).

Usage: python nextastro_windows.py OUT.csv
"""
import sys, json
import numpy as np, pandas as pd
from astropy.coordinates import EarthLocation, AltAz, SkyCoord, get_sun
from astropy.time import Time
import astropy.units as u

SITES = {"New Mexico (aro1/aro2)": (35.5543, -105.8702, 2100), "California (mrc2)": (34.4594, -119.6812, 300),
         "Victoria, Australia (eco/ssco/lcs)": (-37.70, 145.19, 150)}
# name, TIC, ra, dec, T14 (h), mid-transit depth (ppm), Tmag
CANDS = [("GJ 3426", 252947361, 106.907300, 48.687087, 1.53, 974, 10.73),
         ("LP 409-42", 306404119, 32.557978, 19.211130, 1.73, 3368, 12.68),
         ("TIC 30438054", 30438054, 198.532156, -37.595207, 1.29, 12384, 14.00),
         ("TIC 52176526", 52176526, 41.268566, 14.517239, 2.33, 6385, 13.80),
         ("TIC 219066321", 219066321, 251.704416, 34.854833, 1.59, 9209, 13.79),
         ("TIC 257023960", 257023960, 225.6932, 74.5889, 3.19, 2381, 13.24),
         ("TIC 4301086", 4301086, 115.8807, 32.6111, 1.44, 14497, 14.32),
         ("TIC 444060135", 444060135, 231.062664, 48.290230, 1.82, 19910, 14.57),
         ("TIC 198554292", 198554292, 237.586081, 60.111212, 2.25, 4736, 13.01)]


def snr(depth_ppm, dur_h, mag, aperture, airmass=1.2, height=2000):
    area = np.pi * (aperture / 2) ** 2 * 0.8
    rate = 9.3e9 * 10 ** (-0.4 * mag) * area * 0.25
    t = 60.0
    phot = 1 / np.sqrt(rate * t)
    scint = 0.09 * (aperture * 100) ** (-2 / 3) * airmass ** 1.75 * np.exp(-height / 8000) / np.sqrt(2 * t) * 1.5
    per_min = np.hypot(phot, scint); n_in = dur_h * 60
    white = per_min * np.sqrt(1 / n_in + 1 / (2 * n_in))
    floor = 250e-6 if aperture >= 1 else (500e-6 if aperture >= 0.3 else 1500e-6)
    return depth_ppm * 1e-6 / np.hypot(white, floor)


def transits(tic, start, end):
    """(mid BTJD, 1-sigma hours) for every transit in [start, end]."""
    b0, b1 = Time(start).jd - 2457000, Time(end).jd - 2457000
    if tic == 30438054:
        g = json.load(open("../work/fit/tic30438054_ephem_grid.json")); D = np.load("../work/fit/tic30438054_ephem_grid.npy")
        L = np.exp((D - D.max()) / 4.0); L /= L.sum()
        PP, TT = np.meshgrid(np.array(g["Ps"]), g["Tref0"] + np.array(g["dTs"]), indexing="ij")
        P = np.sum(L * PP); out = []
        n0 = int(np.ceil((b0 - g["Tref0"]) / P)); n1 = int(np.floor((b1 - g["Tref0"]) / P))
        for n in range(n0, n1 + 1):
            tt = (TT + n * PP).ravel(); w = L.ravel(); o = np.argsort(tt); c = np.cumsum(w[o])
            q = [tt[o][np.searchsorted(c, f)] for f in (0.1587, 0.5, 0.8413)]
            out.append((q[1], (q[2] - q[0]) / 2 * 24))
        return out
    res = json.load(open(f"../work/fit/tic{tic}_rho.json")); ch = np.load(f"../work/fit/tic{tic}_rho_chain.npy")
    tref = res["t0_btjd"][1] - np.median(ch[:, 1]); P, T0 = ch[:, 0], ch[:, 1] + tref
    Pm, Tm = np.median(P), np.median(T0); out = []
    for n in range(int(np.ceil((b0 - Tm) / Pm)), int(np.floor((b1 - Tm) / Pm)) + 1):
        t = T0 + n * P
        out.append((np.median(t), 0.5 * np.diff(np.percentile(t, [15.87, 84.13]))[0] * 24))
    return out


def main(out):
    rows = []
    for name, tic, ra, dec, t14, depth, mag in CANDS:
        tgt = SkyCoord(ra * u.deg, dec * u.deg)
        for tm, sig in transits(tic, "2026-12-03 06:00", "2027-06-30"):
            half = t14 / 2 + sig + 0.33
            ts = Time(tm + 2457000, format="jd") + np.linspace(-half, half, 25) * u.hour
            for site, (la, lo, h) in SITES.items():
                loc = EarthLocation(lat=la * u.deg, lon=lo * u.deg, height=h * u.m); f = AltAz(obstime=ts, location=loc)
                alt = tgt.transform_to(f).alt.deg
                if (get_sun(ts).transform_to(f).alt.deg < -12).all() and (alt > 30).all():
                    am = 1 / np.sin(np.radians(alt.min()))
                    rows.append(dict(candidate=name, tic=tic, site=site, mid_utc=Time(tm + 2457000, format="jd").iso[:16],
                                     sigma_h=round(sig, 2), block_start_utc=ts[0].iso[:16], block_end_utc=ts[-1].iso[11:16],
                                     block_h=round(2 * half, 1), min_alt=round(alt.min()), depth_ppm=depth,
                                     snr_0p4m=round(snr(depth, t14, mag, 0.4, am, h), 1), snr_0p6m=round(snr(depth, t14, mag, 0.6, am, h), 1),
                                     snr_1m=round(snr(depth, t14, mag, 1.0, am, h), 1)))
    d = pd.DataFrame(rows).sort_values(["candidate", "mid_utc"]); d.to_csv(out, index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
    print(d.groupby(["candidate", "site"]).head(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
