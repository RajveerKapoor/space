"""Observability of predicted transits from free / education robotic-telescope networks.

For each candidate (ephemeris, duration, depth, i'-band magnitude ~ TESS magnitude for M dwarfs) and each
predicted transit between START and END, at each site: is the whole transit (ingress-1 sigma to egress+1 sigma)
in astronomical night (Sun < -12 deg) with the target above 30 deg?  For telescopes at the site, an expected
detection significance is estimated from photon noise + scintillation (Young 1967, Osborn et al. 2015 form) +
a red-noise floor on the transit-averaged depth (250 ppm for >= 1 m, 500 ppm for 0.4 m, 1500 ppm for 0.15 m).
Usage: python obsplan.py OUT_CSV"""
import sys
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun

START, END = Time("2026-11-29 00:00"), Time("2027-06-01 00:00")
# name: (TIC, ra, dec, P, T0_btjd, sigP, sigT0, dur_h, depth_ppm, mag)
CANDS = {
    "GJ 3426 (TIC 252947361)": (252947361, 106.907300, 48.687087, 14.1145112, 2584.520294, 0.00016, 0.0070, 1.32, 860, 10.73),
    "LP 409-42 (TIC 306404119)": (306404119, 32.557978, 19.211130, 21.4846239, 3218.171327, 0.00023, 0.0065, 1.66, 2400, 12.68),
    "TIC 30438054": (30438054, 198.532156, -37.595207, 7.389278, 2312.305384, 0.0002, 0.010, 1.57, 5800, 14.00),
    "TIC 52176526": (52176526, 41.268566, 14.517239, 21.87321, 2492.91011, 0.00033, 0.0075, 1.96, 5650, 13.80),
    "TIC 219066321": (219066321, 251.704416, 34.854833, 15.34484, 2710.46132, 0.00011, 0.0042, 1.36, 8200, 13.79),
    "TIC 257023960": (257023960, 225.6932, 74.5889, 45.2238, 2395.460, 0.0012, 0.016, 2.78, 2200, 13.24),
    "TIC 4301086": (4301086, 115.8807, 32.6111, 19.00915, 1845.690361, 0.00005, 0.004, 0.88, 9000, 14.32),
    "TIC 444060135": (444060135, 231.062664, 48.290230, 37.12018, 2700.4312, 0.00021, 0.0041, 1.36, 15000, 14.57),
    "TIC 198554292": (198554292, 237.586081, 60.111212, 75.08145, 2893.4427, 0.00059, 0.0051, 1.87, 3500, 13.01),
}
# site: (lat, lon, height_m, [(network/telescope, aperture_m)])
SITES = {
    "Haleakala (LCO)": (20.7075, -156.2571, 3055, [("LCO 0.4m", 0.4), ("LCO 2m FTN", 2.0)]),
    "McDonald (LCO)": (30.6801, -104.0153, 2070, [("LCO 0.4m", 0.4), ("LCO 1m", 1.0)]),
    "Teide (LCO)": (28.3003, -16.5117, 2330, [("LCO 0.4m", 0.4), ("LCO 1m", 1.0)]),
    "CTIO (LCO, Skynet PROMPT)": (-30.1673, -70.8048, 2198, [("LCO 0.4m", 0.4), ("LCO 1m", 1.0), ("Skynet PROMPT 0.4m", 0.4)]),
    "SAAO (LCO)": (-32.3806, 20.8101, 1460, [("LCO 0.4m", 0.4), ("LCO 1m", 1.0)]),
    "Siding Spring (LCO)": (-31.2733, 149.0700, 1165, [("LCO 0.4m", 0.4), ("LCO 1m", 1.0), ("LCO 2m FTS", 2.0)]),
    "Whipple Obs., Arizona (MicroObservatory)": (31.6810, -110.8780, 2345, [("MicroObservatory 0.15m", 0.15)]),
    "Sonoma, California (GORT/Exoplanet Watch)": (38.2590, -122.5730, 100, [("GORT 0.36m", 0.36)]),
}


def snr(depth_ppm, dur_h, mag, aperture, airmass, height):
    area = np.pi * (aperture / 2) ** 2 * 0.8
    rate = 9.3e9 * 10 ** (-0.4 * mag) * area * 0.25            # e-/s in an i'-like band
    t = 60.0
    phot = 1 / np.sqrt(rate * t)
    scint = 0.09 * (aperture * 100) ** (-2 / 3) * airmass ** 1.75 * np.exp(-height / 8000) / np.sqrt(2 * t) * 1.5
    per_min = np.hypot(phot, scint)
    n_in = dur_h * 60
    white = per_min * np.sqrt(1 / n_in + 1 / (2 * n_in))         # in-transit vs equal-length baseline
    floor = 250e-6 if aperture >= 1 else (500e-6 if aperture >= 0.3 else 1500e-6)
    return depth_ppm * 1e-6 / np.hypot(white, floor)


rows = []
for name, (tic, ra, dec, P, T0, sP, sT, dur, depth, mag) in CANDS.items():
    c = SkyCoord(ra * u.deg, dec * u.deg)
    n0 = int(np.ceil((START.jd - 2457000 - T0) / P)); n1 = int((END.jd - 2457000 - T0) / P)
    for n in range(n0, n1 + 1):
        tm = T0 + n * P; sig = np.hypot(sT, n * sP)
        t1 = Time(tm - dur / 48 - sig + 2457000, format="jd"); t2 = Time(tm + dur / 48 + sig + 2457000, format="jd")
        grid = t1 + np.linspace(0, 1, 15) * (t2 - t1)
        for site, (lat, lon, h, tels) in SITES.items():
            loc = EarthLocation(lat=lat * u.deg, lon=lon * u.deg, height=h * u.m)
            fr = AltAz(obstime=grid, location=loc)
            alt = c.transform_to(fr).alt.deg; sun = get_sun(grid).transform_to(fr).alt.deg
            ok = (alt > 30) & (sun < -12)
            if ok.mean() < 0.999:
                continue
            X = 1 / np.sin(np.radians(alt.min()))
            for tel, ap in tels:
                rows.append(dict(candidate=name, tic=tic, transit_mid_utc=Time(tm + 2457000, format="jd").utc.iso[:16],
                                 sigma_h=round(sig * 24, 2), site=site, telescope=tel, min_alt_deg=round(alt.min(), 1),
                                 depth_ppm=depth, duration_h=dur, mag=mag,
                                 expected_snr=round(snr(depth, dur, mag, ap, X, h), 1)))
df = pd.DataFrame(rows).sort_values(["transit_mid_utc", "candidate", "expected_snr"], ascending=[True, True, False])
df.to_csv(sys.argv[1], index=False)
print(len(df), "observable (transit, site, telescope) combinations")
best = df[df.expected_snr >= 3].groupby(["candidate", "transit_mid_utc", "sigma_h"]).apply(
    lambda g: "; ".join(f"{r.telescope} @ {r.site.split(' (')[0]} (SNR {r.expected_snr})" for r in g.itertuples()))
print(best.to_string())
