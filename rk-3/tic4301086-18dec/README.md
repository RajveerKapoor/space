# TIC 4301086 — NextAstro aro1, 18 Dec 2026: reduction of request 49

Status: **the data cannot test the transit.** This note records what was delivered, what it
covers, and the depth limit it reaches. No transit is claimed and no null result is claimed
beyond the coverage.

## 1. What was delivered

71 FITS frames from the NextAstro DataCenter
(`downloads.nextastro.org/rajveerkapoor/TIC4301086test18Dec2026/ip/`), 2.8 GB, all complete
(9524 x 6340 SCI extensions, Rice-compressed). No calibration frames are archived with the run;
the pipeline's own flat/bias correction is already applied (`FLATERR` 0.0021 in the headers).

| header | value |
|---|---|
| OBJECT | TIC4301086test18Dec2026 |
| TELID / site | aro1, New Mexico (35.5543 N, -105.8702, 2194 m) |
| telescope | Astrophysics Riccardi-Honders 12 in (APTDIA 304.8 mm), f/4.8, FL 1473 mm |
| camera | QHY600M, 3.76 um pixels, 1x1 binning, 0.528 "/pix |
| field | 83.8' x 55.8' |
| filter / exptime | ip (Pan-STARRS i'), 60 s |
| sequence | 2026-12-18 11:48:07 -> 13:01:37 UTC, 71 frames, 62 s cadence, no gaps |
| airmass | 1.214 -> 1.523 |
| moon | down (alt -45 deg, 60 % illuminated) |
| sun altitude | -27.5 -> -13.2 deg (the last ~15 min are twilight) |
| FWHM | 4.4 - 5.3 " (FWHMASEC), i.e. 8-10 pix |
| sky | 9 -> 21 ADU/pix through dawn |

## 2. Coverage versus the transit

Ephemeris (rk-3 `paper_planets/ephemerides.py`): P = 19.009405 d, T0 = 2568.0357 BTJD,
T14 = 1.44 h, Tmid 2026-12-18 10:31 UTC +/- 0.22 h, depth 14,500 ppm.

Transit window: **09:48 - 11:14 UTC**, egress no later than 11:27 UTC at +1 sigma on Tmid.
First frame: **11:48:07 UTC**. Overlap: **zero**. The sequence is post-transit baseline only,
starting at least 21 min after the latest plausible egress.

## 3. Reduction

`phot5.py` (aperture photometry) and `analyze.py` (light curve, limits, figures).

- Target taken from the RK-3 candidate table, RA 115.8807, Dec +32.6111 (J2000); located on the
  frame with the header SIP WCS and confirmed by centroid.
- The telescope drifted up to ~113 px over the sequence; the shift was measured per frame from a
  bright isolated guide star and applied to all apertures.
- Aperture radius 14 px (7.4 "), background annulus 22-34 px, local median subtracted.
- 13 comparison stars of similar brightness, isolated by > 44 px, each normalised to its median
  and combined with inverse-variance weights to form the ensemble.
- Errors from photon statistics of the star plus sky inside the aperture (gain 1.0 e-/ADU).

## 4. Result

| quantity | value |
|---|---|
| target in-aperture flux | ~2,500 ADU per 60 s frame |
| per-point scatter (empirical RMS) | 43 mmag (4.3 %) |
| median formal error per point | 55 mmag |
| chi2 / dof about the mean | 0.73 |
| binned over the full 72 min | ~5 mmag |
| 3-sigma limit on an 86-min box | ~15,000 ppm (1.5 %) |

The predicted depth (14,500 ppm) is right at that limit: even with complete coverage of the
transit, this configuration would have produced a ~3-sigma blip at best. The limit is set by
the point-spread function, not the exposure time: at 5 " FWHM a 14 px aperture collects ~5,500
ADU of sky for every ~2,500 ADU of star, on a 0.3 m aperture.

## 5. Are the frames worth keeping

Only as (a) an out-of-transit baseline for the target and (b) a worked measurement of what aro1
delivers at 60 s. They cannot constrain the transit and need no further reduction. The 6 Jan 2027
transit is the only remaining shot, and this run shows it needs a larger aperture and better
seeing rather than longer exposures.

## 6. Files

- `finder_tic4301086.png` — 10.5' x 10.5' i-band field; red circle marks TIC 4301086.
- `lc_tic4301086.png` — light curve (ppm) and sky level; the predicted transit window lies
  entirely to the left of the data.
- `lc5.csv` — per-frame photometry: UTC, BJD_TDB, sky median, sky sigma, n comparisons, drift,
  target flux, target error.
- `stats.json` — summary numbers.
- `phot5.py`, `analyze.py` — the code that produced them.
