# Moving-object and background checks of the RK-3 habitable-zone candidates (2026-12-21)

Why this folder exists: one of the four transits of the headline candidate GJ 3426 b (TIC 252947361.01)
turned out to be made by an asteroid. This folder holds the analysis that found it, named the asteroid,
measured what is left of the signal, and checked every other candidate for the same failure.
See `LOG.md` section 53 for the narrative and `paper_planets/hz_candidates.tex` (Section 6) for the write-up.

## Results in one paragraph

* GJ 3426, Sector 20 event at BTJD 1850.566: a moving source (T ~ 16.7) crosses the TESS-SPOC stamp at
  27.6"/h (`track_s20.csv`). It first raises the aperture flux, then inflates the background estimate
  (TESS-SPOC SAP_BKG +813 ppm of the star in transit, 6.6 sigma against the same statistic elsewhere in the
  sector), which produces the 2,228 ppm "transit". The track matches main-belt asteroid **(244436) 2002 RT7**
  (Gaia DR3 and DR4 orbits, integrated with planetary perturbations): same rate and direction to 2"/h,
  predicted T ~ 16.65 (33 e/s) against 21-35 e/s observed, and a constant 7.0' offset from the geocentric
  prediction, the parallax expected for TESS ~3.0e5 km from Earth's centre.
* Without that event the BLS peak (10-45 d) is still at 14.114 d but SNR drops 7.97 -> 6.09, below the median
  maximum SNR of inverted, sector-shifted null light curves (6.48). The three remaining transits give
  612 +- 136 ppm at the fixed period (4.5 sigma; S47 from 2-min data), about 0.55-0.6 R_earth. Aliases P/2, P/3,
  P/4 are disfavoured. A free fit gives P = 14.11443 +- 0.00031 d, T0 = 2584.5251 +- 0.0151 BTJD; the next
  windows are +-1.3 h (1 sigma).
* The other 8 table candidates plus L 37-12: 56 in-sample transits checked. No other transit coincides with a
  moving source. TIC 198554292's Sector 22 transit has a one-cadence transient in the background pixels at its
  deepest point; L 37-12 has a 4-5 sigma background excess at 3 of 8 transits. Transits in strong scattered
  light (TIC 52176526, 219066321, 444060135, 257023960 and two of 198554292) cannot be tested this way.

## Scripts (run from a scratch folder holding the downloaded data)

| Script | What it does | Data it expects |
|---|---|---|
| `astcheck2.py` | own TESScut photometry + moving-source search at every predicted transit | TESScut 15x15 cutouts (`cut/`) |
| `hits.py` | prints the brightest residual pixels cadence by cadence | same |
| `bkgcheck.py` | TESS-SPOC background (SAP_BKG) residual in transit vs elsewhere in the sector -> `bkg_all.json` | TESS-SPOC HLSP light curves (`spoc/`) |
| `track_s20.py` | sky positions of the moving source -> `track_s20.npy/csv` | TESS-SPOC S20 target pixel file (`hlsp/`) |
| `sso_twobody_search.py` | two-body positions of all 154,741 Gaia DR3 orbits at the event | `orbits_all.csv` (gaiadr3.sso_orbits) |
| `sso_nbody_match.py` | integrates the 42 asteroids within 4 deg with planetary perturbations and compares with the track | same |
| `sso_2002rt7_check.py` | DR4 orbit and Gaia DR4 photometry of 2002 RT7 -> predicted position and TESS brightness | `dr4_244436.csv`, `obs_244436.csv` |
| `bls_check2.py`, `bls_null.py` | BLS with and without the asteroid window; inverted and sector-shifted null tests | TESS-SPOC S20/47/60 |
| `alias.py` | depth at the P/2, P/3, P/4 epochs | TESS-SPOC + S47 2-min SPOC |
| `ephem3.py` | refit of P, T0, duration from the three remaining transits -> `ephem3.json` | same |
| `tess_depths.py`, `s47pix.py`, `pixcheck.py` | per-reduction depths (TESS-SPOC, QLP, TARS), S47 pixel apertures, S20 pixel check | HLSPs, S47 TPFs |
| `mearth_prep.py`, `mearth_search.py` | MEarth-North DR11 light curves at the TESS ephemeris (uninformative: -0.74 +- 1.10 mmag) | MEarth DR11 `LSPMJ0707+4841` |
| `fig_gj3426_asteroid.py` | the paper figure | TESS-SPOC S20 TPF |
