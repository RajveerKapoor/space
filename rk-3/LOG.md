# RK-3 research log

Every step of the RK-3 investigation is recorded here in the order it was done, including dead ends,
tool problems and null results. Times are UTC on 2026-11-28 unless stated otherwise.

## 0. Goal and starting point

- **Goal (from the project owner):** find an exoplanet that has not been discovered before and that could be
  suitable for life, or a black hole, by any legitimate means, and record every finding.
- RK-1 (single-transit giant candidate) and RK-2 (blind recovery of the known Teegarden's Star c) are already in
  this repository. RK-2 showed that a blind search can land on an already-published planet, so RK-3 removes
  known signals against every public catalogue it can reach *before* calling anything new.
- A previous session (another assistant) began a blind QLP search of 3,119 cool dwarfs near the southern TESS
  continuous viewing zone (Sectors 94-98). Its working files lived in `/tmp` on a different machine and were not
  available here, so that search was not resumed. Its selection idea (many-sector cool dwarfs) is kept.

## 1. Strategy

Why M dwarfs: the habitable zone (HZ) of a star of 0.1-0.6 solar radii lies at orbital periods of roughly
4-130 days, so TESS can catch several transits, and an Earth-sized planet blocks 0.2-1% of the light.

Plan:
1. Harvest every TESS-SPOC full-frame-image (FFI) light curve of cool dwarfs (TIC Teff <= 4000 K,
   R <= 0.65 R_sun, Tmag <= 16.5) in Sectors 1-81.
2. Stitch all sectors per star, detrend, and run a weighted box search restricted to each star's habitable-zone
   periods (0.8 x recent-Venus period to 1.25 x early-Mars period, Kopparapu et al. 2014).
3. Remove everything already known: TOIs, CTOIs, confirmed planets, every SPOC two-minute TCE (S1-S108 runs)
   and every TESS-SPOC FFI TCE host.
4. Vet survivors (odd/even, secondary eclipse, single-event dominance, centroid motion, background, pixels).
5. Test survivors with *independent* data: predicted transits in Sectors 82-108, which the search never saw.
6. In parallel, screen Gaia DR3 two-body orbits for unseen companions too massive to be stars (black holes).

## 2. Data access (15:45-16:00)

- Network reaches MAST, ExoFOP, NASA Exoplanet Archive, Gaia archive, Hugging Face. VizieR at
  `vizier.cds.unistra.fr/viz-bin/VizieR` returned 404 (not needed so far).
- Found a public Parquet mirror of all TESS-SPOC FFI light curves for Sectors 1-81 binned to 30 minutes
  (`nyu-planet-finders/tess-spoc-ffi-binned`, 252.8 GB, CC BY 4.0; built from the MAST TESS-SPOC HLSP).
  Row groups hold ~2,000 stars; rows are not sorted by TIC, so every row group must be touched.
  Reading only the time/flux/flux_err columns of one row group takes ~1.8 s (~8 MB/s per connection).
- `code/harvest.py` keeps only cool-dwarf rows. Test on Sector 14: 7,584 cool dwarfs of 156,208 stars in 30 s.
  Full run started with three workers.

## 3. Catalogues of known signals (16:00)

`code/known.py` compiles (downloaded 2026-11-28):

| Source | Rows | Stars |
|---|---:|---:|
| ExoFOP TOI list | 8,175 | 7,835 |
| ExoFOP CTOI list | 5,139 | 4,936 |
| NASA Exoplanet Archive `pscomppars` (with TIC) | 6,162 | 4,566 |
| SPOC two-minute TCEs, 133 single/multi-sector runs to S108 | 342,199 | 68,624 |
| TESS-SPOC FFI TCE hosts (DV products, S36+) | 220,237 | 115,201 |

Problem encountered: a first Exoplanet Archive query used the column `gaia_id`, which no longer exists
(ORA-00904); the column is now `gaia_dr3_id`. Re-queried successfully.

## 4. Search code and benchmark (16:00-16:15)

- `code/rk3lib.py`: HZ limits, period/duration relations, numba box-search kernel.
  `code/search.py`: per-star pipeline. Details: 0.25 d trimmed after every gap > 0.5 d; wotan biweight
  detrending with window 3x the longest expected transit (0.5-1.0 d); per-sector robust noise weights;
  flares removed (> 3 sigma upward plus two following bins); frequency grid with total phase drift below a quarter
  of the transit duration across the baseline; five trial durations 0.33-1.5x the central-transit duration;
  up to three passes per star with the previous signal masked; each peak is checked at P/2 and P/3.
- **Benchmark on TOI-700 (TIC 150428135, M2 V, southern CVZ), 24 sectors harvested at the time:**
  - First version (1-134 d, two passes): recovered TOI-700 c (16.0512 d, SNR 28.8) and TOI-700 b
    (9.9771 d, SNR 10.5). 59 s per star: too slow for tens of thousands of stars.
  - HZ-restricted version (20.5-134 d): pass 1 returned c at twice its period (32.102 d, with a matching
    "secondary" at phase 0.5), pass 2 the other half of c's transits.
  - Added the P/2, P/3 check. Final benchmark: pass 1 **c at 16.051 d**, pass 2 **TOI-700 d at 37.4237 d**
    (published 37.426 d; SNR 10.7, 598 ppm, 1.12 R_earth, 0.90 S_earth), pass 3 **b at 9.977 d** (via P/3).
    9.5 s per star. The pipeline therefore recovers a known Earth-sized habitable-zone planet in these data.

## 5. Harvest result (16:05)

- All 81 sectors harvested: **596,700 cool-dwarf light curves of 166,042 stars** (4.4 GB). Per sector
  3,154-10,546 cool dwarfs (fewest in Sectors 65, 80, 81). No download errors were logged.
- Regrouped into 64 shards by TIC (3 min). Sectors per star: median 2, mean 3.6, maximum 38;
  30,516 stars have >= 5 sectors, 6,005 >= 13 and 3,151 >= 26.
- Two more catalogues added to the known-signal table: the TESS eclipsing-binary catalogue (Prsa et al. 2022,
  Sectors 1-26; 4,584 rows) and the Hawthorn et al. (2024) duotransit list (85), both through the
  `nyu-planet-finders/reference-catalogs` mirror.

## 6. Independent-sector test validated on TOI-700 d (16:10)

`code/independent.py` takes a search ephemeris, finds every SPOC two-minute, TESS-SPOC and QLP light curve of
the star in Sectors >= 82 on MAST, detrends with the predicted windows masked and measures the depth at each
predicted time, calibrated against 400 random off-transit boxes per sector.

With the ephemeris the search itself produced for TOI-700 d (P = 37.4237 d, T0 = 1330.4743 BTJD, 2.28 h):
QLP 5 predicted events in Sectors 87-97, mean depth **600 +- 86 ppm (7.0 sigma)**; SPOC two-minute 6 events,
**708 +- 77 ppm (9.1 sigma)**. Every individual event is positive. This shows the test can confirm a genuine
Earth-sized HZ planet from search-only information, and is the bar any new candidate must clear.

## 7. Gaia access problems (16:00-16:10)

- `gea.esac.esa.int/tap-server/tap` (sync and async) returned an HTML page titled "Gaia Science Archive - DR1
  Release" instead of query results. The ESA archive appears to be mid-reconfiguration.
- The ARI Heidelberg mirror (`gaia.ari.uni-heidelberg.de/tap`) answers synchronous ADQL in seconds. An async job
  there produced nothing after 15 min and was killed. Solution counts on the mirror: Orbital 134,598;
  AstroSpectroSB1 33,467; SB1 181,327; OrbitalTargetedSearch(+Validated) 533; OrbitalAlternative(+Validated) 629;
  EclipsingBinary 86,918; SB2 4,630 (and small SB1C/SB2C/EclipsingSpectro sets).
- A long synchronous join on the ARI mirror was cut by the network proxy after ~5 min
  ("Remote end closed connection without response"). The download was rewritten as 35 short source_id slices
  of `nss_two_body_orbit` (no join), with `gaia_source` photometry fetched afterwards only for orbits whose
  mass function exceeds 0.4 M_sun.

## 8. Full search launched (16:09)

- Four workers (one numba thread each) over 64 shards, 166,042 stars. Stars whose habitable-zone period range
  cannot hold two transits in their data span are skipped automatically (P_max = min(1.25 P_early-Mars, 150 d,
  baseline/2)).
- wotan warned for a few faint stars that the median-normalised PDCSAP trend is zero or negative at some points;
  such stars have very large scatter and therefore tiny weights. Noted for vetting.

## 9. Pixel-level check validated on TOI-700 c (16:15)

`code/pixvet.py` builds per-sector difference images from TESS-SPOC target-pixel files with a local linear
baseline around each predicted transit. For TOI-700 c in Sectors 30, 33 and 34 the fitted dip source lies
9.1, 5.7 and 5.5 arcsec from the TIC position (0.26-0.43 TESS pixels); the "closest Gaia source" 3.1 arcsec away
is TOI-700 itself displaced by proper motion since J2000. Sector 31 contained no usable transit.

## 10. Gaia DR3 black-hole screen (16:15-16:25)

**Data.** 350,554 two-body orbits from the ARI mirror: Orbital 134,598; AstroSpectroSB1 33,467; SB1 181,327;
OrbitalAlternative(+Validated) 629; OrbitalTargetedSearch(+Validated) 533.

**Method** (`blackhole/dark_companions.py`). Astrometric orbits: photocentre semi-major axis a0 from the
Thiele-Innes elements, f = (a0/parallax)^3 / P_yr^2, which equals M2^3/(M1+M2)^2 for a dark companion (a luminous
companion can only lower it). SB1 orbits: f = 1.0361e-7 (1-e^2)^1.5 K^3 P (a minimum). M1 is a rough
main-sequence mass from M_G. A first run crashed because a few spurious orbits have f > 1e5 M_sun; the root
bracket was widened.

**Result.** 2,381 orbits with f > 0.4 M_sun, 308 with f > 1; **597 with M2 > 2.5 M_sun and M2 > M1**
(SB1 493, Orbital 40, AstroSpectroSB1 33, OrbitalAlternative 31).

**Recovery check.** Gaia BH1 (DR3 4373465352415301632) gives M2 = 12.7 M_sun with this crude M1 (published
9.6); Gaia BH2 (DR3 5870569352746779008) gives 9.4 M_sun (published 8.9). Both are found.

**Astrometric consistency test** (`blackhole/rv_consistency.py`): inclination from the Thiele-Innes elements,
predicted RV range 2 K1 for a dark companion, compared with Gaia's own epoch-RV range `rv_amplitude_robust`.
- Gaia BH2: predicted 49.4 km/s, observed 37.0 km/s over 32 epochs (ratio 0.75) - consistent.
- **DR3 6281177228434199296** (P = 154 d, M2 = 12.1 M_sun claimed, 233 pc): predicted 167 km/s, observed
  **20 km/s** over 7 epochs (ratio 0.12) - inconsistent; the astrometric orbit is almost certainly spurious.
- **DR3 3509370326763016704** (P = 109 d, M2 = 3.7 M_sun claimed, 125 pc): predicted 126 km/s, observed
  **16 km/s** over 12 epochs (ratio 0.13) - inconsistent.
- The 31 OrbitalAlternative solutions with M2 = 30-290,000 M_sun are faint (G = 15-19), low-parallax-S/N
  solutions with periods clustered near 8, 16, 25 and 31 d: clearly spurious.
- The remaining ~3 M_sun AstroSpectroSB1/Orbital cases have luminous giant primaries (M_G -2.6 to +1), where the
  table mass is capped at 3 M_sun and a luminous companion of similar mass cannot be excluded.

**SB1 consistency test** (`blackhole/sb1_consistency.py`): a1 sin i = K P sqrt(1-e^2)/2pi gives a minimum
wobble; if it exceeds 1 mas for P < 1000 d the star cannot have RUWE < 1.4. 479/493 pass; 455 also have an
epoch-RV range within 0.6-1.4 of 2K. Only **3 have dwarf-like primaries** and pass both tests; nearly all others
are luminous giants (M_G < 1), whose companions can be ordinary stars.
- DR3 4060365702574410752 (f = 9.8 M_sun!) and DR3 3998734261904478848 fail: minimum wobbles 6.3 and 4.3 mas but
  RUWE 0.82 and 1.10.
- **DR3 6021285355771958528 = TYC 7350-249-1** (P = 269.5 d, K = 41.3 +- 1.4 km/s, f = 1.91 M_sun, M2 >= 3.3 M_sun,
  RUWE 7.0, minimum wobble 4.7 mas): passes both tests. Gaia GSP-Phot/FLAME: Teff 5,877 K, log g 4.14,
  [M/H] -0.43, A_G 0.84, M = 1.09 M_sun, R = 1.59 R_sun, L = 2.7 L_sun. A >= 3.3 M_sun normal star would be
  ~30x brighter than this primary.

**Novelty check.** The CDS SIMBAD/VizieR sites returned "This page is currently unavailable" (404); the SIMBAD
mirror at `simbad.cfa.harvard.edu` works.
- TYC 7350-249-1 is already in Jayasinghe et al. 2023 (MNRAS 521, 5927), a search for compact companions to
  high-mass-function Gaia SB1s. That paper reports no strong non-interacting compact-object candidates and notes
  many candidates lie above the main sequence, implying luminous companions; this star is ~1.6 mag above the
  main sequence for its colour.
- DR3 6281177228434199296 and 3509370326763016704 were studied by El-Badry et al. 2023 (MNRAS 518, 1057),
  Tanikawa et al. 2023 (ApJ 946, 79), Shahaf et al. 2023 (MNRAS 518, 2991) and a 2026 RV follow-up paper
  (ApJ 1007, 160).
- DR3 1765585841919040768 (UCAC4 504-140826) is also in Jayasinghe et al. 2023 and in the Gaia DR3 eclipsing
  binary catalogue.

**Conclusion.** No new black-hole candidate survives in Gaia DR3: the screen recovers Gaia BH1 and BH2, and every
other high-mass companion either fails an internal consistency test or has already been examined in the
literature. Gaia DR4 (epoch astrometry and RVs, expected December 2026) is the real opportunity; the same code
can be rerun on it.

## 11. Search speed, a baseline bias, and the first false positive (16:25-16:50)

- **Speed.** The first full launch ran at ~2.1 h per shard per worker (~34 h total). Profiling showed the box
  search itself dominated. Changes: a second/third pass only when the previous pass reached SNR >= 7 (a pass
  after a non-detection can only return a weaker noise peak); the longest trial period capped at one third of
  the star's total observed time (fewer than three transits could not pass the cuts anyway); four trial durations
  (0.35-1.4 x central duration); wrap-around padding instead of a modulo in the kernel. TOI-700 b, c, d are still
  recovered. New estimate ~6 h for all stars, so the search runs in two tiers: stars with >= 6 sectors
  (20,714) first, then stars with 1-5 sectors (145,328).
- **Baseline bias found in the first shard.** TIC 38954627 (new to every catalogue; P = 7.9833 d, 8,050 ppm,
  85 transits in 32 sectors, would be 2.0 R_earth at 1.8 S_earth) had a phase-0.5 *brightening* of -5.9 sigma.
  Flare clipping and skewed noise leave the mean of the detrended flux away from zero, and the search measured
  boxes against zero. Fix: re-centre every sector on its own mean after clipping (`search.py: clean`).
  The search was restarted at 16:46 UTC with the fix; the first shard's output is kept in
  `work/det_v1_biased/` (not used further).
- **TIC 38954627 is stellar rotation, not a planet.** The phase-0.5 hump survived the fix. The fold shows a
  smooth ~21-hour wave rather than a box, and passes 1-3 all return ~7.9834 d after masking. A Lomb-Scargle
  periodogram of the un-detrended flux peaks at **0.726 d with 9,400 ppm amplitude**; 7.9833 / 0.7258 = 11.00.
  The 0.5-1 d biweight window does not fully remove a 0.7-d spot modulation, and the box search locks onto a
  multiple of the rotation period. Centroid and background shifts were insignificant (0.6, 0.4 and 1.1 sigma).
- **New automated checks** (`code/vet_batch.py`): local depth against flanking windows, flank level, phase-0.5
  box of either sign, odd/even, per-transit chi2, SNR in each half of the transits, and a rotation-alias flag
  (detection period within 1% of an integer multiple or divisor of one of the three strongest Lomb-Scargle
  periods). The secondary cut in `rank.py` is now two-sided. Test: TOI-700 c and d pass (flank -1.3 and
  -2.0 sigma, strongest periodicity 59 ppm); TIC 38954627 is flagged as a rotation alias.

## 12. Triage of the first four tier-1 shards (17:05-17:30)

Shards 00-03 (1,272 stars with >= 6 sectors).

- `code/triage.py` chains: label against known signals -> screening cuts -> automated vetting -> one row per
  distinct signal. `code/matchknown.py` now also flags **integer multiples (n <= 300) of a known short-period
  signal**: e.g. TIC 279251651 = TOI-419 (FP, eclipsing binary at 0.40384 d) produced detections at 41.60 d
  (= 103 x) and 13.33 d (= 33 x), harmonics of the binary that the detrending did not fully remove.
- Rotation-alias rule tightened (|P/P_rot - n| < 0.03 and rotation amplitude >= 30% of the transit depth); the
  1%-relative version flagged too many signals by chance.
- Visual inspection of four "auto-pass" signals revealed two more false-positive classes, and checks for both
  were added to `code/vet_batch.py`:
  - **Data-edge events.** TIC 10588033 (30.95 d, 2,190 ppm, 1.7 R_earth, 0.73 S_earth - superficially an ideal
    HZ super-Earth): three of four "transits" fall within one duration of a data gap or segment end (Sectors 52,
    53, 79); without them the SNR is 1.5. TIC 422355010 (79.49 d, 0.42 S_earth) and TIC 153860033
    (38.00 d, 1.03 S_earth) also rely partly on segment-end events. New flag: SNR >= 6 and >= 3 transits after
    discarding events within max(0.3 d, duration) of an edge.
  - **Eccentric eclipsing binaries.** TIC 350933889 (16.75 d, 3,680 ppm, 0.9 h, an SPOC FFI TCE host) has a
    second eclipse of similar depth at phase 0.497 (1.3 h from exact half-phase), which the phase-0.5 test missed.
    New check: the strongest box dip at any phase more than three durations from the primary (11.5 sigma here;
    3.4 sigma for TOI-700 d). Flag if >= 5 sigma.
- With all flags, 14 of 101 screened signals in these shards pass. The independent-sector test (Section 6) is
  now run in batch for every passing signal (`code/indep_batch.py`), comparing the measured depth with both zero
  and the depth expected from the search. Many of these stars have **no TESS light curve after Sector 81**, so
  for them only the internal checks are available.
- First independent results (from the pre-edge-check shortlist): TIC 441807873 (62.85 d, expected 1,385 ppm)
  measured 115 +- 385 ppm in QLP Sectors >= 82, 3.3 sigma below expectation; TIC 391554433 -404 +- 736 ppm;
  TIC 278776514 -555 +- 483 ppm. None of these reproduces.

## 13. Alternate-reduction test (17:35)

Many shortlisted stars have no TESS light curve after Sector 81 (TESS-SPOC FFI products end near Sector 86;
QLP covers Tmag <= 13.5; two-minute data exist only for selected targets). For these, `independent.py` now has an
alternate-reduction mode: the same Sector 1-81 epochs measured in SPOC two-minute light curves and QLP FFI light
curves, which use different pixels/cadence or different apertures and detrending from the TESS-SPOC FFI data the
search used. Validation on TOI-700 d with the search ephemeris: SPOC 674 +- 47 ppm (14.4 sigma, 18 events),
QLP 573 +- 56 ppm (10.3 sigma, 17 events). A dip present only in the TESS-SPOC FFI reduction is a processing
artefact.

Independent-sector results so far (Sectors >= 82): TIC 355651712 expected 14,951 ppm, measured 756 +- 1,505
(9.4 sigma below expectation); TIC 441810113 expected 664 ppm, measured -491 +- 322 (TESS-SPOC); TIC 441807873
expected 1,385 ppm, measured 115 +- 385. 11 of 14 shortlisted signals have no light curve after Sector 81.

## 14. Alternate-reduction results and the first surviving candidate: TIC 334984451 (17:05-17:25)

Alternate-reduction test (Sectors 1-81, SPOC two-minute and QLP; measured depth vs. search depth):

| TIC | P (d) | expected ppm | best product | measured ppm | vs 0 | vs expected | verdict |
|---|---:|---:|---|---:|---:|---:|---|
| 334984451 | 23.899 | 2,564 | SPOC 2-min | 2,505 +- 370 | 6.8 | -0.2 | reproduced (QLP 1,405 +- 376) |
| 172519043 | 28.609 | 1,644 | QLP | 1,228 +- 214 | 5.7 | -1.9 | reproduced (SPOC 1,384 +- 220) |
| 441810113 | 50.983 | 664 | QLP | 481 +- 86 | 5.6 | -2.1 | reproduced, but not in its one Sector >= 82 event |
| 355651712 | 15.438 | 14,951 | QLP | 14,538 +- 3,079 | 4.7 | -0.1 | reproduced, but **refuted at 9.4 sigma in Sectors >= 82** |
| 165819712 | 34.400 | 4,372 | QLP | 3,373 +- 894 | 3.8 | -1.1 | weakly reproduced |
| 193720192 | 27.914 | 3,151 | QLP | 2,351 +- 733 | 3.2 | -1.1 | weakly reproduced |
| 456294979 | 24.099 | 2,170 | QLP | 1,184 +- 321 | 3.7 | -3.1 | partial |
| 57160643 | 30.143 | 2,813 | QLP | 1,291 +- 382 | 3.4 | -4.0 | partial |
| 154256770 | 38.028 | 8,078 | QLP | 8,732 +- 2,886 | 3.0 | 0.2 | one event only |
| 405253504 | 12.768 | 2,022 | QLP | -59 +- 264 | -0.2 | -7.9 | QLP refutes (SPOC 2-min 1,805 +- 362) - conflicting |
| 235555395 | 30.466 | 2,908 | QLP | 220 +- 335 | 0.7 | -8.0 | refuted |
| 441807873 | 62.851 | 1,385 | QLP | 341 +- 122 | 2.8 | -8.5 | refuted |

Reproduction in other reductions of the *same exposures* excludes processing artefacts but not astrophysical
false positives (blends, stellar variability), so the reproduced signals were taken to pixel level.

**Pixel-level location.** A first multi-source fit at fixed Gaia positions (`code/pixfit.py`) works for TOI-700 c
(on-target dip 2,302 +- 266 ppm, 8.6 sigma) but is degenerate when faint neighbours lie within ~1.5 pixels: for
TIC 334984451 it returned 83 +- 87 ppm on the target. Checking the raw aperture sums showed the dip *is* in the
pixels (1,258-3,068 ppm per transit) and is concentrated in the core pixels (1,020-2,966 ppm within 1.5 px),
with a negligible spatially uniform component, so the multi-source fit was misleading, not the signal.
`code/locate.py` instead fits a single PSF at a free position to each sector's difference image, with errors from
noise realisations at random off-transit times, and combines sectors on the sky. Validation on TOI-700 c: source
2.7 arcsec from the target (chi2 4.8), 15-arcsec neighbours excluded (chi2 80-104).

**TIC 334984451** (Gaia DR3 1364812135607228672 = 2MASS J17183140+4629437 = LAMOST J171831.39+462944.1,
M3 V per LAMOST, 68.2 pc, Hercules; Tmag 12.51; TIC Teff 3,491 K, R 0.44 R_sun, M 0.44 M_sun; Gaia RUWE 1.16;
TIC contamination 1.0%):
- 7 transits in Sectors 24, 25, 26 (2020), 53 (2022), 78, 79, 80 (2024); per-transit depths 1,432-3,190 ppm,
  chi2 3.1 for 6 dof; odd/even 0.5 sigma; phase-0.5 box 0.1 sigma; no rotation alias (strongest periodicity
  8.6 d, 394 ppm); centroid and background shifts < 0.3 sigma.
- Two-minute SPOC data dip at all four covered events (S24, S25, S26, S53: 1,645-3,041 ppm, each deeper than
  every random off-transit box).
- Dip source on the sky: -0.5 +- 2.5 arcsec E, -1.9 +- 2.6 arcsec N of the target (chi2 0.6). The only neighbour
  within 30 arcsec bright enough to matter (G = 17.86, 19.3 arcsec, 4.2 mag fainter) is excluded at chi2 = 55.
- MCMC (stellar-density prior from TIC): P = 23.89885 +- 0.00015 d, T0 = 2755.1066 +- 0.0042 BTJD,
  Rp/R* = 0.046 +- 0.004, **Rp = 2.21 +- 0.20 R_earth**, b = 0.70 (+0.10/-0.16). Free-density fit:
  rho* = 14.8 (+8.0/-6.2) rho_sun vs TIC 5.0 (1.6 sigma), b = 0.31.
- Insolation 1.74 S_earth (TIC luminosity 0.026 L_sun); equilibrium temperature ~320 K for zero albedo, ~290 K
  for albedo 0.3. This is slightly **inside the inner edge of the optimistic (recent-Venus) habitable zone**
  (period 23.9 d vs 26.8 d at that edge). 3D climate models of slowly rotating planets around M dwarfs put the
  inner edge at higher fluxes (cloud feedback), so it is a warm, near-HZ sub-Neptune rather than a temperate one.
- Novelty: no TOI, CTOI, confirmed planet, SPOC two-minute TCE (all runs to S108), SPOC FFI TCE, TESS EB or
  duotransit entry; ExoFOP lists no planet parameters or follow-up; SIMBAD's three references are stellar
  catalogues/rotation studies; no web or literature hits for the TIC or Gaia ID (2026-11-28).
- No TESS light curve after Sector 81 exists yet, so there is no out-of-sample test. Next predicted transits:
  2026-12-05 17:28 UTC, 2026-12-29 15:02, 2027-01-22 12:37 (+- 0.3 h); full list in
  `results/candidates/TIC334984451/predicted_transits_2026_2028.csv`.

Status: **planet candidate**. It still needs (i) a transit seen from the ground or by TESS at a predicted time,
(ii) high-resolution imaging to rule out a companion within ~2 arcsec, and (iii) radial velocities for a mass
(a 2.2 R_earth planet of ~6 M_earth would induce ~3 m/s).

## 15. TIC 172519043 is a rotation alias; prewhitening test added (17:25)

TIC 172519043 (28.609 d, 1,644 ppm, 1.8 R_earth, 1.05 S_earth - inside the optimistic HZ, reproduced in SPOC
two-minute and QLP data) fails at pixel and variability level:
- Dip location: dominated by a Sector 45 event at the start of a data segment (amplitude SNR 11.4) placed 15.7
  arcsec from the target (target excluded at chi2 = 76); other sectors are uninformative (amplitude SNR <= 1).
- The star rotates in 0.5502 d (695 ppm); **28.6092 / 0.5502 = 51.996**. The automated alias rule missed it because
  the multi-year periodogram's top peak was a neighbouring spot-evolution alias (0.54979 d -> 52.04 multiples).
- Direct test (`code/prewhiten.py`): fitting and removing a sinusoid + two harmonics at each sector's own rotation
  peak (transit windows masked) drops the box SNR **7.40 -> 4.08** and the depth 1,463 -> 657 ppm. The same test
  leaves TIC 334984451 unchanged (8.06 -> 8.13) and kills TIC 38954627 (12.40 -> 3.41).
  Verdict: rotation alias, rejected.
- The prewhitening test is now part of `vet_batch.py` for every star with a rotation period < 5 d
  (flag: SNR after prewhitening < 75% of before).

## 16. Shards 00-07 triage with prewhitening; two more survivors (17:30-17:45)

After adding the prewhitening flag, 15 of 186 screened signals in shards 00-07 pass every automatic check.
Independent tests and inspection:

| TIC | P (d) | expected ppm | Sectors >= 82 (predicted events) | Sectors 1-81 other reductions | verdict |
|---|---:|---:|---|---|---|
| 317846468 | 30.4949 | 932 | **QLP S85+S86: 755 +- 194 (3.9 sigma, -0.9 vs expected)** | SPOC 966 +- 155; QLP 498 +- 86 | **survives; out-of-sample prediction recovered** |
| 232973380 | 38.4449 | 3,325 | no data | QLP 2,466 +- 372 (6.6 sigma); SPOC 2,262 +- 699 | survives (host is a 1.1" binary) |
| 230125061 | 42.6130 | 4,266 | -2,868 +- 962 (3 events) | 2,105 +- 604 (3.5 sigma) | refuted out of sample |
| 229650375 | 103.74 | 1,419 | -2,790 +- 470 (1 event) | - | refuted |
| 395326726 | 42.918 | 842 | -186 +- 128 (2 events) | - | refuted; 3 of 4 events at gaps |
| 8547142 | 16.077 | 9,242 | no data | QLP 12 +- 1,636 | refuted; events at gaps |
| 441810113 | 50.983 | 664 | S85: -491 +- 322 (1 event) | QLP 481 +- 86, SPOC 463 +- 161 | **low confidence**: conservative-HZ, ~1.1 R_earth, 15 transits all positive, survives prewhitening (7.34 -> 6.98/6.33) but the fold carries the star's 0.354-d rotation pattern and the single out-of-sample event shows no dip |

**TIC 317846468** (Gaia DR3 2281683891192051968, 2MASS 23370803+7734191; M dwarf, Tmag 11.59, 53.9 pc,
TIC Teff 3,555 K, R 0.477 R_sun; proper motion 436 mas/yr; **Gaia RUWE 6.2**; TIC contamination 12%):
- 4 transits (S18, S24, S78, S79; 2019-2024), per-transit depths 958, 958, 575, 919 ppm (chi2_red 0.69);
  odd/even and phase-0.5 consistent; strongest periodicity 4.2 d (162 ppm), SNR after prewhitening 6.98 vs 7.38.
- **Out-of-sample:** the Sector 1-81 ephemeris predicted transits at BTJD 3628.70 (S85) and 3659.19 (S86);
  QLP measured 762 +- 282 and 749 +- 266 ppm there (random-box ranks 0.02 and 0.04).
- Pixel level: free-position location is low-S/N (0.2-2.7 per sector); the multi-source fit (`pixfit.py`, now
  with proper-motion-aware target matching) gives 770 +- 490 ppm on the target and excludes the G = 15.5 neighbour
  at 29 arcsec (needs ~1.1%, measures -0.40 +- 0.22%) and the bright G = 12.0 star at 60 arcsec; the G = 15.7
  star at 39 arcsec is disfavoured at 2.5 sigma.
- MCMC: P = 30.4948 +- 0.0004 d, Rp/R* = 0.028 +- 0.0025, **Rp = 1.46 +- 0.12 R_earth** (undiluted), insolation
  1.50 S_earth (at the optimistic recent-Venus inner edge). **Caveat:** free-density fit rho* = 1.2 (+0.7/-0.6)
  rho_sun vs 4.3 from the TIC: the 4.9-h transit is too long for a central transit of this star (eccentric orbit,
  e >~ 0.4, or a blend). RUWE 6.2 suggests an unresolved companion, which would dilute the transit and could
  host it.
- Novelty: no entry in any catalogue in Section 3; no SIMBAD/literature check yet beyond the catalogues.

**TIC 232973380** (Gaia DR3 1686225433383640448; Tmag 12.94; TIC distance 92 pc):
- Gaia resolves **two stars 1.12 arcsec apart** with G = 14.69 and 14.86, identical parallaxes (11.10 and
  11.07 mas) and common proper motion: a physical M-dwarf binary (~100 AU projected).
- 4 transits (S15, S22, S47, S74): 3,939, 3,181, 2,851, 1,265 ppm; dip source -1.8 +- 1.8 E, +2.9 +- 1.9 N arcsec,
  consistent with the pair (chi2 3.4 and 2.0) and excluding every other source within 90 arcsec (chi2 > 600).
- The TESS depth is diluted by the companion (factor ~1.9-2.2), so the true depth is ~6,000-7,000 ppm and the
  planet radius roughly 3-3.5 R_earth around a ~0.4 R_sun star; with each star carrying about half the combined
  luminosity, insolation is ~0.45-0.5 S_earth, inside the conservative HZ. A temperate sub-Neptune, if real.
- No TESS light curve after Sector 81.

## 17. Verification pass on the survivors (17:45-18:30), requested by the project owner

The owner asked to let the search run and to do what is needed to verify the candidates as planets. Public data
cannot confirm a planet (that needs radial velocities or new transit photometry), but they can test everything
else. Steps taken:

**(a) Own photometry from raw TESS images, including sectors the search never saw** (`code/tesscut_test.py`):
15x15-pixel TESScut cutouts, background from the faintest 30% of pixels, an aperture optimised for minimum
1-hour scatter, detrending with the predicted windows masked, depth at each predicted time calibrated against
500 random boxes. Sector coverage from the TESScut sector service. Validation on TOI-700 d (Sectors 87-97,
search ephemeris): **722 +- 83 ppm (8.7 sigma)**, matching SPOC two-minute 708 +- 77. (A first version with a
fixed-threshold aperture and no proper-motion correction gave 321 +- 159 ppm; both were fixed.)

**(b) Results.**
- **TIC 317846468 - withdrawn.** Our photometry recovers the in-sample dips strongly (S18, 24, 78, 79:
  1,094 +- 104 ppm, 10.5 sigma) but finds nothing at the three clean predicted times outside the search data:
  S59 (2022, a sector absent from the TESS-SPOC product) +205 +- 154, S85 +238 +- 171, S86 -49 +- 162 ppm,
  combined ~130 +- 93 ppm against ~1,000 ppm expected. S58 falls on a post-gap ramp and is unusable. The period
  is fixed to ~0.001 d by the consecutive S78/S79 events and 55 cycles of baseline, and no dip appears within
  +-1 d of any predicted time, so this is not an ephemeris error. The QLP "recovery" in S85/S86 (2.7 sigma per
  event) is not confirmed by the more sensitive photometry. Most likely explanation: four unrelated dip-like
  events that the box search aligned (the look-elsewhere effect with only four events).
- **TIC 232973380 - downgraded to weak.** The star fell in a CCD gap in S21 (two thirds of the cutout is
  off-silicon; the tool now detects this) and S48 has no predicted transit, so there is no out-of-sample test.
  Our photometry of the in-sample events gives 4,484 +- 642 (S15), 13,533 +- 685 (S22, an event at a segment
  edge), 1,245 +- 471 (S47) and 559 +- 619 ppm (S74): the non-edge depths are mutually inconsistent
  (chi2 ~23 for 2 dof), so the signal rests largely on one event.
- **TIC 441810113 - rejected.** Out of sample (S85) -347 +- 383 ppm; in sample our photometry gives 1,124
  (S48), 144 (S57) and 5,760 +- 425 ppm (S74, a segment-edge event).
- **TIC 334984451 - strengthened.** Our photometry gives a dip at every predicted time in all eight sectors
  (S24 2,689 +- 673; S25 2,297 +- 661; S26 2,944 +- 1,122; S51 3,092 +- 761; S53 1,120 +- 677; S78 1,436 +- 785;
  S79 1,737 +- 646; S80 2,296 +- 819 ppm), mean **2,123 +- 261 ppm (8.1 sigma)**, mutually consistent
  (chi2 ~6 for 7 dof), matching the search depth of 2,218 ppm. The S51 event (BTJD 2707.31) lies in a stretch
  that the TESS-SPOC product had flagged out (gap 2704.70-2710.29, scattered light), so it was not used by the
  search; it is consistent but sits in a noisy, scattered-light segment and is not counted as an independent
  detection.

**(c) TIC 334984451 transit shape from SPOC two-minute data** (`code/fit2min.py`; 1,123 points, 4 transits,
free stellar density): Rp/R* = 0.0516 +- 0.0034 (**Rp = 2.48 +- 0.17 R_earth** for R* = 0.44 R_sun),
b = 0.31 (+0.28/-0.21), rho* = 10.0 (+3.4/-4.5) rho_sun (TIC: 5.0, consistent within ~1.1 sigma),
T14 = 2.40 (+0.25/-0.15) h, **grazing (V-shaped) solutions 0.2% of the posterior**. The two-minute fold is
flat-bottomed with sharp ingress and egress, as expected for a planet.

**(d) Additional planets in TIC 334984451:** with the 23.9-d transits masked, a 0.5-100 d search finds nothing
above SNR 7 except an 87.33-d "signal" made of two events, 77% of it a single 4,290-ppm, 2.6-h dip at
BTJD 2021.80 (Sector 26). Recorded as a possible single transit or systematic; not a detection.

**(e) Gaia DR3 on TIC 334984451:** RUWE 1.16, astrometric excess noise 0.038 mas (1.1 sigma),
ipd_frac_multi_peak 2%, non_single_star 0: no sign of a resolved or astrometric companion. Radial velocity
-33.8 +- 1.2 km/s from 26 transits; for this G_RVS (12.0) Gaia used the combined-spectrum method, which
publishes no epoch-variability statistic, so the RV cannot exclude a companion by itself.

**(f) Statistical validation with TRICERATOPS** (Giacalone et al. 2021, version 1.1.0) is running: TESS-SPOC
apertures of the seven transit sectors, the 30-min light curve, no contrast curve. Installation notes: three
pure-Python dependencies (memoization, fbpca, oktopus) could not be built with the system setuptools and were
copied from their source distributions; its Gaia field-star query was redirected to the ARI mirror because the
ESA archive returned "Archive down for maintenance".

## 18. TRICERATOPS for TIC 334984451, stellar parameters, and more own-photometry rejections (18:00-18:15)

**TRICERATOPS, baseline run** (30-min TESS-SPOC light curve, seven TESS-SPOC apertures, no contrast curve,
N = 10^6, three runs): **FPP = 0.108 +- 0.006, NFPP = 0.0024 +- 0.0001.** Validation thresholds (Giacalone et al.
2021) are FPP < 0.015 and NFPP < 0.001, so the candidate is **not statistically validated** by this run.
Scenario breakdown: TP (planet on target) 0.774; PTP (planet on target with an unresolved bound companion)
0.126; **STP (planet on an unresolved companion star) 0.097**; NEB on TIC 1270865624 (the Tmag 17.4 star
19.4 arcsec away, which would need a 26% eclipse) 0.0021; every eclipsing-binary scenario on the target < 4e-4.
FPP is therefore dominated by "planet around an unseen companion", which only high-resolution imaging can
remove, and NFPP entirely by the neighbour that the difference-image localisation already excluded at chi2 = 55.
Two further variants are running: (A) two-minute SPOC light curve with that neighbour cleared by the pixel-level
localisation; (B) as A plus a conservative Gaia-based contrast curve (0.5"/0.0, 0.7"/1.0, 1.0"/2.0, 1.5"/3.0,
2.0"/4.0, 3.0"/5.0, 5.0"/6.0 mag), representing companions Gaia DR3 would have resolved. (B) is a sensitivity
check, not a substitute for AO/speckle imaging.

**Stellar parameters and insolation of TIC 334984451.** TIC: Teff 3,491 K, R 0.440, L 0.026 L_sun -> 1.74
S_earth. Gaia GSP-Phot/FLAME: Teff 3,596 K, R 0.488 -> L 0.036 -> 2.4 S_earth. Mann et al. (2015) radius from
M_Ks = 6.02: 0.44 R_sun. So the planet receives **~1.7-2.4 S_earth**, hotter than the Kopparapu et al. (2014)
recent-Venus edge (~1.5 S_earth at this Teff); equilibrium temperature ~320-345 K for zero albedo. With
Rp ~ 2.2-2.5 R_earth it is most likely a volatile-rich sub-Neptune: a new warm planet candidate, **not** a
habitable-zone rocky world.

**Own-photometry batch** (`code/tesscut_batch.py`; out-of-sample sectors and in-sample consistency for every
shortlisted signal):
- TIC 8547142 (16.08 d): in-sample -7,432 +- 699 ppm vs +9,242 expected, chi2 131 for 2 dof - rejected.
- TIC 436632331 (23.91 d, 11,088 ppm): in-sample 2,305 +- 674 with chi2 64 for 6 dof; out-of-sample (S98)
  -1,976 +- 2,096 - rejected.
- TIC 229650375: photometry failed (empty aperture); already refuted in Sectors >= 82.
- TESScut's sector service returned a spurious sector number (1751) for one star; sector numbers >= 200 are
  now ignored.

## 19. Own-photometry batch on all shortlisted signals (shards 00-11), TRICERATOPS variant A (18:15-18:40)

`code/tesscut_batch.py` results (out-of-sample = TESScut sectors the search never used; in-sample = the search's
own sectors re-measured from the raw images; depth in ppm, z relative to the depth expected from the search):

| TIC | P (d) | expected | out-of-sample | in-sample (chi2/dof) | verdict |
|---|---:|---:|---|---|---|
| **334984451** | 23.90 | 2,564 | no unused sectors | **2,194 +- 261 (8.0/7)** | **survives** |
| 317846468 | 30.49 | 932 | -192 +- 80 (4 events) | 1,030 +- 108 (4.0/3) | rejected (not periodic) |
| 395326726 | 42.92 | 842 | -253 +- 167 (2) | 914 +- 116 (274/2) | rejected |
| 230125061 | 42.61 | 4,266 | -1,023 +- 318 (3) | 305 +- 148 (106/17) | rejected |
| 164463430 | 13.43 | 7,285 | -614 +- 287 (8) | 572 +- 207 (39/8) | rejected |
| 355651712 | 15.44 | 14,951 | 594 +- 821 (8) | 1,814 +- 840 (44/9) | rejected |
| 462552202 | 42.16 | 802 | -45 +- 146 (2) | 59 +- 45 (17/10) | rejected |
| 157977802 | 31.07 | 6,069 | - | 809 +- 531 (8.7/5) | rejected (not in raw pixels) |
| 270279681 | 37.43 | 28,504 | - | 5,060 +- 1,361 (4.8/3) | rejected |
| 48504458 | 52.80 | 2,419 | no predicted event covered | 773 +- 179 (8.4/2) | rejected |
| 57160643 | 30.14 | 2,814 | - | 1,885 +- 333 (32/3): S52 5,876, S78 614, S79 536 | rejected (one event) |
| 232973380 | 38.44 | 3,325 | S21 off-detector | 4,494 +- 294 (267/3) | weak (one event + an edge event) |
| 456889737 | 10.75 | 5,574 | - | 2,152 +- 648 (5.1/9) | unresolved, weak |
| 193720192 | 27.91 | 3,151 | - | 2,974 +- 351 (48/5) | **rejected at pixel level**: the two strongest events (S40, S53) locate 31.5 arcsec E of the target where no catalogued star is bright enough (target chi2 141); survives prewhitening (7.74 -> 7.67), so the cause is a pixel-level systematic, not rotation |
| 8547142, 436632331 | | | | | rejected (Section 18) |
| 229650375, 441807873 | | | | | photometry failed (empty aperture); both already refuted |

**TRICERATOPS variant A** for TIC 334984451 (two-minute SPOC light curve, 1,123 points; TIC 1270865624 cleared
because the difference-image localisation excludes it at chi2 = 55): **FPP = 0.062 +- 0.002, NFPP = 0.000**
(three runs). Scenarios: TP 0.802, PTP 0.137, STP 0.056, EBx2P 0.003. The remaining false-positive probability
is almost entirely "planet transiting an unseen companion star". Variant B (adding a Gaia-based contrast curve)
first failed because TRICERATOPS expects a comma-separated file; it was rerun.

**TRICERATOPS variant B** for TIC 334984451 (as A, plus the conservative Gaia-based contrast curve):
**FPP = 0.047 +- 0.002, NFPP = 0.000** (three runs: 0.0470, 0.0440, 0.0488). Scenarios: TP 0.849, PTP 0.104,
STP 0.040, EBx2P 0.004. Summary of the three set-ups:

| set-up | FPP | NFPP |
|---|---:|---:|
| 30-min FFI light curve, no constraints | 0.108 +- 0.006 | 0.0024 |
| A: two-minute data, neighbour cleared by pixel localisation | 0.062 +- 0.002 | 0 |
| B: A + Gaia-based contrast curve | 0.047 +- 0.002 | 0 |

By the Giacalone et al. (2021) scheme (validated: FPP < 0.015 and NFPP < 0.001; likely planet: FPP < 0.5 and
NFPP < 0.001), TIC 334984451.01 is a **likely planet**, not a validated one. The residual FPP is dominated by
"planet transiting an unresolved companion", which AO or speckle imaging would test.

## 20. Shards 12-15 own-photometry batch; a second survivor: TIC 449671564 = L 37-12 (18:40-19:10)

Own-photometry batch on the new shortlist entries: TIC 229948495 (out-of-sample 215 +- 296 vs 6,069), 8547150,
50473166, 219013069, 335949902, 219466625, 156073035, 441590732 rejected (in-sample depths far below the search
depth and/or inconsistent); 233535694 photometry failed. Two signals survived and were examined in full.

**TIC 116021389** (49.227 d, Tmag 14.18, R 0.33 R_sun, 0.90-d rotator with 5,400 ppm spots): four TESS-SPOC
transits 4,433-11,965 ppm (mean 9,216 +- 1,103), our photometry 11,473 / 7,048 / 1,552 / 10,930 ppm, QLP
5,831 +- 1,424 (4.1 sigma, -2.7 vs expected). Prewhitening SNR 8.36 -> 7.02. Phase-0.5 brightening -3.0 sigma
and odd/even 2.1 sigma (one odd event). Would be ~3.4 R_earth in the conservative HZ (0.38 S_earth). Kept as a
**weak candidate**: faint, very active host and only four events.

**TIC 449671564 = L 37-12** (Gaia DR3 5201488661435528960; 2MASS J10480103-7634158; TIC Teff 3,422 K;
Tmag 11.49; Kmag 9.14; southern sky, Dec -76.6):
- 8 TESS-SPOC transits (S11, 12, 37, 38, 39, 64, 65, 66; 2019-2023), 980 +- 131 ppm (7.5 sigma); odd/even
  0.04 sigma; phase-0.5 -1.4 sigma; centroid/background shifts < 0.3 sigma. Per-transit depths 1,532, 794,
  1,098, 181, 770, 207, 1,189, 1,915 ppm (chi2 17 for 7 dof: S38 and S64 show little).
- **Independent two-minute SPOC data: 882 +- 139 ppm (6.4 sigma, 7 events)**, QLP 734 +- 166 (4.4 sigma).
- Our TESScut photometry: 6 of 9 events positive at 2-4 sigma, but S38 gives a -2,459 ppm brightening;
  Sector 93 (out of sample) is unusable (target peak only ~160 e/s, 9.6% point scatter; the same method works
  for TOI-700 in S93).
- Pixel location (two sectors with amplitude SNR > 2): 0.0 +- 5.1 E, -10.5 +- 4.9 N arcsec; target chi2 4.6,
  nearest faint neighbour (G 18.84, 11.3 arcsec, would need a 28% eclipse) chi2 12.3, others >= 17.6.
- Two-minute MCMC (1,998 points, 7 transits): P = 24.27818 +- 0.0002 d, Rp/R* = 0.0265 +- 0.0025,
  b = 0.31 (+0.33/-0.22), rho* = 4.9 (+5.6/-2.2) rho_sun (TIC 6.0), T14 = 3.0 (+0.5/-0.6) h, grazing
  fraction 3%. Rp = **1.17 +- 0.11 R_earth** before any dilution correction.
- **The host is almost certainly a binary:** Gaia RUWE 16.9, astrometric excess noise 2.22 mas (6,135 sigma),
  epoch-RV amplitude 14.2 km/s over 22 transits (chi2 p = 0.0047). Gaia DR3 parallax 26.97 +- 0.19 mas (37 pc;
  the error is underestimated given the RUWE), whereas the TIC distance is 56.6 pc. A single-star photometric
  distance from G and BP-RP is ~35 pc.
- Planet size and irradiation by scenario (Mann et al. 2015/2019 relations from M_Ks):

| distance | host | R* | Rp | S (S_earth) | HZ position |
|---|---|---:|---:|---:|---|
| 37 pc | single | 0.40 | 1.30 | 1.38 | optimistic HZ (RV edge at 22.9 d) |
| 37 pc | each of an equal pair | 0.31 | 1.40 | 0.99 | optimistic HZ, at the conservative edge (25.5 d) |
| 56.6 pc | single | 0.55 | 1.76 | 2.05 | too hot |
| 56.6 pc | each of an equal pair | 0.43 | 1.95 | 1.48 | at the optimistic inner edge |

- Novelty: SIMBAD calls it L 37-12, a high-proper-motion star with 7 references, all stellar catalogues and target
  lists (it is in the TESS Habitable Zone Star Catalog, Kaltenegger et al. 2019, and the Bioverse sample); no TOI,
  CTOI, confirmed planet, SPOC TCE at this period (one unrelated single-sector TCE at 17.45 d in S64), ExoFOP
  follow-up or web mention.
- TRICERATOPS (two-minute data, eight TESS-SPOC apertures, nothing cleared) is running. Its priors assume the
  field binary fraction, whereas Gaia indicates a companion here, so companion scenarios are under-weighted and
  its FPP should be read as a lower bound.
- TRICERATOPS on L 37-12, first attempt: every scenario returned the same probability (1/27; "FPP" 0.889,
  "NFPP" 0.444, identical in all three runs). This is a failure, not a result: the TIC row has **no parallax** for
  this star (its DR2 astrometry is binary-perturbed), so TRICERATOPS' priors were NaN. A `--plx` option was added
  and the analysis rerun with the Gaia DR3 parallax (26.97 mas) and with the TIC distance (17.68 mas) to bracket
  the distance ambiguity. The two faint neighbours TRICERATOPS considers capable of the signal are TIC 449669948
  (Tmag 18.0, 8.5 arcsec in the J2000 frame, would need a 38% eclipse) and TIC 449667717 (Tmag 17.4, 29 arcsec,
  28%).

## 21. Shards 16-19 (19:10-19:30)

452 screened signals in shards 00-19, 37 pass the automatic flags; seven new ones were tested:
- TIC 336587218 (35.53 d, 25,892 ppm expected): own photometry 840 +- 481 - rejected.
- TIC 165306897 (19.19 d): 14 out-of-sample events 247 +- 532 vs 9,652 - rejected.
- TIC 138397713 (11.67 d): in-sample 1,520 +- 557 vs 12,045 - rejected.
- TIC 405545107 (23.99 d, 1.35 R_earth, 1.9 S_earth): in-sample chi2 828 for 5 dof (one event dominates) -
  rejected.
- TIC 350522259: photometry failed (empty aperture).
- **TIC 323727443** (53.20 d, 465 ppm, 1.28 R_earth, 0.93 S_earth, Tmag 9.82, Teff 3,679 K - superficially an
  Earth-sized HZ planet around a bright M dwarf): TESS-SPOC transits consistent (chi2_red 0.85), but our
  photometry gives 381 +- 126, -50 +- 86, 261 +- 109, 219 +- 82 ppm (mean 166 +- 48) and QLP 158 +- 65 ppm; two
  independent reductions agree on a depth ~1/3 of the search value. **Disfavoured** (at most a ~3-sigma hint).
- TIC 462553616 (131.48 d, 2.5 R_earth, 0.17 S_earth): own photometry 1,829 / 2,525 / 3,784 / 430 ppm, but QLP
  -69 +- 570 ppm over three events - rejected.

**TRICERATOPS for L 37-12 with the Gaia DR3 parallax** (26.97 mas, two-minute data, nothing cleared): first runs
FPP 0.071 and 0.064, **NFPP 0.037 and 0.028**. The NFPP comes from TIC 449669948 (Tmag 18.0, 8.5 arcsec) and
TIC 449667717 (Tmag 17.4, 29 arcsec), which our pixel test only disfavours (Delta chi2 ~ 7.7). Clearing them needs
seeing-limited ground photometry during a transit (the standard TESS follow-up step). L 37-12.01 therefore stays
a **planet candidate**, not a "likely planet" (which needs NFPP < 0.001).

## 22. Machine restart, L 37-12 TRICERATOPS results, shards 20-27 and 30 (2026-11-29 02:30-)

- The session paused (usage limit) and the container rebooted: at 02:33 UTC the machine had been up one minute,
  the four search workers were gone, and 29 tier-1 shards (00-27, 30) were finished. Data and installed packages
  survived. Workers were relaunched with the same commands; finished shards are skipped, so only the partial
  shards being processed at the time are redone.
- **TRICERATOPS for L 37-12 (TIC 449671564)**, two-minute data, nothing cleared, three runs each:

| parallax | FPP | NFPP | TP | PTP | STP | NEB on TIC 449667717 / 449669948 / 449670482 |
|---|---:|---:|---:|---:|---:|---|
| 26.97 mas (Gaia DR3) | 0.064 +- 0.006 | 0.030 +- 0.005 | 0.783 | 0.146 | 0.034 | 0.016 / 0.005 / 0.005 |
| 17.68 mas (TIC distance) | 0.064 +- 0.002 | 0.032 +- 0.002 | 0.804 | 0.130 | 0.036 | 0.013 / 0.004 / 0.004 |

  The result does not depend on the distance ambiguity. The fitted radius in the TP scenario is 1.26-1.27 R_earth.
  NFPP ~0.03 is above the 0.001 "likely planet" limit because three faint neighbours (Tmag 17-18, 8-30 arcsec)
  cannot be excluded at the depth they would need; seeing-limited photometry of one transit would settle it.
- Triage of shards 00-27 + 30: 624 screened signals, 60 pass the automatic flags, 23 new.
- **TIC 467254810 = HIP 101180** (Tmag 8.24, 8.08 pc, Teff 3,437 K): flagged at 54.887 d with SNR 20.4, 492 ppm -
  nominally an Earth-sized planet at 0.46 S_earth around one of the nearest M dwarfs. Rejected on inspection:
  per-transit depths 252, 1,387, 750, 95, -98, 1,100 ppm (chi2_red 85); the three deep "events" are a ramp at a
  segment start (S48) and slow declines into segment ends (S56, S78), while S58 and S76 show nothing. On very
  bright stars, residual ramps of several hundred ppm stack into high-SNR false signals; the edge flag missed some
  because the adjoining gaps are shorter than 0.5 d.

**Own-photometry batch on the 23 new signals** (`tesscut_batch.py`). A bug was found and fixed first: in sectors
where the star lies near a CCD edge the TESScut cutout contains columns that are NaN in every cadence, and the old
code (requiring every pixel to be finite) discarded every cadence ("cannot reshape array of size 0"); such pixels
are now dropped instead. Note also that for faint stars our small, uncorrected aperture includes more neighbour
light than the crowding-corrected PDCSAP flux, so a consistent dip at ~half the search depth is *not* by itself a
refutation.
- Rejected: TIC 352376151 (out-of-sample -122 +- 199 vs 3,114), 264468382 (in-sample 223 +- 56 vs 1,578),
  279923735, 155971477, 39949975, 159819032, 8673878 (chi2 38/2), 142383642 (chi2 117/4), 441590878 (chi2 28/5),
  85407124, 428455447 (two events at 1/3 depth), 300937813 (out-of-sample photometry failure, in-sample half
  depth, chi2 22/5) and 467254810 (Section 22).
- TIC 357372826 (33.69 d, 0.30 S_earth): own 5,312 +- 1,065 ppm (chi2 18.5/4), QLP 2 events 2,185 +- 2,356 - weak.
- TIC 161029342 (14.61 d): own 2,489 +- 712 - weak.

**Two new candidates survive in full:**

**TIC 198207255** (2MASS J16284050+6533342, Gaia DR3 1630203941559738624; G 16.0, Tmag 14.60, 60 pc,
TIC Teff 3,114 K, R 0.21 R_sun; RUWE 1.09; in the revised TESS Habitable Zone Catalog):
- 75 TESS-SPOC transits in 36 sectors (2019-2024), 2,881 +- 504 ppm, chi2 84 for 74 dof; odd/even 0.07 sigma,
  phase-0.5 -0.55 sigma, centroid/background < 0.9 sigma.
- **SPOC two-minute data: 3,422 +- 632 ppm (5.4 sigma, 41 events)**; QLP 2,526 +- 936. Own photometry in sample
  1,999 +- 341 (93 events), **out of sample 1,744 +- 822 ppm (17 events in Sectors 82-86 etc.)**; HLSP Sectors
  >= 82: TESS-SPOC 1,644 +- 1,301 (12 events), QLP 3,093 +- 1,776 - weak but consistent.
- Dip location -2.1 +- 4.0 E, -2.3 +- 4.4 N arcsec: on target (chi2 0.5); a G = 19.1 star 8.7 arcsec away is not
  excluded (chi2 4.5); the G = 15.9 star at 29 arcsec is (chi2 51).
- Two-minute MCMC (6,463 points, 47 transits): P = 8.98700 d, Rp/R* = 0.054 +- 0.008 -> **Rp = 1.24 +- 0.18
  R_earth**, b = 0.41, rho* = 42 (+31/-22) rho_sun (TIC ~20), T14 = 1.03 h, grazing fraction 4%.
- Insolation 1.6 S_earth: just hotter than the optimistic HZ inner edge (recent-Venus period 9.5 d).
- Novelty: no catalogue entry at this period (the star's only SPOC TCE is a 774-d single event); SIMBAD lists four
  references (HZ target catalogue, Gaia nearby stars, ZTF periodic variables - classed SR with a 144-d, 0.07-0.13
  mag cycle - and a ZTF anomaly search); ExoFOP empty.

**TIC 4301086** (2MASS J07433138+3236393, Gaia DR3 881893095247796864; G 15.66, Tmag 14.32, 78 pc,
TIC Teff 3,191 K, R 0.274 R_sun; RUWE 1.00; 2.44-d rotator, 6,900 ppm spots):
- 11 TESS-SPOC transits (S20, 44, 45, 47, 60, 71, 72), 8,402 +- 1,184 ppm (chi2 14.8/10); odd/even 0.24 sigma,
  phase-0.5 -0.72 sigma; centroid < 0.7 sigma.
- **QLP 11,191 +- 1,980 ppm (5.7 sigma, 8 events; matches the expected 11,220 exactly)**; own photometry
  5,151 +- 735 ppm (11 events, chi2 7.8/10, ~half depth as expected for our unweighted aperture on a faint star).
- Dip location +1.1 +- 3.4 E, +0.5 +- 3.3 N arcsec: on target (chi2 0.13); neighbours at 14.9 arcsec (G 19.1) and
  21.4 arcsec (G 14.7) excluded (chi2 22.7 and 39).
- P = 19.0092 d, duration 0.88 h (central-transit expectation ~2.1 h, so a high impact parameter), Rp ~3.1 R_earth,
  insolation **0.90 S_earth: inside the conservative HZ** (runaway-greenhouse period 18.7 d). A temperate
  sub-Neptune candidate. No TESS light curve after Sector 81.
- Novelty: SIMBAD's only reference is the Gaia nearby-star catalogue; ExoFOP empty; not in any list.
- TRICERATOPS is running for both.

## 23. Reruns after the CCD-edge fix; shards 28, 29, 31, 34 (2026-11-29, ~02:50 UTC)

Reruns of the cases that had failed photometry: TIC 229650375, 261727257 (out-of-sample -42 +- 114 vs 3,400),
237305238, 441807873 (out-of-sample -376 +- 151), 400130327, 350522259 (out-of-sample -1,082 +- 1,291 over 11
events vs 8,325), 123100183 and 441810113 are rejected; 257023960 (45.22 d, 1.8 R_earth, 0.59 S_earth) is rejected
too - ignoring one broken Sector 48 measurement our photometry gives ~350 ppm against 2,614 expected; 441710042
(32.04 d) weak (949 +- 282 vs 2,636).
**TIC 233535694** (39.18 d, Tmag 14.9, R 0.19 R_sun, ~1.9 R_earth at 0.23 S_earth, near the outer HZ edge): 15 of 20
own-photometry events positive, mean 6,076 +- 1,113 ppm (chi2 34.7/19); QLP 4,016 +- 2,205 (1.8 sigma, 12 events);
Sectors >= 82 two events, TESS-SPOC 2,009 +- 3,202 - **weak, unresolved** (host too faint for a decisive test).
Shards 00-31 + 34: 720 screened signals, 68 pass the automatic flags; 8 new entries queued for own photometry.

## 24. Eight more own-photometry results; TRICERATOPS for TIC 4301086 (~03:00 UTC)

- TIC 124610274 (chi2 90/7, out-of-sample -1,016 +- 1,066), 219090146 (out-of-sample -422 +- 158 vs 2,684),
  68872735 (chi2 70/2), 237208287 (17 out-of-sample events 337 +- 114 vs 2,498), 258775327 (11 out-of-sample
  events -35 +- 448 vs 13,893): rejected. 159182492 (889 +- 253 vs 2,832, Tmag 12.8 - too shallow for dilution
  to explain): disfavoured. 233187549 (7,919 +- 1,962 vs 20,874, Tmag 14.9) and 142429596 (chi2 54/3): weak.
- **TRICERATOPS, TIC 4301086** (30-min light curve, six TESS-SPOC apertures, nothing cleared): FPP 0.234 +- 0.012,
  NFPP 0.123 +- 0.013 (runs 0.248, 0.219, 0.236). Scenarios: TP 0.706 (Rp 3.13 R_earth); NEB on TIC 4301090
  (Tmag 14.36, 20.3 arcsec, would need a 1.45% eclipse) 0.138; EBx2P 0.047; PTP 0.047; STP 0.022; SEBx2P 0.015;
  PEBx2P 0.009; SEB 0.008. The two neighbours able to mimic the signal, TIC 4301090 and TIC 740787319 (Tmag 18.56,
  16.2 arcsec, 53%), are excluded by the difference-image localisation (chi2 39 and 22.7), so the analysis is being
  rerun with both cleared.
- The first TRICERATOPS run for TIC 198207255 crashed: a MAST request was dropped by the proxy during the TESScut
  downloads, leaving the cutout list one sector short ("list index out of range"); it is being rerun.
- **TRICERATOPS, TIC 4301086 with TIC 740787319 and TIC 4301090 cleared by the pixel-level localisation:**
  **FPP = 0.139 +- 0.015, NFPP = 0** (runs 0.125, 0.159, 0.132). Scenarios: TP 0.812 (Rp 3.08 R_earth), PTP 0.063,
  EBx2P 0.060, STP 0.020, SEBx2P 0.015, PEBx2P 0.013, SEB 0.007. TIC 4301086.01 is a **"likely planet"** by the
  Giacalone et al. (2021) scheme (not validated). The odd/even equality (0.24 sigma) argues against the EBx2P
  scenario, which TRICERATOPS does not use.
- The TIC 198207255 rerun failed the same way: the proxy drops the TESScut download for Sector 49 every time. It is
  rerun without Sector 49 (ten sectors of apertures).

## 25. A bias in the QLP-based tests, found on TIC 233461728 (~03:15 UTC)

**TIC 233461728** (28.367 d, Tmag 12.58, Teff 3,527 K, R 0.50 R_sun; 4.95-h transits; 1.43-d rotator): TESS-SPOC
1,638 +- 209 ppm over 6 transits (odd/even 0.43 sigma, phase-0.5 2.5 sigma, background shift 2.6 sigma); our
photometry 2,991 +- 308 ppm over 5 events (chi2 6.0/4); but the QLP alternate-reduction test gave **-0.5 +- 232 ppm**.
The raw target pixels show the dip concentrated on the star in every sector (aperture dip 2,000-4,281 ppm; core
pixels 1,596-4,378 ppm; spatially uniform part -112 to +301 ppm). Re-measuring the QLP files showed why:

| QLP sector | raw SAP_FLUX dip | detrended KSPSAP_FLUX / DET_FLUX dip |
|---|---:|---:|
| S16 | 2,364 | 321 |
| S22 (cycle 6) | 2,694 | 199 |
| S22 (cycle 7) | 2,510 | 102 |
| S49 | 1,346 | 213 |
| S50 | 1,210 | -835 |
| S77 | 1,006 | 524 |

**QLP's own detrending removes transits of several hours.** Our alternate-reduction and Sector >= 82 tests had used
QLP's detrended flux, so they were biased against long-duration signals. `code/independent.py` now uses QLP's raw
SAP_FLUX and detrends it itself with the predicted windows masked (as for the other products). Both tests are being
rerun for every shortlisted signal, and every rejection that rested mainly on a QLP null for a transit of ~4 h or
longer is being re-examined (e.g. TIC 462553616, 235555395, 456294979, 405253504). TIC 233461728 itself is now an
open candidate (~2.2 R_earth at 1.7 S_earth, hotter than the optimistic HZ edge at 31.4 d).

## 26. Reruns with raw QLP flux, a unified scorecard, and revisited signals (~03:30-03:50 UTC)

**Validation of the raw-QLP test on TOI-700 d (Sectors 1-81): 697 +- 56 ppm (12.4 sigma, 17 events)**, vs
573 +- 56 with QLP's detrended flux and 675 +- 47 from SPOC two-minute data.

Both QLP-based tests were rerun for all 73 shortlisted signals. Selected changes:
- TIC 232973380 (the 1.1-arcsec M-dwarf pair): QLP 2,955 +- 377 ppm (7.8 sigma, consistent) - strengthened.
- TIC 233461728: QLP 2,112 +- 358 (5.9 sigma, consistent).
- TIC 116021389 (49.23 d, ~3.4 R_earth, 0.38 S_earth): QLP 7,858 +- 1,804 (4.4 sigma, consistent) plus own photometry
  7,395 +- 1,282 - strengthened.
- TIC 441810113: QLP 799 +- 91 in sample (8.7 sigma); still nothing in its one out-of-sample event.
- TIC 317846468: Sector >= 82 raw QLP 1,042 +- 214 ppm, but a direct comparison at S85/S86 gives QLP 821 / 406 ppm
  and our photometry 224 / -43 ppm (each +-~200-270); with S59 (205 +- 154) the out-of-sample depth lies between
  zero and the predicted ~950 ppm. **Status changed from "withdrawn" to "unresolved".**
- TIC 462553616 (131.5 d): QLP 1,284 +- 575 (2.2 sigma), SPOC (1 event) 4,704 +- 733 - unresolved rather than rejected.

**Scorecard** (`code/scorecard.py` -> `results/scorecard.csv`): every test for every shortlisted signal, classified
by a fixed rule (refuted: an out-of-sample measurement with >= 2 events more than 4 sigma below expectation;
strong: >= 2 independent reductions at >= 4 sigma and within 2.5 sigma of the expected depth; supported: one such
reduction). For shards 00-35 + 38: 22 refuted, 12 strong, 10 supported, 29 unresolved. The rule does not use the
pixel-level tests, per-event consistency or rotation tests, so manual verdicts take precedence (e.g. TIC 193720192
is "strong" by the rule but its dip is located 31 arcsec off target).

Revisited because of the rerun:
- **TIC 300937813** (44.146 d, 4.3 R_earth, 0.52 S_earth; SPOC 11,911 +- 1,664 and QLP 10,415 +- 1,940): the star's only
  catalogued signals are SPOC TCEs at 2.67 d = 2 x its 1.336-d rotation (6,200 ppm spots), and 44.146 d = 33.04 x the
  rotation period; prewhitening drops the SNR 7.55 -> 5.84 (77%, at the threshold). **Likely rotation alias.**
- **TIC 405545107** (23.99 d, 711 +- 95 ppm, 5 transits, chi2 1.7/4, odd/even 0.39 sigma): SPOC 415 +- 119, QLP
  642 +- 122. ~1.35 R_earth at 1.9 S_earth - a hot super-Earth candidate (outside the HZ; recent-Venus period 28.7 d).
- **TIC 257023960** (2MASS J15034637+7435200, Gaia DR3 1700586704510323328; Tmag 13.24, 78 pc, Teff 3,525 K,
  R 0.36 R_sun, RUWE 1.10): 8 TESS-SPOC transits 1,056-3,828 ppm, mean **2,212 +- 300 ppm (7.4 sigma), chi2 8.9/7**,
  odd/even 1.7 sigma, phase-0.5 -0.5 sigma; raw QLP 1,665 +- 414 (4.0 sigma). P = 45.223 d lies between the
  runaway-greenhouse (32.1 d) and maximum-greenhouse (86.7 d) periods: **~1.8 R_earth inside the conservative HZ
  (0.59 S_earth)**. Our photometry is 3-4x shallower in every sector because a G = 13.4 star (one magnitude
  brighter than the target) lies 35 arcsec away and enters our uncorrected aperture; a dip on that neighbour would
  have been *deeper*, not shallower, in our aperture. Pixel location excluding the anomalous Sector 48 (where our
  photometry shows a 59,000-ppm artefact): -5.5 +- 7.0 E, -8.9 +- 8.5 N arcsec, consistent with the target
  (chi2 ~1.7) and disfavouring the bright neighbour (chi2 ~21). Novel (SIMBAD: Gaia nearby stars only; ExoFOP
  empty). TRICERATOPS running.

Note: the times in the headers of Sections 23-26 were first written as 03:30-06:00; the clock showed 03:53 UTC when
Section 26 was finished, so they were corrected to approximate times after the 02:33 UTC restart.

**TRICERATOPS, TIC 257023960** (30-min light curve, seven TESS-SPOC apertures without the anomalous Sector 48,
nothing cleared): **FPP 0.067 +- 0.002, NFPP 0.017 +- 0.001** (runs 0.070, 0.065, 0.066). Scenarios: TP 0.786
(Rp 1.74 R_earth), PTP 0.144, STP 0.052, NTP on TIC 257023961 (the Tmag 13.03, 6,142 K star 34 arcsec away, needing
a 0.94% transit, i.e. an ~11.5 R_earth planet) 0.016, NEB on it 0.0007. The pixel localisation disfavours that star
at chi2 ~21 (p ~ 3e-5), so a rerun with it cleared is under way.
- **TRICERATOPS, TIC 257023960 with TIC 257023961 cleared by the pixel localisation: FPP 0.044 +- 0.002,
  NFPP 5e-6** (runs 0.0418, 0.0447, 0.0467). Scenarios: TP 0.806 (Rp 1.76 R_earth), PTP 0.153, STP 0.042, all
  eclipsing-binary scenarios < 4e-5. **TIC 257023960.01 is a "likely planet"** by the Giacalone et al. (2021) scheme.
- MCMC (30-min data, TIC density prior): P = 45.2238 +- 0.0012 d, T0 = 2395.460 +- 0.016 BTJD, b = 0.41
  (+0.56/-0.29), Rp/R* = 0.046 (+0.048/-0.005), **Rp = 1.78 (+1.88/-0.19) R_earth** - the upper tail is the
  near-grazing solutions allowed by 30-minute sampling. Next predicted transits 2026-12-10 19:24 and 2027-01-25 00:47
  UTC (+-1.3 h). A variant with the Gaia-based contrast curve is running.
- **TRICERATOPS variant B, TIC 257023960** (as above, plus the Gaia-based conservative contrast curve, which rules
  out companions Gaia would have resolved): **FPP 0.033 +- 0.001, NFPP 5.4e-6** (runs 0.0325, 0.0344, 0.0312).
  Still a "likely planet", not validated (FPP > 0.015): high-resolution imaging would be needed to remove the
  remaining unresolved-companion scenarios (PTP/STP).

## 27. Shards 36, 37, 39, 42: nine new shortlist entries (~04:05 UTC)

Tier 1 had 41 of 64 shards done at 04:07 UTC. Triage of all finished shards: 865 screened signals on stars with no
matching known signal, 82 passing all automatic flags, nine of them new since Section 26.

| TIC | P (d) | SNR | depth (ppm) | Rp (R_earth) | S (S_earth) | Tmag | transits | catalogue status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 38699429 | 11.718 | 28.0 | 21,408 | 2.6 | 0.65 | 15.27 | 59 | TESS-SPOC FFI TCE host |
| 277425957 | 59.454 | 9.7 | 531 | 1.67 | 1.23 | 10.30 | 4 | none |
| 422432426 | 34.694 | 7.9 | 3,042 | 2.75 | 1.31 | 13.15 | 5 | SPOC TCE at 11.85 d (another signal) |
| 260364586 | 14.865 | 7.6 | 2,261 | 1.71 | 1.80 | 13.12 | 14 | none |
| 366659242 | 26.112 | 7.5 | 4,292 | 1.48 | 0.39 | 13.09 | 6 | none |
| 406812327 | 52.871 | 7.5 | 1,157 | 1.82 | 0.95 | 11.85 | 3 | none |
| 201232746 | 22.669 | 7.5 | 2,738 | 2.49 | 1.72 | 12.62 | 5 | none |
| 159940394 | 33.981 | 7.4 | 11,794 | 2.13 | 0.25 | 14.86 | 5 | none |
| 444060135 | 37.120 | 7.3 | 15,755 | 3.30 | 0.34 | 14.57 | 4 | none |

ExoFOP has no TOI, CTOI, imaging or spectroscopy for 38699429, 277425957, 366659242 or 406812327.

- **TIC 38699429 is a rediscovery, not new.** The TESS-SPOC FFI data-validation report for Sectors 56-69 has a
  TCE at P = 11.718684 +- 0.000182 d, T0 = 2970.0643 BTJD, depth 31,660 +- 3,480 ppm, b = 0.90 +- 0.47,
  Rp/R* = 0.216 (16 of 21 expected transits observed, not flagged as an eclipsing binary). Our period (11.7183 d) is
  the same signal. Our known-signal list held only the FFI TCE host IDs, without periods, so the match fell to the
  "ffi-tce-host" class. It was never promoted to a TOI or CTOI. On a 0.17 R_sun, 2,914 K host this would be a
  ~2.6-3.9 R_earth object at 0.65 S_earth, i.e. in the habitable zone of a late M dwarf, but the high impact
  parameter (near-grazing) leaves the radius, and the planetary nature, open. Recorded as "known TCE without TOI".

Independent tests of the eight others (own TESScut photometry = "own"; SPOC two-minute and raw QLP over Sectors
1-81 = "alt"; all products in Sectors >= 82 = "S82+"):

| TIC | expected (ppm) | own, in sample | own, out of sample | alt | S82+ | verdict |
|---|---:|---|---|---|---|---|
| 277425957 | 531 | -56 +- 49 (4) | - | SPOC 39 +- 90 (1), QLP 22 +- 62 (3) | - | **refuted** |
| 422432426 | 3,042 | -1,258 +- 184 (5) | 39 +- 164 (7) | SPOC 1,802 +- 472, QLP 51 +- 456 | QLP -1,484 +- 630 | **refuted** |
| 260364586 | 2,261 | **1,782 +- 308 (15)** | -421 +- 1,197 (2) | **QLP 2,370 +- 403 (11)** | QLP 1,069 +- 1,951 (1) | **reproduced** |
| 366659242 | 4,292 | 767 +- 365 (6) | 1,320 +- 1,115 (1) | **SPOC 3,855 +- 685 (4)**, QLP 1,896 +- 908 | QLP -1,471 +- 1,619 | mixed, see below |
| 406812327 | 1,157 | S21 675 +- 240; S41 10,344 (artefact); S60 -85 +- 204; S74 -1,678 +- 252 | - | S21 only: SPOC 1,115 +- 253, QLP 624 +- 225; S60/S74 QLP -83, -1,235 | - | **periodic signal refuted**; one real-looking event at BTJD 1891.60 |
| 201232746 | 2,738 | 943 +- 249 (6) | **1,154 +- 206 (8)** | QLP 1,128 +- 323 (5) | **QLP 783 +- 249 (6)** | reproduced at ~1/3 of the search depth |
| 159940394 | 11,794 | 4,596 +- 903 (5) | - | QLP 23,400 +- 4,276 (2) | no products | reproduced, but depths scatter (faint, Tmag 14.9) |
| 444060135 | 15,755 | **9,701 +- 2,054 (4)** | - | QLP 5,697 +- 3,253 (3) | no products | reproduced by our photometry (all four transits positive) |
| 38699429 | 21,408 | 2,269 +- 185 (65) | **2,233 +- 282 (33)** | no products | - | known TCE; real, diluted in our aperture |

- **TIC 277425957** (Tmag 10.3, the brightest new host): the two strongest SPOC-FFI events (S57, S77) both end at
  mid-sector gaps and the in-transit depths are inconsistent (chi2 33/3); our photometry, SPOC two-minute and QLP all
  show nothing. Systematic at orbit gaps.
- **TIC 406812327** (52.87 d, ~1.8 R_earth at 0.95 S_earth): of the three SPOC-FFI events, only Sector 21
  (BTJD 1891.60) is seen in other reductions (SPOC two-minute 1,115 +- 253, QLP 624 +- 225, ours 675 +- 240). The
  Sector 60 and 74 events are absent in QLP and our photometry. Free fit: stellar density 0.76 (+1.40/-0.40) solar vs 3.39
  expected from the TIC (transit too long for the star). Not a periodic planet candidate; the S21 dip is logged
  as a possible single transit.
- **TIC 201232746** (22.67 d; Gaia DR3 6521277994908662272, G 13.83, 71 pc, RUWE 1.23): every independent reduction
  finds a dip at the predicted times, including out of sample in 2025-26 (ours 1,154 +- 206 ppm over 8 transits, one
  of which, S96 cycle 113, sits on a ramp; QLP 783 +- 249), but at ~1,000 ppm, a third of the TESS-SPOC search depth
  (2,738). Pixel location (four sectors with amplitude SNR > 2): +2.5 +- 3.5 E, +4.3 +- 3.6 N arcsec, consistent
  with the target (chi2 1.9) and not the G 14.76 star 22 arcsec away (chi2 32). At ~1,000 ppm on a 0.45 R_sun star
  this is ~1.6 R_earth at 1.7 S_earth (warmer than the HZ). Fit running.
- **TIC 260364586** (14.87 d; Gaia DR3 503944700573352192, G 14.48, 62 pc, **RUWE 11.6**, i.e. very likely an
  unresolved binary): reproduced by QLP (5.9 sigma, depth as predicted) and our photometry (5.8 sigma). Free fit:
  Rp 1.70 (+0.16/-0.14) R_earth (TIC radius, undiluted), b 0.34, stellar density 2.36 (+1.73/-1.15) vs 7.57 expected
  for the TIC star - the transit is too long for a 0.35 R_sun dwarf. Pixel location: -7.6 +- 2.3 E, -4.5 +- 2.1 N
  arcsec, 8.8 arcsec from the target (chi2 14.8) and closer to the G 18.93 star 16 arcsec away (chi2 10.8), which
  would need a ~14% eclipse. Real signal, host uncertain. TRICERATOPS running.

- **TIC 444060135** (37.12 d; Gaia DR3 1588285988463148672, G 15.88, 81 pc, RUWE 1.05, Teff 3,240 K, R 0.24 R_sun):
  four transits (S24, S51, S77, S78), each 8,000-24,000 ppm in SPOC-FFI and all four positive in our own photometry
  (3,958 / 9,578 / 14,763 / 10,093 ppm, +- ~4,000 each; 9,701 +- 2,054 combined). Odd/even 0.6 sigma, phase-0.5
  1.2 sigma. P = 37.12 d lies between the runaway-greenhouse (17.3 d) and maximum-greenhouse (47.8 d) periods:
  **~3.2 R_earth in the conservative HZ (0.34 S_earth)** - a sub-Neptune, not a rocky world. Duration 1.36 h vs 2.4 h
  for a central transit (b ~ 0.8). Pixel location: -7.7 +- 3.6 E, +6.8 +- 3.5 N arcsec, closest to the target
  (chi2 8.5) and far from every Gaia neighbour (chi2 >= 86; nearest G 18.08 at 23 arcsec). No data after Sector 81
  on MAST. TRICERATOPS queued.
- **TIC 159940394** (33.98 d; G 16.24, 65 pc, R 0.20 R_sun, S 0.25 S_earth, conservative HZ): five transits; our
  photometry 4,596 +- 903 (all five positive) vs 9,846 +- 1,360 in SPOC-FFI; QLP 23,400 +- 4,276 from two transits.
  ~2.1 R_earth if real; the scatter between reductions and the faint host keep it weak.

### 27.1 TIC 366659242 and a new test: is the dip in the background estimate?

TIC 366659242 (Gaia DR3 584505917539214592; G 14.45, **30.4 pc**, RUWE 1.05, no star brighter than G 17.4 within
60 arcsec) would be a ~1.4 R_earth planet in the conservative HZ (0.39 S_earth). SPOC two-minute PDCSAP flux
reproduces it (3,855 +- 685 ppm, four transits), but our photometry (767 +- 365) and QLP (1,896 +- 908) do not.
SPOC SAP flux also shows it (3,590 +- 591), with no centroid shift (0.4 and 0.0 sigma). But SPOC's background
estimate (SAP_BKG, ~940 e/s in the aperture, more than the star's ~700-860 e/s) **rises** during the deepest
events (Sector 34: +3,085 ppm of the target flux; Sector 45: +8,935), and adding the background back (raw =
SAP + SAP_BKG) cuts the depth to 1,314 +- 530 ppm. A rising background estimate over-subtracts and makes a dip.

The check was turned into a tool, `code/lc2min_deep.py` (SPOC two-minute, or TESS-SPOC FFI with `--ffi`): per
transit, depth in PDCSAP, SAP and raw flux and the in-transit change of the background estimate, each against a
local quadratic. On the control TOI-700 d (24 two-minute transits) the background estimate *falls* in transit
(-66 +- 13 ppm; the star's own wings leak into the background pixels) and raw >= SAP. But the white-noise errors
of the background change are far too small: scattered light makes its residuals strongly time-correlated, and even
for TOI-700 d 67% of transits show a background change beyond 2 sigma. The robust form of the test
(`code/bkg_summary.py`) uses only "quiet" transits (|background change| < 3 sigma) and compares SAP and raw depth
there. Results are in [results/verification/background_test.csv](results/verification/background_test.csv):

A first version called a transit "quiet" on |background change| < 3 sigma alone; a huge scattered-light swing
then passes through its own huge error. That briefly made TIC 257023960 look like a failure (four "quiet" FFI
transits, raw 230 +- 603 vs SAP 1,770 +- 386): three of the four had background swings of 13,000-42,000 ppm with
errors of 16,000-31,000 ppm. The definition now also requires the background error to be smaller than the SAP depth
error. Results with that definition (quiet transits only; full table in the CSV):

| TIC | product | transits (quiet) | SAP (ppm) | raw (ppm) | background change | verdict |
|---|---|---:|---:|---:|---:|---|
| TOI-700 d (control) | SPOC 2-min | 24 (12) | 671 +- 51 | 696 +- 49 | -30 +- 15 | real: raw = SAP |
| TOI-700 d (control) | TESS-SPOC FFI | 18 (8) | 600 +- 65 | 689 +- 63 | -68 +- 19 | real |
| 198207255 | SPOC 2-min | 47 (15) | 4,237 +- 828 | 3,941 +- 774 | 296 +- 320 | **passes** |
| 198207255 | TESS-SPOC FFI | 81 (31) | 3,799 +- 579 | **3,799 +- 539** | -41 +- 230 | **passes (7.0 sigma)** |
| 4301086 | TESS-SPOC FFI | 11 (11) | 6,747 +- 786 | **6,036 +- 726** | 742 +- 304 | passes |
| 260364586 | TESS-SPOC FFI | 14 (5) | 1,626 +- 401 | 2,000 +- 369 | -297 +- 171 | passes |
| 233461728 | TESS-SPOC FFI | 6 (3) | 1,770 +- 295 | 1,621 +- 289 | 186 +- 123 | passes |
| 334984451 | TESS-SPOC FFI | 6 (2) | 1,935 +- 408 | 2,013 +- 398 | -152 +- 192 | passes |
| 449671564 (L 37-12) | SPOC 2-min | 7 (2) | 1,230 +- 242 | 973 +- 231 | 173 +- 92 | passes |
| 449671564 (L 37-12) | TESS-SPOC FFI | 7 (4) | 848 +- 186 | 563 +- 186 | 28 +- 63 | passes (3.0 sigma) |
| 201232746 | TESS-SPOC FFI | 5 (3) | 1,446 +- 365 | 1,178 +- 353 | 81 +- 176 | passes (3.3 sigma) |
| 232973380 | TESS-SPOC FFI | 4 (1) | 2,385 +- 502 | 2,062 +- 480 | 322 +- 290 | passes (one transit) |
| 405545107 | both | 3-5 (1) | ~555 +- 190 | ~510 +- 180 | ~43 +- 63 | passes (one transit, 2.9 sigma) |
| 159940394 | TESS-SPOC FFI | 5 (1) | 15,640 +- 2,148 | 13,643 +- 2,024 | 1,997 +- 700 | one transit |
| 116021389 | TESS-SPOC FFI | 4 (1) | 26,009 +- 7,360 | 25,164 +- 7,358 | 846 +- 704 | one transit |
| 366659242 | SPOC 2-min / FFI | 4 / 6 (3 / 3) | 2,508 +- 740 / 2,130 +- 826 | 1,842 +- 668 / 1,901 +- 724 | 627 +- 359 / 188 +- 399 | **marginal**: ~half the search depth at 2.6-2.8 sigma |
| 257023960 | both | 1 / 8 (1 / 1) | 406 +- 713 (S20) | 227 +- 603 | 179 +- 318 | **untestable** (background-dominated; the one quiet transit is weak in SAP too) |
| 317846468 | both | 2 / 4 (0) | - | - | - | untestable (every transit in a large background swing) |
| 444060135 | TESS-SPOC FFI | 4 (0) | - | - | - | untestable (faint star, background-dominated) |

Conclusion of this test: no surviving candidate is explained by background over-subtraction. TIC 366659242 is
downgraded to "marginal" (its strongest two-minute transits coincide with background rises, and the quiet ones give
about half the depth at < 3 sigma).

- **TRICERATOPS, TIC 260364586** (first run): FPP 0.889 and NFPP 0.444 exactly (8/9 and 4/9) in all three runs -
  the same degenerate output as L 37-12 in Section 22: the TIC entry of this astrometric binary has no parallax, so
  every scenario gets equal weight. Rerun queued with the Gaia DR3 parallax (16.187 mas).
- Novelty (SIMBAD, Harvard mirror): TIC 444060135 has no SIMBAD entry; 366659242 = LP 546-20 (high proper motion,
  4 references); 201232746 = UCAC4 184-217220 (8 references); 260364586 and 159940394 are Gaia-only high-proper-motion
  entries (1 reference each). None carries a planet or eclipsing-binary object type; none is on ExoFOP.

### 27.2 TIC 444060135: a second "likely planet" in the conservative habitable zone (~04:20-04:30 UTC)

- **TRICERATOPS** (30-min TESS-SPOC light curve, apertures of Sectors 24, 51, 77, 78): FPP 0.184 +- 0.010,
  NFPP 0.033 +- 0.001. The nearby term is TIC 444060136 (Tmag 17.37, 23.5 arcsec, = Gaia DR3 1588286022823249280,
  G 18.08), which would need a 31% eclipse; the pixel localisation rejects it (chi2 85.7 vs 8.5 for the target).
  **With it cleared: FPP 0.148 +- 0.018 (runs 0.139, 0.173, 0.133), NFPP 0 -> "likely planet".** Scenarios: TP 0.811
  (Rp 3.16 R_earth), EB at twice the period 0.069 (only four transits, three of them odd, so odd/even is weak), PTP
  0.050, STP 0.022, others < 0.02.
- **MCMC with the TIC density prior** (rho 15.6 solar): P = 37.12018 +- 0.00021 d, T0 = 2700.4312 +- 0.0041 BTJD,
  **b = 0.95 +- 0.17 (near-grazing)**, Rp/R* = 0.197 (+0.135/-0.066), **Rp = 5.2 (+3.5/-1.7) R_earth**. The transit
  (1.36 h) is much shorter than a central one (2.4 h), and 30-minute sampling cannot separate a small planet on a
  high-impact orbit from a larger grazing body; the radius is therefore poorly constrained (3.4-8.7 R_earth, 68%).
  Either way it is a gaseous planet, not a rocky one: in the habitable zone, but not "suitable for life" itself
  (a large moon would be the only habitable option).
- Next predicted transits (UTC, +-0.25 h): 2027-01-02 11:01, 2027-02-08 13:54, 2027-03-17 16:47
  ([results/candidates/TIC444060135/](results/candidates/TIC444060135/)).

### 27.3 TIC 260364586: TRICERATOPS with the Gaia parallax

- With the Gaia DR3 parallax (16.187 mas) supplied: FPP 0.101 +- 0.018, NFPP 0.064 +- 0.005. Nearby terms: TIC
  260364587 (Tmag 14.44, 54 arcsec; NEB 0.035), TIC 260364583 (Tmag 18.03, 16.6 arcsec; NEB 0.019), TIC 703240533
  (Tmag 18.70, 7.4 arcsec; NEB 0.003), TIC 703240535 (Tmag 18.28, 28 arcsec; NEB 0.002).
- The pixel localisation (Section 27) rejects 260364587 (chi2 503), 703240535 (chi2 203) and 703240533 (chi2 34),
  but **not** 260364583 (chi2 10.8, slightly better than the target's 14.7). With the three rejected stars cleared:
  **FPP 0.070 +- 0.002, NFPP 0.024 +- 0.002** (TP 0.750 with Rp 1.71 R_earth, PTP 0.180, STP 0.046, NEB on
  260364583 0.022). NFPP > 0.001, so it stays a **planet candidate**: a ~1.7 R_earth planet at 1.8 S_earth if on the
  target, or a ~11% eclipse on the faint star 16 arcsec away. Seeing-limited imaging resolving that star during a
  predicted transit would decide it.

## 28. Shards 40, 41, 43, 46: nine more shortlist entries (~04:45 UTC)

Triage of all 45 finished tier-1 shards: 970 screened signals on stars with no matching known signal, 91 passing all
automatic flags, nine new since Section 27.

| TIC | P (d) | SNR | depth (ppm) | Rp (R_earth) | S (S_earth) | Tmag | transits | catalogue | first look (vet.py) |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 357185902 | 45.770 | 10.5 | 1,969 | 2.25 | 0.68 | 11.62 | 4 | SPOC TCEs at other periods | the two strongest events (S40, S60) end at data gaps; chi2 29/3 |
| 55663720 | 81.045 | 8.5 | 926 | 2.02 | 0.48 | 12.53 | 9 | eight SPOC TCEs at 96-2,427 d | chi2 21/8; a star whose SPOC light curves keep producing TCEs at unrelated periods |
| 405504750 | 10.094 | 8.1 | 16,474 | 3.03 | 1.25 | 15.18 | 11 | none | faint |
| 418261417 | 10.993 | 7.5 | 8,721 | 2.11 | 1.40 | 15.03 | 13 | none | faint |
| 300514542 | 83.070 | 7.5 | 1,874 | 2.24 | 0.40 | 12.76 | 7 | none | S2 event at a segment end; chi2 19.6/6 |
| 55452078 | 123.084 | 7.4 | 283 | 0.98 | 0.43 | 10.34 | 6 | none | S2 and S34 events at data edges, S66 at a gap; chi2 23.5/5; 8.8 h vs ~6.3 h central |
| 387235307 | 13.431 | 7.4 | 5,738 | 1.98 | 1.38 | 13.97 | 8 | TESS-SPOC FFI TCE host (S46) | |
| 468937320 | 31.527 | 7.4 | 4,046 | 1.49 | 0.38 | 13.02 | 5 | none | five consistent events (chi2 3.1/4, odd/even 1.0 sigma, phase 0.5 -0.1 sigma); S71 at a data edge |
| 122890217 | 59.630 | 7.3 | 2,911 | 2.04 | 0.38 | 12.95 | 4 | none | chi2 6.5/3, odd/even 0.1 sigma; S74 event at a sector start |

For 357185902 the first SPOC TCE (S14-26, P = 58.78 d) has its epoch at BTJD 1857.05, the same dip as our epoch
1857.13: SPOC saw that event but never reached a consistent period. In the habitable zone and worth the full chain:
468937320 (~1.5 R_earth, 0.38 S_earth), 122890217 (~2.0 R_earth, 0.38 S_earth), 300514542 (~2.2 R_earth, 0.40 S_earth)
and 55452078 (~1.0 R_earth, 0.43 S_earth, Tmag 10.3, but edge-dominated). Independent tests running.

- **TRICERATOPS, TIC 198207255** (two-minute SPOC light curve, apertures of ten sectors without Sector 49): each run
  takes ~55 min on this machine (6,463 two-minute points, CPU shared with the search). Run 0, nothing cleared:
  **FPP 0.295, NFPP 0.186** (TP 0.605 with Rp 1.20 R_earth, STP 0.107, PTP 0.100; NEB on TIC 198207253 0.073, NTP on
  it 0.042, NEB on TIC 1201260842 0.038). TIC 198207253 (Tmag 15.03, 27 arcsec = the G 15.9 Gaia star) is rejected by
  the pixel localisation (chi2 51); TIC 1201260842 (Tmag 18.12, 9.5 arcsec = the G 19.1 star) is not (chi2 4.5).
  The run was stopped after run 0 and restarted with 198207253 cleared (three runs, ~3 h).

Independent tests of the nine (own = our TESScut photometry; alt = SPOC two-minute and raw QLP, Sectors 1-81;
S82+ = all products in Sectors >= 82; "oos" = sectors the search did not use):

| TIC | expected | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---|---|---|---|---|
| 357185902 | 1,969 | 986 +- 192 (chi2 339/3) | - | SPOC -2,146 +- 300, QLP -3,859 +- 169 | - | **refuted** (brightenings at the gap edges in both reductions) |
| 55663720 | 926 | 1,436 +- 137 (9) | **-331 +- 141 (8)** | SPOC 952 +- 150, QLP 791 +- 124 | SPOC 323 +- 177, QLP 89 +- 164 | **refuted out of sample**: in-sample dips are in every reduction, but the 81.04-d ephemeris predicts nothing after 2021 |
| 405504750 | 16,474 | 2,847 +- 1,185 | - | none | none | unresolved (Tmag 15.2) |
| 418261417 | 8,721 | 779 +- 438 (chi2 125/13) | 491 +- 404 (22) | none | TESS-SPOC 2,187 +- 1,833 | **refuted** |
| 300514542 | 1,874 | 345 +- 200 | 810 +- 266 (6) | SPOC 77 +- 363, QLP 636 +- 337 | QLP 1,176 +- 528 | weak: ~800 ppm positive out of sample, far below the search depth |
| 55452078 | 283 | 619 +- 37 (chi2 177/5) | 69 +- 58 (2) | SPOC 167 +- 34, QLP 270 +- 33 | SPOC -48 +- 47, QLP -14 +- 47 | **refuted out of sample**; in-sample events are data-edge events, which every reduction shares |
| 387235307 | 5,738 | 2,306 +- 534 | artefact | QLP 3,482 +- 921 | - | see below |
| 468937320 | 4,046 | 634 +- 260 (5) | 229 +- 613 (1) | **SPOC 3,427 +- 470 (4)**, QLP 1,796 +- 557 (5) | QLP -577 +- 1,365 (1) | supported by SPOC two-minute data; background test and location running |
| 122890217 | 2,911 | **1,579 +- 305 (5, chi2 4/4)** | -913 +- 606 (1) | SPOC 1,484 +- 750 (1), QLP 1,657 +- 425 (5) | - | reproduced in sample at about half depth; one out-of-sample transit (S55/S80) shows nothing |

- **TIC 387235307**: its TESS-SPOC FFI TCE (Sector 46 only; two transits) has P = 20.113 +- 0.009 d, epochs
  BTJD 2557.008 and 2577.110, depth 12,966 +- 2,114 ppm. The 2577.110 event is cycle 80 of our 13.4309-d ephemeris
  (phase 0.002), but 2557.008 falls at phase 0.50 of it. Either our period is wrong or there are dips at both
  phases (an eclipsing binary at 26.86 d). Not new, not a clean planet candidate.

### 28.1 TIC 468937320: one artefact transit, three that hold up

- **Sector 7 (BTJD 1493.85) is an artefact.** SPOC two-minute: PDCSAP 4,380 +- 1,059, SAP 3,531 +- 840, but raw
  929 +- 800 with the background estimate rising by 2,602 +- 291 ppm (9 sigma) in transit; our photometry -116 +- 618;
  the Sector 7 difference image (amplitude SNR 8.7) places the change 57 arcsec east of the target. This event
  dominated the first pixel location (+27.7 E, +5.4 N arcsec, chi2 27 for the target).
- **Sectors 34, 44, 45** (two-minute): SAP 2,086 +- 712 / 1,590 +- 702 / 1,813 +- 705, raw 2,027 +- 650 / 858 +- 665
  / 1,855 +- 662, background changes 59, 732, -42; quiet-transit raw 1,587 +- 380 ppm (4.2 sigma). QLP raw 3,723,
  -644, 3,581 (+-1,100-1,300); our photometry 1,181, 977, -279 (+-~580; diluted, see below); Sector 71 (FFI only)
  ours 1,159 +- 555, QLP -248 +- 1,185.
- PDCSAP is ~1.5x SAP: SPOC's crowding correction removes the light of the G 13.73 star 28.6 arcsec west, which is
  brighter than the target (G 14.34) and also dilutes our and QLP's apertures.
- **Pixel location without Sector 7** (34, 44, 45 with amplitude SNR > 2): -4.1 +- 6.1 E, -8.8 +- 6.7 N arcsec,
  consistent with the target (chi2 2.2); the bright G 13.73 neighbour is disfavoured (chi2 17.7), the G 19-20 stars
  within 13 arcsec are not.
- So the signal rests on three-four transits at ~2,900 ppm (PDCSAP, quiet transits) -> ~1.4 R_earth at 0.38 S_earth
  (conservative HZ) on a 0.23 R_sun M dwarf, Tmag 13.0. `run_triceratops.py` gained `--drop=SECTOR` to remove
  artefact transits from the light curve; TRICERATOPS is running on the two-minute light curve without Sector 7.
- TIC 122890217: dip located on the target (+6.7 +- 6.6 E, -8.8 +- 5.7 N arcsec; chi2 3.4, every Gaia neighbour
  >= 40); the background test is not possible (all of its transits sit in large background swings).

## 29. Shards 44, 45, 47: nine more entries, including a signal on a star 14.8 pc away (~05:25 UTC)

Triage of 48 finished shards: 1,077 screened signals on stars with no matching known signal, 100 passing all
automatic flags, nine new:

| TIC | P (d) | SNR | depth (ppm) | Rp (R_earth) | S (S_earth) | Tmag | transits | catalogue |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 374858540 | 35.023 | 11.0 | 2,407 | 2.86 | 1.56 | 11.89 | 5 | none |
| 436616370 | 30.990 | 8.0 | 23,602 | 3.47 | 0.34 | 14.51 | 3 | none |
| 116244652 | 26.286 | 7.8 | 2,479 | 0.85 | 0.21 | 12.54 | 7 | SPOC TCE at 42.82 d (another signal) |
| 103808882 | 41.589 | 7.7 | 11,004 | 3.11 | 0.41 | 14.42 | 4 | none |
| 219502124 | 21.941 | 7.6 | 2,208 | 2.65 | 1.79 | 12.32 | 8 | none |
| 233120620 | 32.758 | 7.5 | 5,078 | 4.26 | 1.44 | 14.44 | 9 | SPOC TCE at 11.75 d, S77 (another signal) |
| 118391858 | 34.926 | 7.4 | 25,851 | 4.29 | 0.36 | 14.76 | 3 | TESS-SPOC FFI TCE host (S70) |
| 389439794 | 33.765 | 7.3 | 946 | 1.87 | 1.88 | 11.92 | 22 | none |
| 207442543 | 42.474 | 7.3 | 6,726 | 2.45 | 0.37 | 14.05 | 7 | none |

ExoFOP has no TOI or CTOI for 116244652, 103808882, 207442543 or 436616370.

- **TIC 116244652 = LP 278-42** (Gaia DR3 4609151442264875648; SIMBAD M5V; G 14.07, BP-RP 3.70, **14.8 pc**,
  RUWE 1.22; TIC Teff 2,897 K, R 0.164 R_sun). Seven transits (S25, 26, 40, 52, 53, 79, 80), 2,272 +- 292 ppm,
  chi2 15.6/6, odd/even 0.04 sigma, phase-0.5 0.1 sigma; S40 and S52 transits sit next to gaps. **~0.83 R_earth at
  0.21 S_earth**: P = 26.29 d lies between the maximum-greenhouse (24.7 d) and early-Mars (26.8 d) periods, i.e. at
  the outer edge of the optimistic habitable zone. Its only catalogued signal is a SPOC two-minute TCE at 42.82 d
  (S14-55, epoch 2000.01, 1.68 h, 5,386 ppm), which does not match. A web search finds no planet report for LP 278-42.
  Independent tests, background test and pixel location running.
- **TIC 103808882** (Gaia DR3 1072320567782279936; G 15.64, 91 pc, RUWE 1.01; R 0.28 R_sun): four transits of
  9,770 +- 1,272 ppm, remarkably consistent (chi2 0.44/3), odd/even 0.5 sigma; ~3.1 R_earth at 0.41 S_earth
  (conservative HZ). Nearest Gaia neighbour G 16.65 at 24 arcsec.
- **TIC 207442543** (Gaia DR3 1429806849201063936; G 15.31, 75 pc, RUWE 0.97; R 0.28 R_sun): seven transits,
  6,370 +- 870 ppm (chi2 10.4/6), odd/even 0.9 sigma; ~2.45 R_earth at 0.37 S_earth (conservative HZ).
- TIC 436616370 (63 pc, RUWE 1.04): `vet.py` fails (no out-of-transit data in one transit window); three transits
  at 2.4% depth, ~3.5 R_earth at 0.34 S_earth.

### 29.1 Disk full (~05:50 UTC) and recovery

The session's disk allowance ran out at about 05:50 UTC. Cause: our own-photometry TESScut cutouts
(`work/tesscut_cache`) had grown to 41 GB, on top of the 7.4 GB of search shards and the per-sector raw downloads.
Recovery:
- deleted `work/lc` (the per-sector downloads already consolidated into `work/shards`; re-downloadable);
- deleted 1,278 cutouts (35 GB) of stars no longer under consideration, keeping those within 2 arcmin of 27
  candidate or control stars;
- scanned every cached FITS file and removed the ones truncated during the full-disk window: 84 cutouts and 105
  light-curve files;
- removed one truncated line from `work/indep_alt_sap/summary.jsonl` (TIC 103808882), and one test record written
  with "No space left on device" (TIC 116244652);
- checked the four search outputs written around that time (shards 48, 50, 51, 54: 533, 508, 470 and 463 rows,
  complete); the search workers did not crash;
- reran every independent test of the nine Section-29 entries, and the background test of TIC 116244652, from
  clean files.
The TRICERATOPS run for TIC 198207255 (with 198207253 cleared) had crashed earlier, at 05:13, for a different
reason - the network proxy dropped one TESScut request - and was restarted.

### 29.2 TIC 468937320: TRICERATOPS without the artefact transit

Two-minute light curve without Sector 7 (1,010 points), apertures of Sectors 34, 44, 45, 71: FPP 0.246 +- 0.006,
NFPP 0.153 +- 0.003. Nearby terms: TIC 468937316 (Tmag 17.1, 19.7 arcsec; location chi2 8.1), 468937324 (Tmag 14.8,
33.5 arcsec; chi2 50.6), 468937307 (Tmag 13.5, 66.7 arcsec; beyond the fitted field, chi2 > 100), 468937318 (Tmag
13.2, 30.9 arcsec, the bright G 13.73 star; chi2 17.7), 760495519 (Tmag 18.5, 14.9 arcsec; chi2 0.8). With the three
rejected by the localisation cleared (468937318, 468937324, 468937307): **FPP 0.165 +- 0.002, NFPP 0.063 +- 0.002**
(TP 0.725 with Rp 1.36 R_earth, PTP 0.111, STP 0.095, NEB on 468937316 0.039 and on 760495519 0.011). Stays a
**planet candidate** (NFPP > 0.001): ~1.4 R_earth at 0.38 S_earth if on the target; the two faint stars within
20 arcsec are not excluded.

### 29.3 Section-29 entries after the clean rerun

| TIC | expected (ppm) | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---|---|---|---|---|
| 374858540 | 2,407 | 1,294 +- 94 (chi2 479/2) | 644 +- 20 (25) | QLP -2,861 +- 1,515 | QLP -181 +- 900 | **refuted** (a variable star; inconsistent depths) |
| 436616370 | 23,602 | 6,824 +- 1,482 (3) | -2,028 +- 2,204 (2) | QLP 611 +- 3,043 | QLP -3,226 +- 2,978 | **refuted** |
| 233120620 | 5,078 | - | 3,995 +- 206 (20) | SPOC 3,822 +- 491, QLP 2,126 +- 616 | QLP 18,415 +- 1,791, TESS-SPOC -6,364 +- 910 | **refuted** (out-of-sample depths contradict; star has a SPOC TCE at 11.75 d, 3.9% deep) |
| 118391858 | 25,851 | 36,314 +- 2,341 (chi2 178/3) | 950 +- 5,157 | QLP 80,769 +- 7,320 | TESS-SPOC 10,959 +- 6,650 | **refuted** (depths 1-8%, inconsistent: eclipsing binary) |
| 389439794 | 946 | - | - | QLP 530 +- 142 | QLP -557 +- 270 | **refuted** |
| **219502124** | 2,208 | **2,273 +- 448 (chi2 2/7)** | - | **QLP 2,333 +- 511 (7)** | - | **reproduced** |
| 207442543 | 6,726 | 397 +- 288 (8) | -351 +- 778 (1) | QLP 9,774 +- 2,033 (3) | QLP -1,984 +- 2,543, TESS-SPOC -2,233 +- 1,720 | mixed: QLP agrees, our photometry and every out-of-sample product do not |
| 116244652 (LP 278-42) | 2,479 | 1,172 +- 283 (chi2 47/6) | - | SPOC 1,028 +- 478 (5), QLP 1,010 +- 327 (7) | - | marginal, see below |
| 103808882 | 11,004 | 2,005 +- 653 (chi2 50/5) | - | QLP 6,317 +- 2,055 (3) | - | unresolved: our photometry sees three dips of 6,900-10,200 ppm (S14, S40, S41) but nothing at the predicted S48 and S74 times (-4,244 +- 1,364 and 1,228 +- 1,059) |

- **LP 278-42 (TIC 116244652)**: three reductions agree on a ~1,000-1,200 ppm dip, less than half the search depth.
  But in SPOC two-minute data only the S40 and S53 transits show it (4,169 +- 864 and 4,585 +- 1,000 ppm), while S25,
  S26 and S52 are flat (31 +- 703, 262 +- 682, -483 +- 935), and S40 and S53 fall on enormous background swings
  (+15,000 and -188,000 ppm of the target flux). No transit has a quiet background, so the background test cannot
  clear it. Pixel location: +4.7 +- 3.2 E, +4.6 +- 3.1 N arcsec, on the target (chi2 4.4; the nearest Gaia star,
  G 18.22 at 21 arcsec, chi2 28). **Marginal**: if real at ~1,100 ppm, ~0.6 R_earth at 0.21 S_earth.
- **TIC 219502124** (Gaia DR3 1385537727928475520; G 13.71, 63.6 pc; P 21.94 d; 2,268 +- 300 ppm, chi2 9.7/7,
  odd/even 0.3 sigma): reproduced by our photometry and QLP at the predicted depth. **But Gaia resolves a companion
  1.4 arcsec away** (Gaia DR3 1385537727927679744, G 15.58, parallax 15.83 +- 0.08 vs 15.72 mas, proper motion
  -42.4/+64.6 vs -34.8/+63.9 mas/yr): a bound M-dwarf pair ~90 au apart, unresolved by TESS. On the primary,
  ~2.65 R_earth at 1.79 S_earth (too hot for the HZ; recent-Venus period 25.2 d); on the companion, larger.
  Pixel location and background test running.
- **TIC 219502124, location and background**: dip at -2.2 +- 5.9 E, -2.7 +- 5.9 N arcsec - on the 1.4-arcsec pair
  (chi2 0.35 for the primary, 0.12 for the companion) and not on any other Gaia star (chi2 >= 41). TESS-SPOC FFI
  background test: all eight transits PDCSAP 2,772 +- 238, SAP 2,599 +- 215, raw 1,733 +- 385; the one quiet transit
  raw 2,196 +- 486 = SAP 1,786 +- 508. Passes.
- **TRICERATOPS, TIC 219502124** (30-min, Sectors 24, 25, 50, 52, 77, 78, 79): **FPP 0.133 +- 0.002, NFPP 0.095 +-
  0.003** (TP 0.739, PTP 0.127, STP 0.036; on the companion TIC 1200914529, Tmag 15.10 at 1.38 arcsec: NEB 0.058,
  NTP 0.019, NEBx2P 0.017). The companion cannot be cleared - no pixel or seeing-limited method separates 1.4 arcsec -
  so this stays a **planet candidate on a bound M-dwarf pair**. Note that 0.019 of the "nearby false positive"
  probability is itself a planet (transiting the companion). Warm (1.8 S_earth if on the primary), not habitable-zone.

## 30. Shards 48-51, 54: two entries, both refuted (~06:20 UTC)

Triage of 53 finished shards: 1,133 screened signals on stars with no matching known signal, 102 pass all automatic
flags; two new, both faint:
- TIC 233085747 (8.05 d, 11,056 ppm, Tmag 15.75, 61 transits): our photometry 1,201 +- 380 in sample (chi2 177/67)
  and 1,282 +- 1,047 out of sample (40 transits) vs 11,056 expected. **Refuted.**
- TIC 237304566 (22.20 d, 17,407 ppm, Tmag 15.51; TESS-SPOC FFI TCE host): the S79 FFI TCE is a 5% eclipse at
  P = 13.940 d (epoch 3460.41), unrelated to our period (cycle 77.4). Our photometry 1,060 +- 738 in sample vs 17,407.
  **Refuted** (an eclipsing-binary host with a separate signal).
Shard 58 finished at 06:18; ten tier-1 shards remain (52, 53, 55-57, 59-63).

## 31. Shards 52, 53, 55, 58: thirteen entries (~06:45 UTC)

Triage of 57 finished shards: 1,221 screened signals on stars with no matching known signal, 115 pass all automatic
flags, thirteen new:

| TIC | P (d) | SNR | depth (ppm) | Rp (R_earth) | S (S_earth) | Tmag | transits | note |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 453210423 | 32.521 | 9.6 | 23,016 | 4.99 | 0.62 | 14.39 | 4 | faint, deep |
| 164525365 | 37.688 | 9.0 | 905 | 1.74 | 1.82 | 11.02 | 4 | warm |
| 258923893 | 69.613 | 8.8 | 652 | 1.48 | 0.63 | 11.97 | 12 | chi2 97.5/11, odd/even 2.1 sigma; dominated by one S57 event next to a gap |
| 258923893 | 136.022 | 7.4 | 1,043 | 1.74 | 0.26 | 11.97 | 7 | same star, second pass; not a harmonic of 69.61 d |
| 154164602 | 51.268 | 8.3 | 15,716 | 2.82 | 0.21 | 14.96 | 3 | faint |
| 293223290 | 58.418 | 8.2 | 2,723 | 3.27 | 0.82 | 12.82 | 5 | chi2 23.5/4 |
| 154487354 | 43.328 | 8.0 | 12,377 | 3.10 | 0.27 | 14.64 | 6 | faint |
| 232975159 | 34.081 | 7.8 | 23,006 | 2.54 | 0.20 | 15.46 | 6 | faint |
| 356227255 | 30.678 | 7.7 | 11,048 | 2.61 | 0.35 | 14.54 | 9 | faint |
| 117124981 | 41.259 | 7.6 | 744 | 1.58 | 1.01 | 10.37 | 3 | TESS-SPOC FFI TCE host (S71); `vet.py` fails |
| 198554292 | 75.081 | 7.5 | 3,961 | 2.81 | 0.41 | 13.01 | 4 | four clean transits (4,646 / 4,956 / 2,954 / 2,083 ppm, chi2 6.3/3), odd/even 0.8 sigma, phase-0.5 0.0 sigma; conservative HZ |
| 154905399 | 9.107 | 7.4 | 14,396 | 2.55 | 1.27 | 15.92 | 30 | faint |
| 198610362 | 38.484 | 7.4 | 860 | 1.73 | 1.64 | 11.90 | 5 | warm |

Independent tests running.

Independent tests of the Section-31 entries:

| TIC | expected (ppm) | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---|---|---|---|---|
| 164525365 | 905 | 104 +- 70 | 55 +- 94 (3) | SPOC 655 +- 126, QLP 452 +- 97 | QLP -754 +- 270, TESS-SPOC 356 +- 179 | **refuted** out of sample |
| 258923893 (69.61 d) | 652 | 469 +- 57 (chi2 2,227/13) | 212 +- 116 (2) | SPOC -85 +- 94, QLP 159 +- 83 | TESS-SPOC -506 +- 120 | **refuted** |
| 258923893 (136.02 d) | 1,043 | 375 +- 87 (chi2 50/5) | -256 +- 176 (1) | SPOC 1,034 +- 133, QLP 589 +- 121 | QLP 65 +- 242, SPOC 60 +- 226, TESS-SPOC 575 +- 219 | **refuted** out of sample (in-sample dips reproduce; the ephemeris predicts nothing in 2025) |
| 293223290 | 2,723 | 497 +- 67 (chi2 304/4) | 181 +- 37 (17) | SPOC 1,988 +- 374, QLP 68 +- 225 | QLP -8,823 +- 412 | **refuted** |
| 198610362 | 860 | 516 +- 143 | -96 +- 187 (2) | SPOC 708 +- 136, QLP 432 +- 106 | - | **refuted** out of sample |
| 453210423 | 23,016 | 1,144 +- 1,019 | -5,901 +- 3,949 (1) | QLP -22,495 +- 3,498 | QLP 14,996 +- 5,022 | **refuted** (inconsistent) |
| 232975159 | 23,006 | 18,541 +- 2,374 (chi2 125/6) | - | - | - | inconsistent depths, Tmag 15.5; weak |
| 154905399 | 14,396 | 15,947 +- 1,947 (chi2 284/32) | 5,284 +- 9,625 | - | TESS-SPOC 5,646 +- 11,821 | inconsistent depths, Tmag 15.9; weak |
| 356227255 | 11,048 | 932 +- 595 | - | QLP 2,322 +- 2,874 | - | not reproduced; weak |
| 117124981 | 744 | 489 +- 117 (3) | - | SPOC 233 +- 127, QLP 245 +- 115 | - | weak (Tmag 10.4; TESS-SPOC FFI TCE host) |
| **198554292** | 3,961 | **2,155 +- 398 (chi2 5/4)** | - | SPOC 3,060 +- 809 (1), **QLP 2,075 +- 530 (4)** | - | **reproduced** in three reductions |
| **154487354** | 12,377 | **7,582 +- 1,366 (chi2 10/5)** | - | QLP 9,354 +- 3,804 (3) | - | **reproduced** |
| **154164602** | 15,716 | **9,121 +- 1,791 (chi2 17/3)** | - | QLP 749 +- 5,323 (2) | - | reproduced by our photometry |

- **TIC 198554292** (Gaia DR3 1627082050091250432; G 14.11, 87.5 pc, RUWE 1.17; Teff 3,564 K, R 0.44 R_sun; only one
  Gaia star within 60 arcsec, G 16.7 at 42 arcsec): P = 75.081 d, four transits (S22, S55, S58, S77). The independent
  reductions agree on ~2,100 ppm (search depth 3,961, inflated as usual at SNR 7.5): **~2.0-2.8 R_earth at
  0.41 S_earth, conservative HZ** (runaway-greenhouse period 40.3 d, maximum-greenhouse 108.5 d).
- **TIC 154487354** (Gaia DR3 1690233118907041024; G 15.99, 83 pc, RUWE 1.08; Teff 3,174 K, R 0.26 R_sun; nearest
  comparable star G 16.33 at 27.5 arcsec): P = 43.328 d, five clear transits of 13,000-18,000 ppm in SPOC-FFI (S14,
  S21, S40, S41, S48; S75 flat at -120 +- 4,393), odd/even 0.6 sigma: **~3.1 R_earth at 0.27 S_earth, conservative
  HZ** (17.3-48.0 d).
- **TIC 154164602** (Gaia DR3 1673224704817480320; G 16.22, 90 pc, RUWE 1.06; no Gaia star within 60 arcsec):
  P = 51.268 d, three transits; odd/even 2.55 sigma; P is just beyond the early-Mars period (49.3 d), so 0.21
  S_earth sits at the outer edge of the optimistic HZ; ~2.8 R_earth.
- Background tests, pixel location and TRICERATOPS running for all three.

### 31.1 Background tests, locations and TRICERATOPS for the three reproduced HZ signals (~07:00-07:35 UTC)

Note: the user's usage limit paused the session between ~07:00 and 07:30 UTC; the background jobs kept running.

| TIC | background test (quiet transits, raw vs SAP) | pixel location | TRICERATOPS (first run) |
|---|---|---|---|
| 198554292 | FFI 4 (1): raw 4,322 +- 838 = SAP 3,908; two-minute 1 (1): raw 1,515 +- 880 vs SAP 3,103 | +2.9 +- 2.9 E, +8.7 +- 3.3 N arcsec; target chi2 8.1, the only neighbour (G 16.7, 42 arcsec) chi2 174 | FPP 0.116 +- 0.008, NFPP 0.019 (NEB on TIC 198554289 = that neighbour, 0.016); TP 0.828, Rp 2.86 R_earth |
| 154487354 | FFI 6 (2): raw 7,353 +- 1,903 = SAP 6,613 | +8.3 +- 3.9 E, +1.6 +- 3.0 N; target chi2 4.9, G 16.33 at 27.5 arcsec chi2 26 | FPP 0.594 +- 0.032, NFPP 0.405 (NEB on TIC 154487352 = the G 16.33 star, 0.295); TP 0.42 with a grazing Rp 19.9 R_earth solution |
| 154164602 | FFI 3 (1): raw 6,000 +- 2,621 = SAP 6,567 | +17.9 +- 3.0 E, -8.7 +- 3.2 N (target chi2 42), but the three sectors disagree (S15 +30.9 E -15.6 N, S21 -4.3 E +23.9 N, S76 +5.9 E -0.6 N); no Gaia star brighter than G 21.4 within 60 arcsec, and none could make a 1.4% dip | **FPP 0.034 +- 0.002, NFPP 0** (TP 0.894, Rp 2.77 R_earth) -> "likely planet" by the numbers |

- TIC 154164602: the location scatter between sectors (35 arcsec) is far larger than the formal errors (4-12 arcsec),
  so the offset is a systematic of the method on this faint (G 16.2), isolated star; Sector 76 alone places the dip on
  the target. No other source can produce it. But odd/even is 2.55 sigma (two odd transits, one even) and P = 51.27 d
  is just past the early-Mars period: 0.21 S_earth, at or slightly beyond the outer edge of the optimistic HZ.
  Classed **likely planet (with caveats: three transits, odd/even 2.6 sigma, faint host, marginal HZ)**.
- TIC 198554292 and 154487354: the NEB stars are rejected by the localisation (chi2 174 and 26); reruns with them
  cleared are running, plus an MCMC fit of 198554292.

## 32. Tier 1 complete; shards 56, 57, 59, 61, 62 and the first tier-2 shards (~07:45 UTC)

**Tier 1 (stars with >= 6 sectors) finished at ~07:40 UTC: all 64 shards searched.** The workers moved on to tier 2
(stars with 1-5 sectors); shards 02 and 06 of tier 2 were done by 07:35.

Triage of everything so far: 1,415 screened signals on stars with no matching known signal, 127 pass all automatic
flags, twelve new:

| TIC | P (d) | SNR | depth (ppm) | Rp (R_earth) | S (S_earth) | Tmag | transits | sectors | first look |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 306739391 | 98.051 | 10.2 | 659 | 1.63 | 0.66 | 11.31 | 6 | 30 | chi2 47.5/5; star has a 749-d SPOC TCE |
| 318841149 | 35.960 | 9.4 | 1,090 | 1.94 | 1.45 | 11.45 | 4 | 6 | warm |
| 316493570 | 15.092 | 8.9 | 12,124 | 2.87 | 1.20 | 14.56 | 5 | 4 | tier 2 |
| 206355257 | 36.023 | 8.3 | 21,866 | 3.84 | 0.39 | 14.85 | 4 | 6 | faint, deep |
| 459213881 | 40.355 | 7.8 | 3,097 | 2.14 | 0.72 | 13.18 | 6 | 7 | chi2 26.5/5, odd/even 2.2 sigma |
| 159856764 | 31.228 | 7.8 | 7,794 | 2.68 | 0.51 | 14.31 | 4 | 7 | chi2 13.1/3, odd/even 2.1 sigma |
| 201795964 | 11.765 | 7.4 | 17,979 | 2.62 | 0.83 | 15.63 | 11 | 7 | faint |
| 261156988 | 127.085 | 7.4 | 284 | 1.16 | 0.45 | 10.55 | 8 | 34 | chi2 35.5/7; star has a 1,522-d SPOC TCE |
| 288510911 | 129.894 | 7.3 | 951 | 1.44 | 0.25 | 11.65 | 4 | 27 | chi2 9.7/3, odd/even 2.5 sigma |
| 350516418 | 29.963 | 7.3 | 3,964 | 3.65 | 1.78 | 12.96 | 4 | 5 | tier 2, warm |
| **164522302** | 29.963 | 7.3 | 10,383 | 3.09 | 0.70 | 14.41 | 7 | 8 | **chi2 2.3/6, odd/even 0.4 sigma; conservative HZ** |
| **237289147** | 129.736 | 7.3 | 1,608 | 2.34 | 0.34 | 12.00 | 3 | 24 | **chi2 2.8/2, odd/even 1.5 sigma; conservative HZ** |

Independent tests running.
- **TRICERATOPS, TIC 198207255, final** (two-minute light curve, ten sectors, TIC 198207253 cleared; three runs of
  ~55 min each, 05:47-07:53 UTC): **FPP 0.194 +- 0.004, NFPP 0.065 +- 0.001** (runs 0.199, 0.190, 0.193). Scenarios:
  TP 0.682 (Rp 1.21 R_earth), STP 0.130, PTP 0.120; NEB on TIC 1201260842 (Tmag 18.1, 9.5 arcsec, the G 19.1 star the
  localisation cannot exclude, chi2 4.5) 0.046, NTP on it 0.011; NEB on TIC 1201260843 0.006. Remains a **planet
  candidate**: ~1.2 R_earth at 1.6 S_earth, supported by the background test (7 sigma in quiet transits); a
  seeing-limited image resolving the star 9.5 arcsec away during a predicted transit would decide it.

### 32.1 Cleared TRICERATOPS runs: TIC 198554292 a "likely planet" in the conservative HZ; TIC 154487354 ambiguous

- **TIC 198554292** with TIC 198554289 (the G 16.7 star 42 arcsec away, location chi2 174) cleared: the first two
  attempts crashed because the proxy dropped the Sector 22 TESScut request (IndexError in `calc_depths`, as for TIC
  198207255 in Section 26); the third succeeded with all four sectors. **FPP 0.129 +- 0.001 (runs 0.130, 0.129,
  0.128), NFPP 0 -> "likely planet"**. Scenarios: TP 0.776 (Rp 2.85 R_earth), PTP 0.093, STP 0.066, EB at twice the
  period 0.036 (only four transits), others < 0.014.
- **MCMC with the TIC density prior** (rho 5.06 solar): P = 75.08145 +- 0.00059 d, T0 = 2893.4427 +- 0.0051 BTJD,
  **b = 1.06 (+0.17/-0.13), Rp/R* = 0.16 (+0.15/-0.09), Rp = 7.7 (+7.3/-4.1) R_earth**. As for TIC 444060135, the
  transit (1.87 h) is much shorter than a central one (~4.4 h), and with 30-minute sampling the fit cannot tell a
  ~2.9 R_earth planet on a high-impact orbit from a larger, grazing body. The size is therefore 3.6-15 R_earth (68%)
  in our fit vs 2.85 in TRICERATOPS's: a sub-Neptune to giant planet, not a rocky one.
- Next predicted transits (UTC, +-0.3 h): **2026-12-20 13:43**, 2027-03-05 15:40, 2027-05-19 17:37
  ([results/candidates/TIC198554292/](results/candidates/TIC198554292/)).
- **TIC 154487354** with TIC 154487352 (G 16.33, 27.5 arcsec, location chi2 26) cleared: FPP 0.318 +- 0.056, NFPP 0,
  which meets the "likely planet" numbers. But the best TP solution is a grazing body of **16.5 R_earth** (1.5 Jupiter
  radii) on a 0.26 R_sun star, and EB at twice the period carries 0.156: a 1.2%-deep, 1.1-h dip on a mid-M dwarf
  sampled at 30 minutes is as consistent with a grazing brown dwarf or low-mass star as with a planet. Not counted
  as a planet candidate of interest.

### 32.2 Independent tests of the Section-32 entries

| TIC | expected (ppm) | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---|---|---|---|---|
| 306739391 | 659 | 3,564 +- 63 (chi2 42,503/6) | 134 +- 97 (3) | SPOC 292 +- 84, QLP 241 +- 71 | SPOC 142 +- 158 | **refuted** |
| 316493570 | 12,124 | 4,099 +- 605 | -431 +- 550 (11) | QLP 4,624 +- 1,594 | - | **refuted** out of sample |
| 206355257 | 21,866 | 1,859 +- 1,023 | 1,069 +- 930 (3) | - | QLP 4,500 +- 2,690 | **refuted** |
| 201795964 | 17,979 | 305 +- 680 | 6,127 +- 1,016 (7) | - | - | **refuted** |
| 350516418 | 3,964 | 1,414 +- 606 | - | QLP -4,117 +- 726 | - | **refuted** |
| 237289147 | 1,608 | 285 +- 137 (chi2 31/4) | -37 +- 295 (1) | SPOC 1,672 +- 282 (1), QLP 771 +- 173 (4) | QLP 218 +- 267, TESS-SPOC 232 +- 256, SPOC 56 +- 244 (1 transit) | **refuted out of sample** at 129.74 d (in-sample dips reproduce; the 2025 transit is absent in all four products) |
| 318841149 | 1,090 | 982 +- 119 (chi2 234/3) | - | SPOC 250 +- 179, QLP 455 +- 141 | - | weak (inconsistent depths) |
| 288510911 | 951 | 265 +- 135 (chi2 23/3) | - | SPOC 886 +- 178 (2), QLP 335 +- 128 | - | weak |
| 459213881 | 3,097 | 416 +- 122 | - | QLP 1,007 +- 527 | - | weak |
| 159856764 | 7,794 | 1,430 +- 675 | - | QLP 1,281 +- 2,357 | - | weak |
| 261156988 | 284 | 93 +- 40 | 409 +- 92 (2) | SPOC 138 +- 37, QLP 43 +- 39 | SPOC 112 +- 88 | weak |
| **164522302** | 10,383 | **6,355 +- 1,087 (chi2 10/6)** | -2,619 +- 2,248 (1) | **SPOC 6,342 +- 1,962 (2)**, QLP 840 +- 1,947 (6) | - | reproduced in sample; the one out-of-sample transit is negative |

## 33. First tier-2 shards (stars with 1-5 sectors) (~08:20 UTC)

Nine tier-2 shards (00, 01, 02, 03, 05, 06, 07, 10 and one more) took 13-23 min each (vs 30-45 min in tier 1). Triage
of everything: 1,596 screened signals on stars with no matching known signal, 138 pass all automatic flags; eleven
new:

| TIC | P (d) | SNR | depth (ppm) | Rp (R_earth) | S (S_earth) | Tmag | transits | sectors | catalogue |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1735555 | 21.507 | 8.3 | 16,939 | 2.29 | 0.30 | 14.22 | 3 | 4 | SPOC TCE (S1-65) at 44.97 d with the **same epoch** (1577.03): same dip, different period |
| 113882759 | 32.295 | 8.1 | 6,090 | 2.40 | 0.58 | 13.49 | 4 | 5 | TESS-SPOC FFI TCE host |
| 44891214 | 24.770 | 7.8 | 5,435 | 2.37 | 0.69 | 13.49 | 4 | 4 | none |
| 60614084 | 12.003 | 7.7 | 4,883 | 2.19 | 1.78 | 12.41 | 4 | 2 | none |
| 52176526 | 21.873 | 7.7 | 4,746 | 2.52 | 0.93 | 13.80 | 6 | 4 | none |
| 423360896 | 14.819 | 7.7 | 14,221 | 3.02 | 1.25 | 14.22 | 5 | 5 | none |
| 148654862 | 18.417 | 7.6 | 2,224 | 1.95 | 1.61 | 11.83 | 4 | 3 | SPOC TCEs at 12.64, 30.10 and 19.90 d with epochs 1879.5-1880.2 (ours 1880.18): same dips, SPOC never settled the period |
| 39828558 | 13.650 | 7.5 | 7,133 | 2.50 | 1.71 | 14.51 | 9 | 5 | none |
| 394588234 | 35.858 | 7.4 | 2,366 | 1.60 | 0.49 | 12.93 | 4 | 5 | SPOC TCE at 14.09 d, 8.7% deep (an eclipsing binary on this star) |
| 293615489 | 10.363 | 7.4 | 14,777 | 2.94 | 1.87 | 14.40 | 6 | 3 | none |
| 204590670 | 10.230 | 7.3 | 33,715 | 3.38 | 0.90 | 15.79 | 6 | 3 | none |

Independent tests running. Also running: background test, location and TRICERATOPS for TIC 164522302 (Gaia DR3
2106889408123919616; G 15.60, 97 pc, RUWE 1.07; two faint Gaia stars within 6 arcsec, G 21.1 and 19.6, and a G 16.23
star at 37 arcsec), whose seven in-sample transits are all positive in our photometry (3,394 to 13,630 ppm).

### 33.1 Checks of TIC 164522302 and independent tests of the Section-33 entries

- **TIC 164522302** (29.963 d, conservative HZ): pixel location +0.8 +- 5.1 E, +4.6 +- 5.4 N arcsec - on the
  target (chi2 0.8), but equally consistent with two faint Gaia stars 5-6 arcsec away (G 21.1, chi2 0.3; G 19.6,
  chi2 0.9; TIC 1716743559 = the G 19.6 star would need a 77% eclipse); the stars at 32-37 arcsec (G 16.2-20.2) are
  rejected (chi2 26-48). Background test impossible (every transit sits in large background swings). TRICERATOPS
  (30-min, seven sectors): FPP 0.149 +- 0.002, NFPP 0.082 +- 0.002 (TP 0.776, Rp 2.84 R_earth; NEB on TIC 164458861
  0.034, 164458871 0.020, 164458872 0.011 - at 35, 33 and 51 arcsec, all rejected by the location). Rerun with them
  cleared is running.

| TIC | expected (ppm) | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---|---|---|---|---|
| 44891214 | 5,435 | 5,264 +- 765 (chi2 2/3) | 644 +- 959 (4) | SPOC 6,015 +- 1,098, QLP 3,769 +- 797 | SPOC -722 +- 1,171 (3) | **refuted out of sample** (in-sample dips reproduce in three reductions; the period predicts nothing in 2025) |
| 60614084 | 4,883 | 44 +- 251 | 614 +- 318 (5) | SPOC 4,489 +- 723, QLP 868 +- 662 | QLP 241 +- 1,063 | **refuted** |
| 423360896 | 14,221 | 4,389 +- 1,500 | 2,073 +- 2,028 (3) | QLP 9,150 +- 2,851 | QLP 1,261 +- 1,990 | **refuted** |
| 394588234 | 2,366 | 906 +- 154 | -464 +- 262 (2) | SPOC 3,725 +- 553, QLP 7,336 +- 370 | QLP -981 +- 1,336 | **refuted** (eclipsing-binary host) |
| 204590670 | 33,715 | 691 +- 479 | 339 +- 661 (4) | - | - | **refuted** |
| 1735555 | 16,939 | 21 +- 759 | 987 +- 1,834 | SPOC 13,408 +- 2,158, QLP -12,949 +- 4,033 | QLP -1,444 +- 7,554 | inconsistent; not a candidate (and shares a known TCE event) |
| 148654862 | 2,224 | 1,444 +- 213 (chi2 1/3) | - | SPOC 3,398 +- 497, QLP 2,808 +- 395 | - | real dips, but **already a SPOC TCE star** (same events found at 12.64, 30.10 and 19.90 d); our 18.4166 d is a new period solution, warm (1.6 S_earth) |
| **52176526** | 4,746 | **7,455 +- 1,240 (chi2 4/5)** | - | **QLP 5,173 +- 1,357 (6)** | - | **reproduced** |
| 113882759 | 6,090 | 2,499 +- 676 | - | QLP 2,024 +- 1,029 | - | weak; host has a separate S71 FFI TCE at 12.06 d (epoch 3244.38, 7,941 ppm) not on our ephemeris |
| 39828558 | 7,133 | 1,205 +- 437 (chi2 37/6) | - | QLP 3,659 +- 1,584 | - | weak |
| 293615489 | 14,777 | 3,514 +- 999 | - | QLP 2,407 +- 2,908 | - | weak |

- **TIC 52176526** (Gaia DR3 32877944586807936; G 15.09, 70 pc, RUWE 1.02; Teff 3,268 K, R 0.30 R_sun; one Gaia
  star within 60 arcsec, G 17.41 at 31 arcsec; ExoFOP empty): P = 21.873 d, six transits (S42 x2, S43, S44, S71 x2)
  of 4,000-9,000 ppm (chi2 8.4/5), odd/even 1.7 sigma, phase-0.5 -0.15 sigma. **~2.5 R_earth at 0.93 S_earth**:
  P sits just inside the runaway-greenhouse period (21.9 d), i.e. at the inner edge of the conservative HZ / inside
  the optimistic HZ. Background test, location, TRICERATOPS and fit running.

### 33.2 TIC 164522302 and TIC 52176526: validation

- **TIC 164522302**, TRICERATOPS with the three rejected neighbours (TIC 164458861, 164458871, 164458872) cleared:
  **FPP 0.075 +- 0.004, NFPP 0.00114 +- 0.00004** (TP 0.834, Rp 2.86 R_earth; PTP 0.086, STP 0.034, EB at twice the
  period 0.032). NFPP sits just above the 0.001 "likely planet" limit: the residual comes from the faint Gaia stars
  5-6 arcsec away that no TESS-based method can exclude. **Planet candidate** (~2.9 R_earth at 0.70 S_earth,
  conservative HZ; on the boundary of "likely planet").
- **TIC 52176526**:
  - pixel location +0.2 +- 2.8 E, +7.8 +- 4.0 N arcsec (S42 and S71 with amplitude SNR > 2; S42 alone -0.3 +- 2.8 E,
    +7.3 +- 4.1 N): target chi2 3.8; the only neighbour within 60 arcsec (G 17.41, 31 arcsec = TIC 52176525) chi2 73;
  - background test (TESS-SPOC FFI, six transits, four quiet): **quiet raw 5,222 +- 894 ppm = SAP 5,018** - passes;
  - **MCMC with the TIC density prior: P = 21.87321 +- 0.00033 d, T0 = 2492.9101 +- 0.0075 BTJD, b = 0.35
    (+0.25/-0.24), Rp/R* = 0.0752 (+0.0065/-0.0059), Rp = 2.46 +- 0.20 R_earth, stellar density 10.3 +- 2.9 solar -
    identical to the TIC value (10.3)**: the transit shape is what a planet around this star should look like;
  - TRICERATOPS (30-min; Sectors 42, 43, 44, 71): FPP 0.060 +- 0.002, NFPP 0.019 (TP 0.827, Rp 2.50 R_earth; PTP
    0.112, STP 0.035; NEB on TIC 52176525 0.015 + 0.0045 at twice the period). Rerun with 52176525 cleared running.
- **TRICERATOPS, TIC 52176526 with TIC 52176525 cleared: FPP 0.041 +- 0.002 (runs 0.040, 0.039, 0.043), NFPP 0 ->
  "likely planet"** (TP 0.842 with Rp 2.72 R_earth, PTP 0.118, STP 0.036, every eclipsing-binary scenario < 0.003).
  SIMBAD lists the host only as a Gaia high-proper-motion star; ExoFOP has nothing.
- **TIC 52176526.01 is the best-characterised habitable-zone candidate of the search so far**: six transits, a
  well-constrained radius (2.46 +- 0.20 R_earth) from a transit shape consistent with the host's catalogued density,
  background and location tests passed, and FPP 0.04. It is a sub-Neptune-sized planet (not rocky at 2.5 R_earth by
  the usual ~1.6-1.8 R_earth transition) at 0.93 S_earth, the inner edge of the conservative HZ. Next predicted
  transits (UTC, +-0.7 h): **2026-11-29 12:08 (today)**, 2026-12-21 09:05, 2027-01-12 06:03, 2027-02-03 03:00
  ([results/candidates/TIC52176526/](results/candidates/TIC52176526/)). Also: TIC 198554292 has no SIMBAD entry;
  164522302 = UCAC4 675-067971 (PM*).

## 34. Tier-2 shards to 14 of 64: thirteen entries, mostly warm (~08:25 UTC)

Triage: 1,734 screened signals on stars with no matching known signal, 151 pass all automatic flags; thirteen new:
447890696 (16.85 d, SNR 14.3, 15,718 ppm, ~5.0 R_earth, 1.62 S_earth), 422003717 (12.65 d, 1.57 S_earth),
248950155 (16.20 d; TESS-SPOC FFI TCE host), 90504905 (19.57 d; **host is TOI-1234, dispositioned FP/EB at 2.27 d**),
14007881 (10.39 d), 288554066 (13.55 d), 358582217 (18.27 d; SPOC TCEs at 692 d and 7.21 d), 464812626 (7.01 d),
313404043 (12.97 d), **160299144** (13.98 d, ~1.8 R_earth, **0.35 S_earth**, Tmag 15.0), **438641803** (23.95 d,
~1.7 R_earth, 0.41 S_earth, Tmag 13.6), 16273106 (13.98 d, 1.15 S_earth) and 14456905 (11.61 d).

- TIC 438641803 is **not new**: its SPOC TCE from Sectors 1-39 has P = 24.2418 d and epoch 1602.04 (ours 23.9518 d,
  1602.08) - the same dips with a period 1.2% different (and later TCEs at 23.23 and 37.13 d). The match was missed
  because our harmonic test also requires the epochs to line up over the baseline, which a 1.2% period difference
  breaks. Recorded as "known TCE, period unsettled".
- Independent tests running for all thirteen.

Independent tests (08:33 UTC): **ten of thirteen refuted or not new.**
- Refuted out of sample (dips absent in Sectors >= 82 or in sectors the search did not use): 447890696 (own oos
  2,321 +- 908 over 6 transits vs 15,718), 422003717, 248950155, 14007881, 288554066, 464812626, **160299144** (own oos
  1,048 +- 730 over 12 transits vs 19,264 - the one habitable-zone entry of this round).
- **438641803 is an eclipsing binary**: our photometry finds dips of 19-20% (192,645 +- 373 ppm in sample,
  199,211 +- 513 out of sample; QLP 265,659 +- 1,542), far deeper than the 6,518 ppm of the 30-min SPOC-FFI search
  light curve (a ~6.4-h eclipse diluted and detrended). Together with its SPOC TCEs, not a planet.
- 358582217: our photometry 980 +- 74 (chi2 292/3) vs QLP 15,252 +- 2,104 - inconsistent; host has SPOC TCEs at
  692 d (2.6% deep) and 7.21 d; eclipsing-binary-like. Not a candidate.
- 90504905: host is TOI-1234 (FP/EB). Not a candidate.
- Weak, warm (S > 1.1), unresolved: 313404043 (own 10,974 +- 2,043, QLP 13,019 +- 6,466), 16273106, 14456905.

## 35. Tier-2 shards to 17 of 64: six entries, none survives (~08:40 UTC)

Triage: 1,815 screened signals on stars with no matching known signal, 157 pass all automatic flags; six new:
289826774 (19.01 d, ~3.1 R_earth, 0.73 S_earth), 428119628 (11.23 d), 26984399 (32.64 d, ~2.7 R_earth, 0.67 S_earth),
102900236 (29.13 d, ~2.8 R_earth, 0.68 S_earth; TESS-SPOC FFI TCE host), 193577814 (9.49 d), 228507414 (24.97 d).
- Refuted: 428119628 (own 333 +- 118 vs 23,892; S82+ QLP -8,042 +- 3,527), 193577814 (own oos 28 +- 192 over 13
  transits), 289826774 (own 9,844 +- 1,923 but chi2 67/2; out-of-sample transit -2,275 +- 1,988), 228507414 (QLP
  -4,135 +- 785).
- **102900236**: one transit is much deeper than the others in every reduction (S53: ours 45,789 +- 2,241 ppm, QLP
  21,481 +- 2,870; S20 and S60: ours 4,268 and 5,606, QLP 2,679) - chi2 287/2. An eclipsing-binary-like or
  systematic pattern, on a star that already has a pipeline TCE. Not a candidate.
- 26984399: ours 2,299 +- 812 (chi2 1/2), QLP 1,477 +- 1,150 (3 transits): weak, unresolved.

## 36. Tier-2 shards to 21 of 64: three entries (~08:50 UTC)

Triage: 1,934 screened signals on stars with no matching known signal, 160 pass all automatic flags; three new:
- 404348122 (12.02 d, 1.98 S_earth): **refuted** out of sample (ours -972 +- 548 over 9 transits; S82+ QLP 247 +- 676).
- 293463059 (24.19 d, ~2.7 R_earth, 1.46 S_earth, Tmag 13.4, three transits in four sectors): reproduced in sample
  (ours 2,673 +- 643; QLP 6,220 +- 770 over 2 transits). Warm, not habitable-zone; logged as a weak warm candidate
  (three transits only).
- 9632083 (21.98 d, ~3.8 R_earth, 0.81 S_earth, Tmag 14.4): ours 4,547 +- 1,457 (3.1 sigma), QLP 3,441 +- 3,511, one
  out-of-sample transit 2,183 +- 4,256 - too weak to decide; unresolved.

## 37. Tier-2 shards to 25 of 64: a rocky-sized habitable-zone signal 35 pc away (~09:05 UTC)

Triage: 2,047 screened signals on stars with no matching known signal, 167 pass all automatic flags; seven new.
Independent tests:

| TIC | P (d) | expected (ppm) | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---:|---|---|---|---|---|
| 127427358 | 7.631 | 20,148 | 405 +- 128 | 124 +- 182 (2) | SPOC 6,841 +- 2,973, QLP 4,556 +- 7,233 | QLP 9,041 +- 5,348 | **refuted** |
| 27398487 | 22.573 | 6,764 | 4,628 +- 678 | 1,289 +- 483 (7) | QLP 4,883 +- 875 (9) | QLP -1,200 +- 1,683 | **refuted out of sample** (in-sample dips reproduce; the period predicts too little later) |
| 458781534 | 7.562 | 9,734 | 1,357 +- 492 | -4,074 +- 659 (2) | SPOC 5,480 +- 1,596, QLP 8,728 +- 3,079 | QLP -5,191 +- 2,912 | **refuted** |
| 57066455 | 25.444 | 18,952 | 2,930 +- 1,803 | 2,616 +- 2,407 (2) | QLP 586 +- 5,035 | QLP 4,552 +- 4,296 | **refuted** |
| 39023838 | 18.952 | 4,025 | 3,338 +- 448 (chi2 34/4) | - | QLP 2,028 +- 745 | - | warm (1.61 S_earth); weak |
| **219066321** | 15.345 | 8,515 | **5,302 +- 1,280** | - | **SPOC 9,624 +- 2,435 (2), QLP 4,876 +- 1,805 (4)** | - | reproduced in three reductions |
| **306404119** | 21.485 | 3,046 | **2,331 +- 384 (chi2 3/3)** | - | **SPOC 2,462 +- 408 (4), QLP 2,651 +- 492 (3)** | - | **reproduced in three reductions, every transit** |

**TIC 306404119** (2MASS J02101386+1912399; Gaia DR3 93008311364433280; G 13.97, BP-RP 2.84, **35.3 pc**, RUWE 1.08;
TIC Teff 3,260 K, R 0.258 R_sun, Tmag 12.68; no Gaia star brighter than G 17.5 within 60 arcsec; ExoFOP empty; no
catalogued signal):
- P = 21.4849 d, four transits (Sectors 42, 43, 70, 71), search depth 2,808 +- 370 ppm (chi2 4.8/3), odd/even 1.0
  sigma, phase 0.5 -1.4 sigma.
- Every transit in every reduction: ours 2,111 / 2,029 / 1,690 / 3,611; SPOC two-minute 2,044 / 1,922 / 2,115 / 3,810;
  QLP (S43, 70, 71) 2,964 / 2,083 / 3,001 ppm (each +- ~800).
- At ~2,400 ppm, **Rp ~1.4 R_earth at 0.78 S_earth**: P lies between the runaway-greenhouse (18.8 d) and
  maximum-greenhouse (51.8 d) periods - **inside the conservative habitable zone, at a size consistent with a rocky
  planet.**
- Background test, location, two-minute fit and TRICERATOPS (two-minute light curve) running.

**TIC 219066321** (Gaia DR3 1326907266809677056; G 15.10, 43.0 pc, RUWE 1.05; nearest Gaia star G 16.29 at 21 arcsec):
P = 15.345 d, five transits, 8,557 +- 1,138 ppm (chi2 9.0/4); ~2.0 R_earth at 0.86 S_earth (between the
runaway-greenhouse 14.5 d and maximum-greenhouse 40.2 d periods: conservative HZ, near its inner edge). Checks to
follow.

### 37.1 TIC 306404119 = LP 409-42: a "likely planet" of ~1.5 Earth radii in the conservative habitable zone

- **Pixel location**: +0.9 +- 5.1 E, +7.5 +- 4.7 N arcsec (S42 and S70, amplitude SNR > 2): on the target (chi2 2.6);
  every Gaia star within 60 arcsec rejected (G 17.5-20.4 at 34-55 arcsec: chi2 72-108).
- **Background test**: SPOC two-minute, 4 transits (3 quiet): quiet SAP 2,079 +- 503, **raw 2,025 +- 469**, background
  change 71 +- 160; TESS-SPOC FFI, 4 (3 quiet): SAP 1,960 +- 536, raw 1,993 +- 497, background 25 +- 161. Passes:
  the dip is in the photons, not in the background subtraction.
- **Two-minute MCMC** (free stellar density; 1,273 points, 4 transits): P = 21.48462 +- 0.00023 d, T0 = 3218.1713 +-
  0.0065 BTJD, **Rp/R* = 0.0544 (+0.0054/-0.0051)**, b = 0.33 (+0.32/-0.23), T14 = 1.66 (+0.33/-0.32) h, stellar
  density 27 (+25/-16) solar (TIC 13.7: consistent), grazing fraction 4%.
- **30-min MCMC with the TIC density prior**: Rp/R* = 0.0563 (+0.0066/-0.0062), **Rp = 1.59 (+0.19/-0.17) R_earth**,
  b = 0.65 (+0.14/-0.26), stellar density 14.6 +- 4.1 (TIC 13.7).
- **TRICERATOPS** (two-minute light curve, apertures of Sectors 42, 43, 70, 71): **FPP 0.167 +- 0.002, NFPP 0**
  (TP 0.728 with Rp 1.63 R_earth; STP 0.155, PTP 0.107; every eclipsing-binary scenario < 0.01). **Variant B** (plus
  the conservative Gaia-based contrast curve): **FPP 0.122 +- 0.004, NFPP 0** (TP 0.798, STP 0.114, PTP 0.075).
  -> **"likely planet"**; not validated (FPP > 0.015), the remaining risk being an unresolved bound companion, which
  Gaia's RUWE of 1.08 also argues against but TRICERATOPS does not use.
- **Novelty**: SIMBAD knows the host as **LP 409-42** (high-proper-motion star, no spectral type); ExoFOP has no TOI,
  CTOI or follow-up; no catalogued TESS signal of any period; a web search finds no planet report.
- **Summary: TIC 306404119.01 / LP 409-42 b (candidate) - P = 21.4846 d, Rp = 1.5-1.6 R_earth, S = 0.78 S_earth,
  conservative habitable zone, around an M3-M4 dwarf 35.3 pc away (Tmag 12.7, Ks ~9).** At ~1.5 R_earth it sits at
  the rocky side of the radius valley for M dwarfs. Of all candidates in this search it is the smallest one with a
  well-measured radius inside the conservative HZ, and the nearest such host.
- Next predicted transits (UTC, +-0.35 h): **2026-12-03 20:11**, 2026-12-25 07:48, 2027-01-15 19:26,
  2027-02-06 07:04 ([results/candidates/TIC306404119/](results/candidates/TIC306404119/)).

### 37.2 TIC 219066321: a "likely planet" of ~2.0 Earth radii in the conservative habitable zone, 43 pc

- Pixel location +3.3 +- 3.6 E, -0.4 +- 3.1 N arcsec (S25, S51, S79): on the target (chi2 0.9); the G 16.29 star
  21 arcsec away (TIC 219066323) chi2 49, the stars at 34-51 arcsec chi2 97-229.
- Background test not possible (all transits in background swings; FFI PDCSAP 7,467 +- 1,068, SAP 6,294 +- 926).
- MCMC with the TIC density prior: P = 15.34484 +- 0.00011 d, T0 = 2710.4613 +- 0.0042 BTJD, b = 0.44 (+0.25/-0.29),
  Rp/R* = 0.0907 (+0.0093/-0.0076), **Rp = 2.01 (+0.21/-0.17) R_earth**, stellar density 22.0 +- 5.8 solar (TIC 21.4).
- TRICERATOPS (30-min, Sectors 25, 51, 52, 78, 79): FPP 0.144, NFPP 0.047 (NEB on TIC 219066323 0.037). With the four
  stars rejected by the localisation cleared (219066323, 1270331104, 219066324, 1270331105): **FPP 0.105 +- 0.002,
  NFPP 0 -> "likely planet"** (TP 0.776 with Rp 2.08 R_earth, PTP 0.115, STP 0.089).
- Host: Gaia DR3 1326907266809677056 (SIMBAD "XDEEP2 F2-0020", no spectral type), G 15.10, 43.0 pc, RUWE 1.05,
  Teff 3,222 K, R 0.20 R_sun. ExoFOP empty.
- **~2.0 R_earth at 0.86 S_earth** (P between the runaway-greenhouse 14.5 d and maximum-greenhouse 40.2 d periods:
  conservative HZ, near its inner edge). Next predicted transits (UTC, +-0.3 h): 2026-12-08 13:09, 2026-12-23 21:26,
  2027-01-08 05:42 ([results/candidates/TIC219066321/](results/candidates/TIC219066321/)).

## 38. Tier-2 shards to 31 of 64: twelve entries; two hot planet candidates confirmed out of sample (~09:30 UTC)

Triage: 2,192 screened signals on stars with no matching known signal, 179 pass all automatic flags; twelve new.

| TIC | P (d) | S (S_earth) | expected | own in sample | own out of sample | alt | S82+ | verdict |
|---|---:|---:|---:|---|---|---|---|---|
| **79490453** | 8.374 | 2.37 | 6,601 | 5,441 +- 507 | **4,356 +- 654 (7)** | QLP 5,561 +- 1,116 | **QLP 3,878 +- 1,017 (3)** | **predicted transits recovered in later data**: hot (~2.1 R_earth), outside the HZ |
| **417732194** | 5.307 | 4.70 | 2,965 | 2,970 +- 252 | **2,444 +- 388 (7)** | SPOC 1,207 +- 262 (13), QLP 2,308 +- 228 (16) | **QLP 2,505 +- 729, TESS-SPOC 2,143 +- 606** | **recovered out of sample**: hot (~1.6 R_earth), Tmag 12.3; SPOC two-minute depth is half the others |
| 29235298 | 8.735 | 1.35 | 11,731 | 8,861 +- 1,831 | - | QLP 6,207 +- 3,159 | - | warm; weak support |
| 111755544 | 26.309 | 1.31 | 5,736 | 277 +- 412 | - | SPOC 5,779 +- 588, QLP -906 +- 633 | - | inconsistent; host has another signal |
| 336800021 | 19.502 | 0.91 | 8,978 | 922 +- 709 | - | QLP 1,731 +- 1,413 | - | the one HZ entry; not reproduced |
| 58798232 | 27.657 | 1.70 | 1,836 | 771 +- 150 | -1,181 +- 318 (1) | QLP 827 +- 207 | QLP 198 +- 426, TESS-SPOC -1,343 +- 383 | **refuted** out of sample |
| 272395938, 339271765, 12423835, 260754594, 344278933, 352276322 | | | | | | | | **refuted** (out-of-sample or in-sample non-detections) |

TIC 79490453 and 417732194 are the first tier-2 signals whose transits reappear at the predicted times in data the
search never used (2025 sectors). They are too hot to be habitable but are new planet candidates in their own right;
TRICERATOPS queued for both.

## 39. Tier-2 shards to 35 of 64: ten entries (~09:50 UTC)

Triage: 2,335 screened signals on stars with no matching known signal, 189 pass all automatic flags; ten new:
243205983 (21.29 d, 1.14 S_earth), 427586730 (18.69 d, ~0.9 R_earth, 1.20 S_earth, Tmag 10.4), 22716255, 30438054,
455138794, 53952541 (19.86 d, ~1.3 R_earth, 0.69 S_earth, Tmag 12.5), 29477162, 31472102, 246861994 (15.37 d,
~2.2 R_earth, 0.84 S_earth), 286814620 (15.24 d, ~2.5 R_earth, 0.95 S_earth).
- **TIC 53952541 is not new**: it is CTOI-53952541.01 (community TOI, disposition PC, no period given, epoch 1346.31 -
  ours 1346.46), on a star with five SPOC TCEs including 9.6% and 15% eclipse-like events. The CTOI carries no period,
  so our period matching could not catch it.
- TIC 427586730 has fourteen SPOC TCEs at fourteen different periods (13.8 to 745 d) and three TESS-SPOC FFI TCE
  sectors: a light curve that keeps producing detections; ours (18.69 d) is very likely one more.
- Independent tests running.

Independent tests of the Section-39 entries:

| TIC | P (d) | S (S_earth) | expected | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---:|---:|---|---|---|---|---|
| **30438054** | 7.389 | 1.32 | 7,095 | 3,897 +- 1,198 | **5,729 +- 1,150 (6)** | SPOC 6,729 +- 1,251 (5), QLP 2,699 +- 1,387 | **QLP 7,947 +- 1,036 (5)** | **recovered out of sample** |
| **246861994** | 15.372 | 0.84 | 8,732 | 4,179 +- 1,134 | 3,906 +- 2,200 (1) | SPOC 4,742 +- 1,912 (2), QLP 3,486 +- 2,764 | - | reproduced (modestly) |
| **286814620** | 15.241 | 0.95 | 10,112 | 2,680 +- 675 | - | QLP 10,442 +- 2,774 (4) | - | reproduced |
| 243205983 | 21.287 | 1.14 | 4,564 | 4,269 +- 700 (chi2 27/3) | -9,436 +- 2,841 (1) | QLP -3,710 +- 923 | - | **refuted** |
| 427586730 | 18.691 | 1.20 | 737 | -77 +- 105 | - | SPOC 658 +- 135, QLP 144 +- 125 | - | **refuted** (a systematics-prone light curve) |
| 455138794, 53952541, 31472102 | | | | | | | | **refuted** (53952541 is also a CTOI) |
| 22716255, 29477162 | | 1.1-1.3 | | 10,170 +- 2,967 / 2,520 +- 855 | | - | - | faint (Tmag 15.1-15.3), warm; unresolved |

- **TIC 30438054** (late M dwarf: Teff 2,993 K, R 0.164 R_sun, Tmag 14.0): P = 7.389 d lies between the recent-Venus
  (6.8 d) and runaway-greenhouse (9.6 d) periods - **the optimistic habitable zone** - and the predicted transits are
  recovered in data the search never used (our photometry 5,729 +- 1,150 ppm over six 2024-25 transits; QLP 7,947 +-
  1,036 over five in Sectors >= 82). Six in-sample transits of 4,500-9,500 ppm (plus one 25,551-ppm outlier in S64;
  chi2 19.5/5), odd/even 0.01 sigma. ~1.6 R_earth.
- **TIC 246861994** (Teff 3,136 K, R 0.22 R_sun, Tmag 13.7): P = 15.372 d between the runaway-greenhouse (14.2 d) and
  maximum-greenhouse (39.6 d) periods - conservative HZ; four transits of 7,500-11,500 ppm (chi2 2.0/3); ~2.2 R_earth.
- **TIC 286814620** (Teff 3,205 K, R 0.22 R_sun, Tmag 14.0): P = 15.241 d, just inside the runaway-greenhouse period
  (15.5 d) - optimistic HZ; six transits of 10,000-13,000 ppm and one of 2,715 (chi2 4.5/5), odd/even 0.4 sigma;
  ~2.5 R_earth.
- Background tests, locations and TRICERATOPS running for all three.
- Gaia DR3: TIC 30438054 = 6141760116105495552 (G 15.45, BP-RP 3.45, **32.7 pc**, RUWE 1.02; nearest comparable star
  G 16.35 at 22 arcsec); TIC 246861994 = 2319145042621371520 (G 15.03, 40.5 pc, **RUWE 3.99** - likely an unresolved
  binary; only a G 19.2 star within 60 arcsec); TIC 286814620 = 3969276219388140416 (G 15.29, 52.2 pc, RUWE 1.18;
  G 17.56 star at 13.8 arcsec).

### 39.1 The two hot candidates recovered out of sample (Section 38): location and TRICERATOPS

- **TIC 79490453** (8.37 d, ~2.1 R_earth, 2.4 S_earth): dip at -5.6 +- 1.9 E, -2.0 +- 2.0 N arcsec over five sectors;
  closest to the target (chi2 9.8) and rejecting every Gaia neighbour (G 18.5-21.5 at 12-22 arcsec: chi2 51-216).
  TRICERATOPS (30-min, Sectors 1, 27, 28, 67, 68): FPP 0.199 +- 0.007, NFPP 0.137 (NEB on TIC 79490454, 23.5 arcsec,
  0.108; on 79490452, 16.7 arcsec, 0.014). Rerun with the three rejected neighbours cleared queued.
- **TIC 417732194** (5.31 d, ~1.6-2.0 R_earth, 4.7 S_earth, Tmag 12.3): dip at +2.3 +- 2.1 E, -2.7 +- 2.1 N arcsec, on
  the target (chi2 2.7; neighbours chi2 >= 103). TRICERATOPS (Sectors 19, 59, 60; the first attempt crashed on a dropped
  TESScut request and was rerun): FPP 0.477 +- 0.086, NFPP 0.003 (TP 0.435, **EB at twice the period 0.329**, STP
  0.085, PTP 0.058, EB 0.050). The 0.7-h transit sampled at 30 min cannot separate a planet from an eclipsing binary
  at 10.6 d with equal eclipses; the SPOC two-minute depth (1,207 +- 262) being half the FFI/QLP depth (2,308-2,970)
  adds doubt. Rerun with the rejected neighbours cleared queued; expected to stay ambiguous.

### 39.2 Checks of TIC 30438054 and TIC 246861994

- **TIC 30438054** (7.39 d, optimistic HZ, 32.7 pc):
  - pixel location -3.8 +- 3.4 E, -0.5 +- 3.8 N arcsec (Sector 64; Sector 37 too weak): target chi2 1.2; the G 16.35
    star 22 arcsec away (TIC 30438050) chi2 50, the G 17.68 star at 30 arcsec (TIC 30438057) chi2 55; a G 20.8 star at
    14 arcsec chi2 9.2 (not excluded, but it would need a >100% eclipse);
  - background test: SPOC two-minute (5 transits) PDCSAP 6,342 +- 950, SAP 5,193 +- 813, **raw 5,369 +- 772**;
    TESS-SPOC FFI SAP 5,667 +- 825, **raw 5,824 +- 808** - passes (background change 315 +- 345 and 371 +- 349);
  - TRICERATOPS (30-min, Sectors 37, 64): FPP 0.615 +- 0.030, **NFPP 0.586**, almost all NEB on TIC 30438050 (0.525) -
    a star the localisation rejects at chi2 50. Reruns with 30438050 and 30438057 cleared (30-min and two-minute light
    curves) and a fit queued.
- **TIC 246861994** (15.37 d, conservative HZ, 40.5 pc, RUWE 3.99):
  - pixel location +7.0 +- 5.4 E, +3.5 +- 5.8 N arcsec: target chi2 2.0; the only Gaia stars within 90 arcsec
    (G 19.2-20.9 at 48-88 arcsec) chi2 74-211;
  - background test: TESS-SPOC FFI, all four transits: SAP 7,348 +- 1,080, raw 5,885 +- 1,084, background change
    1,477 +- 514 (2.9 sigma) - the dip survives in raw flux; two-minute (2 transits) raw 4,029 +- 1,652;
  - TRICERATOPS (30-min, Sectors 2, 29, 69): **FPP 0.175 +- 0.006, NFPP 0 -> "likely planet" by the numbers** (TP
    0.747, STP 0.083, PTP 0.081, EB at twice the period 0.053). But TRICERATOPS's best planet radius is **4.8 R_earth**
    (a high-impact solution for the 0.71-h transit, much shorter than the ~2-h central duration), and Gaia's RUWE of
    3.99 says the host is very likely an unresolved binary, which TRICERATOPS's PTP/STP scenarios underweight without
    imaging. A fit is queued; classed **candidate (binary host)**.

## 40. Tier-2 shards to 41-47 of 64: a sub-Earth signal on GJ 3426, 10.6 pc away (~10:30 UTC)

Round 14 (shards up to 41; eleven entries). Independent tests:

| TIC | P (d) | S (S_earth) | expected | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---:|---:|---|---|---|---|---|
| **252947361 = GJ 3426** | 14.114 | 0.98 | 1,031 | **786 +- 148 (chi2 5/3)** | - | **SPOC 557 +- 161 (2), QLP 1,044 +- 128 (4)** | - | **reproduced in three reductions** |
| 14364519 | 11.764 | 1.55 | 5,294 | 2,581 +- 724 | - | SPOC 3,656 +- 668, QLP 2,269 +- 890 | - | reproduced; warm |
| 144146030 | 21.902 | 0.42 | 17,903 | 5,742 +- 1,174 | -1,567 +- 1,872 (1) | - | - | one out-of-sample transit absent; unresolved |
| 241463278, 164833571, 385652257, 25246958, 321920612 | | | | | | | | **refuted** (out of sample) |
| 336778019, 310776100, 445073198 | | | | | | | | not reproduced by our photometry; unresolved/weak |

**TIC 252947361 = GJ 3426 = G 107-48 = Karmn J07076+486** (Gaia DR3 978338677527779200; SIMBAD dM4.5, 37
references; G 12.03, BP-RP 2.87, **parallax 94.22 +- 0.03 mas = 10.61 pc**, RUWE 1.19, RV -54.9 km/s; TIC Teff
3,247 K, R 0.20 R_sun, Tmag 10.73; no Gaia star brighter than G 18.7 within 60 arcsec):
- P = 14.1144 d, four transits in Sectors 20 and 47 (Sector 60 had none), 929 +- 123 ppm in the search (chi2 8.7/3),
  odd/even 1.8 sigma, phase-0.5 0.1 sigma.
- Every reduction sees it: ours 912 / 914 / 1,106 / 312 ppm (+-266-340); QLP 1,684 / 1,233 / 550 / 594 (+-248-265);
  SPOC two-minute (Sector 47 only) 795 / 320 (+-228).
- **~0.67 R_earth at 0.98 S_earth**: P lies between the recent-Venus (10.3 d) and runaway-greenhouse (14.7 d) periods -
  the optimistic habitable zone, with almost exactly Earth's insolation.
- Novelty: not a TOI or CTOI; no SPOC or FFI TCE; not in the NASA Exoplanet Archive; it is a CARMENES input-catalogue
  star (Karmn J07076+486), but a web search finds no planet report for GJ 3426 / G 107-48.
- Caveats: only four transits; individual events are 1-6 sigma; the Sector 47 second transit is weak in two of three
  reductions. Background test, location and fits running.

Round 15 triage (shards up to 47; 2,684 screened signals, 206 passing automatic flags): six new - 95929193 (18.60 d,
1.21 S_earth), 302296434 (11.38 d, host has another signal), 185193573 (23.47 d, ~3.6 R_earth, 0.69 S_earth),
337009842 (18.34 d), 444062121 (23.51 d), 44892011 (14.82 d, ~1.8 R_earth, 0.31 S_earth). Tests running.
- **GJ 3426, checks**: pixel location -1.0 +- 3.0 E, +2.3 +- 2.9 N arcsec (S20 +6.5/+6.0, S47 -7.9/-4.5): on the target
  (chi2 0.7); every Gaia star within 80 arcsec rejected (chi2 310-754). **Background test: TESS-SPOC FFI, all four
  transits quiet: SAP 1,050 +- 130, raw 942 +- 128 ppm (7.4 sigma), background change 57 +- 46; SPOC two-minute,
  both transits quiet: SAP 603 +- 177, raw 575 +- 173.** Passes.
- **MCMC with the TIC density prior** (30-min, four transits): P = 14.11451 +- 0.00017 d, T0 = 2584.5203 +- 0.0070
  BTJD, b = 0.32 (+0.29/-0.22), Rp/R* = 0.0293 +- 0.0026, **Rp = 0.64 +- 0.06 R_earth**, stellar density 20.9 +- 5.8
  solar (TIC 21.9). The two-minute-only fit (two transits) cannot constrain the period and is not used.
- TRICERATOPS (30-min; Sectors 20 and 47; with and without the Gaia contrast curve) running.

### 40.1 GJ 3426: TRICERATOPS - a "likely planet" that reaches the validation threshold with Gaia companion limits

| run | contrast curve | cleared | FPP | NFPP | TP (Rp) | PTP | STP |
|---|---|---|---:|---:|---|---:|---:|
| baseline | none | - | 0.046 +- 0.004 | 0.0035 | 0.890 (0.65 R_earth) | 0.069 | 0.038 |
| B | Gaia-based | - | 0.017 +- 0.001 | 0.0038 | 0.957 (0.64) | 0.026 | 0.014 |
| cleared | none | TIC 252947364 | **0.046 +- 0.005** | **0** | 0.870 | 0.079 | 0.051 |
| B, cleared | Gaia-based | TIC 252947364 | **0.0142 +- 0.0006** (runs 0.0138, 0.0151, 0.0137) | **0** | 0.961 | 0.025 | 0.014 |

The only nearby-false-positive term came from TIC 252947364 (Tmag 14.2, 62.5 arcsec = the G 14.61 star, location
chi2 412). With it cleared, NFPP is 0, and with the conservative Gaia-based contrast curve the FPP is 0.0142, just
below the Giacalone et al. (2021) validation threshold of 0.015 (one of three runs at 0.0151). Without the curve it is
0.046 ("likely planet"). **This is not a validation**: the threshold was defined with ground-based high-resolution
imaging, and our curve is a conservative proxy from Gaia's ability to resolve companions; the result is that GJ 3426
needs only an AO/speckle image (to rule out a bound companion at < 1 arcsec) to be formally validated.

**Summary: TIC 252947361.01 = GJ 3426 b (candidate)**: P = 14.11451 +- 0.00016 d, Rp = 0.64 +- 0.06 R_earth (between
Mars and Venus), insolation 0.98 S_earth (optimistic habitable zone, Earth-like irradiation), host dM4.5 at 10.61 pc
(G 12.0, Tmag 10.7, J ~8.3), four transits in two TESS sectors, every test passed. Predicted transits (UTC,
+-0.5 h): **2026-12-02 13:31, 2026-12-16 16:15, 2026-12-30 19:00, 2027-01-13 21:45**
([results/candidates/TIC252947361/](results/candidates/TIC252947361/)). A ~650-ppm, 1.3-h transit is within reach of
1-2 m ground-based telescopes on a J ~ 8 star.

### 40.2 Validation of the Section-39 candidates, and round 15

- **TIC 30438054** (7.39 d, ~1.5 R_earth, 1.32 S_earth - optimistic HZ - late M dwarf at 32.7 pc; transits recovered
  in 2024-25 data): TRICERATOPS (30-min) with the two stars rejected by the localisation (TIC 30438050 at 20 arcsec,
  chi2 50; TIC 30438057 at 31 arcsec, chi2 55) cleared: **FPP 0.053 +- 0.006, NFPP 0.00026 -> "likely planet"** (TP
  0.831 with Rp 1.54 R_earth, PTP 0.111, STP 0.052). A two-minute-light-curve run is in progress.
- **TIC 79490453** (8.37 d, ~1.9 R_earth, 2.4 S_earth; transits recovered out of sample), three rejected neighbours
  cleared: **FPP 0.064 +- 0.006, NFPP 3e-9 -> "likely planet"** (hot, outside the HZ).
- **TIC 417732194** (5.31 d, 4.7 S_earth), two rejected neighbours cleared: FPP 0.48 +- 0.14, NFPP 0.0008 - formally
  "likely planet", but an eclipsing binary at twice the period keeps 0.24 and the two-minute depth disagrees; ambiguous.
- **TIC 286814620** (15.24 d, optimistic HZ): the per-sector locations disagree (S45 +6 E +3 N; S49 -59 E -28 N;
  S72 -5 E +32 N), and their combination sits 44 arcsec from the target; the background test passes (FFI raw 6,302 +-
  1,646 = SAP 5,360 +- 1,333, all six transits). TRICERATOPS crashed on a dropped TESScut request. **Unresolved**:
  the location is inconclusive rather than clearly off-target (the same scatter as TIC 154164602, Section 31.1).
- **Round 15** (six entries): 95929193, 302296434 and 44892011 refuted (out of sample, or our photometry negative);
  444062121 (23.51 d, 1.63 S_earth) reproduced by our photometry (2,675 +- 368) and QLP (1,777 +- 517) - warm;
  185193573 and 337009842 not reproduced.

## 41. Tier-2 shards to 52 of 64: seven entries, none survives (~10:55 UTC)

Triage: 2,807 screened signals on stars with no matching known signal, 213 pass all automatic flags; seven new
(42827245, 289936364 at 19.40 d and 10.46 d, 84336954, 366044464, 125843437, 135271855). Five are refuted (out of
sample, or our photometry far from the expected depth; 289936364 at 10.46 d shows 35,940 +- 991 ppm with chi2
7,863/5 in our photometry - an eclipsing binary). 84336954 (30.68 d, host with another catalogued signal): SPOC
two-minute 26,115 +- 3,654 vs ours 2,945 +- 610 - inconsistent, not a candidate. 135271855 (12.00 d, 1.46 S_earth):
ours 4,312 +- 1,157, QLP 16,213 +- 5,554 - warm, unresolved.

## 42. Tier-2 shards to 56-58 of 64: a 1% transit on a 30-pc M dwarf, recovered at 25 sigma in 2025 data (~11:15 UTC)

Round 17 (2,924 screened signals, 223 passing automatic flags; ten new). Independent tests:

| TIC | P (d) | S (S_earth) | expected | own in sample | own oos | alt | S82+ | verdict |
|---|---:|---:|---:|---|---|---|---|---|
| **178659582** | 12.508 | 1.02 | 9,686 | 4,119 +- 294 (chi2 3/5) | **3,951 +- 313 (4)** | **SPOC 11,633 +- 679 (2), QLP 12,084 +- 566 (5)** | **QLP 11,289 +- 451 (4)** | **recovered out of sample at 25 sigma** (the scorecard's "refuted" compares our diluted aperture with the SPOC-FFI depth; see below) |
| 113917619 | 28.106 | 1.21 | 2,191 | 1,686 +- 317 | - | QLP 1,821 +- 395 | - | reproduced; warm |
| 188580030, 192543860, 321927219, 47294899, 53858164 | | | | | | | | **refuted** out of sample |
| 349442035, 438266033, 22514675 | | | | | | | | not reproduced by our photometry; unresolved |

**TIC 178659582 = SIPS J1103-4201** (Gaia DR3 5389862113109816960; G 14.51, BP-RP 3.14, **30.5 pc**, RUWE 1.10;
TIC Teff 3,119 K, R 0.207 R_sun, Tmag 13.1; ExoFOP empty; no SPOC or FFI TCE):
- P = 12.5081 d; five SPOC-FFI transits in Sectors 9, 10, 36 (8,246 / 7,598 / 9,077 / 9,559 / 9,522 ppm; chi2 2.4/4),
  odd/even 0.3 sigma, phase 0.5 -0.05 sigma.
- Every transit in every product: QLP S9-10 8,072 / 11,721 / 13,159 / 15,808; S36 QLP 10,712, SPOC two-minute 11,296
  and 11,969; **and in 2025, at the predicted times (+-1.5 h), QLP Sectors 99-100: 12,393 / 8,310 / 11,918 / 12,385
  ppm (each +-~900)** - a prediction made from 2019-2021 data, confirmed four times in data the search never used.
  Our own photometry gives ~4,000 ppm in and out of sample alike (its aperture includes the G 14.28 star 27.5 arcsec
  away, brighter than the target, and a G 16.18 star at 12.8 arcsec).
- At ~11,000 ppm on a 0.207 R_sun star: **~2.4 R_earth at 1.02 S_earth**; P lies between the recent-Venus (9.4 d) and
  runaway-greenhouse (13.5 d) periods - the optimistic habitable zone.
- Because a star brighter than the target sits 27.5 arcsec away, the location test is decisive here; location,
  background test, fits and TRICERATOPS running.

### 42.1 TIC 178659582: the dip is on the neighbour - a nearby eclipsing binary, not a planet

- **Pixel location: -11.0 +- 0.7 E, -7.1 +- 0.6 N arcsec**, consistent across all three sectors (S9 -10.7/-2.5,
  S10 -11.8/-8.7, S36 -9.9/-7.8, amplitude SNR 13-16). That is **on the G 16.18 star 12.8 arcsec away (chi2 0.28)**;
  the target is rejected at chi2 392.
- The transit is far too long for the target: two-minute fit T14 = 4.7 h, stellar density 0.65 (+0.41/-0.43) solar,
  vs 20.6 for the 0.21 R_sun M dwarf.
- TRICERATOPS: **NEB at twice the period on TIC 178659579 (Tmag 15.67, 15.1 arcsec, R 2.2 R_sun, Teff 5,713 K):
  probability 0.995**; every planet scenario ~0.
- The background test passes (the dip is in the photons) - it is simply in the photons of another star.
- **Verdict: an eclipsing binary (likely P = 25.016 d with near-equal eclipses) on TIC 178659579, diluted into the
  target's aperture.** Not in the TESS EB catalogue we used; recorded as a by-product. This is exactly the case the
  pixel-location step exists for: a signal reproduced in every reduction and in out-of-sample data, on the wrong star.

## 43. The search is complete (11:30 UTC)

All 64 tier-1 and all 64 tier-2 shards were finished by 11:30 UTC on 2026-11-29 (tier 1 started on 2026-11-28 and was
interrupted once by a machine restart, Section 22).
- Stars processed: **166,038** of the 166,042 cool dwarfs (four had no usable data).
- **Searched: 73,546** - 20,194 with >= 6 sectors (tier 1) and 53,352 with 1-5 sectors (tier 2).
- Skipped by design: 92,492 stars (520 in tier 1, 91,972 in tier 2) whose time coverage cannot contain three
  transits anywhere in their habitable-zone period range (mostly single-sector stars). A planet in their HZ could
  show at most two transits in TESS Sectors 1-81 and needs a single/duo-transit search instead.
- Output: 194,187 detection rows (all passes), in `work/det/`.

## 44. Last rounds: tier-2 shards 49-63 (~11:20-11:45 UTC)

Round 18 (fourteen entries, shards up to 63 except 61):
- Refuted: 448744245 (17.87 d, 0.65 S_earth; ours 134 +- 205 vs 10,745), 380940155 (both 14.61 and 18.96 d),
  327710327, 73571127.
- **416521208** (8.631 d, ~1.2 R_earth, 0.93 S_earth, Tmag 13.5): ours 2,585 +- 1,049 (chi2 14/2), SPOC two-minute
  4,150 +- 886 (2 transits), QLP 2,206 +- 795 (5) - reproduced at modest significance; one out-of-sample transit
  is unusable (-86,975 +- 42,890).
- 5577525 (27.06 d, 0.61 S_earth, Tmag 15.2): ours 10,435 +- 3,584, SPOC 29,101 +- 3,309 - inconsistent depths.
- 377308089 (16.42 d, 1.13 S_earth): ours 3,087 +- 760, SPOC 3,463 +- 1,123, QLP 2,993 +- 1,006 - reproduced; warm.
- 115109173 (20.85 d, 0.77 S_earth): ours 6,525 +- 1,051, QLP 8,973 +- 2,758; one out-of-sample transit
  1,424 +- 1,959 - unresolved.
- 17566009, 27034428, 258239161, 53209911, 91398075: our photometry covered none of their transits (coverage
  < 60%); unresolved.

**Final triage** (all 128 shards): **3,159 screened signals on stars with no matching known signal, 244 passing all
automatic flags** (the final shortlist). Seven new in the last triage (34940349, 4283775, 52094269, 100411133,
61127423, 408528189, 229567103); their independent tests are the last step.

### 44.1 TIC 30438054 and TIC 246861994: fits and the two-minute validation

- **TIC 30438054**, TRICERATOPS on the SPOC two-minute light curve with TIC 30438050 and 30438057 cleared: **FPP 0.065
  +- 0.002, NFPP 0.0002 -> "likely planet"** (TP 0.860, PTP 0.078, STP 0.062), agreeing with the 30-min run (FPP
  0.053). MCMC with the TIC density prior: Rp/R* = 0.104 (+0.014/-0.011), **Rp = 1.87 (+0.25/-0.21) R_earth**, b = 0.29,
  stellar density 25 +- 11 solar (TIC 31.5). The fitted period (7.3862, +0.0027/-0.0051 d) wanders among aliases of
  the two in-sample sectors (S37, S64), but the search period 7.389278 d is the one whose predicted 2024-25 transits
  were recovered (our photometry 5.0 sigma over 6, QLP 7.7 sigma over 5), which pins it to < 0.0002 d; predictions use
  it ([results/candidates/TIC30438054/](results/candidates/TIC30438054/)).
- **TIC 246861994**, MCMC with the TIC density prior: b = 1.06 (+0.14/-0.14), Rp = 5.2 (+2.9/-2.3) R_earth - a grazing
  geometry, consistent with TRICERATOPS's 4.8 R_earth; with Gaia RUWE 3.99 it stays a candidate (binary host,
  size unconstrained, not a small planet).

## 45. Final round and close-out (~11:40 UTC)

The final seven entries: 100411133 refuted (out of sample; QLP depth 33,402 vs SPOC 7,757); 52094269 (23.62 d,
~2.7 R_earth, 0.93 S_earth) reproduced by QLP only (6,503 +- 1,378 over 3 transits; our photometry covered no
transit) - unresolved; 408528189 (10.11 d, 1.62 S_earth) reproduced (ours 1,997 +- 636, SPOC 7,490 +- 907) - warm;
34940349, 4283775, 61127423 and 229567103 unresolved (faint, or our photometry covered no transit; 4283775 QLP
negative).

Final scorecard over the 244 shortlisted signals (fixed rule, before the pixel-location, background, rotation and
TRICERATOPS overrides documented above): 97 refuted, 85 unresolved, 40 supported, 22 strong.

**Final candidate list** (details in README.md):
- Habitable-zone "likely planets" (FPP < 0.5, NFPP < 0.001): GJ 3426 (0.64 R_earth, 0.98 S_earth, 10.6 pc; FPP
  0.046, 0.014 with Gaia companion limits), LP 409-42 (1.59 R_earth, 0.78 S_earth, 35 pc), TIC 30438054 (1.87 R_earth,
  1.32 S_earth, 33 pc; recovered out of sample), TIC 52176526 (2.46 R_earth, 0.93 S_earth), TIC 219066321
  (2.01 R_earth, 0.86 S_earth), TIC 257023960 (~1.8 R_earth, 0.59 S_earth), TIC 4301086, TIC 444060135, TIC 198554292,
  TIC 154164602 (with caveats).
- Habitable-zone candidates: TIC 164522302, 468937320, L 37-12, 246861994, 154487354, 286814620, 52094269; marginal:
  LP 278-42, TIC 366659242.
- Outside the HZ: likely planets TIC 334984451 and 79490453; candidates 198207255, 260364586, 219502124; ambiguous
  417732194.
- Black holes: none new.
- **None of these is confirmed.** The single most useful next step is ground-based photometry of GJ 3426 at
  2026-12-02 13:31 or 2026-12-16 16:15 UTC (+-0.5 h) and of LP 409-42 at 2026-12-03 20:11 UTC (+-0.35 h), plus one
  high-resolution image of GJ 3426.

## 46. After the search: online follow-up options and newer TESS data (2026-11-29, ~11:50 UTC on)

The user asked for a free way to observe the candidates online, and then for a black-hole search.

**Follow-up plan** ([results/followup/](results/followup/)): `code/obsplan.py` takes every predicted transit to
2027-06-01, checks whether it is fully observable at night (Sun < -12 deg, target > 30 deg) from the free / education
networks, and estimates the detection significance per telescope.
- Networks: Las Cumbres Observatory's six sites (0.4/1/2 m), MicroObservatory 0.15 m, GORT 0.36 m and Skynet
  PROMPT 0.4 m.
- GJ 3426's 860-ppm transit needs 1-2 m telescopes and several transits (~3 sigma each).
- LP 409-42 needs 1 m (~7 sigma).
- TIC 219066321, 444060135, 4301086, 52176526 and 30438054 are within reach of 0.4 m (7-14 sigma).
- tess-point shows TESS will not revisit GJ 3426 or LP 409-42 in the published schedule (to about Sector 130).
- A draft community-TOI file for the five strongest candidates was written. It was not submitted: that needs the
  user's own ExoFOP account.

**Newer TESS data.**
- TIC 30438054: Sectors 101-102 were already used; its predicted transits were recovered there.
- TIC 198554292: Sectors 82 and 85 have products, but no predicted transit falls inside them.
- TIC 257023960: TESScut lists Sector 83, but the cutout holds no flux at all. The star sits off the active pixels
  (camera 4, CCD 3, cutout starting at column -4), so Sector 83 cannot test it. TESS returns to it in Sectors 119-121
  and 125-128 (2027).

## 47. A new black-hole search: period-free minimum companion masses for RV-variable stars (2026-11-29, ~13:30 UTC)

The Section 10 screen covered every Gaia DR3 orbital solution. This search targets the much larger population of
stars whose Gaia epoch radial velocities vary strongly but which never received an orbit.

**Sample** (`blackhole/rv_variables.py`). Gaia DR3 sources with rv_amplitude_robust > 80 km/s and rv_nb_transits >= 8.
- One unsliced query returned exactly 100,000 rows: it was capped by the service's default row limit (MAXREC).
  It was discarded and the query was rerun in 300 source_id slices. The proxy cut some long queries; the slices
  retried and none failed.
- Result: **237,010 stars**. Of these, 102,436 have no NSS solution, a highly significant variability (chi2
  p < 1e-6, renormalised gof > 4) and parallax/error > 5.
- Kept 38,952 cool (RV template Teff < 7,000 K; hotter stars' broad lines inflate RV scatter) and luminous
  (M_G < 3.5) stars.

**Method** (`blackhole/roche_min_mass.py`).
- With K >= A/2 (A = epoch-RV peak-to-peak) and a primary of radius R1 and mass M1 (Gaia FLAME), the companion
  mass needed is smallest for the shortest period at which the star still fits inside its Roche lobe (Eggleton
  1983), with sin i = 1.
- Solving K_max(M2) = A/2 gives a **strict lower limit on M2 that needs no orbital period**.
- A giant cannot be on a short orbit, so a large RV amplitude on a giant requires a heavy companion. If that
  companion is heavier than the giant yet contributes no light, it is a black-hole candidate.
- Pulsating and other intrinsically variable stars (Gaia classes CEP, RR, LPV, MIRA/SR, DSCT, GDOR, RS, YSO, ACV,
  ...) are removed, because their line profiles, not orbits, move the RVs.

**Results.**

| Stage | Stars |
|---|---:|
| Cool, luminous, significantly RV-variable stars without an NSS solution | 38,952 |
| with Gaia FLAME radius and mass | 26,866 |
| not pulsating or otherwise intrinsically variable | 23,712 |
| GSP-Phot Teff within 1,000 K of the RV template | 21,733 |
| not classed as eclipsing | 18,600 |
| **M2_min > 3 M_sun and > M1** (from rv_amplitude_robust) | 11 |

**Failure modes found, in order:**
1. **Hot stars mis-templated as cool.** Gaia's best match for RV is a cool template, but GSP-Phot says 15,000-24,000 K;
   one is SIMBAD's LS III +57 2, an OB star.
2. **Pulsators missed by Gaia's classifier.** NSVS 6053881 is listed in SIMBAD as a pulsating variable.
3. **Double-lined blends.** TYC 1590-2071-1 (DR3 4514619143398364800; A = 476 km/s, M2_min 4.6 M_sun) has a Gaia line
   width (vbroad) of **166 km/s**. That is too broad for its rotation, and is the signature of two stars' lines
   blended together.
4. **Eclipsing binaries.** V* DN Del, V* AD Lup and CRTS J081015.5+134333 are known eclipsing binaries, and their
   TESS amplitudes are 25-47%.
5. **Overlapping spectra.** Many of the large-amplitude stars have several deblended RVS transits (up to 13 of 23):
   a neighbour's spectrum fell on theirs.
6. **rv_amplitude_robust is unreliable at these values.** Requiring it to agree with the epoch scatter implied by
   radial_velocity_error (within a factor 1.6) leaves three stars. One is an eclipsing binary (CRTS J081015.5+134333);
   one has an unusable TESS light curve; the third is **ZTF J171011.84+641204.4** (DR3 1631379903604826624).
   - This third star is a K-type subgiant (R 3.5 R_sun, M 1.46 M_sun, 844 pc) with A = 347 km/s and M2_min = 2.6 M_sun.
   - Only one of its 23 RVS transits was deblended.
   - TESS (39 sectors) shows a 3.7045-d spot modulation whose amplitude varies from 7% to 26%: an RS CVn star.
   - It is not in Muller-Horn et al. (2026)'s 40,692 Gaia DR3 dormant-BH candidates (Zenodo 10.5281/zenodo.19181131),
     nor in An & Gu (2026).

**The decisive test: APOGEE.** APOGEE DR17 (high-resolution infrared spectra, per-visit precision ~0.1-0.3 km/s) has
visits for 6 of the 357 candidates with M2_min > 1.5 M_sun.

| Gaia DR3 | APOGEE visits | APOGEE RV range | Gaia rv_amplitude_robust | M2_min from Gaia | M2_min from APOGEE |
|---|---:|---:|---:|---:|---:|
| 1631379903604826624 (ZTF J171011.84+641204.4) | 4 | 71.7 km/s | 346.5 km/s | 2.60 | **0.28** |
| 4454395141998171008 | 4 | 80.0 | 175.2 | 1.63 | 0.58 |
| 3302426196715055616 | 3 | 41.3 | 141.0 | 1.95 | 0.41 |
| 1557424037101725952 | 5 | 121.9 | 155.6 | 0.50 (3.08 from scatter) | 0.37 |
| 867683247489462272 | 4 | 7.2 | 189.2 | 1.54 | 0.03 |
| 3313000131320423168 | 2 | 1.7 | 156.9 | 0.80 (2.87 from scatter) | 0.01 |

In every case Gaia's summary statistic overstates the RV swing, by 1.3x to 90x. With APOGEE's amplitudes, every minimum
companion mass is 0.01-0.6 M_sun: ordinary stars. For ZTF J171011.84+641204.4, the three 2015 APOGEE visits fitted
with the 3.7045-d period allow K up to ~113 km/s (f(M) <= 0.55 M_sun). That is consistent with an ordinary RS CVn
companion; a ~1.8 M_sun dark companion is not excluded but is not indicated either.

**Conclusion.** Gaia DR3's summary RV statistics, even after every consistency cut, do not yield a credible new black
hole. Wherever independent precise RVs exist, the large amplitudes collapse. The method itself works, and it will
become powerful with Gaia DR4's epoch radial velocities (release scheduled for 2 December 2026), which let each
candidate's RVs be examined directly. A check-in is scheduled for that day to rerun the screens on DR4.

## 48. Gaia DR4 is out: the black-hole search on DR4 (2026-12-02, from ~11:15 UTC)

Gaia DR4 was released on 2 December 2026 (66 months of data). Both the ESA archive and the ARI Heidelberg mirror
serve the `gaiadr4` schema (143 tables). On release day ESA's anonymous TAP queue was full for most of the session
(HTTP 429: "maximum number of jobs allowed per user in the queue (50)"; HTTP 503: "150 synchronous jobs queued"), and
ARI returned empty replies, 502s and finally no connection. `blackhole/dr4_tap.py` therefore retries both servers and
falls back to asynchronous jobs.

### 48.1 What Gaia itself published: `gaiadr4.bh_two_body_orbit`

Saved as `results/blackhole/dr4/gaia_dr4_bh_two_body_orbit.csv` (126 rows). These define what is already "discovered".

| confidence_level | meaning (archive documentation) | rows |
|---|---|---:|
| 1 | solid black holes: Gaia BH1-BH3 plus new DR4 ones (named Gaia BH1 ... BH26) | 26 |
| 2 | uncertain DR4 candidates | 29 |
| 3 | refuted or unreliable | 71 |

Refutation reasons for the 71: bad bootstrap 41, inconsistent with RV 16, eclipsing 5, no astrometric signal 3, too
large scan-angle signal 3, implausibly large eccentricity 1, luminous companion 1, refuted in literature 1. Solution
types: mostly astrometric `Orbital`, plus AstroSpectroSB1 and only 6 RV-only `SB1` systems. Gaia's paper (A&A, DOI
10.1051/0004-6361/202662927) reports 26 high-confidence BHs, 23 new; the paper itself returned HTTP 403 to automated
access, so its preselection cuts are not known here.

### 48.2 DR4 epoch radial velocities: access and calibration

- DR4 publishes per-transit RVs through DataLink, retrieval type `EPOCH_PARAMETERS_RVS_SINGLE`, with
  `DATA_STRUCTURE=DATAMODEL_STANDARD` (the old `INDIVIDUAL` structure is refused). On release day each request took
  ~45 s per star. `blackhole/dr4_epoch.py` fetches and caches them (`work/gaia/dr4_epoch_rv/`).
- Times are `obs_time_rv` in Gaia days (TCB days since J2010.0).
- **Orbit fitter check.** My fitter (vectorised sine periodogram, then Keplerian least squares) recovers Gaia BH4 from
  its 26 valid DR4 epochs with no prior: P = 1.8778 d, K = 317.1 km/s (Gaia: 318), e = 0.03, f(M) = 6.19 M_sun,
  M2,min = 8.0 M_sun.
- **DR4 `t_periastron` is relative to J2017.5** (2,739.375 d after J2010.0), not J2016.0 as in DR3. Calibrated on
  Gaia BH2 (SB1), BH3 and BH12 (AstroSpectroSB1): their published orbits fit their epoch RVs with chi2/N = 1.0, 0.9
  and 1.1 with this offset, and chi2/N = 85-1,500 with J2016.0 or J2010.0.
- **Astrometric and spectroscopic omega differ by 180 deg** (BH2: Orbital omega = 310.4 deg, SB1 omega = 132.3 deg),
  so the RV test below tries both signs.
- **Invalid-flagged epochs.** `rv_invalid_reason` 512 epochs carry RVs that are noisier but usable (median
  |residual|/error 2.5 vs 1.6 for valid epochs on BH4). Reason 8 appears on every epoch of a G_RVS ~ 7.5 star whose
  epochs have 0.6 km/s errors and fit a clean orbit (rms 1.4 km/s). `clean(..., lenient=True)` keeps 8 and 512
  (512 errors inflated by 1.6).

### 48.3 Screening Gaia's DR4 mass catalogue (`gaiadr4.nss_masses`, 4.35 million rows)

- 9,257 rows have m2_lower > 2 M_sun (111 of them are sources in Gaia's BH table).
- **RV-only (SB1_M1).** 2,974 of those rows; only m2_lower is given (sin i = 1). 702 have m2_lower > 3 and > m1 (7 are
  in Gaia's table, among them Gaia BH4). Many are hot or pulsating stars with absurd minimum masses (up to 2,474 M_sun).
  Priority subset: m1 < 3, Teff < 7,500 K, not LPV/Cepheid/delta Sct/Be/YSO/S-class variables: 234 stars.
- **Astrometric with a dark companion.** Rows from ORBITAL_M1, ORBITAL_SB1_M1, ORBITAL_LIA_M1 and ASTROSPECTROSB1_M1
  with m2_lower > 3 and flux ratio < 0.1 or not fitted: 835 (83 in Gaia's table). With m2_lower > m1: 168 (76 in
  Gaia's table), leaving **92 outside Gaia's list**.
- Most astrometric+RV solutions with m2 > m1 have fitted flux ratios of 0.1-1, so their companions are visible stars.
- Documentation of the `flag` column: M = primary-mass warning (giant, parallax error > 20 %, or FLAME flag), G = poor
  goodness of fit, S = low signal-to-noise, P = photometry, A = an OrbitalAlternative solution was used. Almost every
  surviving candidate carries M.

### 48.4 Testing astrometric dark-companion orbits with the DR4 RVs (`blackhole/dr4_astro_rvtest.py`)

For a dark companion the photocentre orbit is the star's orbit, so a1 = a0 / parallax and the RV semi-amplitude is
predicted, K_pred = 2 pi a1 sin i / (P sqrt(1 - e^2)). The test fits the epoch RVs with the astrometric orbit shape and
reports K_fit / K_pred. A dark companion gives ~1. "Inconsistent with RV" (Gaia's own refutation) gives << 1. A
luminous companion shrinks the photocentre orbit and gives > 1: K_fit / K_pred = 1 / (1 - beta / B), where beta is
the companion's share of the light and B its share of the mass.

**Positive controls.** Gaia BH1: K_fit/K_pred = 1.05 (chi2 146 -> 55 for 24 RVs). Gaia BH2: 0.93 (chi2 1,105 -> 30
for 22 RVs). BH6, BH7 and BH8 have no RVS epochs.

**First nine candidates (outside Gaia's list):**

| Gaia DR4 | P (d) | Star | K_pred | K_fit / K_pred | chi2: constant -> astrometric orbit (N RVs) | Verdict |
|---|---:|---|---:|---:|---|---|
| 6060956216337076480 | 3,299 | giant, 4,381 K, G 11.1 | 15.5 | 0.89 | 10,215 -> 77 (31) | orbit confirmed |
| 3059728418141006336 | 2,362 | giant, 5,062 K, G 12.6 | 11.1 | 0.92 | 392 -> 28 (34) | orbit confirmed |
| 4504345031869793152 | 2,769 | giant, 4,735 K, G 12.6 | 14.9 | 1.04 | 1,408 -> 40 (21) | orbit confirmed |
| 4517969110477246976 | 3,271 | giant, 5,118 K, G 12.0 | 10.8 | 1.09 | 2,827 -> 25 (40) | orbit confirmed |
| 5692904491447325568 | 3,965 | giant, 4,667 K, G 12.9 | 13.2 | 0.76 | 921 -> 65 (52) | orbit confirmed |
| 4867118482415325696 | 14,368 | F/G dwarf, 6,136 K, G 10.9, 241 pc | 2.7 | 0.93 | 92 -> 46 (49) | trend consistent |
| 2059430122608561152 | 3,386 | giant, 5,209 K, G 11.8 | 9.9 | 1.35 | 1,776 -> 51 (47) | orbit confirmed; companion luminous? |
| 4044526172423743488 | 62.9 | A star, 9,013 K, G 12.0 | 69.2 | 0.26 | 126 -> 122 (10) | **inconsistent with RV** |
| 4260349584719779328 | 791 | giant, 4,313 K, G 11.5 | 10.4 | 0.16 | 205 -> 34 (32) | **inconsistent with RV** |

The A star 4044526172423743488 (nss_masses: 3.43 M_sun dark companion, in the 3-5 M_sun "mass gap") looked like the
most exciting candidate until this test: its RVs show none of the predicted +-69 km/s orbit.

### 48.5 Gaia's mass table overstates long-period companion masses

The RV-confirmed orbits above looked like 3-10 M_sun dark companions in `nss_masses`. Recomputing the dark-companion
mass directly from the published orbit (f = (a0/parallax)^3 / P^2 = m2^3 / (m1 + m2)^2, with Gaia's own m1) gives
much less:

| Gaia DR4 | nss_masses m2 (16-84 %) | m2 from Gaia's orbit | m2 from DR4 RVs + astrometric i | M2 floor (m1 -> 0) |
|---|---|---:|---:|---:|
| 6060956216337076480 | >= 3.93 (to 10.2) | 2.46 | 1.97 (1.82-2.17) | 0.89 |
| 3059728418141006336 | 3.55 (3.10-4.38) | 2.01 | 1.78 | 0.30 |
| 4504345031869793152 | 3.30 (3.01-3.55) | 3.18 | **3.37 (3.11-3.66)** | 1.08 |
| 4517969110477246976 | >= 3.26 (to 11.9) | 1.51 | 1.72 | 0.44 |
| 5692904491447325568 | >= 9.58 (to 80) | 3.45 | 2.18 (1.78-2.69) | 0.61 |
| 4867118482415325696 | 4.53 (3.05-6.79) | 0.55 | 0.50 | 0.05 |
| 2059430122608561152 | 3.67 (3.03-4.47) | 1.62 | 2.56 | 0.80 |

(`blackhole/dr4_masses.py`: Monte Carlo over the RV fit error, inclination (+-5 deg where the error was not
retrieved), a0, parallax and m1.)

Across all 168 heavy dark-companion astrometric systems:
- For Gaia's own BHs, the orbit-derived m2 is 1.1-1.6x the nss_masses 16th percentile at every period, as it
  should be.
- For the 92 others with periods longer than the ~1,900-day baseline, the median ratio is **0.36**: nss_masses
  overstates their companion masses about threefold.
- Orbit-derived m2 > 3 M_sun holds for 96 % of those with P < 0.5 baseline, 62 % at 0.5-1, 33 % at 1-1.5 and 24 %
  beyond.

**Lesson: never take a DR4 nss_masses value for an orbit longer than the baseline at face value.**

### 48.6 A 4.7 M_sun mass function that is not a black hole: Gaia DR4 1972851209762785664

- **Star.** G = 8.3 yellow bright giant in Cygnus (RA 327.4952, Dec +43.9658; Teff 5,097 K, log g 1.62; GSP-Phot
  [M/H] = -3.8, evidently a failed fit). Astrometric orbit: P = 140.79 d, e = 0.08, i = 70 deg, significance 21.8.
  nss_masses: m1 5.2, dark m2 5.8 (5.4-6.4), fluxratio_upper 0. Not in Gaia's BH table, and Gaia publishes no mean
  RV for it.
- **Its RVs.** All 54 DR4 epochs carry rv_invalid_reason 8 or 2,056. The 22 with velocities agree to ~1 km/s in
  pairs taken 0.07 d apart. A fit with no prior gives **P = 140.81 d** (the astrometric period), K = 68.6 km/s,
  e = 0.04, rms 1.4 km/s: **f(M) = 4.7 M_sun**. Any companion must be >= 4.7 M_sun, and >= 5.7 M_sun at i = 70 deg.
- **Light test.** A dark companion predicts an astrometric orbit of a0 = a1 x parallax = 0.392 mas; Gaia measures
  0.295 +- 0.014 mas (K_fit/K_pred = 1.35). Equivalently, the dynamical parallax would be 0.312 mas against a
  trigonometric 0.415 +- 0.011.
- **Verdict.** The companion supplies a substantial share of the light, roughly 15-25 % in G for plausible masses.
  It is a luminous, more massive star (most plausibly an early-B main-sequence star, perhaps after mass transfer),
  **not a black hole**, even though Gaia's mass table says no flux from the companion is allowed.

**Light test of this star (`dr4_light_test.py`, below).** At Gaia's m1 = 5.2 M_sun, M2 = 12.1 M_sun (11.5-13.1)
and beta_obs = 0.18 (0.15-0.22). A single main-sequence star of 12 M_sun would supply 0.50 of the light, twin
6 M_sun stars 0.27. So the companion is clearly luminous, yet ~3x fainter than a normal star of its dynamical mass.
That, together with the failed [M/H] = -3.8 photometric fit (a composite spectrum), resembles the black-hole
impostors LB-1 and HR 6819: a bloated, stripped low-mass star orbiting a B/Be star, in which the "giant" is far
lighter than its luminosity suggests. In any case it is not a black hole.

### 48.7 All 51 orbit-derived m2 > 3 M_sun systems against the DR4 RVs, and the luminous-companion test

- **RV test** (`results/blackhole/dr4/rvtest_51_m2direct_gt3.csv`; cached orbits, J2017.5 phase).
  - **42 orbits confirmed** with 0.6 < K_fit/K_pred < 1.25: chi2 drops from 10^2-10^6 to roughly the number of
    RVs.
  - **5 inconsistent with RV**: 4053747020535962624, 3130230478098419584, 5864090033843009280, 4260349584719779328,
    and the "mass-gap" A star 4044526172423743488.
  - **4 have no usable RVs**: 6055569399626877056 (a 26,600 K B star), 5313528758879725952, 5258969033399679872, and
    1972851209762785664, which was recovered with its flagged epochs (48.6).
- **Who they are.** Almost all of the 42 are luminous red or yellow giants, M_G = -1 to -4.7, with the giant-mass
  warning (flag M). Gaia gives m1 = 2.4-6.4 M_sun, and the companions come out 1-2x heavier.
- **Luminous-companion test** (`blackhole/dr4_light_test.py`).
  - The photocentre/RV comparison gives the companion's share of the G light, beta_obs = B (1 - a0 / (a1 x
    parallax)).
  - It is compared with one main-sequence star of mass M2 and with two stars of M2/2 (an inner binary), using a
    mass-M_G table (Mamajek), the primary's M_G from G, parallax and A_G, and Monte Carlo errors.
  - Positive controls: Gaia BH1, M2 = 11.8 M_sun (7.2-18.4), beta_obs = 0.05 (84th percentile 0.19), dark at
    P = 1.00. Gaia BH2, M2 = 8.4 M_sun, beta_obs = -0.07, dark at P = 1.00.
  - With Gaia's m1, about 35 of the 42 look "dark", with beta_obs ~ 0 against 0.1-0.3 predicted for a normal
    companion.
  - Black holes are far too rare for that to be real, so this is a systematic.
- **The systematic is the giant mass** (`blackhole/dr4_lowm1.py`, `lowm1_robustness_42.csv`).
  - A luminous red giant can be a ~1 M_sun star near the RGB tip or on the AGB just as well as a 3-6 M_sun giant, and
    the isochrone mass chain cannot tell them apart.
  - Redoing every system with m1 = 0.9 M_sun, the lightest giant possible in a Hubble time:
    - every companion drops to 1.5-3.8 M_sun (the m1 -> 0 floor is 0.6-2.5);
    - a normal main-sequence companion of that mass would supply only 1-9 % of the light next to such a bright
      giant, too little to tell from beta_obs ~ 0.
  - The controls stay robust under the same test: BH1 M2(0.9) = 11.8 M_sun and BH2 8.3 M_sun, both dark at
    P = 1.00.
- **Verdict for this channel: no robust new black hole.** Every apparent dark heavy companion to a giant can be an
  ordinary star if the giant is a low-mass star, and DR4 alone cannot rule that out.
- **The best of them**, which keep M2(m1 = 0.9) above 3 M_sun at the median:
  - 3033552722779458304: G 9.5 A-type bright giant, P = 1,119 d, M2 = 3.8 M_sun (16th percentile 3.4).
  - 2165577215661667840: G 11.1 AGB long-period variable, P = 454 d, 3.6 (3.6).
  - 5865217647344332928: G 12.0, P = 2,232 d, 3.5 (3.2).
  - 5350435825181969408: G 13.1, P = 1,530 d, 3.3 (3.1).
  - Even these allow a main-sequence companion at m1 = 0.9 (predicted beta 0.02, consistent with the measurement).
  - They would need an independent giant mass (asteroseismology, or a spectroscopic gravity plus radius) to become
    candidates.
- **4504345031869793152**, the best case before this test, drops to M2 = 2.2 M_sun at m1 = 0.9.

### 48.8 Track D: ellipsoidal variables with heavy unseen companions (`gaiadr4.vari_compact_companion`)

The table gives Gomel et al.'s "modified minimum mass ratio" (mmmr): the smallest mass ratio a dark, non-eclipsing
companion can have, given the ellipsoidal amplitude. `blackhole/dr4_compact.py` fetched every row with
mmmr_one_sigma > 0.5: 4,609 stars (`results/blackhole/dr4/compact_companion_mmmr_gt05.csv`).
- mmmr_three_sigma > 1 for 366 of them (none in Gaia's BH table).
- The extreme values (mmmr 25-74) are faint (G 14.5-17), crowded bulge-direction stars: blends.
- **Bright, usable subset** (mmmr_3sigma > 0.8, G < 14, >= 10 RVS transits): 28 stars, all toward the bulge
  (RA 255-285 deg), all F-type (6,000-8,800 K, log g 3.5-4.0) with P = 0.3-1.6 d. That is the profile of W UMa
  contact binaries, the method's textbook false positive.
- **Their DR4 epoch RVs** (`blackhole/dr4_ell_rv.py`, circular fit at P_phot and 2 P_phot,
  `ellipsoidal_bright_rvfits.csv`):
  - The orbit fits are poor, with reduced chi2 15-560.
  - The few clean fits (reduced chi2 1.5-3) have small mass functions, <= 0.26 M_sun.
  - Free-period fits of the noisiest eight give K = 450-2,000 km/s at periods unrelated to the photometry, still
    with reduced chi2 19-258: overfitted noise.
  - The RVS velocities of these faint, crowded stars are dominated by catastrophic outliers.
- **No candidate from this channel.**

### 48.9 Gaia's own selection (the DR4 BH paper, supplied by the user)

The user supplied the paper ("Gaia Data Release 4: Dormant black holes discovered in binaries", Gaia Collaboration,
Mazeh, Panuzzo, Holl, El-Badry et al., A&A, accepted 14 Nov 2026). Its selection fixes exactly which parameter space
is already "searched":

- **Astrometric orbits (`Orbital`).** Astrometric mass function f_M,a = (a0 / parallax_corr)^3 P^-2 > 2 M_sun, with
  the parallax corrected by `tentative_parallax_bias`: 103 sources. Further steps:
  - drop spurious scan-angle signals (`spurious_signal.astro_scanangle_ampl35_over_error` > 5 with P < 1 yr);
  - drop bad bootstraps (56);
  - check epoch RVs (16 incompatible) and eclipses (4);
  - recompute M2 for a dark companion.
  - 25 `OrbitalPoorlyConstrained` solutions with f_M,a > 2 were not pursued.
- **RV orbits (`SB1`).** significance > 20, rv_n_good_obs_primary > 20 and G_RVS < 13.5 leave 96,380 of 356,545.
  Then M2,min > 5 M_sun, M2,min - 3 sigma > M1 + 3 sigma(M1), and M2,min > 2 M1. **Only Gaia BH4 survives.**
- **AstroSpectroSB1.** f_M,a > 2 M_sun: 14 sources.
- **Classes.** Systems with M2,min <= 2 M1 are "uncertain": the luminous star might be evolved or stripped, with a
  main-sequence companion. This is the same ambiguity found independently in 48.7.
- **Stated gaps.** The catalogue is "clearly not complete". More candidates could come from acceleration and
  spectroscopic-trend solutions, from lower mass functions, and from the epoch astrometry and RVs. Cygnus X-1 has no
  DR4 orbit at all; they recovered it by folding its epoch astrometry at the known period.
- Short-period BH binaries are rare: fewer than 1 in 10^5 solar-type stars (Green et al. 2025). BH4 is the only one
  among all DR4 SB1s.

**What this means for the search here.** Parameter space they did not cover, and which tracks A and B do:
- SB1 orbits with significance <= 20 or <= 20 good RVs;
- SB1 orbits with 3 < M2,min < 5 M_sun ("mass gap" to light BHs);
- stars with large RV variability but no NSS orbit at all, examined through their epoch RVs.

Track C (astrometric) overlaps their search. Its survivors are all in their "uncertain" regime (M2 <= 2 M1 once the
giant mass is free), consistent with 48.7.

(13:01 UTC: the check-in scheduled in section 47 fired. Its request, to rerun the black-hole screen on DR4, was
already under way from ~11:15 UTC and is covered by tracks A-D in this section. The DR3-era scripts
dark_companions.py, rv_consistency.py and sb1_consistency.py are superseded by the DR4 tools, which use epoch RVs
directly instead of summary statistics.)

### 48.10 Track A: Gaia's RV-only (SB1) orbits outside their cuts, refitted from the epochs

- **Sample.** 694 SB1 orbits with m2_lower > 3 M_sun and > m1, outside Gaia's BH table. Priority subset: m1 < 3,
  Teff < 7,500 K, not a pulsator class, giving 234. 195 had >= 8 valid epochs.
- **Refit** (`dr4_sb1_vet.py`, `results/blackhole/dr4/sb1_refits_priority.csv`). A free-period fit recovers Gaia's
  period (within 2 %) for only **47 of 195**. Most are giants, many are eclipsing (a luminous companion) or
  ellipsoidal.
- **The robust quantity is f(M)**, the companion mass for a massless primary. Five reproduced orbits have
  f(M) > 3 M_sun, and **all five fall outside Gaia's own cuts** (significance <= 20 and/or <= 20 good RVs):

| Gaia DR4 | Star | P (d) | K (km/s) | f(M) | Test | Verdict |
|---|---|---:|---:|---:|---|---|
| 6598609362108241280 | K dwarf, G 13.0, 232 pc | 15.58 | 167 | 4.7 | needs >= 0.88 mas wobble; astrometric excess noise 0.15 mas (RUWE 1.98). Environment pipeline: a G 16.8 neighbour at 0.68 arcsec (parallax 3.35 mas) shares its transits, and SEAPipe finds 2 components | **refuted**: neighbour contaminates the RVS spectrum, no astrometric signal |
| 3430457002856349952 | cool giant, 3,960 K, M_G -2.0, 5.7 kpc | 91.6 | 80 | 4.8 | radius ~61 R_sun exceeds its Roche lobe (~39-45 R_sun) for that orbit | not a detached dark-companion orbit; if real, an interacting binary |
| 2931899058859494144 | F dwarf, 7,190 K, G 13.8 | 10.7 | 178 | 4.1 | folded RVs: 8/45 epochs > 3 sigma off, sign-alternating jumps of 150-250 km/s, errors 18-90 km/s | **refuted**: incoherent (double-lined peak switching or failed RVs) |
| 5640795165065527040 | F dwarf, 6,780 K, G 14.5 | 8.1 | 200 | 4.1 | the same: 6/33 epochs > 3 sigma off | **refuted** |
| 339374984153619840 | eclipsing, G 12.1 | 63 | 123 | 12.2 | RUWE 3.5, 16 % multi-peak images, 23 km/s RV errors | **refuted**: blend |

### 48.11 Track B: stars with large RV variability (with or without an NSS orbit), from their epoch RVs

- **The table.** `gaiadr4.all_source_rvs` gives 114,711 bright RV variables (G_RVS < 12, >= 12 transits,
  sigma_RV > 30 km/s and > 6x the mean error; ESA async job; `rvvar_bright.csv`).
  - 113,154 have >= 1 deblended transit, so DR4 needs a fractional cut (< 20 % deblended).
  - Mira-like pulsators (G_RVS amplitude > 0.15 mag, templates < 3,800 K) dominated the first ranking and are
    removed.
- **Screen.** 3,886 clean stars (`rvvar_clean_screen.csv`). The Roche-limited minimum companion mass (m1 = 1) with
  K_est = sqrt(2 (sigma^2 - err^2)) exceeds 1 M_sun for 74, 3 M_sun for 16 and 5 M_sun for 8.
- **Epoch fits of the 74** (`dr4_rvvar_fit.py`, `rvvar_top74_fits.csv`; 62 with epochs, 12 with none returned by
  DataLink):
  - Most fail: reduced chi2 of 20-700 (noise or pulsation), or periods the primary's Roche lobe forbids.
  - Clean orbits (reduced chi2 < 2) have small mass functions (<= 0.3 M_sun), with three exceptions:

| Gaia DR4 | Fit | Test | Verdict |
|---|---|---|---|
| 6161594446875347328 | P = 284.6 d, K = 66, f(M) = 8.4 (13 RVs; period kept in 11/13 jackknife fits; shuffle FAP 0/100) | 6,060 K subgiant at 633 pc. The RVs alone give a1 sin i = 1.72 AU, i.e. >= 2.7 mas of wobble; Gaia measures RUWE 1.02 and excess noise 0.03 mas | **refuted** (no astrometric signal; the 27 km/s line width suggests a twin double-lined pair) |
| 5878720753964339200 | P = 79.7 d, K = 223, e = 0.86, f(M) = 12.3 (12 RVs) | one epoch at +354 km/s, the other eleven at 15-24 km/s; jackknife f(M) 0-628 | **refuted** (single outlier) |
| 2178494828017267072 | P = 2,040 d, K = 55, f(M) = 31.8 (31 RVs, smooth trend) | Gaia: a 14,400 K **Be star** (BE\|GCAS) measured with a 6,500 K template; a1 sin i ~ 10 AU means ~6 mas of wobble at 1.7 kpc, but Gaia's only astrometric orbit has a0 = 0.06 mas (at P = 140 d) | **refuted** (Be-disk RV cycles and template mismatch) |

- Also checked: 6734611563148165632.
  - Clean circular orbit: P = 14.345 d, K = 105 km/s, reduced chi2 1.3, f(M) = 1.71 M_sun. It is a Gaia SB1
    with significance 62, excluded from Gaia's list only by having 12 good RVs.
  - The star is a 10,200 K A-type subgiant at 980 pc, M_G = -0.5, about 2.5-3 M_sun, so M2 ~ 4 M_sun (< 2 M1).
  - A dark companion requires >= 0.14 mas of photocentre motion, easily seen at G = 11. Gaia measures excess noise
    0.017 mas (RUWE 1.01). The photocentre barely moves, so the companion is luminous. **Refuted.**
- 5718917459085374464 (P = 33.5 d, f(M) = 1.3) is a reddened 16,000 K B star measured with a cool template: an
  ordinary B-star binary.

### 48.12 Conclusion of the DR4 search

| Track | What it searched | Gaia's paper covered it? | Result |
|---|---|---|---|
| Gaia's list | `bh_two_body_orbit` | (is the paper) | 26 solid, 29 uncertain, 71 refuted: these are "discovered" |
| C: dark astrometric orbits | nss_masses m2 > 3, dark, outside the list: 92 | partly (f_M,a > 2 only) | nss_masses overstates long-period m2 ~3x; 42 RV-confirmed orbits, all "uncertain" once the giant mass is free; no robust BH |
| A: RV-only orbits | significance <= 20, <= 20 RVs, 3 < M2,min < 5: 234 refitted | no | 5 with f(M) > 3, all refuted (contamination, incoherent RVs, Roche overflow, blend) |
| B: RV variables, from epochs | 114,711 bright stars -> 3,886 clean -> 74 fitted | no | 3 large-f(M) fits plus 1 clean mass-gap-like orbit, all refuted by the astrometric-signal test or as artefacts |
| D: ellipsoidal compact companions | vari_compact_companion: 4,609 -> 28 bright | no | no coherent orbits |

**No robust new black hole was found in Gaia DR4 outside the 126 systems Gaia itself published.**

The most informative by-products:
1. **Gaia's `nss_masses` overstates companion masses** for astrometric orbits longer than the baseline (median 3x).
2. **A cheap, decisive test for any RV-only BH claim**: a1 sin i from the RVs alone sets a minimum photocentre
   wobble, and Gaia's own RUWE and excess noise must show it. It disposed of five apparent BHs here.
3. **Gaia DR4 1972851209762785664** (G 8.3, P = 140.8 d, f(M) = 4.7 M_sun): a luminous but underluminous massive
   companion, a probable stripped-star + B-star binary (LB-1/HR 6819-like). Worth a spectrum.
4. **Reusable tools**: DR4 epoch-RV access and calibration (J2017.5 periastron epoch; the 180 deg astrometric/
   spectroscopic omega offset; behaviour of invalid-flag classes).

What would still be worth doing (beyond DR4 alone):
- Independent masses (asteroseismology, spectroscopic gravities) for the four giants that keep M2(m1 = 0.9) > 3 M_sun
  (48.7).
- Gaia's acceleration and spectroscopic-trend solutions, which the paper names as unexplored.
- The bootstrap on epoch astrometry (paper, Appendix A) for the remaining long-period dark-companion orbits.

## 49. Continuing the black-hole hunt: Gaia's own list re-tested, and isolated black holes in microlensing (2026-12-02, from ~14:00 UTC)

The user asked to keep hunting "by any means", and to document any other major findings along the way. Gaia's
paper (48.9) names what it left out: lower mass functions, acceleration and trend solutions, and the epoch data
themselves. Four new lines of attack:

### 49.1 All 119 orbit-based entries of Gaia's BH table against their DR4 epoch RVs

`dr4_astro_rvtest.py` (J2017.5 phase, both omega signs) on every Orbital / AstroSpectroSB1 entry of
`bh_two_body_orbit`; 54 have >= 5 RVs (`results/blackhole/dr4/rvtest_gaia_bh_table.csv`).

- **All 8 solid BHs with RVs pass:** K_fit/K_pred = 0.85 (BH15), 0.88 (BH17), 0.93 (BH2), 0.94 (BH12), 0.95 (BH1),
  0.96 (BH26), 0.97 (BH3), 0.99 (BH4).
- **All 16 that Gaia refuted as "inconsistent with RV" fail** (0.00-0.13), as Gaia found. The bad-bootstrap
  refutations with RVs also fail (<= 0.5, except BHOI-067: 0.85 but reduced chi2 ~ 80, a luminous m1 = 5.8 giant).
  **No refuted candidate is resurrected.**
- **Gaia's 18 "uncertain" (confidence 2) candidates with RVs** split three ways (new information):
  - RVs do **not** support the astrometric orbit (K ratio 0.28-0.42): **BHOI-123** (6907829587034411520),
    **BHOI-072** (4060423843624457728), **BHOI-085** (5241913370370766848).
  - The companion supplies light (K ratio 1.20-2.02): **BHOI-107** (5858879379518839168), **BHOI-075**
    (4156798541685865984; beta/B = 0.26), **BHOI-111** (5876932703214903296).
  - Dark-consistent (0.74-1.09): BHOI-057, -042, -094, -109, -037, -046, -126, -041, -096, -044, -074, -043.

### 49.2 Mass floors and light tests for the dark-consistent "uncertain" candidates

`dr4_lowm1.py` on the solid BHs plus the uncertain candidates with m1 given (`gaia_bh_table_light_lowm1.csv`).

**The mass floor.** M2,floor = f(M) / sin^3 i comes from the epoch-RV semi-amplitude and the astrometric
inclination. It holds even for a massless luminous star. It exceeds 3 M_sun for:
- BHOI-096: 10.6 (G = 6.2);
- BHOI-043: 5.3;
- BHOI-057: 4.5;
- BHOI-044: 4.1;
- BHOI-094: 4.0;
- BHOI-109: 3.5;
- BHOI-041: 3.3;
- BHOI-037: 3.2;
- BHOI-126: 3.1.

These companions are heavier than any neutron star whatever the luminous star's mass. For most of them, though,
the luminous star is very bright (M_G -1 to -6). A 4-6 M_sun main-sequence companion would then add only 1-7 % of
the light, so the light test cannot decide. They stay "uncertain".

**Gaia-BHOI-126 = Gaia DR4 4050270953275933440** (RA 270.6092, Dec -29.5821, toward the bulge; G = 12.63) is the
exception:
- **Orbit:** AstroSpectroSB1, P = 183.71 d, e = 0.39, i = 75 +- 4 deg, a0 = 0.336 mas, parallax 0.339 +- 0.013 mas.
- **Primary:** K giant, M_G,0 = -0.72, (BP-RP)_0 = 1.16; Gaia m1 = 3.07 M_sun (isochrones). Gaia classified it
  "uncertain" only because M2,lower = 4.8 <= 2 M1.
- **RVs:** 28 DR4 epoch RVs give K = 57.3 km/s against K_pred = 61.6 for a dark companion (ratio 0.93; chi2
  5,261 -> 67 -> 38).
- **Mass floor:** >= 3.1 M_sun for any m1. 4.5 M_sun at m1 = 0.9 (the lightest possible giant), 6.7 at Gaia's m1.
- **Light:** the companion supplies beta <= 0.10 (84th percentile) of the G light. Independently, Gaia's own
  combined fit gives a flux ratio of 0.05 (upper 0.16). At m1 = 0.9 a single 4.5 M_sun main-sequence companion
  would supply ~0.5, and twin 2.25 M_sun stars ~0.2-0.25. So a single star is excluded, and a twin pair is
  disfavoured (P = 0.976 dark vs twin pair).
- **Other options:** white dwarfs cannot reach 3.1 M_sun even in a pair. A neutron star plus ordinary star would
  itself contain a compact object. The remaining loophole is an exotic, stripped, very low-mass (~0.3 M_sun)
  bloated primary: even then M2 ~ 3.4 and a twin pair (beta ~ 0.2) is still disfavoured.
- **Verdict: BHOI-126 holds up as a dark companion of 3.1-6.7 M_sun, i.e. a black hole.** This is stronger than
  Gaia's "uncertain" label, but the object is in Gaia's published list, so it is not a new discovery. It deserves a
  high-resolution spectrum, to exclude any trace of a second spectrum, and an independent giant mass.

### 49.3 Isolated black holes: Gaia DR4 microlensing with astrometric Einstein radii

**The table.** `gaiadr4.vari_microlensing` has 1,360 events, saved as
`results/blackhole/dr4/vari_microlensing.csv`. Its "Level 3" fit to the epoch astrometry gives the angular
Einstein radius theta_E. With the microlensing parallax pi_E, the lens mass is M = theta_E / (kappa pi_E),
kappa = 8.144 mas/M_sun, and the lens distance follows from pi_rel = theta_E pi_E.

**What the documentation says** (read through a web agent):
- Level 2 = photometric parallax fit, no blending.
- Level 3 = a linear fit to the AL epoch astrometry, with the Level-2 parameters fixed; its theta_E errors are
  "optimistic".
- The Level-2 parallax errors are zero for 763 of 1,360 rows, a listed DR4 known issue ("several errors are
  equal to 0").
- The chapter's Table 15.7 lists 36 "highly tentative" dark-lens candidates: 11 BH-range, 17 NS-range,
  8 brown-dwarf-range. It was built from G0 < 19, theta_E/sigma > 1, visual inspection, tE > 40 d and
  **pi_E/sigma_piE > 1**.
- That last cut excludes events whose pi_E is consistent with zero, i.e. the most massive lenses.
- The companion paper is "expected 2027".

**My own parallax fits** (`blackhole/dr4_ml_fit.py`):
- Point-source point-lens model with annual parallax (geocentric formalism), fitted to the Gaia G epoch photometry
  (DataLink EPOCH_PHOTOMETRY), with free or no blending, emcee posteriors.
- Positions are decoded from the source_id HEALPix level-12 index (checked on Gaia BH4 to 0.01 deg), because the
  TAP services refused coordinate queries.
- **Validation:** 6059816980526317568 gives pi_E = 0.2768 with Gaia's no-blending convention, against Gaia's
  0.2749. 5842035376687579904 gives 0.66 +- 0.11, against 0.559.

**Events whose catalogue pi_E is tiny (implying 20-600 M_sun)** are all artefacts: refitting gives ordinary
pi_E.
- 4102798575018377600: pi_E 0.4-0.66, M ~ 0.3-0.5.
- 4254983555662524288: pi_E 0.28, M ~ 0.8.
- 4120111897425615616: pi_E ~ 1.0, M ~ 0.6.
- 4123609924935863040: pi_E > 2, M < 0.5.
- 4059326835886778240: M ~ 0.5-0.9.
- 5300280227888771712: pi_E 1.35, M ~ 0.7.

Others are inconclusive because blending and pi_E are degenerate (equal chi2 at fs ~ 0.1 and fs = 1):
1824543515127797376 (M 1.7 or 3.2) and 4060931336940814848 (M 2.0 or 4.9; OGLE-2016-BLG-0428 at 22 arcsec).

#### OGLE-2015-BLG-0142 = Gaia DR4 4042386316815947648: a dark lens of ~3-4 M_sun, a candidate isolated black hole

- **Event.** RA 17:56:35.58, Dec -33:56:22.6 (l = 356.89, b = -4.57; bulge, near Baade's window).
  - Matched to OGLE EWS OGLE-2015-BLG-0142 within the 21 arcsec source_id pixel. Peak 2015-12-16 in both OGLE's and
    my fits.
  - OGLE's standard fit: tE = 239.8 +- 1.8 d, u0 = 0.108, fbl = 1.000. Baseline I = 17.83, G0 = 19.05.
  - **Gaia's dark-lens table excluded it**: their G0 < 19 cut.
  - No published analysis found (web search; CDS was unreachable all session).
- **Photometric parallax** (`blackhole/dr4_ml_joint.py`).
  - Data: OGLE I-band EWS photometry (665 points, 2010 to 2015-11-04; covers the baseline and the whole rise) plus
    Gaia G (57 points; covers the December peak, when the bulge was unobservable from the ground, and the
    2016-17 decline).
  - Fit: shared trajectory, per-dataset fluxes, errors rescaled by 1.55 (OGLE) and 2.48 (Gaia).
  - The u0 < 0 branch is worse by delta chi2 = 55.
  - Result (free blending): tE = 206 (200-215) d, u0 = 0.074, pi_E = (N -0.076, E +0.033), |pi_E| = **0.083
    (0.066-0.100; 2.3-97.7 %: 0.050-0.118)**.
  - Without blending: |pi_E| = 0.072 (0.056-0.087).
  - Gaia-only fits agree: 0.082-0.089, or 0.081 with errors inflated x2.5.
- **theta_E.** Gaia Level 3 gives 2.73 +- 0.73 mas, but computed with Gaia's own trajectory (pi_E 0.16, u0 -0.029).
  - Independently, refitting the 54 transits of DR4 epoch astrometry (per-CCD AL centroids, excess noise added in
    quadrature; `blackhole/dr4_ml_astro.py`) with each joint-fit trajectory gives **theta_E = 2.05-2.38 +- 0.9-1.0
    mas**.
  - The lensing term improves chi2 by 5.3 (a ~2.3 sigma astrometric detection). theta_E > 0 in 98 % of draws.
  - The 5-parameter astrometric fit alone has chi2 = 68 for 49 dof.
- **Mass.**
  - With Gaia's theta_E: M = 4.0 (2.8-5.6) M_sun, P(M > 3) = 0.80, P(M > 1.4) = 0.991.
  - With my astrometric theta_E (mixture of the two perpendicular-sign conventions the astrometry cannot
    distinguish, delta chi2 = 0.1): M = **3.2 (1.5-5.2) M_sun**, P(M > 3) = 0.54, P(M > 2) = 0.77, P(M > 1.4) = 0.86.
- **Lens distance.** pi_rel = theta_E pi_E ~ 0.2 mas plus a bulge source at ~0.12 mas gives D_L = 3.3 (2.4-4.8) kpc.
  The relative proper motion theta_E / tE ~ 4 mas/yr, ~60 km/s: an ordinary disk lens.
- **Dark-lens test.**
  - The OGLE blend flux is <= 5.6 % of the baseline I flux (97.7th percentile); the best fit is slightly negative.
  - A main-sequence lens heavier than ~0.65 M_sun at that distance would exceed it (M_I from Mamajek, A_I 0.3-1.2).
  - 100 % of the posterior samples with M > 1.4 M_sun would be visibly too bright as stars. **The lens is dark.**
- **Interpretation.**
  - Black hole (M > 3 M_sun): 54-80 %, depending on which theta_E is used.
  - Neutron star or mass-gap object (1.4-3 M_sun): ~20-30 %.
  - White dwarf: ~1-14 %.
- **Strength and caveats.**
  - pi_E is now well measured (20 %). theta_E is only a ~2.3-3.8 sigma astrometric detection, so the mass is
    uncertain by ~50 %.
  - The event lies near the faint end of Gaia's astrometric reach, in a crowded field.
  - Gaia's G-band photometric errors are underestimated by ~2.5x.
- **What would settle it:**
  - KMTNet/MOA data for the 2016 decline;
  - a careful joint photometric + astrometric fit;
  - HST/JWST/AO imaging years after the event, to look for lens light (a dark lens shows none) and measure the
    lens-source separation, as done for OGLE-2011-BLG-0462.

Files: `results/blackhole/dr4/microlensing/` (fits, chains, mass samples). The OGLE photometry is not
redistributed: OGLE requests contact before any publication use.

#### OGLE-2015-BLG-0142 with KMTNet 2016: a heavier lens, ~5-8 M_sun

- **The match.** The event is also **KMT-2016-BLG-1369** (identical coordinates; KMT field BLG22, A_I = 0.90).
  KMTNet's 2016 pySIS light curves from CTIO, SAAO and SSO (public, citable under the KMTNet data policy) cover
  the whole 2016 decline, which OGLE's EWS archive lacks.
  - The pySIS "Delta_flux" column correlates **positively** with magnitude (+0.66 to +0.97), i.e. it is stored
    with inverted sign, so it is flipped.
  - KMT's baseline term is left free; frames in the worst 10 % of seeing are dropped.
- **Fit.** Five datasets (OGLE 665, Gaia 57, KMTC 750, KMTS 676, KMTA 512 points; errors rescaled 1.37-2.5x;
  `blackhole/dr4_ml_ob150142.py`).
  - Best solution: u0 = +0.13, tE = 189 d (179-210), **|pi_E| = 0.047 (0.042-0.053)** with negative blending
    allowed down to -50 %.
  - With no blending for OGLE/Gaia: 0.040 (0.034-0.048).
  - The alternative u0 ~ 0 solution (|pi_E| = 0.119) is worse by delta chi2 = 30 (~13 after error rescaling).
  - The data prefer a slightly negative blend (OGLE fs = 1.07-1.35), a known crowded-field baseline systematic.
    Either way there is **no positive blend light**.
- **pi_E tension.** The KMT-constrained pi_E is ~2 sigma below the OGLE+Gaia-only value (0.083 +- 0.017), which
  lacked ground coverage of the decline. KMT's dense 2016 data dominate.
- **Mass.**

  | pi_E fit | theta_E source | M (M_sun) | P(M > 3) | P(M > 1.4) |
  |---|---|---|---:|---:|
  | blending allowed | Gaia L3 (2.73 +- 0.73 mas) | **7.0 (5.1-9.1)** | 0.98 | 0.999 |
  | blending allowed | own astrometric refit (1.95 +- 1.0 mas) | **5.0 (2.2-7.8)** | 0.77 | 0.90 |
  | no blending | Gaia L3 | 8.3 (5.8-11.2) | 0.99 | 0.999 |
  | no blending | own astrometric refit (2.29 +- 1.1 mas) | 6.8 (3.2-10.5) | 0.87 | 0.94 |

- **Lens distance.** pi_rel = theta_E pi_E ~ 0.09-0.13 mas plus a bulge source (~0.12 mas) gives D_L ~ 4.2-4.8 kpc.
  The relative proper motion is ~4.4 mas/yr (~95 km/s).
- **Dark lens.** A 5-8 M_sun main-sequence lens (M_I ~ -1.2 to -1.8) at that distance, with A_I <= 0.9, would be
  I ~ 13: ~100x the entire baseline flux. Even a 1 M_sun star (I ~ 18) would contribute ~45 % of the baseline.
  The fits allow none.
- **Conclusion (best result of the whole search).** OGLE-2015-BLG-0142 = KMT-2016-BLG-1369 = Gaia DR4
  4042386316815947648 is a **candidate isolated stellar-mass black hole of ~5-8 M_sun** at ~4.5 kpc toward the
  bulge, with P(M > 3 M_sun) = 0.77-0.99 depending on the theta_E adopted.
  - It is not in Gaia DR4's tentative dark-lens list (cut G0 < 19), and no published analysis was found.
  - The weak link remains theta_E. Its astrometric signal is 2.3-3.8 sigma, from a G ~ 19 bulge source.
  - A joint fit of Gaia's per-CCD astrometry with all the photometry, and late-time high-resolution imaging (to
    confirm the absence of lens light and to resolve the lens-source separation, as for OGLE-2011-BLG-0462), would
    test it decisively.
- Files: `results/blackhole/dr4/microlensing/OGLE-2015-BLG-0142_multisurvey_*`. KMTNet and OGLE photometry are not
  redistributed.

#### Systematic multi-survey checks of the other Gaia DR4 lensing events

**Gaia's own 11 BH-range dark lenses** (Table 15.7), refitted from the Gaia G photometry
(`ml_gaia_bh_lens_refits.csv`, `ml_piE_vs_gaia_lenses.csv`). Gaia's stored Level-2 parameters are heliocentric
after a geocentric fit, and its chi2 uses another error model. So the fair test is the chi2 penalty, in my model on
the same data, of forcing |pi_E| to Gaia's value (direction free), against leaving it free.

| Gaia candidate | Gaia M (M_sun) | Penalty for Gaia's pi_E (delta chi2, effective) | Verdict |
|---|---:|---|---|
| **Arawnisia** 1863548552693642496 | 3.4 | **41.9 (~14)**; the data want pi_E ~ 0.8 | **refuted**: M ~ 0.13 M_sun |
| Osirysia 6727552728557265536 | 3.4 | 7.6 (~5.6) | disfavoured, ~2.4 sigma |
| Tuonysia 4274948109837878528 | 3.2 | 4.8 (~4.1) | disfavoured, ~2 sigma |
| Tartarysia, Yamisia, Oyasia | 10.3, 6.5, 4.9 | 3-7 (1.4-2) | mildly disfavoured |
| Izanamisia 4511290951726598656 | 5.8 | 1.6 | **supported**: pi_E 0.112 +- 0.013, M = 5.2 (4.5-6.0) |
| Donnisia 4258874624245218304 | 3.4 | 0.0 | **supported**: M = 3.8 (3.3-4.3) without blending |
| Erebysia, Ereshkysia, Hadysia | 4.4, 4.0, 4.0 | <= 1.6 | consistent |

**All DR4 events vs OGLE EWS 2014-2020** (10,805 OGLE events parsed):
- 301 Gaia events have an OGLE counterpart within 40 arcsec with peaks within 60 d; 27 of them have a significant
  theta_E.
- Joint OGLE + Gaia fits (`dr4_ml_joint_batch.py`, `ml_joint_ogle_gaia_batch.csv`) give mostly ordinary lenses
  (M < 1).
- Dark, NS-range lenses **not** in Gaia's table:

| Gaia DR4 / OGLE | M (M_sun), median (16-84 %) | P(M > 1.4) | Note |
|---|---|---:|---|
| 4040599133555482496 / OGLE-2015-BLG-0233 | 2.3 (1.6-3.4) | 0.93 | |
| 4040709973745011712 / OGLE-2018-BLG-1359 | 1.8 (1.4-2.4) | 0.84 | fs = 1.02 |
| 4043405529565027072 / OGLE-2017-BLG-0019 | 2.0 (1.6-2.6) | 0.95 | poor OGLE fit |
| 4060931336940814848 / OGLE-2016-BLG-0428 | 2.2 (1.7-2.7) | 0.96 | G0 = 19.4 |

- Gaia's OGLE-matched candidates:
  - **Yamisia** (OGLE-2015-BLG-0448) comes out at **1.5-2.4 M_sun**, not Gaia's 6.5: NS range rather than BH.
  - **Velysia** (OGLE-2018-BLG-0417) is **2.6 (1.9-4.0) M_sun**, as Gaia found.

**KMTNet 2016-2019** (11,489 events parsed): 257 Gaia events match, 55 of them with a significant theta_E. The
promising long, high-theta_E ones:
- 4063160287489483520 (KMT-2016-BLG-0127; theta_E = 3.67 +- 0.20 mas): Gaia photometry gives pi_E ~ 0.35, so
  M ~ 1.3 M_sun.
- 4063095725661430272: ordinary lens.
- 4061090697405023616 (KMT-2016-BLG-1123) and 4050971720286842496 (KMT-2017-BLG-1236): the fits fall into the
  extreme-blending degeneracy (source fraction 2-5 %, u0 ~ 0.001, tE at the 3,000-d bound).
  - For KMT-2016-BLG-1123 the KMT errors need x15-18 rescaling, so the model does not describe those data.
  - Their apparent 2-7 M_sun rely on 95-98 % of the light coming from something other than the source, possibly a
    luminous lens. **Not credible BH candidates.**

**Microlensing conclusion.** OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 is the only event where:
- all three surveys agree;
- the lens is demonstrably dark;
- two independent theta_E estimates agree;
- the mass is in the BH range.

#### Correction and paper (2026-12-02 evening)

- **Correction to the text above.** Gaia did **not** observe the peak of OGLE-2015-BLG-0142. Its nearest epochs are
  2015-09-02 and 2015-10-24 on the rise (A ~ 2.4 and 4.2), then 2016-03-08. The peak (2015-12-13/14) fell near solar
  conjunction and was observed by no one.
- **Gaia + KMTNet only** (no OGLE photometry; `dr4_ml_multi.py`, BLEND_FLOOR = 0.5):
  - tE = 221 (198-248) d, u0 = 0.085, pi_E = 0.060 (0.048-0.074).
  - The parallax is detected at delta chi2 = 34 over a no-parallax fit; the competing local minimum is worse by
    delta chi2 = 100 before error rescaling.
  - M = 5.6 (3.8-7.8) M_sun with Gaia's theta_E, or 4.7 (2.4-7.5) with the refitted theta_E = 2.3 +- 1.1 mas;
    P(M > 3) = 0.94 / 0.76.
  - D_L = 3.5 (2.8-4.5) kpc. A main-sequence lens of that mass would be G ~ 12.5-13 against the 19.05 baseline.
- **Paper.** Written as `paper/` in two versions:
  - `paper_noOGLE.pdf` (Gaia + KMTNet; publishable under both data policies);
  - `paper_withOGLE.pdf` (all three surveys; a draft for the OGLE team, since OGLE asks to be contacted before its
    EWS photometry is used in publications).

## 50. Can ~5 h of remote telescope time confirm the black hole? A Spitzer cross-check (2026-12-02, ~18:15 UTC)

The question: would ~5 h on a worldwide remote telescope network be enough to confirm OGLE-2015-BLG-0142?
Plan: `results/followup/telescope_time_plan.md`.

**OGLE-2015-BLG-0142: no.**
- **Signal left.** From the Gaia + KMTNet chain with Gaia's θE (2.73 ± 0.73 mas), the lens is now 49 (36–63) mas
  from the source and shifts the source's centroid by 0.15 (0.11–0.19) mas. By 2030 these become 65 mas and 0.11 mas.
  μrel = 4.5 (3.3–5.8) mas/yr; the π_E direction is PA 153° (146–160°).
- **Visibility.** The field is in solar conjunction. It is above 30° in astronomical darkness for 0 h/night until
  mid-February from CTIO, SAAO and SSO, then 0.7 h on Feb 15, 1.9 h on Mar 1 and 4.3 h on Apr 1. Never from
  McDonald or Teide.
- **Archives.** MAST (CAOM TAP, 3.6′ cone) holds no HST or JWST data, only TESS. IRSA ObsCore has only NEOWISE.
  The event is not among the 170 events of Spitzer's 2015 campaign (Calchi Novati et al. 2015 list, from the OSU
  campaign page). As a 2015 event it would not have been re-alerted in 2016.
- **What settles it.** Gaia DR5 (longer epoch astrometry) is the deciding test. HST, JWST or 8–10 m AO imaging
  can only check the field for unresolved neighbours and set a lens-light limit at ~50 mas.

**Independent check of my microlensing parallaxes with Spitzer: Yamisia.** Gaia's BH-range lens Yamisia
(4048864055145726976 = OGLE-2015-BLG-0448) was in Spitzer's 2015 campaign. Poleski et al. (2016, arXiv:1512.08520)
measured its satellite parallax:

| Solution (±±) | χ² | π_E,N | π_E,E | \|π_E\| | M with Gaia θE = 1.57 ± 0.53 mas |
|---|---:|---:|---:|---:|---|
| (++) | 346.5 | −0.0174 | −0.0912 | 0.093 | 2.1 ± 0.7 M☉ |
| (+−) | 344.1 | +0.0008 | −0.0956 | 0.096 | 2.0 ± 0.7 |
| (−−) | 380.3 | −0.1321 | −0.0870 | 0.158 | 1.2 ± 0.4 |
| (−+), preferred by Δχ² = 6.7 | 337.4 | +0.1142 | −0.1088 | 0.158 | 1.2 ± 0.4 |

- **Gaia's own value is far off.** Gaia's Level-2 π_E is 0.030 (−0.0105 N, −0.0281 E), which is where its 6.5 M☉
  comes from. That is 3–5× below the Spitzer values, which carry ~1 % errors.
- **My value agrees.** My joint OGLE + Gaia fit gave π_E = 0.079 (no blending) to 0.126 (blending), i.e.
  1.5–2.4 M☉, inside the range the Spitzer solutions span.
- **Result.** An independent space-based parallax confirms that Yamisia is a 1.2–2.1 M☉ lens (a neutron star or
  massive white dwarf if dark), not a black hole. It also validates the ground + Gaia parallax method used for
  OGLE-2015-BLG-0142.
- **Score so far.** With Arawnisia refuted (§49), 2 of Gaia's 11 tentative BH-range dark lenses are now shown not
  to be black holes.

**Best use of the time instead** (details in the plan): ground-based transits of the habitable-zone candidates.
- **TIC 4301086.01:** 3.1 R⊕, 0.90 S⊕, 9,000 ppm. Transit 2026-12-18 09:59 ± 0.19 UTC, a 2.6 h block, SNR 8–27 on
  0.4–2 m telescopes.
- **LP 409-42 b:** 1.6 R⊕, 0.78 S⊕. Transit 2026-12-25 07:48 UTC, 2 m from Hawaii.
- **With a spectrograph:**
  - a composite-spectrum test of the impostor 1972851209762785664 (December–mid-January only);
  - RVs of Gaia-BHOI-126 from late February.

**Not completed: mass-gap astrometric orbits (1 < f_M,a < 2 M☉) and DR4 acceleration solutions.** Both queries
(`blackhole/dr4_massgap_query.py`, `blackhole/dr4_accel_query.py`) were retried for several hours on 2026-12-02. They
were stopped because ESA's Gaia archive refused anonymous jobs (limit of 50 queued per user) and the ARI mirror's
async jobs never finished. They can be rerun as-is once the archive frees up, or with a logged-in ESA account.

## 51. Close-out: papers, proposals, follow-up (2026-12-03)

The user asked to close the project out: papers, proposals, commits, and anything else worth finishing.

### 51.1 Papers

| Paper | Files | Notes |
|---|---|---|
| Black hole: "A dark, black-hole-mass microlens in OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 from Gaia DR4 astrometry" | `paper/paper_noOGLE.pdf`, arXiv source `paper/dist/arxiv_paper_noOGLE.tar.gz` (`paper/make_arxiv.py`) | New paragraph on why Gaia's Level-2 parallaxes must be refitted (Spitzer vs Gaia for Yamisia, §50); Gaia DR5 named as the decisive test. The arXiv builder flattens the source and removes every `\ifogle` block, so no OGLE-only text reaches the public source; the flattened file compiles to text identical to the committed PDF. |
| Planets: "Temperate planet candidates from a blind search of 166 000 M dwarfs in TESS full-frame images" | `paper_planets/hz_candidates.pdf`; figures `make_figures.py`; ephemerides `ephemerides.py`, `ephem_table.py` | Nine habitable-zone likely planets; false-alarm test below. |
| Research note: "Gaia DR4 black-hole candidates re-tested with the DR4 epoch radial velocities and microlensing photometry" | `paper_dr4/dr4_bh_note.pdf`, arXiv source in `paper_dr4/dist/` | Gaia data and the published Spitzer parallax only; no OGLE photometry. |
| Observing proposals | `proposals/proposals.pdf` | (1) four ground-based transits of three HZ candidates, 15.1 h (5.1 h minimum); (2) 1 h of VLT/ERIS (or Keck) AO imaging of the OGLE-2015-BLG-0142 field, plus a second epoch in 2030+; (3) RVs and a high-SNR spectrum of Gaia-BHOI-126 and a blue spectrum of the impostor 1972851209762785664. |

`CITATION.cff` and `.zenodo.json` (repository root) describe the work for citation and for Zenodo's GitHub
archiving. There is no LICENSE file; choosing one is the owner's decision.

### 51.2 Corrections found while writing

- **TIC 4301086.** Its first full MCMC fit (TIC density prior) is grazing: b = 1.00, Rp = 5.9 (3.6-9.8) R⊕, so a
  sub-Neptune to Neptune, not the ~3.1 R⊕ quoted earlier. The fit's ephemeris puts the 2026-12-18 transit at
  10:31 ± 0.22 h UTC, 32 min later than the search ephemeris.
- **Durations.** The posterior first-to-fourth-contact T14 is longer than the box-search durations used for the
  first observing plan: 1.44 h, not 0.88 h, for the V-shaped TIC 4301086, and 1.53-1.73 h for GJ 3426 and
  LP 409-42. Mid-transit depths without 30-min binning are larger too (TIC 4301086: 14,500 ± 1,900 ppm, against
  ~9,000 ppm in 30-min bins). All observing blocks were recomputed to cover T14 + 2σ timing + 30 min of baseline
  each side.
- **Wording.** The 3,159 screened signals are those that match no known signal; 2,051 of them are on stars with no
  known signal at all (the rest are on stars with an unrelated known signal or an FFI TCE). The planet paper says so.
- **Transit tonight.** LP 409-42 transits on 2026-12-03 at 20:14 ± 0.42 h UTC. From the Canary Islands or
  Europe the target is 47-81° up, with the Sun below -15° from 19:20 and below -18° from 19:35 UTC; from SAAO it is
  35-38° up in full darkness. Added to the telescope plan as a same-day option (1 m: SNR ~7).

### 51.3 ExoFOP's rules have changed

ExoFOP's candidate-upload guidelines (https://exofop.ipac.caltech.edu/tess/candidate_help.php, read 2026-12-03):
- new community candidates can be uploaded **only after publication in a refereed journal**, with the paper's URL
  as a required field, after a one-time "Published Candidate Upload Request";
- RNAAS no longer accepts notes that use open data and standard tools to present TESS planet candidates.

So the route is: submit `paper_planets/hz_candidates.pdf` to a journal, then upload. The upload file is ready in
ExoFOP's pipe-delimited bulk format (`paper_planets/ctoi_file.py` →
`paper_planets/build/params_planet_TEMPLATE_001.txt`, flag `newctoi`, 46 columns), with posterior period, epoch,
mid-transit depth, T14, inclination, impact parameter, Rp/R*, a/R*, radius, insolation and fitted stellar density
for all nine candidates. `TAG` and `PAPER_URL` are placeholders. Nothing was submitted.

### 51.4 False-alarm rate from inverted light curves

- **Method** (`code/inverted_shards.py`, `paper_planets/falsealarm.py`). Each sector's flux is cleaned of flares
  in its true orientation (median-filter trend; points > 3σ above it and the two following bins removed) and then
  inverted, f → 2·median(f) − f. The unchanged pipeline runs on the result: `search.py`, then `triage.py`
  (`rank.py` cuts, `vet_batch.py` metrics, automatic flags). Real dips become bumps, so every survivor is a false
  alarm from noise or systematics. This is the inverted-light-curve test of the Kepler DR25 catalogue (Thompson et
  al. 2018).
- **Sample.** Shards 00–03 first (10,514 stars; 4,596 searched in the inverted run, 4,625 in the real one), in the
  table below. **Final, with shards 04–05 (15,683 stars; 6,874 searched): 271 screened against 301 real, and 15
  automatically vetted against 18 real, so ~160 (120–214) of the 244 vetted signals are expected to be noise. The
  real excess is 3 ± 6.** The planet paper uses the final numbers.

| Stage | Real (same stars) | Inverted | Inverted, scaled to all 73,546 searched stars |
|---|---:|---:|---:|
| Screened, matching no known signal | 217 | 191 | ~3,060 (real: 3,159) |
| Pass every automatic flag | 13 | 11 | **~176 (124–247)** (real: 244) |

- **Result.** Noise and systematics produce about as many automatically vetted signals as the real data. The real
  excess in these shards is 2 ± 5, consistent with zero. The inverted survivors look like the candidates: SNR
  7.4–8.3 (the nine paper candidates have 7.3–9.1), 3–8 transits, 2,200–9,500 ppm, 1.3–3.4 R⊕.
- **What this means.** The later tests (independent reductions, the background test, the pixel location) use the
  same photons, so they remove pipeline systematics and astrophysical false positives but not a noise dip in the
  target's own pixels. TRICERATOPS assumes the dip is astrophysical. Only recovery in new data, or a transit shape
  that independently matches the star's density, tests for noise.
  - TIC 30438054 has passed such a test (transits recovered in Sectors 101–102). It is the most reliable candidate.
  - For the others, "likely planet" holds only if the signal is real, which TESS alone cannot establish at SNR ~7.5.
    Several of them may be noise.
- **Downstream fate of the 13 real survivors in these shards:** 4 refuted, 4 unresolved, 2 supported, 3 strong
  (none of the nine paper candidates is in these shards).
- **Consequence.** The planet paper now says this in its abstract and in Section 4. The ground-based transits are
  the decisive test, and a clean non-detection over the full window is a useful result too: it removes the
  candidate.

### 51.5 DR4 queries retried

`blackhole/dr4_massgap_query.py` and `blackhole/dr4_accel_query.py` were retried on 2026-12-03 (04:46–05:00 UTC).
ESA still refused anonymous jobs ("maximum number of jobs allowed per user in the queue (50)"), and the ARI mirror's
connection dropped. Both need a logged-in ESA archive account or a later retry.

### 51.6 Telescope time: decision for 2026-12-03

The user can use NextAstro time today. The black hole cannot use it: its field is behind the Sun until
mid-February, and the signal left (0.15 mas) is far below what any ground-based telescope can measure. The
habitable-zone candidates can. **Tonight: LP 409-42, 18:35–21:55 UTC, on a ≥ 1 m telescope in Europe, the
Mediterranean or the Middle East** (target 48–79° up; it crosses the meridian during the transit at most European
sites, so avoid a pier flip). The request sheet is
`results/followup/nextastro_request_2026-12-03_LP409-42.pdf`. Then TIC 4301086 on 2026-12-18 (09:14–11:47 UTC,
2.5 h). If tonight fails: LP 409-42 on 2026-12-25 from Hawaii.

### 51.7 Checking the planned NextAstro run, NextAstro's real network, and a better ephemeris for TIC 30438054

**The planned run.** The user has a NextAstro run planned for GJ 3426 on 2027-02-11 around 03:08 UTC: 5 h of
60 s i′ exposures on aro1/aro2.
- **Transit time:** correct. Posterior mid-transit 03:15 ± 0.66 h; the search ephemeris also gives 03:15.
- **Site:** NextAstro's public observatory list (`sky.nextastro.org/arbiter/observatories/public/choices`) puts
  aro1/aro2 at 35.554°N, 105.870°W (New Mexico), mrc2 at 34.459°N, 119.681°W (California) and eco1–3/lcs1/ssco1–2
  in Victoria, Australia. Apertures are not public; the fields of view (1.40° × 0.94°, 0.80° × 0.63°) suggest small
  telescopes.
- **Conditions:** from New Mexico on Feb 11, GJ 3426 is 52–77° up. The Sun is below −12° from 01:40 UTC and below
  −18° from 02:08, so the first hour of a block centred on 03:08 is twilight. The nominal transit (02:29–04:01) is
  dark.
- **Verdict:** timed and placed correctly, but ~1.8σ per transit at 0.4–0.6 m (3.5σ at 1 m), so it cannot decide
  GJ 3426 alone.
- **Correction to §51.6:** NextAstro has no European, Hawaiian or Chilean site in its public list, so it cannot
  observe LP 409-42 tonight or on Dec 25.

**Every candidate window from NextAstro's sites** (`code/nextastro_windows.py` →
`results/followup/nextastro_windows_2026-12_2027-06.csv`; whole block dark, target > 30°):
- **TIC 4301086:** New Mexico or California, 2026-12-18 and 2027-01-06 (SNR ~15 at 0.4 m).
- **TIC 30438054:** Victoria, 2027-02-18, 03-27, 05-03 and one more (SNR ~14 at 0.4 m).
- **TIC 219066321:** New Mexico or California, 2027-04-10 and 05-26 (SNR ~11).
- **GJ 3426:** New Mexico or California, 2027-02-25 only (SNR ~1.8).
- **No window:** LP 409-42, TIC 52176526, 257023960, 444060135 and 198554292.

**TIC 30438054 ephemeris refined** (`code/refine_ephemeris.py`).
- **First attempt (bug):** the first joint fit lost every in-transit point. wotan returned NaN for the masked
  transits and those points were dropped; the trend is now fitted out of transit and interpolated.
- **Per-sector timings:** unreliable at this SNR (the two 2025 sectors disagree by 2 h).
- **Joint scan:** a box scan of (P, epoch) over all four QLP sectors (S37, S64, S101, S102) shows a family of
  near-equal solutions. Weighting them by exp(Δχ²/4), to allow for red noise, gives P = 7.38927 ± 0.00022 d and 2027
  transit times to ±0.5 h, against ±1.4 h from the search ephemeris.
- **Updated:** `paper_planets/ephemerides.py`, the paper's Table 2 and text, and the ExoFOP file.

The full list of tests and the user's checklist: `CHECKLIST.md`.

## 52. KMTNet's review: the black-hole candidate does not survive (2026-12-09)

**What happened.** The user sent the version-1 paper on OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 to KMTNet
(C.-U. Lee). KMTNet replied that its public data may be used with the standard acknowledgment. They added that S. Dong
found that excluding the two *Gaia* measurements near HJD 2458395.6 changes the Einstein radius to
θE = 0.79 ± 0.65 mas, that those two points are also outliers in the *Gaia* photometry, and that the black-hole
interpretation therefore depends on them. KMTNet then provided image stamps of the event from 2015 (commissioning),
2016 and 2017.

### 52.1 The outlying Gaia scan, reproduced (`blackhole/dr4_ml_astro_outliers.py`)

- **The two transits** are HJD 2458395.607 and 2458395.681 (2018 Oct 1): the preceding and following fields of view
  of one scan, at scan angle ψ = 138.5°.
  - Both are 0.054–0.060 mag brighter than the 2017–2020 median G (scatter 0.040).
  - Both are displaced the same way along the scan; one is the largest residual (−4.0σ).
  - *Gaia* flags neither (`blended` and `multipeak` are false).
- **θE along the final trajectory** (orientation most favourable to a detection):

| Data | θE (mas) | Δχ² vs no lensing |
|---|---|---|
| All 54 transits | 2.37 ± 0.98 | 5.8 |
| Without the 2018 Oct 1 scan | 1.39 ± 1.00 | 1.9 |
| Leaving out any other single scan (27 cases) | 1.80–3.06 | |
| All transits, Student-t (ν = 4) | 2.0 ± 0.9 | |
| *Gaia* Level 3 (catalogue) | 2.73 ± 0.73 | |
| KMTNet (S. Dong) without the scan | 0.79 ± 0.65 | |

- The astrometric χ² falls from 62 to 37 for 46 dof when the scan is removed.
- **Likely cause: crowding** (not proven).
  - Gaia DR3 lists a G = 18.81 star 1.53″ away at PA 128°, and a G = 16.24 star 2.58″ away
    (`results/blackhole/dr4/microlensing/OGLE-2015-BLG-0142_gaia_dr3_neighbours_6arcsec.csv`).
  - At ψ = 138.5° the 1.53″ neighbour lies almost exactly along the scan (1.51″ AL, 0.27″ AC).
  - Other scans at similar angles do not show the offset, so this is suggestive only.
- **A second weakness in version 1.**
  - The astrometric code tries both orientations of the trajectory, and version 1 kept the one that gave θE > 0.
  - That choice favours a detection: the two orientations give ±θE with equal χ².
  - Marginalised over orientations, θE is consistent with zero even with all transits.

### 52.2 KMTNet image stamps: my own difference imaging (`blackhole/kmt_dia.py`)

- **The stamps.**
  - 5,513 stamps of field BLG22: CTIO 2,235, SAAO 1,875, SSO 1,403.
  - 300 × 300 pixels at 0.4″, all from CCD N, re-centred on the event in every frame.
  - 2015: Feb–Sep at CTIO and SAAO, Jun–Sep at SSO, covering the rise. Also 2016 and 2017; some V-band frames.
- **Pipeline.**
  - One reference per site from the 15 best-seeing low-sky 2017 frames.
  - For each frame: FFT alignment, a 15 × 15 delta-function kernel plus background (Bramich 2008) fitted over a
    121 × 121-pixel box with the source region masked, then PSF photometry of the difference image.
  - 4,801 I-band frames reduced.
- **A bug in the first run.**
  - It assumed the source is at the stamp centre and looked for it in the most variable central pixels. It is not
    at the centre: at SSO it is (+3.0, +6.0) pixels off.
  - The resulting light curves showed no event (correlation with KMTNet's pySIS −0.03).
  - Fixed by locating the source as the peak of (median 2016 Feb–May difference) − (median 2017 difference), and by
    widening the kernel-fit mask to 10 pixels.
  - The source is then found at 21σ (SSO) and 16σ (SAAO); the CTIO peak is weaker (1.8× the noise), but its
    light curve shows the event cleanly.
- **Bad frames.**
  - They are flagged by a low photometric scale (cloud) and high local noise.
  - Cuts are made per season, because the 2015 frames come from another part of the detector. Without that, the
    cut removed 80% of 2015.
  - After the cuts the robust scatter is ~1.5× the formal errors.
- **A remaining systematic.** My 2016–17 photometry drifts by ~5% of the source flux through 2017, from crowding:
  the G = 16.24 star is ~2″ from the source.

### 52.3 Parallax and mass (`blackhole/dr4_ml_ob150142_kmtdia.py`; no OGLE data)

| Fit (all with Gaia G, without the 2018 Oct 1 points) | u0 | tE (d) | πE |
|---|---|---|---|
| **KMTNet pySIS 2016 + my DIA 2015 (adopted)** | 0.085 ± 0.031 | 217 ± 20 | **0.066 (+0.010/−0.008)** |
| My DIA 2015–17, one data set per site | −0.013 | 229 | 0.123 (0.112–0.134) |
| My DIA, 2015 split off | bimodal (−0.01 / +0.08) | 239 | 0.106 (bimodal, 0.06 / 0.12) |
| Version 1 (Gaia + pySIS 2016) | 0.085 | 221 | 0.060 |

- **The parallax is reduction-dependent at the factor-2 level.** KMTNet's pipeline photometry is adopted for 2016.
  The conclusions rest on θE, not πE.
- **Mass along the adopted trajectory, without the 2018 Oct 1 scan, best orientation:**
  - θE = 1.36 (0.32–2.50) mas;
  - M = 2.5 (0.6–4.7) M☉, below 6.1 M☉ at 95%;
  - P(M > 3 M☉) = 0.41, set mainly by the flat θE prior.
- **Interpretation.** Gaia's source fraction is 1.10 (+0.16/−0.13), which excludes a main-sequence lens above
  ~0.9 M☉. A lighter ordinary star, a white dwarf, a neutron star or a black hole are all allowed.
- **The black-hole interpretation is not supported.**

### 52.4 What changed

- **Black-hole paper rewritten as version 2:** `paper/paper_v2.tex` + `body_v2.tex`, figures from
  `paper/make_figures_v2.py`, arXiv source `paper/dist/arxiv_paper_v2.tar.gz`.
  - New title: "The Gaia DR4 Einstein radius of OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 rests on one contaminated
    scan".
  - `paper/paper_noOGLE.pdf`, the link sent to KMTNet, now holds version 2. The version-1 arXiv tarball was deleted.
- **Gaia DR4 note corrected:** "one new isolated black-hole candidate ... reported separately" became the
  withdrawal. Izanamisia and Donnisia (Level-3 θE) were marked as needing the same transit-by-transit check.
- **Proposal 2** (AO imaging of the field) withdrawn.
- **Lesson for DR4 Level-3 θE:** for faint sources in crowded fields, check leave-one-scan-out stability and the
  epoch photometry before using the catalogue value. Gaia's own tentative dark-lens list uses the same Level-3 values.

## 53. GJ 3426 b: its deepest transit is an asteroid (2026-12-21)

Prompted by a question about confirming GJ 3426 b. Scripts and outputs: `asteroid_check/` (see its README).

- **The Sector 20 event at BTJD 1850.566 is an asteroid.** In the TESS-SPOC S20 target pixels a point source
  (T ~ 16.7) crosses the stamp at 27.6"/h from -5.7 h to +0.8 h. It first raises the aperture flux
  (+4,000-4,700 ppm), then raises the background estimate (SAP_BKG +813 ppm of the star in transit, 6.6 sigma
  against the same statistic elsewhere in S20), which makes the 2,228 ppm "transit". The S20 row of
  `results/candidates/TIC252947361/background_test_ffi.json` had flagged it at 2.6 sigma (bkg 711 +- 275 ppm), but
  with only two in-transit cadences it carried little weight.
- **Identified as (244436) 2002 RT7** (a 3.09 au, e 0.38, i 14 deg; r 1.92 au, Delta 0.99 au at the event). All
  154,741 Gaia DR3 orbits were propagated to the event; the 42 within 4 deg were integrated with planetary
  perturbations. Only 2002 RT7 matches: rate (-27.9, -8.8)"/h vs (-26.1, -8.9)"/h observed, a constant 7.0' offset
  (scatter 0.05') that is TESS's parallax (implies TESS 3.0e5 km from Earth's centre), DR3 and DR4 orbits agree to
  0.15', and Gaia DR4 photometry predicts T ~ 16.65 (33 e/s) vs 21-35 e/s observed. A JPL Horizons query with TESS
  as observer (@-95) would remove the parallax offset exactly; ssd.jpl.nasa.gov is not reachable from the sandbox.
- **What is left of the signal.** Masking 1850.28-1850.60: BLS (10-45 d, S20/47/60 TESS-SPOC) still peaks at
  14.1141 d but SNR 7.97 -> 6.09; inverted + sector-shifted nulls (40) have median max SNR 6.48, 90th pct 6.79;
  sector-shifted only, median 6.17. Fixed-period depth of the three remaining transits 612 +- 136 ppm (S47 from
  2-min), ~0.55 R_earth. Aliases P/2, P/3, P/4 at new epochs: 7 +- 137, -7 +- 124, 28 +- 90 ppm. Free fit
  (`ephem3.py`): P = 14.11443 +- 0.00031 d, T0 = 2584.5251 +- 0.0151, depth 600-740 ppm, duration unconstrained.
  Next windows (1 sigma 1.3 h): 2026-12-30 18:51, 2027-01-13 21:35, 01-28 00:20, 02-11 03:05 UTC.
- **Independent data.** S60 predicted transits: scattered-light ramp and data gap. MEarth-North DR11 (tel02+tel03,
  2011-2018, 6,973 visits): -0.74 +- 1.10 mmag at the ephemeris, uninformative. Gaia DR4: RUWE 1.06, no NSS or
  acceleration solution, RV -55.24 +- 0.23 km/s constant over 30 transits. TESS does not revisit through S134.
  Not in CARMENES DR1. Not a TOI/CTOI, not in the NASA Exoplanet Archive (checked 2026-12-21).
- **Status: GJ 3426.01 is a sub-threshold candidate**, no longer a "likely planet". The paper
  (`paper_planets/hz_candidates.tex`) now has eight likely planets and a new Section 6 on GJ 3426.
- **Other candidates, same checks** (56 in-sample transits of the eight table candidates and L 37-12): no other
  transit coincides with a moving source. TIC 4301086 has an asteroid crossing its aperture 8-10 h after the S46
  transit (no overlap). TIC 198554292 S22: one-cadence transient in the background pixels at the deepest
  in-transit point (about half that transit's depth). L 37-12: TESS-SPOC background 4-5 sigma high at 3 of 8
  transits (S11, S37, S64), no moving source. The background test is uninformative at 20 of 56 transits
  (scattered light or no data in transit).
- Lesson: every few-transit candidate needs a moving-object check. GJ 3426 is 26 deg from the ecliptic and S20 saw
  it ~10 days from opposition.
