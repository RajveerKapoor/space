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
