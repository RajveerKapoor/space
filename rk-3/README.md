# RK-3 · A blind search for new habitable-zone planets around cool dwarfs

**Status: search running (tier 1 of 2).** This page is updated as shards finish. Every step, every rejected
signal and every tool problem is recorded in [LOG.md](LOG.md).

RK-3 searches every cool dwarf observed in TESS full-frame images during Sectors 1-81 (2018-2024) for
transiting planets at habitable-zone periods. Everything already reported anywhere (TOIs, community TOIs,
confirmed planets, every SPOC pipeline detection, TESS eclipsing binaries) is removed before a signal is called
new. A parallel screen of Gaia DR3 orbits looks for black-hole companions.

## Candidates that survive every test so far

None of these is a confirmed planet. Each is a periodic dip that is absent from every catalogue and survives all
the false-positive tests listed below; each needs ground-based or new TESS photometry, high-resolution imaging and
radial velocities.

| TIC | Period (d) | Radius (R⊕) | Starlight (S⊕) | Host | Strongest evidence | Main caveat |
|---|---:|---:|---:|---|---|---|
| [334984451](results/candidates/TIC334984451/) | 23.89885 ± 0.00015 | 2.2 ± 0.2 | 1.74 | M3 V, 68 pc, Hercules | 7 transits 2020-2024; same depth in independent two-minute data (6.8σ); dip located on the star (±2.6″) | Warmer than the optimistic HZ inner edge; no data after Sector 81 |
| [317846468](results/candidates/TIC317846468/) | 30.4948 ± 0.0004 | 1.46 ± 0.12 (undiluted) | 1.50 | M dwarf G 242-36, 54 pc | Predicted transits recovered in 2025 TESS data (S85-86, 3.9σ) | Transit too long for the TIC star (4σ); Gaia RUWE 6.2 hints at a companion |
| 232973380 | 38.4449 | ~3-3.5 (dilution-corrected) | ~0.45-0.5 | 1.1″ M-dwarf binary, 90 pc | 4 transits reproduced in QLP (6.6σ); on the binary, every other source excluded | Only 4 transits; unknown which star; no data after Sector 81 |

## Black holes

No new black-hole candidate survives in Gaia DR3. The screen of 350,554 orbits recovers Gaia BH1 and BH2; every
other system implying a dark companion above 2.5 M☉ either fails an internal consistency test (Gaia's own
radial velocities, or the astrometric wobble an orbit requires) or has already been examined in the literature.
Details: [LOG.md §10](LOG.md), [results/blackhole](results/blackhole/).

## How it works

1. **Data.** 596,700 TESS-SPOC FFI light curves of 166,042 cool dwarfs (TIC Teff ≤ 4,000 K, R ≤ 0.65 R☉),
   Sectors 1-81, from a public 30-minute-binned Parquet mirror of the MAST TESS-SPOC product.
2. **Search** (`code/search.py`). Per star: stitch all sectors, trim 0.25 d after gaps, biweight detrending
   (window 3× the longest expected transit), flare clipping, per-sector re-centring and noise weights, then a
   weighted box search from 0.8× the recent-Venus to 1.25× the early-Mars period (Kopparapu et al. 2014), with
   up to three passes. Benchmark: blind recovery of TOI-700 b, c and the habitable-zone planet TOI-700 d.
3. **Known-signal removal** (`code/known.py`, `code/matchknown.py`). ExoFOP TOI and CTOI lists, NASA Exoplanet
   Archive, all 133 SPOC two-minute TCE releases to Sector 108, TESS-SPOC FFI TCE hosts, the TESS EB catalogue
   and the Hawthorn et al. (2024) duotransits; period matches including integer harmonics of known signals.
4. **Automated vetting** (`code/vet_batch.py`, `code/triage.py`). Flat flanks, no secondary at any phase,
   odd/even, consistent halves, no data-edge dependence, no rotation alias, and survival after removing the star's
   spot modulation.
5. **Independent tests** (`code/independent.py`). (a) Predicted transits in Sectors ≥ 82, which the search never
   used; (b) the same epochs in SPOC two-minute and QLP light curves (different pixels, cadence, apertures and
   detrending). Validated on TOI-700 d: 7-9σ and 10-14σ.
6. **Pixel level** (`code/locate.py`, `code/pixfit.py`). Difference images locate the source of the dip on the
   sky against Gaia positions (validated on TOI-700 c).
7. **Transit fits** (`code/fit.py`). batman + emcee, with and without a stellar-density prior.

The intermediate products (`work/`) are not committed; all scripts run from `code/`.

This work uses data from NASA's TESS mission (MAST, STScI), the MIT QLP and TESS-SPOC high-level science
products, ExoFOP-TESS, the NASA Exoplanet Archive, ESA Gaia DR3 (via the ARI Heidelberg mirror), SIMBAD (via its
Harvard mirror), and the `nyu-planet-finders` Hugging Face mirrors of TESS-SPOC light curves and reference
catalogues. The search, analysis and write-up were carried out with Claude, an AI model by Anthropic.
