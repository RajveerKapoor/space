# RK-3 · A blind search for new habitable-zone planets around cool dwarfs

**Status: search running (tier 1 of 2: 16 of 64 shards done).** This page is updated as shards finish. Every step, every rejected
signal and every tool problem is recorded in [LOG.md](LOG.md).

RK-3 searches every cool dwarf observed in TESS full-frame images during Sectors 1-81 (2018-2024) for
transiting planets at habitable-zone periods. Everything already reported anywhere (TOIs, community TOIs,
confirmed planets, every SPOC pipeline detection, TESS eclipsing binaries) is removed before a signal is called
new. A parallel screen of Gaia DR3 orbits looks for black-hole companions.

## Result so far: one likely planet, not habitable

**TIC 334984451.01** is the only signal that survives every test applied so far (search tier 1, shards 00-15).
It is a new planet candidate with statistical support, **not** a confirmed planet and **not** a habitable world.

| Property | Value |
|---|---|
| Host | M3 V dwarf (LAMOST), 68 pc, Hercules; Gaia DR3 1364812135607228672; Tmag 12.51 |
| Period | 23.89885 ± 0.00015 d (7 transits 2020-2024; an 8th, in a flagged stretch of Sector 51, is consistent) |
| Radius | 2.5 ± 0.2 R⊕ from the two-minute data (2.2 ± 0.2 R⊕ from 30-min data) |
| Starlight | ~1.7-2.4 × Earth's (TIC vs Gaia stellar parameters): hotter than the optimistic habitable-zone inner edge |
| Likely nature | warm sub-Neptune with a volatile envelope |
| Statistical validation | TRICERATOPS FPP 0.047 ± 0.002, NFPP 0 → "likely planet" (validation needs FPP < 0.015) |

Evidence: the dip is present in three independent reductions (TESS-SPOC FFI, SPOC two-minute, our own photometry
from raw images: 2,194 ± 261 ppm, 8.4σ, depths mutually consistent); it is located on the star to within
~2.5″ and every neighbour is excluded; the two-minute transit is flat-bottomed (0.2% of fits grazing); no
odd/even difference, secondary eclipse, rotation alias or data-edge dependence; Gaia shows no companion
(RUWE 1.16); it is in no catalogue, ExoFOP record, SIMBAD reference or web page. TESS has not re-observed the
star since Sector 80, so there is no out-of-sample transit yet. Next predicted transits (±0.3 h):
**2026-12-05 17:28, 2026-12-29 15:02, 2027-01-22 12:37 UTC**
([full list](results/candidates/TIC334984451/predicted_transits_2026_2028.csv)). Confirmation needs a transit
from the ground, AO/speckle imaging and radial velocities (~3 m/s expected).
[Evidence package](results/candidates/TIC334984451/)

### Signals that looked promising and failed

| TIC | Period (d) | Would have been | Why it failed |
|---|---:|---|---|
| 317846468 (G 242-36) | 30.495 | 1.5 R⊕, 1.5 S⊕ | Real dips in 2019-2024, but none at three predicted times in 2022-2025 in our photometry (130 ± 93 ppm vs ~1,000) |
| 232973380 | 38.445 | ~3 R⊕ in the HZ of an M-dwarf pair | Rests on one event plus a segment-edge event; no out-of-sample data (weak, unresolved) |
| 441810113 | 50.983 | 1.1 R⊕ in the conservative HZ | Fold carries the star's 0.354-d rotation; no dip out of sample; in-sample events driven by an edge event |
| 172519043 | 28.609 | 1.8 R⊕ at 1.05 S⊕ | Exactly 52 × the 0.5502-d rotation period; SNR 7.4 → 4.1 once rotation is removed |
| 193720192 | 27.914 | 2.4 R⊕ at 1.16 S⊕ | Strongest events locate 31″ from the target (pixel-level systematic) |
| 10588033 | 30.951 | 1.7 R⊕ at 0.73 S⊕ | Three of four events at data edges |
| 350933889 | 16.750 | — | Eccentric eclipsing binary (secondary at phase 0.497) |
| 38954627 | 7.983 | — | 11 × the 0.726-d rotation period |

Every other rejection, with its evidence, is in [LOG.md](LOG.md).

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
