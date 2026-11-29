# RK-3 · A blind search for new habitable-zone planets around cool dwarfs

**Status: search running (tier 1 complete; tier 2, stars with 1–5 sectors, running).** This page is updated as shards finish. Every step, every rejected
signal and every tool problem is recorded in [LOG.md](LOG.md).

RK-3 searches every cool dwarf observed in TESS full-frame images during Sectors 1-81 (2018-2024) for
transiting planets at habitable-zone periods. Everything already reported anywhere (TOIs, community TOIs,
confirmed planets, every SPOC pipeline detection, TESS eclipsing binaries) is removed before a signal is called
new. A parallel screen of Gaia DR3 orbits looks for black-hole companions.

## Result so far: planet candidates, none confirmed

The search is still running (tier 1 complete, tier 2 running). These signals survive every test applied so far. **None is a
confirmed planet**: confirmation needs a transit observed from the ground at a predicted time, high-resolution
imaging and radial velocities. "Likely planet" follows Giacalone et al. (2021): TRICERATOPS false-positive
probability (FPP) < 0.5 and nearby-false-positive probability (NFPP) < 0.001; "validated" would need FPP < 0.015.

### In or at the edge of the habitable zone

| TIC | Period (d) | Radius (R⊕) | Starlight (S⊕) | Host | TRICERATOPS | Main caveat |
|---|---:|---:|---:|---|---|---|
| **[257023960](results/candidates/TIC257023960/)** | 45.2238 | 1.8 (+1.9/−0.2) | 0.59, conservative HZ | M dwarf, 78 pc, Tmag 13.2 | **FPP 0.044, NFPP ≈ 0 → likely planet** | Our own photometry is diluted by a brighter neighbour; 30-min data leave the radius uncertain |
| [4301086](results/candidates/TIC4301086/) | 19.0092 | ~3.1 | 0.90, conservative HZ | M dwarf, 78 pc, Tmag 14.3 | FPP 0.139, NFPP 0 → likely planet | Faint host; short (grazing-like) transit; sub-Neptune size |
| [449671564 = L 37-12](results/candidates/TIC449671564/) | 24.2782 | 1.2 (undiluted) – 2.0 | 1.0–2.0, at the inner edge | M dwarf, 37–57 pc, **astrometric binary** | FPP 0.064, NFPP 0.030 | Three faint neighbours not excluded; host binarity |
| 232973380 | 38.4449 | ~3–3.5 | ~0.5 | 1.1″ M-dwarf pair, 90 pc | not run | Rests largely on one event; host is a binary |
| 116021389 | 49.2272 | ~3.4 | 0.38 | very active M dwarf, Tmag 14.2 | not run | Only four transits on a faint, spotted star |
| [444060135](results/candidates/TIC444060135/) | 37.1202 | 3.2–5.2 (near-grazing) | 0.34, conservative HZ | M dwarf, 81 pc, Tmag 14.6 | FPP 0.148, NFPP 0 → likely planet | New (shard 42); gaseous, not rocky; four transits, all reproduced by our photometry |
| 159940394 | 33.9808 | ~2.1 | 0.25, conservative HZ | M dwarf, 65 pc, Tmag 14.9 | not run | Depths scatter between reductions; weak |
| **[252947361 = GJ 3426](results/candidates/TIC252947361/)** | 14.1145 | **0.64 ± 0.06** | **0.98, optimistic HZ** | dM4.5, **10.6 pc**, Tmag 10.7 | **FPP 0.046 (0.014 with Gaia companion limits), NFPP 0** | New (tier 2). Sub-Earth at Earth-like insolation; four transits, three reductions, background and location passed; needs one high-resolution image to be formally validated |
| **[306404119 = LP 409-42](results/candidates/TIC306404119/)** | 21.4846 | **1.59 (+0.19/−0.17)** | **0.78, conservative HZ** | M dwarf, **35 pc**, Tmag 12.7 | **FPP 0.122–0.167, NFPP 0 → likely planet** | New (tier 2). Rocky-sized; every transit seen in three reductions; background and location tests passed |
| [219066321](results/candidates/TIC219066321/) | 15.3448 | 2.01 (+0.21/−0.17) | 0.86, conservative HZ | M dwarf, 43 pc, Tmag 13.8 | FPP 0.105, NFPP 0 → likely planet | New (tier 2); five transits, reproduced by our photometry, SPOC two-minute and QLP |
| 30438054 | 7.3893 | ~1.5 | 1.32, optimistic HZ | late M dwarf, 33 pc, Tmag 14.0 | FPP 0.053, NFPP 0.0003 → likely planet | New (tier 2); predicted transits recovered in 2024–25 data the search never used |
| [52176526](results/candidates/TIC52176526/) | 21.8732 | **2.46 ± 0.20** | 0.93, HZ inner edge | M dwarf, 70 pc, Tmag 13.8 | **FPP 0.041, NFPP 0 → likely planet** | New (tier 2); six transits; radius well constrained; transit shape matches the star; background and location tests passed |
| 164522302 | 29.9634 | ~2.9 | 0.70, conservative HZ | M dwarf, 97 pc, Tmag 14.4 | FPP 0.075, NFPP 0.0011 → candidate (at the likely-planet limit) | Seven transits all seen by our photometry; two faint stars within 6″ not excluded |
| [198554292](results/candidates/TIC198554292/) | 75.0815 | 2.9–15, near-grazing | 0.41, conservative HZ | M dwarf, 88 pc, Tmag 13.0 | FPP 0.129, NFPP 0 → likely planet | New (tier 1, shard 58); four transits, reproduced by our photometry and QLP; size poorly constrained |
| 468937320 | 31.5265 | ~1.4 | 0.38, conservative HZ | M dwarf, Tmag 13.0 | FPP 0.165, NFPP 0.063 → candidate | One of four transits (Sector 7) is a background artefact; three remain; two faint neighbours not excluded |
| 116244652 = LP 278-42 | 26.2860 | ~0.6–0.8 | 0.21, outer edge (optimistic HZ) | M5V, **14.8 pc**, Tmag 12.5 | not run | Marginal: three reductions see ~1,100 ppm, but in two-minute data only two of five transits show it, both during large background swings |

### Outside the habitable zone

| TIC | Period (d) | Radius (R⊕) | Starlight (S⊕) | TRICERATOPS | Note |
|---|---:|---:|---:|---|---|
| [334984451](results/candidates/TIC334984451/) | 23.8988 | 2.5 ± 0.2 | 1.7–2.4 | FPP 0.047, NFPP 0 → likely planet | Best-characterised: flat-bottomed two-minute transit, three independent reductions |
| [198207255](results/candidates/TIC198207255/) | 8.98704 | 1.24 ± 0.18 | 1.6 | FPP 0.194, NFPP 0.065 → candidate | Earth-sized; 75 transits; SPOC two-minute 5.4σ; passes the background test at 7σ; a G 19 star 9.5″ away not excluded |
| 405545107 | 23.9855 | ~1.35 | 1.9 | not run | Five consistent transits; SPOC and QLP reproduce it |
| 233461728 | 28.3673 | ~2.2 | 1.7 | not run | Revealed a bias in QLP's detrended flux (Section 25 of the log) |
| 260364586 | 14.8652 | ~1.7 | 1.8 | FPP 0.070, NFPP 0.024 → candidate | Reproduced by QLP and our photometry; host is an astrometric binary (RUWE 11.6) and the dip locates 9″ off the target |
| 201232746 | 22.6685 | ~1.6 | 1.7 | not run | Seen out of sample (2025-26) in two reductions, but at a third of the search depth |
| 219502124 | 21.9411 | ~2.6 | 1.8 | FPP 0.133, NFPP 0.095 → candidate | Reproduced by our photometry and QLP at full depth; host is a bound pair 1.4″ apart, either star could host it |

Next predicted transits (UTC, ±σ): TIC 257023960 **2026-12-10 19:24 (±1.3 h)**, 2027-01-25 00:47;
TIC 4301086 2026-12-18 10:00 (±0.4 h); L 37-12 2026-12-11 02:00 (±0.5 h); TIC 334984451 2026-12-29 15:02 (±0.3 h);
TIC 198207255 2026-12-07 19:50 (±0.3 h); TIC 444060135 2027-01-02 11:01 (±0.25 h); TIC 198554292 2026-12-20 13:43 (±0.3 h); TIC 52176526 2026-12-21 09:05 (±0.7 h); **TIC 306404119 (LP 409-42) 2026-12-03 20:11 (±0.35 h)**; **TIC 252947361 (GJ 3426) 2026-12-02 13:31 (±0.5 h)**. Full lists are in each candidate folder.

Every tested signal and its verdict is in [results/scorecard.csv](results/scorecard.csv) (a fixed rule over all
independent tests) and, with the pixel-level and rotation tests that override it, in [LOG.md](LOG.md).

### Signals that looked promising and failed

| TIC | Period (d) | Would have been | Why it failed |
|---|---:|---|---|
| 317846468 (G 242-36) | 30.495 | 1.5 R⊕, 1.5 S⊕ | Out-of-sample depth (2022-2025) between zero and the prediction in different reductions; every in-sample transit falls in a large background swing — unresolved |
| 366659242 | 26.112 | 1.4 R⊕ in the conservative HZ, 30 pc | SPOC two-minute data reproduce it, but its deepest transits coincide with rises in SPOC's background estimate; transits with a quiet background give half the depth at < 3σ — marginal |
| 406812327 | 52.871 | 1.8 R⊕ at 0.95 S⊕ | Only one of three transits (Sector 21) appears in other reductions |
| 277425957 | 59.454 | 1.7 R⊕ at 1.2 S⊕ | Transits at mid-sector gaps; absent in three other reductions |
| 441810113 | 50.983 | 1.1 R⊕ in the conservative HZ | Fold carries the star's 0.354-d rotation; no dip out of sample; in-sample events driven by an edge event |
| 172519043 | 28.609 | 1.8 R⊕ at 1.05 S⊕ | Exactly 52 × the 0.5502-d rotation period; SNR 7.4 → 4.1 once rotation is removed |
| 193720192 | 27.914 | 2.4 R⊕ at 1.16 S⊕ | Strongest events locate 31″ from the target (pixel-level systematic) |
| 10588033 | 30.951 | 1.7 R⊕ at 0.73 S⊕ | Three of four events at data edges |
| 350933889 | 16.750 | — | Eccentric eclipsing binary (secondary at phase 0.497) |
| 38954627 | 7.983 | — | 11 × the 0.726-d rotation period |

TIC 38699429 (11.72 d, 2–4 R⊕ at 0.65 S⊕) was rediscovered blind: it is an existing TESS-SPOC FFI pipeline detection
(Sectors 56–69) that was never made a TOI. Every other rejection, with its evidence, is in [LOG.md](LOG.md).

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
6. **Background check** (`code/lc2min_deep.py`, `code/bkg_summary.py`). In transits where SPOC's background
   estimate stays quiet, the dip must survive in raw (not background-subtracted) flux. Validated on TOI-700 d.
7. **Pixel level** (`code/locate.py`, `code/pixfit.py`). Difference images locate the source of the dip on the
   sky against Gaia positions (validated on TOI-700 c).
8. **Transit fits and validation** (`code/fit.py`, `code/run_triceratops.py`). batman + emcee, with and without a
   stellar-density prior; TRICERATOPS false-positive probabilities.

The intermediate products (`work/`) are not committed; all scripts run from `code/`.

This work uses data from NASA's TESS mission (MAST, STScI), the MIT QLP and TESS-SPOC high-level science
products, ExoFOP-TESS, the NASA Exoplanet Archive, ESA Gaia DR3 (via the ARI Heidelberg mirror), SIMBAD (via its
Harvard mirror), and the `nyu-planet-finders` Hugging Face mirrors of TESS-SPOC light curves and reference
catalogues. The search, analysis and write-up were carried out with Claude, an AI model by Anthropic.
