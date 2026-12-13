# RK-3 · A blind search for new habitable-zone planets around cool dwarfs

**Status: search complete (2026-11-29); papers, proposals and follow-up plan written (2026-12-03).** Every step,
every rejected signal and every problem with the tools is recorded in [LOG.md](LOG.md).

RK-3 searched the TESS full-frame-image light curves of 166,042 cool dwarfs (Sectors 1–81, 2018–2024) for transiting
planets at habitable-zone periods. It removed everything already reported anywhere first: TOIs, community TOIs,
confirmed planets, every SPOC pipeline detection and the TESS eclipsing binaries. Every surviving signal was tested
in independent data. A parallel screen of Gaia DR3 orbits looked for black-hole companions.

## The result in one paragraph

**No planet is confirmed. Confirmation needs a ground-based transit at a predicted time, high-resolution imaging and
radial velocities.** The search did produce a short list of new, previously unreported planet candidates in or at the
edge of the habitable zones of nearby M dwarfs. Each candidate survived all of these tests:
- consistency between transits and odd/even transits;
- no secondary eclipse at any phase, and no data-edge dependence;
- survival after removing the star's rotation;
- reproduction in independent reductions of the same photons (SPOC two-minute, QLP and our own photometry);
- a check that the dip is not made by background subtraction;
- pixel-level localisation of the dip on the target against Gaia;
- statistical validation with TRICERATOPS.

The strongest is **GJ 3426 (TIC 252947361)**: a **0.64 R⊕ planet candidate at Earth-like insolation (0.98 S⊕)
around an M4.5 dwarf only 10.6 pc away**. Its false-positive probability is 0.046, or 0.014 with Gaia-based companion
limits, which is at the formal validation threshold. The second is **LP 409-42 (TIC 306404119)**: a **1.6 R⊕
"likely planet" inside the conservative habitable zone (0.78 S⊕) of an M dwarf 35 pc away**. No new black-hole
candidate survives in Gaia DR3 or DR4. A candidate isolated black hole proposed on 2026-12-03 (OGLE-2015-BLG-0142)
was **withdrawn on 2026-12-09**: its Gaia Einstein radius rests on one contaminated Gaia scan (below; LOG.md §52).

## Papers, proposals and follow-up

| What | File | Status |
|---|---|---|
| OGLE-2015-BLG-0142 paper, **version 2 (correction, 2026-12-09)**: "The Gaia DR4 Einstein radius of OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 rests on one contaminated scan" (Gaia + KMTNet, including KMTNet's 2015 commissioning images) | [paper/paper_v2.pdf](paper/paper_v2.pdf); arXiv source [paper/dist/](paper/dist/) | replaces version 1, which claimed a ~5 M☉ black hole |
| Planet paper: "Temperate planet candidates from a blind search of 166 000 M dwarfs in TESS full-frame images" | [paper_planets/hz_candidates.pdf](paper_planets/hz_candidates.pdf) | ready to submit to a journal |
| Research note: Gaia DR4 black-hole candidates re-tested with epoch RVs, photometry and astrometry | [paper_dr4/dr4_bh_note.pdf](paper_dr4/dr4_bh_note.pdf); arXiv source [paper_dr4/dist/](paper_dr4/dist/) | ready to post |
| Observing proposals: HZ transits; AO imaging of the dark lens; spectra of Gaia-BHOI-126 and an LB-1-like impostor | [proposals/proposals.pdf](proposals/proposals.pdf) | drafts |
| **Roadmap: from candidate to confirmed discovery** (TIC 30438054, GJ 3426) | [ROADMAP.md](ROADMAP.md) | start here |
| Everything worth testing, in detail (incl. the Feb 11 NextAstro check) | [CHECKLIST.md](CHECKLIST.md) | reference |
| Telescope-time plan | [results/followup/telescope_time_plan.md](results/followup/telescope_time_plan.md); NextAstro windows: [nextastro_windows_2026-12_2027-06.csv](results/followup/nextastro_windows_2026-12_2027-06.csv) | Dec 18 TIC 4301086 (New Mexico); Feb 18 TIC 30438054 (Victoria) |
| ExoFOP community-candidate upload file (nine candidates) | [paper_planets/build/params_planet_TEMPLATE_001.txt](paper_planets/build/params_planet_TEMPLATE_001.txt) | not submitted: ExoFOP now accepts new candidates only after refereed publication |

## Habitable-zone candidates

**Reliability caveat (2026-12-03, LOG.md §51.4).** Running the same pipeline on inverted light curves shows that
at SNR ≈ 7.5 noise produces about as many automatically vetted signals as the real data (~160 of the 244 expected
to be noise). The later tests remove systematics and astrophysical false positives but not a noise dip in the
target's own pixels, and TRICERATOPS assumes the dip is real. So several candidates below may be noise; only
TIC 30438054 has passed a test that noise would fail (transits recovered in later data). Ground-based transits
settle it either way.

"Likely planet" follows Giacalone et al. (2021): TRICERATOPS false-positive probability (FPP) < 0.5 and
nearby-false-positive probability (NFPP) < 0.001. "Validated" would need FPP < 0.015 with high-resolution imaging.
S is the insolation in Earth units. "Conservative HZ" lies between the runaway- and maximum-greenhouse limits;
"optimistic HZ" extends from recent Venus to early Mars (Kopparapu et al. 2014).

### Likely planets

| # | Candidate | P (d) | Radius (R⊕) | S (S⊕) | Host | FPP / NFPP | Notes |
|---|---|---:|---:|---:|---|---|---|
| 1 | **[GJ 3426 = TIC 252947361](results/candidates/TIC252947361/)** | 14.1145 | **0.64 ± 0.06** | **0.98**, optimistic HZ | dM4.5, **10.6 pc**, Tmag 10.7 | **0.046 (0.014 with Gaia limits) / 0** | Four transits in two sectors, seen in three reductions; background test 7.4σ in raw flux; dip on the target. Needs one adaptive-optics or speckle image to be formally validated. |
| 2 | **[LP 409-42 = TIC 306404119](results/candidates/TIC306404119/)** | 21.4846 | **1.59 (+0.19/−0.17)** | **0.78**, conservative HZ | M dwarf, **35 pc**, Tmag 12.7 | 0.167 (0.122) / 0 | Rocky-sized. Every transit seen in three reductions; background and location passed; transit shape matches the star. |
| 3 | [TIC 30438054](results/candidates/TIC30438054/) | 7.3893 | 1.87 (+0.25/−0.21) | 1.32, optimistic HZ | late M dwarf, 33 pc, Tmag 14.0 | 0.053–0.065 / 0.0002 | Predicted transits recovered in 2024–25 data the search never used: own photometry 5.0σ, QLP 7.7σ. |
| 4 | [TIC 52176526](results/candidates/TIC52176526/) | 21.8732 | 2.46 ± 0.20 | 0.93, conservative-HZ inner edge | M dwarf, 70 pc, Tmag 13.8 | 0.041 / 0 | Six transits; radius well constrained; transit shape matches the star's density. |
| 5 | [TIC 219066321](results/candidates/TIC219066321/) | 15.3448 | 2.01 (+0.21/−0.17) | 0.86, conservative HZ | M dwarf, 43 pc, Tmag 13.8 | 0.105 / 0 | Five transits in three reductions; dip on the target. |
| 6 | [TIC 257023960](results/candidates/TIC257023960/) | 45.2238 | 1.8 (+1.9/−0.2) | 0.59, conservative HZ | M dwarf, 78 pc, Tmag 13.2 | 0.033–0.044 / 0 | Radius uncertain with 30-min data; background test not possible. |
| 7 | [TIC 4301086](results/candidates/TIC4301086/) | 19.0094 | 3.6–9.8 (grazing) | 0.90, conservative HZ | M dwarf, 78 pc, Tmag 14.3 | 0.139 / 0 | Grazing sub-Neptune to Neptune (first full fit, 2026-12-03); background test 8.3σ. |
| 8 | [TIC 444060135](results/candidates/TIC444060135/) | 37.1202 | 3.5–8.7 (near-grazing) | 0.34, conservative HZ | M dwarf, 81 pc, Tmag 14.6 | 0.148 / 0 | Gaseous. |
| 9 | [TIC 198554292](results/candidates/TIC198554292/) | 75.0815 | 3.6–15 (near-grazing) | 0.41, conservative HZ | M dwarf, 88 pc, Tmag 13.0 | 0.129 / 0 | Size poorly constrained. |
| 10 | TIC 154164602 | 51.2680 | ~2.8 | 0.21, outer edge | M dwarf, 90 pc, Tmag 15.0 | 0.034 / 0 | Three transits; odd/even 2.6σ; inconsistent per-sector locations. |

### Candidates (not "likely planet", or with a decisive caveat)

| Candidate | P (d) | Radius (R⊕) | S (S⊕) | Status / caveat |
|---|---:|---:|---:|---|
| TIC 164522302 | 29.9634 | ~2.9 | 0.70 | FPP 0.075, NFPP 0.0011 (just above the limit): two faint stars within 6″ |
| TIC 468937320 | 31.5265 | ~1.4 | 0.38 | FPP 0.165, NFPP 0.063: one of four transits is a background artefact |
| [L 37-12 = TIC 449671564](results/candidates/TIC449671564/) | 24.2782 | 1.2–2.0 | 1.0–2.0 | FPP 0.064, NFPP 0.030: astrometric-binary host |
| TIC 246861994 | 15.3718 | 2.9–8 (grazing) | 0.84 | FPP 0.175, NFPP 0, but Gaia RUWE 4.0 (binary host) and a grazing, large-body fit |
| TIC 154487354 | 43.3281 | grazing, ~16 in the TRICERATOPS fit | 0.27 | FPP 0.32, NFPP 0, but the best "planet" is the size of a brown dwarf |
| TIC 286814620 | 15.2411 | ~2.5 | 0.95 | location inconclusive; validation incomplete |
| TIC 52094269 | 23.6243 | ~2.7 | 0.93 | QLP 4.7σ over three transits; own photometry missing |
| LP 278-42 = TIC 116244652 | 26.2860 | ~0.6–0.8 | 0.21 | 14.8 pc; marginal (transits coincide with background swings) |
| TIC 366659242 | 26.1119 | ~1.4 | 0.39 | 30 pc; marginal (background over-subtraction suspected) |

## Outside the habitable zone

| Candidate | P (d) | Radius (R⊕) | S (S⊕) | Status |
|---|---:|---:|---:|---|
| [TIC 334984451](results/candidates/TIC334984451/) | 23.8988 | 2.5 ± 0.2 | 1.7–2.4 | likely planet (FPP 0.047) |
| TIC 79490453 | 8.3745 | ~1.9 | 2.4 | likely planet (FPP 0.064); transits recovered in 2025 data |
| [TIC 198207255](results/candidates/TIC198207255/) | 8.98704 | 1.24 ± 0.18 | 1.6 | candidate (FPP 0.194, NFPP 0.065); background test 7σ |
| TIC 260364586 | 14.8652 | ~1.7 | 1.8 | candidate (FPP 0.070, NFPP 0.024) |
| TIC 219502124 | 21.9411 | ~2.6 | 1.8 | candidate on a 1.4″ bound pair (FPP 0.133, NFPP 0.095) |
| TIC 417732194 | 5.3073 | ~2.0 | 4.7 | ambiguous (FPP 0.48: planet or eclipsing binary at 10.6 d); recovered in 2025 data |

Other warm signals reproduced in at least one independent reduction but not followed further: TIC 405545107,
233461728, 201232746, 293463059, 113917619, 377308089, 14364519, 444062121 and 408528189. See the log.

## Follow-up: next predicted transits (UTC)

| Candidate | Next transits (±1σ) |
|---|---|
| GJ 3426 (TIC 252947361) | 2026-12-16 16:15, 2026-12-30 19:00, 2027-01-13 21:45 (±0.65 h) |
| LP 409-42 (TIC 306404119) | **2026-12-03 20:14**, 2026-12-25 07:52, 2027-01-15 19:30 (±0.42 h) |
| TIC 30438054 | 2026-12-06 19:30, 2026-12-14 04:50 (±0.5 h; four-sector ephemeris, LOG.md §51.7) |
| TIC 52176526 | 2026-12-21 09:05, 2027-01-12 06:03 (±0.56 h) |
| TIC 219066321 | 2026-12-08 13:10, 2026-12-23 21:26 (±0.32 h) |
| TIC 257023960 | 2026-12-10 19:13, 2027-01-25 00:35 (±1.2 h) |
| TIC 4301086 | **2026-12-18 10:31**, 2027-01-06 10:45 (±0.22 h) |
| TIC 198554292 | 2026-12-20 13:43, 2027-03-05 15:40 (±0.35 h) |
| TIC 444060135 | 2027-01-02 11:01, 2027-02-08 13:54 (±0.23 h) |
| L 37-12 | 2026-12-11 02:00 (±0.5 h) |
| TIC 334984451 | 2026-12-05 17:28, 2026-12-29 15:02 (±0.3 h) |
| TIC 198207255 | 2026-12-07 19:50, 2026-12-16 19:31 (±0.3 h) |

The first nine rows are from each fit's full posterior (`paper_planets/ephemerides.py`, 2026-12-03); the last three
are search ephemerides. Lists to the end of 2028 are in each candidate folder (`predicted_transits_2026_2028.csv`;
these use the search ephemerides, which for TIC 4301086 are 32 min early).

## What the search covered, and what it rejected

- **Stars**
  - 166,038 of 166,042 cool dwarfs (TIC Teff ≤ 4,000 K, R ≤ 0.65 R☉) processed.
  - **73,546 searched:** 20,194 with ≥ 6 sectors (tier 1) and 53,352 with 1–5 sectors (tier 2).
  - 92,492 stars, mostly single-sector, have too little time coverage to hold three transits anywhere in their
    habitable-zone period range. They were not searched; a single/duo-transit search would be needed.
- **Signals**
  - 194,187 detections in total.
  - **3,159 screened signals** on stars with no matching known signal; **244 passed all automatic vetting flags**.
  - All 244 went through the independent tests in [results/scorecard.csv](results/scorecard.csv): 97 refuted,
    85 unresolved, 40 supported and 22 strong under the scorecard's fixed rule.
  - Pixel-location, background, rotation and TRICERATOPS checks then overrode the scorecard for many of them; see the
    log.
- **Typical failure modes**
  - transits absent at predicted times in 2022–2025 data;
  - dips at data edges or gaps;
  - rotation aliases;
  - eclipsing binaries, among them TIC 438641803, 102900236 and 154487354;
  - dips made by SPOC background over-subtraction;
  - **dips located on a neighbouring star.** TIC 178659582 is the clearest case. Its 1.1% transit was reproduced in
    every reduction and recovered at 25σ in 2025 data, but it locates on a star 12.8″ away, at χ² 0.3 against 392
    for the target. It is an eclipsing binary on that neighbour.
- **Rediscoveries and missed catalogue matches**
  - Several signals turned out to be catalogued already in ways the period matching could not catch:
    - TIC 38699429, an FFI TCE never made a TOI;
    - TIC 438641803, a TCE at a 1.2% different period;
    - TIC 53952541, a CTOI with no period;
    - TIC 148654862, TCEs at other periods.
  - They are reported as known, not new.

### Signals that looked promising and failed

| TIC | Period (d) | Would have been | Why it failed |
|---|---:|---|---|
| 178659582 | 12.508 | 2.4 R⊕ at 1.0 S⊕, 30 pc | Dip located on a neighbouring star (eclipsing binary) |
| 317846468 (G 242-36) | 30.495 | 1.5 R⊕, 1.5 S⊕ | Out-of-sample depths inconsistent; transits in background swings |
| 237289147 | 129.736 | 2.3 R⊕ at 0.34 S⊕ | In-sample dips reproduce, but the 2025 transit is absent in four products |
| 160299144 | 13.984 | 1.8 R⊕ at 0.35 S⊕ | Absent in 12 out-of-sample transits |
| 406812327 | 52.871 | 1.8 R⊕ at 0.95 S⊕ | Only one of three transits appears in other reductions |
| 441810113 | 50.983 | 1.1 R⊕ in the conservative HZ | Rotation in the fold; no dip out of sample |
| 172519043 | 28.609 | 1.8 R⊕ at 1.05 S⊕ | 52 × the rotation period |
| 193720192 | 27.914 | 2.4 R⊕ at 1.16 S⊕ | Strongest events locate 31″ from the target |
| 350933889 | 16.750 | — | Eccentric eclipsing binary |

## Black holes

No new black-hole candidate survives in Gaia DR3. The screen covered 350,554 orbits and recovers Gaia BH1 and BH2.
Every other system implying a dark companion above 2.5 M☉ either fails an internal consistency test (Gaia's own
radial velocities, or the astrometric wobble the orbit requires) or has already been examined in the literature.
Details: [LOG.md §10](LOG.md), [results/blackhole](results/blackhole/).

A second search (LOG.md §47) looked at the 237,010 stars whose Gaia DR3 radial velocities vary by more than
80 km/s but which have no orbit. It used a period-free minimum companion mass from the Roche-lobe limit, plus cuts
for pulsators, hot stars, blended double-lined spectra, eclipsing binaries and overlapping spectra.
- Its best candidates collapse under APOGEE's precise infrared velocities, where they exist: Gaia's summary
  amplitudes are 1.3–90× too large, and the real minimum companion masses are 0.01–0.6 M☉.
- No new black hole is claimed.

**Gaia DR4 (released 2 December 2026; LOG.md §48).** Gaia's own paper lists 26 solid black holes, 29 uncertain and
71 refuted. The search here aimed at what that paper did not cover. It used DR4's new per-transit radial velocities
to refit or test every orbit independently. The fitter recovers Gaia BH4, and BH1 and BH2 pass the consistency
tests.

| Track | Searched | Result |
|---|---|---|
| Dark-companion astrometric orbits outside Gaia's list | 92 → 51 → 42 RV-confirmed | All are giants whose "black-hole" masses depend on the giant's mass; with a 0.9 M☉ giant every companion is 1.5–3.8 M☉ and could be an ordinary star |
| RV-only orbits below Gaia's cuts | 234 refitted | 5 with mass function > 3 M☉; all refuted |
| Stars with large RV swings, from their epoch RVs | 114,711 → 3,886 → 74 | 4 apparent heavy companions; all refuted, three by the missing astrometric wobble their RVs demand |
| Ellipsoidal "compact companion" variables | 4,609 → 28 | No coherent orbits |

- **No robust new black hole is found in DR4** beyond Gaia's own list.
- **By-products:**
  - Gaia's `nss_masses` overstates companion masses about threefold for astrometric orbits longer than the
    ~1,900-day baseline.
  - The RVs alone set a minimum astrometric wobble, which disposes of RV-only black-hole claims cheaply.
  - Gaia DR4 1972851209762785664 (G 8.3, P = 140.8 d, f(M) = 4.7 M☉) has a luminous yet underluminous massive
    companion: a probable stripped-star + B-star binary of the LB-1/HR 6819 kind.
- **Code and results:** `blackhole/dr4_*.py`, [results/blackhole/dr4](results/blackhole/dr4/). Written up as a
  research note: [paper_dr4/dr4_bh_note.pdf](paper_dr4/dr4_bh_note.pdf).

**Continued hunt (LOG.md §49–52): an isolated black-hole candidate, proposed and then withdrawn.**

**OGLE-2015-BLG-0142 = KMT-2016-BLG-1369 = Gaia DR4 4042386316815947648**, a microlensing event toward the bulge
(RA 17:56:35.58, Dec −33:56:22.6) that peaked on 2015 December 14 with t_E ≈ 220 d.
- **Version 1 (2026-12-03)** combined Gaia DR4's catalogue Einstein radius (θE = 2.73 ± 0.73 mas) and my refit
  (2.3 ± 1.1) with a microlens parallax to propose a dark ~5 M☉ lens: a candidate isolated black hole.
- **KMTNet's review (2026-12-09).** S. Dong (via C.-U. Lee and A. Gould) showed that the astrometric signal comes
  from the two Gaia transits of 2018 October 1, which are also photometric outliers. I confirm it:
  - those two transits, one scan, are 0.06 mag too bright and up to 4σ off along the scan;
  - with them θE = 2.37 ± 0.98 mas (Δχ² = 5.8), without them 1.39 ± 1.00 (Δχ² = 1.9);
  - removing any other scan leaves 1.8–3.1.
  A star of nearly equal brightness 1.53″ away lies almost exactly along that scan's direction.
- **KMTNet image stamps** of 2015 (commissioning, the rise), 2016 and 2017, provided by KMTNet, reduced here with
  my own difference imaging (`blackhole/kmt_dia.py`, 4,801 I-band frames). With KMTNet's 2016 pipeline photometry and
  Gaia: t_E = 217 ± 20 d, π_E = 0.066 (+0.010/−0.008). My own 2016–17 photometry prefers π_E ≈ 0.12, so the
  parallax is reduction-dependent by up to 2×; the conclusion does not depend on it.
- **Status: no black hole.** Without the contaminated scan the lens mass is 2.5 (0.6–4.7) M☉, below 6.1 M☉ at 95%,
  with no significant astrometric signal. Anything from an ordinary low-mass star to a few-M☉ black hole is
  allowed. Written up as version 2: [paper/paper_v2.pdf](paper/paper_v2.pdf). Gaia DR5 can still settle it.
- **Lesson.** DR4 Level-3 Einstein radii of faint sources in crowded fields should be checked transit by transit
  (leave-one-scan-out and the epoch photometry) before use.
- **Method check against Spitzer** (still valid). For Gaia's BH-range lens "Yamisia" (OGLE-2015-BLG-0448),
  Spitzer's satellite parallax (π_E = 0.093 or 0.158; Poleski et al. 2016) gives 1.2–2.1 M☉ with Gaia's θE, not
  Gaia's 6.5 M☉.

Gaia's own lists, re-tested with DR4's epoch data:
- **Microlensing.** Gaia's tentative black-hole-lens "Arawnisia" (1863548552693642496) is refuted: its photometry
  demands π_E ≈ 0.8, i.e. a ~0.13 M☉ lens. A transit-by-transit refit of all 11 black-hole-range lenses' epoch
  astrometry (`blackhole/dr4_ml_lens_scan.py`, results in `results/blackhole/dr4/microlensing/lens_scan/`) leaves
  one: **"Izanamisia"** (4511290951726598656), independently confirming Kaczmarek et al. (2026, arXiv:2612.06217).
  A joint photometry + astrometry fit with any blend (`blackhole/dr4_ml_astrojoint.py`) gives M = 5.5 (3.8–7.5) M☉,
  P(M > 3) = 0.97, at ~1 kpc; blending can only raise the mass. The lens moves ~100 km/s (≥ 72 at 97.7%) faster than
  local disc stars: a natal kick, or a thick-disc/halo origin. "Donnisia"'s θE rests on one 3-day visit; "Erebysia"'s
  is not reproduced.
- **Binaries.** All 8 solid Gaia black holes with RVs pass the RV test. Three "uncertain" candidates are
  disfavoured by their RVs, and three show a luminous companion. **Gaia-BHOI-126** (4050270953275933440) passes
  the dark-companion light test: its companion is ≥ 3.1 M☉ for any giant mass, and no single or twin normal star
  fits. It is the strongest of Gaia's "uncertain" candidates.

## How it works

1. **Data.** 596,700 TESS-SPOC FFI light curves of 166,042 cool dwarfs, Sectors 1–81, from a public 30-minute-binned
   Parquet mirror of the MAST TESS-SPOC product.
2. **Search** (`code/search.py`). For each star:
   - stitch all sectors and trim 0.25 d after gaps;
   - biweight detrending, flare clipping, per-sector re-centring and noise weights;
   - a weighted box search from 0.8× the recent-Venus to 1.25× the early-Mars period, with up to three passes.

   Benchmark: blind recovery of TOI-700 b, c and d.
3. **Known-signal removal** (`code/known.py`, `code/matchknown.py`). Sources:
   - TOI and CTOI lists;
   - the NASA Exoplanet Archive;
   - all SPOC TCE releases to Sector 108 and TESS-SPOC FFI TCE hosts;
   - the TESS EB catalogue and the Hawthorn et al. (2024) duotransits.

   Matches include integer harmonics of known periods.
4. **Automated vetting** (`code/vet_batch.py`, `code/triage.py`).
5. **Independent tests**:
   - own TESScut photometry (`code/tesscut_batch.py`);
   - SPOC two-minute and raw QLP light curves (`code/independent.py`);
   - every product in Sectors ≥ 82, which the search never used.
6. **Background check** (`code/lc2min_deep.py`, `code/bkg_summary.py`). In transits where SPOC's background estimate
   is quiet, the dip must survive in raw flux. Validated on TOI-700 d.
7. **Pixel location** (`code/locate.py`). Difference images locate the dip on the sky against Gaia.
8. **Fits and validation** (`code/fit.py`, `code/fit2min.py`, `code/run_triceratops.py`). batman + emcee fits;
   TRICERATOPS, clearing neighbours that the pixel location rejects.

The intermediate products (`work/`) are not committed; all scripts run from `code/`.

This work uses data from NASA's TESS mission (MAST, STScI), the MIT QLP and TESS-SPOC high-level science
products, ExoFOP-TESS, the NASA Exoplanet Archive, ESA Gaia DR3 (via the ARI Heidelberg mirror), SIMBAD (via its
Harvard mirror), and the `nyu-planet-finders` Hugging Face mirrors of TESS-SPOC light curves and reference
catalogues. The search, analysis and write-up were carried out with Claude, an AI model by Anthropic.
