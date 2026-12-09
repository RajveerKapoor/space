# What ~5 hours of remote telescope time can and cannot do (written 2026-12-02)

**Update 2026-12-03:** NextAstro's own sites and the GJ 3426 Feb 11 run are checked in `../../CHECKLIST.md`, and
every NextAstro-observable window is in `nextastro_windows_2026-12_2027-06.csv`. That supersedes the
recommended package below.

## The black-hole candidate: telescope time cannot confirm it

**Update 2026-12-09: the candidate is withdrawn.** Its Gaia Einstein radius rests on one contaminated Gaia scan
(KMTNet review; `../../LOG.md` §52, `../../paper/paper_v2.pdf`). Without that scan the lens mass is 2.5 (0.6–4.7) M☉,
so there is nothing for telescope time to confirm. The section below is kept as written on 2026-12-02.

OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 (RA 17:56:35.58, Dec −33:56:22.6) is out of reach for this kind of time:

- **The event is over.** It peaked in December 2015 and was back at baseline by 2017. The lens is dark, so there is
  nothing new to photograph.
- **The signal left is tiny.** The lens is now 49 (36–63) mas from the source and displaces the source's image by
  0.15 (0.11–0.19) mas, falling to 0.11 mas by 2030 (from the Gaia + KMTNet chain and Gaia's θE). Seeing-limited
  telescopes reach ~1,000 mas resolution and a few mas of astrometry on a G = 19 star in a crowded bulge field.
- **The field is in solar conjunction.** From CTIO, SAAO and Siding Spring it is above 30° in dark sky for
  0 h/night until mid-February, 0.7 h on Feb 15, 1.9 h on Mar 1, 3 h on Mar 15 and 4.3 h on Apr 1. It never rises
  above 30° at night from McDonald or Teide.
- **The archives have nothing either.** MAST holds no HST or JWST images within 3.6′ (only TESS). Spitzer's 2015
  campaign monitored 170 events, and this one was not among them. As a 2015 event it was not re-alerted in 2016,
  so Spitzer's 2016 campaign is very unlikely to have observed it.

What would settle it:

1. **Gaia DR5** (expected around the end of the decade). It doubles the astrometric baseline, so the source's
   proper motion and parallax separate cleanly from the lensing deflection, which sharpens θE. This is the deciding
   test.
2. **High-resolution imaging** (HST, JWST, or 8–10 m adaptive optics), now or later. It would check the field for
   unresolved neighbours inside Gaia's resolution that could bias θE. It would also set a lens-light limit at the
   predicted position, along the parallax direction (PA ≈ 153°/333°, 50 mas now, 65 mas in 2030). Getting it means
   a proposal, which I can draft.

## Where the time does real good: testing habitable-zone planet candidates

**Reliability (added 2026-12-03).** The false-alarm test (`../../LOG.md` §51.4) shows that at SNR ≈ 7.5 noise
produces almost as many signals as the real data, so several candidates may be noise; only TIC 30438054 has
passed a test that noise would fail (transits recovered in later data). A ground-based transit is exactly the test
that settles this, and a clean non-detection over the full window is a useful result too: it removes the candidate.

These candidates come from the RK-3 blind habitable-zone search (`../../LOG.md`, `ctoi_candidates_draft.csv`).
A ground-based transit at the predicted time, on the target star and of the same depth in every filter, is the
standard next step towards confirming a planet. Expected significances are per transit and optimistic (from
`code/obsplan.py`; full table in `observability_2026-12_to_2027-05.csv`). Block = transit ± 2σ timing ± 0.5 h of
baseline. All times are UTC. Transit times were revised on 2026-12-03: they now come from each fit's full
posterior (`paper_planets/ephemerides.py`); TIC 4301086 moved 32 min later after its first full fit. Durations are
the posterior first-to-fourth-contact T14 (`paper_planets/ctoi_file.py`), which is longer than the box-search
duration used before, most of all for the grazing TIC 4301086 (1.44 h, not 0.88 h), so the blocks grew.

| # | Target (J2000) | Planet if real | Transit | Block (UTC) | Site | Telescope → expected SNR |
|---|---|---|---|---|---|---|
| **1** | **TIC 4301086** 07:43:31.4 +32:36:40, Tmag 14.3, M4 V at 78 pc | 0.90 S⊕ (conservative HZ), P = 19.0094 d; V-shaped, 14,500 ± 1,900 ppm deep at mid-transit (~9,000 ppm in 30-min bins), T14 = 1.44 h; grazing, so 3.6–9.8 R⊕ (a sub-Neptune to Neptune, not rocky) | **2026-12-18 10:31 ± 0.22 h** | 08:51–12:10 (3.3 h), or 09:14–11:47 (2.5 h) at ±1σ with 20-min baselines | Hawaii, Texas or California | 0.4 m → 8; 1 m → 18; 2 m → 27 |
| 1b | same, backup or second filter | | 2027-01-06 10:45, 01-25 10:58, 02-13 11:12, 03-04 11:25 (± 0.23 h) | 3.4 h each (2.6 h compact), starting 1.7 h before mid-transit | same | same |
| **2** | **LP 409-42** (TIC 306404119) 02:10:13.9 +19:12:40, Tmag 12.7 | 1.6 R⊕, 0.78 S⊕, P = 21.485 d, 3,400 ± 600 ppm at mid-transit (2,400 ppm box depth), T14 = 1.73 h | **2026-12-25 07:52 ± 0.42 h** | 05:39–10:04 (4.4 h), or 06:15–09:28 (3.2 h) at ±1σ with 20-min baselines | Hawaii | 2 m → 9; 0.4 m → 4 (too small) |
| 2a | same, **tonight**: not possible on NextAstro (its sites are New Mexico, California and Victoria); only a European ≥ 1 m observatory scheduling same-day (request sheet: `nextastro_request_2026-12-03_LP409-42.pdf`) | | **2026-12-03 20:14 ± 0.42 h** | **18:35–21:55 (3.3 h)**; 18:00–22:25 (4.4 h) covers ±2σ | **Europe, Mediterranean or Middle East** (dark by 18:35, target 48–79° up; it crosses the meridian during the transit, so avoid a pier flip); Canary Islands from 19:00; SAAO (31–38° up) last | 1 m → ~7; 0.4 m → ~4 (do not use) |
| 2b | same | | No later transit is fully observable at night before the 2027–28 season (Jan 15 19:30 starts in twilight), so Dec 25 is the last chance this winter | | | |
| 3 | TIC 219066321 (TESS returns in 2027–28) | 2.0 R⊕, 0.86 S⊕, 9,200 ppm at mid-transit, T14 = 1.59 h | 2027-03-10 14:49 ± 0.34 h | 12:50–16:47 (4.0 h) | Hawaii | 0.4 m → 10; 2 m → 29 |

**GJ 3426** (0.64 R⊕, 0.98 S⊕, 10.6 pc) is the most Earth-like candidate but the hardest to test. Its transit is
only ~900 ppm deep, and ground-based photometry has a red-noise floor of ~250 ppm on transit timescales, so one
transit reaches SNR ≈ 3.5 **whatever the aperture** (1 m: 3.6, 2 m: 3.8, 8 m: 3.9). A single transit can neither
confirm nor rule it out; about **four transits on ≥ 1 m telescopes (~14 h)** are needed for ~7σ. That does not fit
in 5 h, but it is the right request if more time is offered. Its next transits (blocks cover T14 = 1.53 h, ±1σ
timing and 20-min baselines):

| Transit (UTC, ±0.65 h) | Block (3.5 h) | Where it is dark with the star above 30° |
|---|---|---|
| 2026-12-16 16:15 | 14:30–17:59 | China, Japan |
| 2026-12-30 19:00 | 17:15–20:44 | Israel, India, China, Japan |
| 2027-01-13 21:45 | 20:00–23:29 | Canary Islands, Spain, Italy, Israel |
| 2027-01-28 00:30 | 22:45–02:14 | Canary Islands, Spain, Italy |
| 2027-02-25 06:00 | 04:15–07:44 | Texas, California |
| 2027-03-11 08:45 | 07:00–10:29 | Hawaii |

One i′/z′ light curve per transit, as for the other targets; the four are combined in the fit. TIC 52176526 (±0.56 h timing) is not reachable from NextAstro's sites this season. TIC 30438054 was ±1.4 h; the
joint four-sector fit (2026-12-03) brings it to ±0.5 h, so a 2.9 h block now covers it (Feb 18, Mar 27 or May 3
from Victoria; see `nextastro_windows_2026-12_2027-06.csv`).

**Recommended 5-hour package**

- **Decided 2026-12-03 (tonight available):** LP 409-42 tonight, 18:35–21:55 UTC on a ≥ 1 m telescope in Europe
  (3.3 h); then TIC 4301086 on Dec 18, 09:14–11:47 UTC (2.5 h, 0.4 m is enough), 5.8 h in all. If tonight is
  lost to weather, use LP 409-42 on Dec 25 instead (06:15–09:28 UTC, Hawaii, 2 m).
- **1–2 m telescopes available:** #1 on Dec 18 + #2 on Dec 25, both with the compact blocks: 2.5 h + 3.2 h = 5.7 h
  (6.5 h with the safer 3.3 h block for #1). If only exactly 5 h: #1 compact on Dec 18 plus #1b compact on Jan 6
  in a second filter (5.1 h).
- **Only 0.4 m-class telescopes:** #1 on Dec 18 + #1b on Jan 6, in two different filters (5.1 h compact, 6.7 h
  full).
- **Instructions for every transit:**
  - Use one red filter (i′ or z_s) for M dwarfs, or simultaneous multi-band if the camera has it.
  - Slightly defocus so the star stays well below saturation, with exposures of 30–120 s.
  - Keep the field fixed on the same pixels, and include several comparison stars of similar brightness.
  - Ask for the raw and calibrated FITS frames with exposure mid-times in UTC (BJD_TDB is computed afterwards). I
    can reduce them and fit the transit.

## If the network has a spectrograph

| Target | Why | When | Time |
|---|---|---|---|
| Gaia DR4 1972851209762785664, 21:49:58.8 +43:57:57, G = 8.3 | Its 4.7 M☉ mass function is not a black hole (LOG §48.6). One R ≳ 5,000 blue spectrum (3,900–5,000 Å, SNR ≳ 100) should show a hidden B star (He I 4026/4471, broad Balmer wings) behind the yellow giant: a stripped-star binary of the LB-1/HR 6819 kind. A second epoch 3–5 weeks later shows the two stars moving differently. | Northern sites, early evening, **until mid-January** (3.5 h/night above 30° now, 0.5 h by Jan 15) | 2 × 0.5 h |
| Gaia-BHOI-126 = Gaia DR4 4050270953275933440, 18:02:26.2 −29:34:56, G = 12.6 | Dark companion of 3.1–6.7 M☉ (LOG §49.2), labelled only "uncertain" by Gaia. Independent RVs (P = 183.7 d, K = 57 km/s, needing ~1 km/s precision) and a high-SNR check for a second set of lines would firm up a black hole in a binary. | Southern sites, **from late February** (1.7 h/night on Mar 1, 4 h by Apr 1) | 3 × 1 h on ≥ 1 m echelle (2 m better) |
