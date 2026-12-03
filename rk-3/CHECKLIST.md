# RK-3: every result worth testing, and your checklist (2026-12-03)

Times are UTC. This supersedes the telescope parts of `ACTION_PLAN.md`.

## 1. The Feb 11 GJ 3426 run, verified

**The plan checked:** GJ 3426 on 2027-02-11 around 03:08 UTC, 5 h of 60 s exposures in i′, on NextAstro's
telescopes aro1/aro2. Reserved NexTokens are refunded on cancellation and on clouded-out nights. Whether the request
is actually submitted shows in hub.nextastro.org → Calendar and NexTokens.

**Checks.**

| Check | Result |
|---|---|
| Transit time | **Correct.** Full fit: mid-transit 03:15 ± 0.66 h (1σ); the search ephemeris also gives 03:15. The planned 03:08 is 7 min early, which doesn't matter. T14 = 1.53 h, depth ≈ 970 ppm (0.1 %). |
| Site | aro1 and aro2 are at **35.55°N, 105.87°W (northern New Mexico)**, from NextAstro's public observatory list. |
| Visibility | GJ 3426 is 52–77° up for the whole evening. The Sun is below −12° from **01:40 UTC** and below −18° from 02:08. A block centred on 03:08 (00:38–05:38) spends its first hour in daylight or twilight. The transit itself (02:29–04:01 if on time) is in full darkness. Coverage is complete unless the transit comes more than ~1σ early. |
| Telescope size | Not public. The fields of view (1.40° × 0.94° and 0.80° × 0.63°) point to small telescopes, probably 0.2–0.5 m. |
| Expected result | **About 1.8σ on a 0.4–0.6 m telescope, and ~3.5σ even at 1 m**, because the atmosphere sets a noise floor near 0.05 % on these timescales. A single run can neither confirm GJ 3426 (a 2σ dip is not a detection) nor rule it out. |

**Verdict.** The run is timed correctly and the star is well placed, but **it cannot settle GJ 3426**. Your
choice; my recommendation is A.

- **A (recommended): move the tokens to two tests these telescopes *can* decide** (13–19σ even at 0.4 m):
  - **TIC 4301086, 2026-12-18, 09:15–11:48 UTC on aro1 or aro2** (2.5 h). Backup: Jan 6, 09:28–12:01 UTC.
  - **TIC 30438054, 2027-02-18, 15:30–18:18 UTC on a NextAstro telescope in Victoria, Australia** (eco1–3, ssco1–2
    or lcs1; 2.8 h). This is our most reliable habitable-zone candidate. Backups: Mar 27 14:11–17:02 and May 3
    12:52–15:46.
  - Together about 5.3 h. Check that your tokens also work on the Australian telescopes.
- **B: keep GJ 3426 on NextAstro, but better placed:**
  - Feb 25, 04:14–07:45 UTC, from the same New Mexico site (fully dark, 3.5 h); or
  - Feb 11 trimmed to 01:40–05:40 UTC (4 h, saving about an hour of tokens).

  Treat it as one piece of a multi-transit stack, not a test on its own.
- **Either way, GJ 3426 itself needs about four transits on ≥ 1 m telescopes**, for example at European 1–2 m
  observatories.
  - Windows: Dec 30 (19:00 ± 0.65 h; block 17:15–20:44), Jan 13 (21:45 ± 0.66 h; 20:00–23:29) and Jan 28
    (00:30 ± 0.66 h; Jan 27 22:45–02:14).
  - The fitted depth is **~1.0 ppt (970 ppm), lasting 1.5 h**; quote these values in any request.

## 2. Corrections to what I told you earlier today

- **NextAstro cannot observe LP 409-42 tonight.** Its public network is New Mexico, California and Victoria
  (Australia), and the 20:14 UTC transit is in daylight at all three. **Don't send NextAstro tonight's request.**
  The request sheet still works for a European ≥ 1 m observatory that can schedule same-day, which is unlikely.
- **LP 409-42 is out of NextAstro's reach all season.** The Dec 25 transit needs a 2 m in Hawaii (the LCO 2 m
  there). Otherwise it waits for the 2027–28 season.
- **The Dec 16 GJ 3426 transit is visible only from East Asia.** It is daylight then at US telescopes, and from
  Krakow the star is only 22–34° up.
- **TIC 30438054 is now practical.** A new joint fit of all four TESS QLP sectors (2021, 2023 and the 2025
  recovery) predicts its transits to ±0.4 h instead of ±1.4 h (`code/refine_ephemeris.py`). The planet paper, its
  ephemeris table and the ExoFOP file now use it.

## 3. Every result worth testing

Reliability tiers: **A** = has passed a test that noise would fail; **B** = "likely planet" with no such test yet.

### Planet candidates

| # | Candidate | What it is | Tier | Decisive next test | Where and when | Priority |
|---|---|---|---|---|---|---|
| 1 | **TIC 30438054** | 1.87 R⊕, 1.32 S⊕ (optimistic HZ), 33 pc | **A**: 2025 transits recovered | One ground transit, 12,400 ppm deep (~14σ at 0.4 m) | NextAstro Victoria: **Feb 18**, Mar 27, May 3 | **1** |
| 2 | **GJ 3426** | 0.64 R⊕, 0.98 S⊕, 10.6 pc; the most Earth-like | B | ~4 transits on ≥ 1 m, then one AO/speckle image | Europe ≥ 1 m: Dec 30, Jan 13, Jan 28; New Mexico: Feb 25 | **1** (science), hard |
| 3 | **LP 409-42** | 1.6 R⊕, 0.78 S⊕ (conservative HZ), 35 pc | B | One transit on ≥ 1 m (~8σ) | Dec 25 07:52, 2 m in Hawaii; else 2027–28 | **1**, no NextAstro access |
| 4 | **TIC 4301086** | grazing, 3.6–9.8 R⊕, 0.90 S⊕ | B | One transit (14,500 ppm, ~15σ at 0.4 m) | NextAstro New Mexico/California: **Dec 18**, Jan 6 | **2** (cheap, decisive) |
| 5 | **TIC 219066321** | 2.0 R⊕, 0.86 S⊕ (conservative HZ) | B | One transit (9,200 ppm, ~11σ at 0.4 m) | NextAstro New Mexico/California: Apr 10, May 26. TESS also returns in 2027 (Sectors 117+) | **2** |
| 6 | TIC 52176526 | 2.46 R⊕, 0.93 S⊕ | B | One transit (6,400 ppm) | Not reachable from NextAstro sites this season; Americas/Hawaii sites (e.g. LCO) | 3 |
| 7 | TIC 257023960 | ~1.8 R⊕, 0.59 S⊕ | B | Free test: TESS re-observes it in 2027 (Sectors 119–128) | Wait for TESS data | 3 |
| 8 | TIC 444060135, TIC 198554292 | grazing, 3.5–15 R⊕ | B | Free test: TESS returns 2027–28 | Wait | 4 |
| 9 | TIC 79490453 | ~2.1 R⊕ at 2.4 S⊕ (warm, outside the HZ), P = 8.37 d | **A**: 2025 transits recovered; FPP 0.064 | Ground transit (6,600 ppm) | Not in the planet paper; a short note could add it | 3 |
| 10 | TIC 334984451 | 2.5 R⊕ at 1.7–2.4 S⊕, FPP 0.047 | B | Ground transit | Outside the HZ | 4 |

### Black holes

| # | Object | What it is | Decisive next test | When | Priority |
|---|---|---|---|---|---|
| 11 | **OGLE-2015-BLG-0142** | Candidate isolated black hole, ~5 M☉, dark | **Gaia DR5** (~2030; nothing to do but wait). Adaptive-optics imaging (proposal 2) checks neighbours and lens light. | AO: Apr–Aug 2027 (ESO/Gemini/Keck calls) | **1**: publish now; AO proposal |
| 12 | **Gaia-BHOI-126** | Dark companion ≥ 3.1 M☉ in Gaia's "uncertain" list | Echelle spectra: confirm the RV orbit and look for a second star (proposal 3) | From late Feb 2027 (southern sites) | 2 |
| 13 | Gaia DR4 1972851209762785664 | LB-1-like black-hole impostor, G = 8.3 | One blue spectrum (He I lines of a hidden B star) | Before mid-Jan (northern evenings), or from ~May (mornings) | 3 |
| 14 | Four giants with M2 > 3 M☉ even at 0.9 M☉ | Possible black holes if the giants are massive | Independent giant masses (asteroseismology or spectroscopic log g) | Any time | 4 |
| 15 | DR4 mass-gap and acceleration searches | The last unsearched black-hole channels | Needs a free ESA Gaia archive account; the scripts are ready | Any time | 3 |

## 4. Your checklist

### This week
- [ ] **NextAstro:** log in to hub.nextastro.org and check Calendar and NexTokens. Is the Feb 11 GJ 3426 request
      submitted, and how many tokens are reserved?
- [ ] **Choose A or B** (section 1). If A: cancel or trim Feb 11, book **TIC 4301086 on Dec 18, 09:15–11:48 UTC**
      (aro1 or aro2, i′ or r′, 60–90 s, keep the star on the same pixels).
- [ ] **Ask NextAstro:**
  - the apertures of aro1/aro2 and of the Victoria telescopes;
  - whether your tokens work in Victoria, and which telescopes have an i′ filter;
  - whether a request can start at nautical twilight.
- [ ] **European ≥ 1 m observatories (GJ 3426):** request Dec 30, Jan 13 and Jan 28; depth ~1.0 ppt, T14 1.5 h.
- [ ] **Do not send** tonight's LP 409-42 sheet to NextAstro (their telescopes can't see it).
- [ ] **Black-hole paper:** email OGLE and KMTNet (`SUBMITTING.md`), ask for an arXiv endorsement, get a Zenodo
      DOI, then post the paper and the Gaia DR4 note on arXiv.

### December–January
- [ ] **Dec 18:** TIC 4301086 (NextAstro New Mexico). Send me the FITS files and I'll reduce and fit them.
- [ ] **Dec 25:** LP 409-42 from Hawaii on a 2 m, only if you can get LCO time.
- [ ] **Dec 30, Jan 13, Jan 28:** GJ 3426 from European ≥ 1 m telescopes, if accepted.
- [ ] **Before mid-Jan (optional):** a spectrum of Gaia DR4 1972851209762785664 from any small echelle.

### February–August 2027
- [ ] **Feb 18** (backups Mar 27, May 3): TIC 30438054 from NextAstro Victoria.
- [ ] **Feb 25:** GJ 3426 from New Mexico (only under option B).
- [ ] **Late Feb onwards:** Gaia-BHOI-126 spectra (proposal 3).
- [ ] **Apr 10 / May 26:** TIC 219066321 from NextAstro New Mexico/California.
- [ ] **Apr–Aug:** AO imaging of OGLE-2015-BLG-0142 (proposal 2). Check the current ESO, Gemini Fast Turnaround and
      Keck calls.
- [ ] **Planet paper:** add the ground-based results, submit to a journal, and post on arXiv. Upload the ExoFOP
      file only after acceptance.

### Later
- [ ] **When TESS Sectors 117+ are public (2027–28):** run the out-of-sample test on TIC 219066321, 257023960,
      198554292 and 444060135. Start a session and say "test the RK-3 candidates in the new TESS sectors".
- [ ] **Gaia DR5 (~2030):** rerun the OGLE-2015-BLG-0142 analysis with the longer epoch astrometry.
- [ ] **Housekeeping:**
  - create a free ESA Gaia account (for the two refused DR4 queries);
  - choose a licence;
  - merge the pull request;
  - decide about the early commit that contains the OGLE version, before the repository is public.

## Sources for the checks

- NextAstro site coordinates: https://sky.nextastro.org/arbiter/observatories/public/choices (aro1, aro2: 35.554°N,
  105.870°W; mrc2: 34.459°N, 119.681°W; eco/lcs/ssco: 37.3–37.8°S, 143.8–145.3°E).
- Windows and SNRs: `results/followup/nextastro_windows_2026-12_2027-06.csv` (`code/nextastro_windows.py`).
  The SNRs assume a dark site; light-polluted suburban skies lower them.
- GJ 3426 ephemeris: `paper_planets/ephemerides.py` (posterior) and the search ephemeris in `code/obsplan.py`.
- TIC 30438054 refit: `code/refine_ephemeris.py`, `work/fit/tic30438054_ephem_grid.*`.
