# RK-3 close-out: your action plan (written 2026-12-03)

Everything is written, compiled and committed. What remains needs you: your accounts, your name on submissions,
your emails, and the NextAstro booking. Times are UTC.

## What the NextAstro hours are for

**The habitable-zone planet candidates, not the black hole.**

- **Black hole (OGLE-2015-BLG-0142): telescope time cannot help.** Its field is behind the Sun until mid-February.
  The only signal left is a 0.15-milliarcsecond shift of a faint star, about a thousand times smaller than a ground
  telescope can measure. Its decisive test is Gaia DR5; adaptive-optics imaging on an 8–10 m telescope is the only
  useful observation (proposal 2).
- **Planet candidates: telescope time is exactly what they need.** A transit at the predicted time decides whether
  a signal is a real planet. This matters more after this morning's false-alarm test (below): at their
  signal-to-noise ratio, several candidates may be noise. Either a detection or a clean non-detection is a result.

## Today, Thursday 2026-12-03: LP 409-42 transits tonight

1. **Now:** send NextAstro the one-page request,
   `01_TONIGHT_NextAstro/nextastro_request_2026-12-03_LP409-42.pdf`.
   - Ask for: **a telescope of 1 m or larger, in Europe, the Mediterranean or the Middle East, 18:35–21:55 UTC
     (3.3 h)**, i′ filter. The Canary Islands work from 19:00, and SAAO as a last resort.
   - If they only have 0.4 m-class telescopes tonight, **decline tonight**: the signal is too small for 0.4 m to
     decide anything. Keep the hours for Dec 18.
   - Tell them not to flip the telescope across the meridian during 19:20–21:10 UTC; if they must, they should
     note the time.
2. **After the night:** ask for all raw frames, calibration frames and a log (the sheet lists them). Start a
   Claude Code session on this repository and say "reduce the NextAstro LP 409-42 data". The reduction and transit
   fit take about an hour.

## The rest of the telescope time

| Date (UTC) | Target | Block | Telescope | Hours | Notes |
|---|---|---|---|---:|---|
| **Tonight, Dec 3** | LP 409-42 (1.6 R⊕, habitable zone) | 18:35–21:55 | ≥ 1 m, Europe | 3.3 | top priority |
| **Dec 18** | TIC 4301086 | 09:14–11:47 | 0.4 m or larger; Hawaii, Texas or California | 2.5 | highest-SNR candidate; cheap test |
| Dec 25 (only if tonight fails) | LP 409-42 | 06:15–09:28 | 2 m, Hawaii | 3.2 | last chance this season |
| Jan 6 (backup for Dec 18) | TIC 4301086 | 09:28–12:01 | as Dec 18 | 2.6 | |

Tonight plus Dec 18 is 5.8 h. If you have exactly 5 h, ask NextAstro for the extra 0.8 h, or do tonight only and
keep the rest for Dec 25 if the weather fails.

**GJ 3426 (the most Earth-like candidate) is not in the 5 h on purpose.** Its transit is so shallow (~0.09 %)
that one ground-based transit reaches only ~3.5σ on any telescope, 1 m or 8 m, because of the atmosphere's noise
floor. Spending 3.5 h on it would give a hint, not an answer, either way. It needs about four transits on ≥ 1 m
telescopes (~14 h). **If NextAstro can give more time, ask for that campaign.** The windows are 2026-12-16 (East
Asia), 12-30 (Middle East/Asia), 2027-01-13 and 01-28 (Europe), 02-25 (Texas/California) and 03-11 (Hawaii);
details are in `telescope_time_plan.md`.

**If NextAstro has a spectrograph** (optional, black-hole side): 0.5 h on the bright Gaia DR4 1972851209762785664
before mid-January would test whether it is a black-hole impostor like LB-1 (proposal 3). It is publishable either
way.

## This week: the papers

### Black-hole paper: `02_black_hole_paper/`

1. **Email OGLE and KMTNet first** (drafts in `06_submission_and_emails/SUBMITTING.md`). Attach
   `PRIVATE_for_OGLE_only/paper_withOGLE.pdf` to OGLE only, and the public `paper_noOGLE.pdf` to KMTNet. Ask
   either team for an arXiv endorsement.
2. **Zenodo DOI:** upload `paper_noOGLE.pdf` as a preprint and paste the description from `.zenodo.json`. Pick a
   licence (CC BY 4.0 is standard).
3. **arXiv:** upload `arxiv_paper_noOGLE.tar.gz` as-is, category astro-ph.SR. A first-time submitter needs an
   endorsement.
4. **Journal:** MNRAS Letters, ApJ Letters, A&A Letters or the Open Journal of Astrophysics.
5. **Post the Gaia DR4 note with it** (`04_gaia_dr4_note/`): same steps, arXiv astro-ph.SR. It uses only public
   Gaia data and a published Spitzer value, so it needs no one's permission.

### Planet paper: `03_planet_paper/`

1. **Wait for the NextAstro results if you can** (tonight and Dec 18). A detection or non-detection makes the
   paper much stronger, and I can add it in a short session. Otherwise submit as is.
2. **Journal:** AJ, MNRAS, A&A or the Open Journal of Astrophysics. Post to arXiv (astro-ph.EP,
   `arxiv_hz_candidates.tar.gz`) at submission.
3. **After acceptance only:**
   - request ExoFOP upload rights ("Published Candidate Upload Request");
   - in `params_planet_TEMPLATE_001.txt`, replace `TAG` and `PAPER_URL`, rename it `params_planet_YYYYMMDD_001.txt`
     and upload it.

   ExoFOP no longer accepts candidates before refereed publication.

### Proposals: `05_proposals/proposals.pdf`

Three stand-alone drafts; paste them into the relevant call.

1. **Planet transits (15 h):** for LCO Global Sky Partners, NASA Exoplanet Watch, or the TESS Follow-up Program
   (TFOP SG1).
2. **AO imaging of the black-hole field (1 h, 8–10 m):** the field is best placed April–August. Check the current
   ESO (VLT/ERIS), Gemini (including the monthly Fast Turnaround call) or Keck calls and their eligibility rules.
3. **Spectra of two Gaia candidates (4–5 h):** for 1–2 m echelle time. BHOI-126 is observable from late February;
   the impostor until mid-January.

## Housekeeping (any time)

- **Pull request** `RajveerKapoor/space#2`: merge it when you are happy. One early commit (`d1f5b8b`) contains the
  with-OGLE PDF, which later commits removed. If OGLE asks for it not to be public, squash-merge and delete the
  branch, or have the history rewritten, before the repository is public.
- **Licence:** the repository has none. A common choice is MIT for the code and CC BY 4.0 for the papers.
- **ESA Gaia account (free):** with one, the two DR4 queries the archive refused (mass-gap orbits and acceleration
  solutions; `rk-3/blackhole/dr4_massgap_query.py`, `dr4_accel_query.py`) can be rerun. That is the last open
  black-hole search line.

## Key dates

| When | What |
|---|---|
| 2026-12-03 20:14 | LP 409-42 transit (tonight) |
| 2026-12-18 10:31 | TIC 4301086 transit |
| 2026-12-25 07:52 | LP 409-42 transit (backup) |
| 2027-01-06 10:45 | TIC 4301086 transit (backup) |
| to mid-Jan 2027 | spectrum window for Gaia DR4 1972851209762785664 |
| from late Feb 2027 | Gaia-BHOI-126 spectra; black-hole field rises again |
| 2027-03-10 14:49 | TIC 219066321 transit (Hawaii) |
| Apr–Aug 2027 | best months for AO imaging of OGLE-2015-BLG-0142 |
| 2027–28 | TESS re-observes TIC 219066321, 257023960, 198554292, 444060135 |
| ~2030 | Gaia DR5: the decisive black-hole test |

## The honest state of the results

- **Black hole:** a candidate, about 5 solar masses (5.6, range 3.8–7.8), dark, not in Gaia's list. Its weak
  point is the 2–4σ Einstein-radius measurement. Not confirmed.
- **Planets:** nine habitable-zone signals classed as "likely planets" by TRICERATOPS, but the false-alarm test
  shows noise makes about as many signals at this strength. Only TIC 30438054, recovered in later data, has passed
  a test that noise would fail. Tonight's and Dec 18's observations are what turn "candidate" into an answer.
