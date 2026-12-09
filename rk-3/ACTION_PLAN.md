# RK-3 close-out: your action plan (written 2026-12-03, updated 2026-12-09)

Everything is written, compiled and committed. What remains needs you: your accounts, your name on submissions,
your emails, and the NextAstro booking. Times are UTC.

## Telescope time: see `CHECKLIST.md` (updated later on 2026-12-03)

The telescope parts of this plan were superseded the same day, after checking NextAstro's actual network and your
planned Feb 11 run:

- **NextAstro's telescopes are in New Mexico, California and Victoria (Australia).** None can see LP 409-42 tonight
  or on Dec 25, so **don't send NextAstro tonight's request**.
- **The planned Feb 11 GJ 3426 run is timed correctly and visible from New Mexico.** On those small telescopes,
  though, it can reach only ~2σ, so it cannot confirm or rule out GJ 3426.
- **Recommended use of the tokens:**
  - TIC 4301086 on Dec 18 (New Mexico, 2.5 h);
  - TIC 30438054, our most reliable candidate, on Feb 18 (Victoria, 2.9 h).
- **GJ 3426 itself:** ~4 transits on ≥ 1 m telescopes, via the European observatories already contacted.

**Black hole: withdrawn on 2026-12-09.** KMTNet's review showed that the Gaia Einstein radius of
OGLE-2015-BLG-0142 rests on one contaminated Gaia scan; without it the lens mass is not determined (LOG.md §52;
paper version 2). Nothing about it needs telescope time; Gaia DR5 (~2030) is the next test.

## This week: the papers

### OGLE-2015-BLG-0142 paper: `02_black_hole_paper/` (now version 2, a correction)

1. **Do not post version 1** anywhere (no Zenodo, no arXiv). Its black-hole claim was wrong.
2. **Send a correction to anyone who received version 1.**
3. **Reply to KMTNet** (draft provided): Professor Dong's point is confirmed; share version 2.
4. **Version 2** (`paper_v2.pdf`) is a short correction and a caution about Gaia DR4 Einstein radii. Post it only
   after KMTNet has seen it, and ask whether they are happy to be thanked by name.
5. **The Gaia DR4 note** (`04_gaia_dr4_note/`) is corrected and can still be posted: it uses only public Gaia data
   and a published Spitzer value.

### Planet paper: `03_planet_paper/`

1. **Wait for the ground-based results if you can** (Dec 18, then Feb 18). A detection or non-detection makes the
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
2. **AO imaging of the black-hole field: withdrawn** (2026-12-09).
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
| 2026-12-03 20:14 | LP 409-42 transit (Europe only; not NextAstro) |
| 2026-12-18 10:31 | **TIC 4301086 transit: NextAstro New Mexico, 09:15–11:48** |
| 2026-12-25 07:52 | LP 409-42 transit (2 m in Hawaii only) |
| 2026-12-30 19:00 | GJ 3426 transit (Europe ≥ 1 m) |
| 2027-01-06 10:45 | TIC 4301086 transit (backup) |
| 2027-01-13 21:45 | GJ 3426 transit (Europe ≥ 1 m) |
| to mid-Jan 2027 | spectrum window for Gaia DR4 1972851209762785664 |
| 2027-01-28 00:30 | GJ 3426 transit (Europe ≥ 1 m) |
| 2027-02-11 03:15 | GJ 3426 transit (the planned NextAstro New Mexico run) |
| **2027-02-18 16:54** | **TIC 30438054 transit: NextAstro Victoria, 15:27–18:22** |
| 2027-02-25 06:00 | GJ 3426 transit (New Mexico, fully dark) |
| from late Feb 2027 | Gaia-BHOI-126 spectra |
| 2027-03-27, 05-03 | TIC 30438054 backups (Victoria) |
| 2027-04-10, 05-26 | TIC 219066321 transits (NextAstro New Mexico/California) |
| Apr–Aug 2027 | best months for AO imaging of OGLE-2015-BLG-0142 |
| 2027–28 | TESS re-observes TIC 219066321, 257023960, 198554292, 444060135 |
| ~2030 | Gaia DR5: OGLE-2015-BLG-0142 re-tested |

## The honest state of the results

- **Black hole:** withdrawn. The ~5 solar-mass claim for OGLE-2015-BLG-0142 rested on one contaminated Gaia scan;
  without it the lens mass is undetermined (0.6–4.7 solar masses at 1σ). No new black hole survived the search.
- **Planets:** nine habitable-zone signals classed as "likely planets" by TRICERATOPS, but the false-alarm test
  shows noise makes about as many signals at this strength. Only TIC 30438054, recovered in later data, has passed
  a test that noise would fail. The Dec 18 and Feb 18 observations are what turn "candidate" into an answer.
