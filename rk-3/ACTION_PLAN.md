# RK-3 close-out: your action plan (written 2026-12-03)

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

The black hole still cannot use telescope time: its field is behind the Sun until mid-February, and its decisive test
is Gaia DR5. Adaptive-optics imaging (proposal 2) is the only useful observation before then.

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
| from late Feb 2027 | Gaia-BHOI-126 spectra; black-hole field rises again |
| 2027-03-27, 05-03 | TIC 30438054 backups (Victoria) |
| 2027-04-10, 05-26 | TIC 219066321 transits (NextAstro New Mexico/California) |
| Apr–Aug 2027 | best months for AO imaging of OGLE-2015-BLG-0142 |
| 2027–28 | TESS re-observes TIC 219066321, 257023960, 198554292, 444060135 |
| ~2030 | Gaia DR5: the decisive black-hole test |

## The honest state of the results

- **Black hole:** a candidate, about 5 solar masses (5.6, range 3.8–7.8), dark, not in Gaia's list. Its weak
  point is the 2–4σ Einstein-radius measurement. Not confirmed.
- **Planets:** nine habitable-zone signals classed as "likely planets" by TRICERATOPS, but the false-alarm test
  shows noise makes about as many signals at this strength. Only TIC 30438054, recovered in later data, has passed
  a test that noise would fail. The Dec 18 and Feb 18 observations are what turn "candidate" into an answer.
