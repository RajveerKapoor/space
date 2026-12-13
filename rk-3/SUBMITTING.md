# Submitting the RK-3 papers: what to do, in order

Everything below is for the author to do; nothing has been sent or submitted.

## 1. OGLE-2015-BLG-0142 (`paper/paper_v2.pdf`): version 1 withdrawn

Version 1 claimed a candidate isolated black hole. KMTNet's microlensing team showed on 2026-12-09 that its Gaia
Einstein radius rests on one contaminated Gaia scan, and this repository confirms it (LOG.md §52). Do not post
version 1. Version 2 is a short correction; post it, if at all, only after KMTNet has seen it. The drafts to OGLE and
KMTNet that used to be here are obsolete (the KMTNet email was sent; KMTNet's reply led to the correction).

## 2. The planet paper (`paper_planets/hz_candidates.pdf`)

1. **Journal first.** ExoFOP now accepts new community candidates only after refereed publication, and RNAAS no
   longer takes TESS-candidate notes of this kind. Suitable journals: *AJ*, *MNRAS*, *A&A* (all take planet-candidate
   catalogues), or the Open Journal of Astrophysics.
2. **arXiv** at submission or acceptance (category astro-ph.EP).
3. **ExoFOP upload after acceptance.** Request upload rights ("Published Candidate Upload Request" on ExoFOP), then
   upload `paper_planets/build/params_planet_TEMPLATE_001.txt` after replacing `TAG` and `PAPER_URL` and renaming it
   `params_planet_YYYYMMDD_001.txt`. Upload the light-curve figure to each star's page under the same tag.
4. **Before then,** a ground-based transit of LP 409-42 (tonight, 2026-12-03 20:14 UTC, or 2026-12-25 07:52 UTC)
   or TIC 4301086 (2026-12-18 10:31 UTC) would strengthen the paper. See `results/followup/telescope_time_plan.md`.

## 3. The Gaia DR4 note (`paper_dr4/dr4_bh_note.pdf`)

Uses only public Gaia data (the 11 lenses' epoch files are in `gaia-dr4-epoch/`) and a published Spitzer parallax, so it can be posted directly: arXiv (astro-ph.SR, source
in `paper_dr4/dist/`), then a journal such as *A&A* (research note), *MNRAS* or the Open Journal of Astrophysics.
It now records the withdrawal of the OGLE-2015-BLG-0142 candidate.

## 4. Disclosure

All three papers acknowledge that the analysis software was developed with an AI coding assistant (Claude,
Anthropic) and that the author is responsible for the content. Most journals and arXiv require that such use be
disclosed; check each journal's current policy when submitting.
