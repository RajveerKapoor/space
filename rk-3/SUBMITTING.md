# Submitting the RK-3 papers: what to do, in order

Everything below is for the author to do; nothing has been sent or submitted.

## 1. The black-hole paper (`paper/paper_noOGLE.pdf`)

1. **Zenodo DOI.** Upload `paper/paper_noOGLE.pdf` to Zenodo as a preprint (the metadata in `/.zenodo.json` can be
   copied into the form). Choose a licence when uploading; CC BY 4.0 is the usual choice for papers. The repository
   itself has no licence file yet.
2. **arXiv.** Upload `paper/dist/arxiv_paper_noOGLE.tar.gz` as-is (one flattened `.tex` plus three figures; it
   compiles with pdflatex and contains no OGLE-only text). Category: astro-ph.SR (cross-list astro-ph.GA). A first
   submission needs an endorsement from an established arXiv author in that category; ask one of the people below
   when you write to them.
3. **Journal.** A short paper with one new object suits *MNRAS Letters*, *ApJ Letters* or *A&A Letters*. The
   Open Journal of Astrophysics is free to publish in and takes arXiv submissions directly.
4. **Write to KMTNet and OGLE before or with the arXiv posting** (drafts below). KMTNet's data are public and cited
   as required. OGLE asks to be contacted before its EWS photometry is used in a publication, which is why the
   public version leaves it out. The with-OGLE draft (`paper/paper_withOGLE.pdf`, built locally from
   `paper/paper_withOGLE.tex`) is for them only.

**Note on git history.** An early commit of this branch (`d1f5b8b`) contained `paper_withOGLE.pdf`. It was removed
in the next commits, but it is still in the branch history. If OGLE asks for it not to be public, the branch history
has to be rewritten (or the branch squash-merged and deleted) before the repository is made public or merged.

### Draft email to the OGLE team

> Subject: OGLE-2015-BLG-0142: a dark ~5 solar-mass lens from Gaia DR4 astrometry, and a request about EWS data
>
> Dear OGLE team,
>
> I am an independent researcher. Gaia DR4's astrometric microlensing solutions include OGLE-2015-BLG-0142
> (= KMT-2016-BLG-1369 = Gaia DR4 4042386316815947648), which is not in Gaia's tentative dark-lens list because of
> its G0 < 19 cut. Combining Gaia's Einstein radius (2.73 ± 0.73 mas) with a microlensing parallax from Gaia and
> KMTNet photometry gives a dark lens of 5.6 (+2.2/−1.8) solar masses at about 3.5 kpc, a candidate isolated black
> hole. Adding your EWS photometry of the rise gives a consistent, tighter parallax.
>
> I have written the result up in two versions. The attached one uses your EWS light curve; the one I intend to
> post on arXiv uses Gaia and KMTNet data only. I would be glad to include the OGLE data, and OGLE co-authorship if
> you wish, in whatever form you prefer, or to keep the OGLE-free version if that is better for you. I would be
> grateful for any comments on the analysis, and for an arXiv endorsement in astro-ph if you are willing.
>
> Best regards,
> Rajveer Kapoor

### Draft email to the KMTNet team

> Subject: KMT-2016-BLG-1369: a candidate isolated black hole using your public light curves
>
> Dear KMTNet team,
>
> I used your public 2016 light curves of KMT-2016-BLG-1369 (= OGLE-2015-BLG-0142) together with Gaia DR4
> photometry and astrometry. The KMTNet coverage of the 2016 decline is what pins down the microlensing parallax;
> with Gaia's astrometric Einstein radius the lens is a dark object of about 5 solar masses. A note on the data:
> the pySIS Delta_flux column in these files correlates positively with magnitude, so I treated it as stored with
> inverted sign. The paper is attached, and I would welcome comments before I post it on arXiv.
>
> Best regards,
> Rajveer Kapoor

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

Uses only public Gaia data and a published Spitzer parallax, so it can be posted directly: arXiv (astro-ph.SR, source
in `paper_dr4/dist/`), then a journal such as *A&A* (research note), *MNRAS* or the Open Journal of Astrophysics.
It refers to the black-hole paper as a companion paper; post the two together.

## 4. Disclosure

All three papers acknowledge that the analysis software was developed with an AI coding assistant (Claude,
Anthropic) and that the author is responsible for the content. Most journals and arXiv require that such use be
disclosed; check each journal's current policy when submitting.
