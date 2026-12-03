# Observing the RK-3 candidates online, for free

There is no free service where anyone can point a large telescope on demand and watch a transit live. There are
four free routes, though, and each fits some candidates. Expected significances per transit are from
`code/obsplan.py`, which assumes photon noise, scintillation and a red-noise floor. The floor is 250 ppm on the
transit-averaged depth for ≥ 1 m, 500 ppm for 0.4 m and 1,500 ppm for 0.15 m. Treat the numbers as optimistic upper
estimates. The full table is [observability_2026-12_to_2027-05.csv](observability_2026-12_to_2027-05.csv): every
predicted transit to 2027-06-01 that is entirely in astronomical night, with the target above 30°, at each site.

## 1. TESS itself (free, online, no account)

TESS data become public a few weeks to months after each sector.

| Candidate | Sectors so far | Sectors after the search | Future sectors (tess-point) |
|---|---|---|---|
| GJ 3426 | 20, 47, 60 | none | none in the known schedule (to ~S130) |
| LP 409-42 | 42, 43, 70, 71 | none | none |
| TIC 30438054 | 37, 64 | **101, 102: predicted transits recovered** | — |
| TIC 219066321 | 25, 51, 52, 78, 79 | — | **117, 124, 130, 131** (2027–28) |
| TIC 257023960 | 14–76 | **83** | 119–121, 125–128 (2027) |
| TIC 198554292 | 15–78 | **82, 85** | 121, 123, 127–130 |
| TIC 444060135 | 16–78 | — | 122, 123, 128, 130 |

The two best candidates, GJ 3426 and LP 409-42, will not be re-observed by TESS in the published schedule, so
confirming them needs ground-based telescopes.

## 2. Free robotic telescopes

| Route | Telescopes | Access | Which candidates it can detect |
|---|---|---|---|
| **NASA Exoplanet Watch** (<https://exoplanets.nasa.gov/exoplanet-watch/>) | MicroObservatory 0.15 m (Arizona), GORT 0.36 m (Sonoma), LCO through its Global Sky Partner status | Free; observations requested through the project | 0.15 m: only TIC 219066321 (SNR ~3.5). 0.36 m: TIC 219066321 (~9), 4301086 (~7). GJ 3426: no (≤ 1.6). |
| **MicroObservatory DIY Planet Search** (<https://pweb.gws.cfa.harvard.edu/research/diy-planet-search>) | 0.15 m, web-browser control | Free, anyone | TIC 219066321 only |
| **Las Cumbres Observatory, Global Sky Partners** (<https://lco.global/education/partners/>) | 0.4 m network on 6 sites, plus 1 m and 2 m | Free for accepted education partners; needs a free LCO Observing Portal account and an application | 0.4 m: 444060135 (~14), 219066321 (~10), 4301086 (~8), 52176526 (~7), 30438054 (~7), LP 409-42 (~4). 1–2 m: LP 409-42 (7–9), GJ 3426 (~3 per transit). |
| **ExoClock Unlocked** (UCL/Ariel, <https://www.ucl.ac.uk/mathematical-physical-sciences/news/2025/oct/exoclock-unlocked-2026-citizen-science-opportunity>) | LCO telescopes | Free; application, with monthly online training | Programme targets are known planets, so unlikely to take new candidates, but it is good training |
| **Skynet** (<https://skynet.unc.edu/>) | PROMPT 0.4 m at CTIO, and others | Free through its self-paced courses | TIC 30438054 (~7) |

Paid services (iTelescope, Slooh, Telescope Live, which has a one-week free trial) give on-demand access to
0.1–0.7 m telescopes.

## 3. The professional route: a community TOI on ExoFOP (free)

Submitting a candidate to ExoFOP-TESS (<https://exofop.ipac.caltech.edu/tess/>) as a **community TOI (CTOI)** puts
it in front of the TESS Follow-up Observing Program (TFOP). TFOP's members operate 0.3–4 m telescopes worldwide and
take high-resolution images and spectra of promising CTOIs. For GJ 3426 this is the realistic way to get the 1 m+
photometry and the adaptive-optics image it needs. Submission needs a free ExoFOP account in the submitter's own
name.

**ExoFOP's rule as of December 2026** (<https://exofop.ipac.caltech.edu/tess/candidate_help.php>): new community
candidates can be uploaded only once they are published in a refereed journal (the paper's URL is a required
field), after a one-time "Published Candidate Upload Request" for upload rights. RNAAS no longer takes notes that
present TESS planet candidates found with open data and standard tools. So the order is: submit the planet paper
(`../../paper_planets/hz_candidates.pdf`) to a journal, then upload once it is accepted.

The upload file is ready in ExoFOP's bulk format:
[../../paper_planets/build/params_planet_TEMPLATE_001.txt](../../paper_planets/build/params_planet_TEMPLATE_001.txt)
(`paper_planets/ctoi_file.py`). It holds all nine candidates with posterior ephemerides, mid-transit depths, T14,
impact parameters, radius ratios, a/R*, radii, insolations and fitted stellar densities. Replace `TAG` and
`PAPER_URL`, rename it `params_planet_YYYYMMDD_001.txt`, and re-check that no TOI or CTOI has appeared on these
stars. **It has not been submitted**; that is the account owner's decision. The older
[ctoi_candidates_draft.csv](ctoi_candidates_draft.csv) (five candidates, box-search depths and durations) is kept
for the record.

## 4. Joining TFOP SG1 yourself

TFOP accepts amateur members with their own (or rented) telescopes: <https://tess.mit.edu/followup/apply-join-tfop>.
The AAVSO exoplanet course is the usual entry point.

## The best upcoming windows (full transit at night, target above 30°)

| Candidate | Depth | Best windows (UTC, ±1σ timing) | Minimum telescope |
|---|---:|---|---|
| **GJ 3426** | 860 ppm | **2026-12-02 13:31** (Haleakala), 2027-01-13 21:45 and 01-28 00:30 (Teide), 02-11 03:15 and 02-25 06:00 (McDonald), 03-11 08:45 (Haleakala); ±0.5 h | 1–2 m, and several transits combined (SNR ~3 each) |
| **LP 409-42** | 2,400 ppm | **2026-12-03 20:11** (SAAO), **2026-12-25 07:48** (Haleakala); ±0.35 h | 1 m (SNR ~7); 0.4 m marginal (~4) |
| TIC 30438054 | ~5,800 ppm | 2027-03-20 06:04 (CTIO), 03-27 15:25 (Siding Spring), 04-04 00:45 (SAAO), 04-18, 04-26, 05-03; ±1.4 h | 0.4 m (~7) |
| TIC 52176526 | ~5,650 ppm | 2026-12-21 09:06 (Haleakala); ±0.7 h | 0.4 m (~7) |
| TIC 219066321 | ~8,200 ppm | 2027-03-10 14:49 (Haleakala), 04-10 07:22 (McDonald), 05-10 23:56 (Teide), 05-26 08:12; ±0.3 h | 0.36–0.4 m (~9–10); MicroObservatory marginal |
| TIC 4301086 | ~9,000 ppm | 2026-12-18 09:59, 2027-01-06 10:12, 01-25 10:26, 02-13, 03-04 (McDonald/Haleakala); ±0.2 h | 0.4 m (~8) |
| TIC 444060135 | ~15,000 ppm | 2027-02-08 13:54 (Haleakala), 05-30 22:33 (Teide); ±0.26 h | 0.4 m (~14) |
| TIC 257023960 | 2,200 ppm | 2027-04-25 11:29 (Haleakala); ±1.4 h | 2 m (~8); TESS returns in 2027 |
