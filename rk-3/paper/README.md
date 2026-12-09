# Paper: OGLE-2015-BLG-0142 / KMT-2016-BLG-1369

**Current version: `paper_v2.pdf`** — "The *Gaia* DR4 Einstein radius of OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 rests
on one contaminated scan". It **withdraws** the black-hole claim of version 1.

Version 1 called the lens a candidate black hole. The KMTNet team (C.-U. Lee, A. Gould, S. Dong) pointed out that the
*Gaia* Einstein radius depends on two transits of a single scan (2018 October 1) that are also photometric outliers.
Version 2 confirms this transit by transit, adds KMTNet 2015–2017 difference imaging, and finds a lens mass of
2.5 (0.6–4.7) M☉ (< 6.1 M☉ at 95%), which does not identify the lens. Details: `../LOG.md`, section 52.

| File | Status |
|---|---|
| `paper_v2.pdf` | Current. *Gaia* DR4 + KMTNet (pySIS 2016 from the KMTNet event page; 2015–2017 image stamps provided by the KMTNet team). No OGLE data. |
| `paper_noOGLE.pdf` | Same content as `paper_v2.pdf`, kept at this path because the version-1 link was shared. |
| `dist/arxiv_paper_v2.tar.gz` | arXiv source for version 2 (flattened TeX + figures; compiles with pdflatex). |
| `body.tex`, `paper_noOGLE.tex`, `paper_withOGLE.tex`, `make_figures.py`, `build/*_B.*` | Version 1 sources, **withdrawn**; kept for the record. |
| `paper_withOGLE.pdf` | Version 1 with OGLE EWS photometry. Never committed (OGLE asks to be contacted before publication use). |

The KMTNet light curves are not posted here: they were reduced from image stamps the KMTNet team provided, and are
available from the author with the team's agreement.

## Rebuilding version 2

```
# 1. KMTNet difference imaging, per site (stamps from the KMTNet team, unpacked into STAMP_DIRs)
python ../blackhole/kmt_dia.py DIA_DIR CTIO STAMP_DIR...      # likewise SAAO, SSO

# 2. Outlier tests on the Gaia DR4 epoch astrometry (leave-one-scan-out, Student-t, photometric agreement)
python ../blackhole/dr4_ml_astro_outliers.py <epoch_astrometry.csv> <chain.csv> <epoch_photometry.csv>

# 3. Parallax fit: Gaia (without the 2018-10-01 scan) + KMTNet pySIS 2016 + own DIA 2015
#    (without PYSIS_DIR it uses the own DIA for all seasons; SPLIT2015=1 splits 2015 from 2016-17)
PYSIS_DIR=<kmt pysis dir> python ../blackhole/dr4_ml_ob150142_kmtdia.py DIA_DIR <epoch_astrometry.csv> \
       ../results/blackhole/dr4/microlensing/OB150142_kmtdia_pysis2016

# 4. Figures and PDF
python make_figures_v2.py DIA_DIR ../results/blackhole/dr4/microlensing/OB150142_kmtdia_pysis2016 \
       <epoch_astrometry.csv> build <kmt pysis dir>
pdflatex paper_v2.tex && pdflatex paper_v2.tex
python make_arxiv.py paper_v2.tex dist/arxiv_paper_v2.tar.gz
```

The chains and logs of step 3 are in `../results/blackhole/dr4/microlensing/OB150142_kmtdia_*`.
