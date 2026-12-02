# Paper: OGLE-2015-BLG-0142 / KMT-2016-BLG-1369, a candidate isolated black hole

Two versions of the same short paper:

| File | Data | Purpose |
|---|---|---|
| `paper_noOGLE.pdf` | *Gaia* DR4 + KMTNet 2016 | Publishable. Both data sets permit publication: *Gaia* with the standard acknowledgement; KMTNet 2016 data are released under its data policy. OGLE appears only as the public event name. |
| `paper_withOGLE.pdf` | *Gaia* DR4 + OGLE EWS + KMTNet 2016 | **Draft for the OGLE team.** OGLE EWS photometry is "for informative purposes"; OGLE asks to be contacted before it is used in publications. Do not post this version without their agreement. |

The two differ only in data, numbers and framing. The text lives in `body.tex`; `paper_noOGLE.tex` and
`paper_withOGLE.tex` set the version-specific values; `preamble.tex` holds the layout.

## Rebuilding

The figures and numbers come from `make_figures.py` (version `A` = with OGLE, `B` = without), which needs:
- the MCMC chains, saved as CSV in `../results/blackhole/dr4/microlensing/`;
- *Gaia* DR4 epoch photometry and astrometry (DataLink);
- KMTNet pySIS files;
- for version A only, the OGLE EWS `phot.dat`.

```
python make_figures.py B <gaia_kmt_chain.npy> none <kmt_dir> <epoch_astrometry.csv> build
python make_figures.py A <ogle_gaia_kmt_chain.npy> <ogle phot.dat> <kmt_dir> <epoch_astrometry.csv> build
pdflatex paper_noOGLE.tex && pdflatex paper_noOGLE.tex
pdflatex paper_withOGLE.tex && pdflatex paper_withOGLE.tex
```

The fits themselves are `../blackhole/dr4_ml_multi.py` (Gaia + KMTNet) and `../blackhole/dr4_ml_ob150142.py`
(with OGLE), both run with `BLEND_FLOOR=0.5`. The research log is `../LOG.md`, section 49.
