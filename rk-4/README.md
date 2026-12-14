# RK-4 · Which way does the light bend? A direction test of Gaia DR4 astrometric microlensing

**Status: analysis complete and paper written (2026-12-14).** Every step is recorded in [LOG.md](LOG.md).

A lens deflects its source's light *along* the lens–source trajectory, and the light curve alone fixes the direction of
that trajectory through the microlens parallax. Rotating the model trajectory on the sky therefore gives a null test
that the astrometric data cannot fake: a real deflection is strongest at zero rotation, while bad scans, blends and
calibration errors have no preferred direction relative to the lens. The 90° rotation also gives every event a
pure-noise measurement, which calibrates the errors.

RK-4 applies this test, together with leave-one-scan-out, Student-t and blend-shift checks, to the transit-level Gaia
DR4 epoch astrometry of 1,359 of the 1,360 catalogued microlensing events. It first verifies from first principles the
sign convention of the published Einstein radii θE.

## Results

- **Gaia's along-scan errors for microlensed sources are too small.**
  - Even with the excess noise and χ² rescaling, they need a further factor of 1.7 (G < 17) or 1.3 (fainter).
  - The catalogued θE uncertainties are a median 1.9 times too small.
  - 51 catalogued θE values are negative, which is unphysical, at more than 5σ.
  - The excess grows with the catalogue's own significance. Many moderate catalogue detections are correlated noise.
- **Real deflections are present, and point the right way.** Among events whose strongest calibrated signal exceeds
  4σ, 25 peak within 30° of the photometric trajectory, against 2.7 expected without lensing (about 22 real). This is,
  to my knowledge, the first detection of the *direction* of astrometric microlensing on a population of events.
- **Few catalogued Einstein radii are confirmed.** Of the 187 events with a catalogued θE above 5σ, only 15 (8%) pass
  every test. Twelve of them keep their deflection when their photometry is refitted independently. Apart from
  Izanamisia, their lens masses are 0.4–1.7 M☉: ordinary stars and white dwarfs.
- **One isolated black hole is confirmed: Izanamisia** (Gaia DR4 4511290951726598656).
  - It is a dark lens of 5.0 (4.0–6.3) M☉, with θE = 4.64 ± 0.63 mas at 7.4σ along its trajectory.
  - It survives every single-scan removal.
  - It is the second secure isolated black hole, after OGLE-2011-BLG-0462.
- **The other published black-hole candidates.**
  - Anubysia (3.6σ) and Asphodelysia (2.9σ) remain unconfirmed. Their strongest signals lie 40–60° off the trajectory.
  - Velysia (12.6 M☉), Acherysia (13.1 M☉), Nyxia, Arawnisia and Erebysia show no deflection along their own
    trajectories, so their published masses are not measurements.
  - None of the Gaia team's ten other dark-lens candidates is a black hole.
- **No new black hole.** The best-aligned new event (4102798575018377600) is a 3.5σ lens of about 1 M☉.
- **OGLE-2015-BLG-0142**, the black hole I claimed and then withdrew (rk-3, version 2), fails the same tests. This
  campaign also found that version 2 had misdated the contaminated scan: it is **2018 October 4**, not October 1.
  The date is now corrected in rk-3 (rk-3/LOG.md §53). Nothing else changes.
- **The results are robust.** An alternative error calibration in bins of both G and catalogued significance changes no
  verdict: Izanamisia is at 7.8σ, the direction excess at z > 4 is 17, and 13 of the 15 verified events stay verified.

## Papers

| What | File |
|---|---|
| Campaign paper: "Which way does the light bend? A direction test of Gaia DR4 astrometric microlensing confirms one isolated black hole and few of the catalogued Einstein radii" | [paper/rk4_direction_test.pdf](paper/rk4_direction_test.pdf); arXiv source [paper/dist/arxiv_rk4.tar.gz](paper/dist/arxiv_rk4.tar.gz) |
| The correction it builds on: "The Gaia DR4 Einstein radius of OGLE-2015-BLG-0142 / KMT-2016-BLG-1369 rests on one contaminated scan" (version 2) | [../rk-3/paper/paper_v2.pdf](../rk-3/paper/paper_v2.pdf); arXiv source [../rk-3/paper/dist/arxiv_paper_v2.tar.gz](../rk-3/paper/dist/arxiv_paper_v2.tar.gz) |

## Data products

| File | Contents |
|---|---|
| `results/verified_catalogue.csv` | The 15 verified events: θE along the catalogue trajectory, the independent refit, and joint lens masses |
| `results/population_tests_table.csv` | Every test statistic for every event, with the calibrated errors applied |
| `results/population_full.csv` | Raw (uncalibrated) per-event battery output for all 1,359 events |
| `results/error_calibration.json` | k(G), the error calibration used in the paper |
| `results/error_calibration_gz.json` | k(G, catalogued \|z\|), the robustness check |
| `results/calib_errors_full.csv` | The 90° rotation statistic w for every event |
| `results/candidates_cal/`, `gaialist_cal/`, `verified_cal/` | Photometric refits, astrometric battery, MCMC chains, joint posteriors and lens-light tests |
| `data/ztf/` | ZTF light curves from IRSA used in the refits |

## Reproducing

All code is in `code/`. Python 3 with numpy, scipy, pandas, h5py, astropy, emcee and matplotlib. Run it from `code/`.

```bash
python3 fetch_epochs.py ../data/priority_ids.csv ../data/epoch 8
```

```bash
python3 validate_conventions.py && python3 gaia_l3_repro.py
```

```bash
python3 population_audit.py ../results/population_full.csv 4
```

```bash
python3 calib_errors.py ../results/population_full.csv ../results/calib_errors_full.csv
```

```bash
python3 population_tests.py ../results/population_full.csv ../results/population_tests
```

```bash
CALIB_GZ=../results/error_calibration_gz.json python3 population_tests.py ../results/population_full.csv ../results/population_tests_gz
```

```bash
bash run_cal.sh
```

```bash
python3 make_numbers.py ../results/population_tests ../paper && python3 verified_refit_summary.py && python3 make_numbers.py ../results/population_tests ../paper
```

- `fetch_epochs.py` downloads the Gaia DR4 epoch HDF5 files from the Flatiron mirror. They take about 0.4 GB and
  are not committed.
- `validate_conventions.py` and `gaia_l3_repro.py` check the sign convention.
- `population_audit.py` runs the battery on every event.
- `run_cal.sh` runs the calibrated candidate refits from `results/cal_queue.txt`.
- The figures come from `fig_population.py` and `fig_candidates.py`. The paper builds with
  `pdflatex main.tex` (run twice) in `paper/`.

## Data policy

- Gaia DR4 data are from the ESA Gaia archive. The epoch data come through the Flatiron Institute mirror.
- ZTF light curves are from IRSA.
- No OGLE or KMTNet photometry is used or redistributed here. The OGLE-2015-BLG-0142 numbers that depend on KMTNet are
  quoted from rk-3.
