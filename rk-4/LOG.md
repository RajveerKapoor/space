# RK-4 research log: direction test of Gaia DR4 astrometric microlensing

Campaign started 2026-12-14. Goal: a transit-level, sign- and direction-verified audit of every Gaia DR4
astrometric microlensing Einstein radius and of the published isolated black-hole candidates. The withdrawn
OGLE-2015-BLG-0142 claim (rk-3, version 2 of 2026-12-09) is folded in as the case study that showed the failure mode.

## 1. Conventions (code/validate_conventions.py, code/gaia_l3_repro.py)

- Microlensing geometry follows the geocentric formalism of Gould (2004) for an observer at L2, with the Earth
  ephemeris scaled by 1.01.
  - Source position relative to the lens: u = τ m̂ + β n̂, with m̂ = π_E/|π_E|.
  - Dark-lens centroid shift: θ_E u_SL/(u² + 2), with u_SL = −u_LS. A physical lens has θ_E > 0.
- Parallax factors computed as −(observer · AL direction) match Gaia's published AL parallax factors
  (correlation 0.999997).
- A two-image centroid simulation matches the model to ≤ 0.0009 mas.
- Gaia's L3 θE is reproduced along Gaia's own L2 trajectory for 68 test events:
  - correlation 0.87; same sign in 97%; flipping u0 changes the sign in 22%.
  - The catalogue therefore uses the physical sign, and its negative values are unphysical.

## 2. Population battery (code/population_audit.py, code/population_tests.py)

- Per event and per u0 branch, along Gaia's L2 trajectory:
  - weighted least-squares θE;
  - Student-t fit (ν = 4);
  - leave-one-scan-out (scans are transits less than 0.5 d apart);
  - blend-shift nuisance fit;
  - rotation scan z(φ), every 10°, with the expected pure-signal curve z(0) C(φ).
- Direction test: φ_best (the angle of the strongest signal in either branch) is counted in a ±30° signal window.
  Three control windows of the same width (centred on 90°, 180° and 270°) estimate the false positives empirically.
- Events with π_E = 0 in the catalogue get only a direction-free z_max.

## 3. Error calibration (code/calib_errors.py), the key correction

- The 90° rotation gives w = (z(90) − z(0) C(90)) / sqrt(1 − C(90)²). If the errors are right, w ~ N(0,1) for
  every event, whatever its true θE.
- The robust scatter of w is 1.41, not 1:
  - G < 17: 1.7;
  - G > 17: 1.3;
  - without the excess noise: 1.52.
- Interpretation: residuals correlated on the weeks-to-months timescale of a lensing template (for example attitude
  or calibration errors shared by consecutive scans), which a per-transit χ² cannot see.
- Calibration k(G) is stored in `results/error_calibration.json`. It comes from the first 1,010 events (842 with a
  direction) and is applied on top of the excess noise and the χ² rescaling.
- Independent check: after calibration, the negative half of the both-branch z distribution has scale 0.99 on the
  first 1,010 events and 0.88 on all 1,359.
- Out-of-sample check (2026-12-14, full sample of 1,359 events):
  - The epoch data were downloaded in order of decreasing catalogued |θE/σ|, so the last 349 events (306 with a
    direction) all have catalogued |z| < 0.9.
  - Their raw w scatter is 1.16, and the frozen k(G) over-corrects it to 0.86.
  - The excess depends on catalogued |z| (`code/calib_gz.py`, `results/error_calibration_gz.json`). For G > 17 it is
    1.13 at |z| < 1, rising to 1.63 at |z| = 5–10, and 1.20 above 10. Bright sources sit at 1.5–2.0 throughout.
  - Interpretation: correlated noise inflates both the catalogued z and the perpendicular w. Many moderate catalogue
    detections are noise.
- Robustness: every test was repeated with k(G, catalogued |z|) (`results/population_tests_gz*`).
  - Direction-test excess at z_max > 4: 17, against 22.
  - Verified: 17 events (13 in common with the 15).
  - Izanamisia 7.8σ, Anubysia 3.9σ, Asphodelysia 2.3σ, 4102798575018377600 3.0σ.
  - No verdict changes. The paper uses k(G) and quotes the alternative.
- Before the calibration, my verified list had 28 events and the new candidate 4102798575018377600 was at 6.3σ. With
  calibrated errors the list has 15 events and that candidate is at 3.5σ. All numbers in the paper are calibrated.

## 4. Black-hole candidates (code/candidate_audit.py, code/lens_light.py, code/mode_compare.py)

- Method:
  - photometric refit (Gaia G, plus ZTF where available), both u0 branches, emcee;
  - the astrometric battery along the MAP trajectory;
  - a joint posterior from importance weighting by the calibrated astrometric likelihood (θE ≥ 0, flat prior);
  - a lens-light test against the blend flux, with the full SFD extinction × 1.3.
- Final verdicts (calibrated; runs in `results/candidates_cal/`):
  - **Izanamisia**: confirmed at 7.4σ; M = 5.0 (4.0–6.3) M☉; dark.
  - **Anubysia**:
    - 3.6σ along the u0 < 0 standard-mode trajectory; drops to 1.5σ with the blend-shift term;
    - the extreme-blending photometric mode (tE ≈ 3000 d) is disfavoured by the astrometry;
    - M = 4.4 (3.2–5.9) if real. Unconfirmed.
  - **Asphodelysia**: 2.9σ; M = 4.4 (2.5–7.5) if real. Unconfirmed.
  - **Not detected** along their own trajectories:
    - Velysia (published 12.6 M☉) and Acherysia (13.1 M☉): the signal is 45–110° off-axis;
    - Nyxia and Arawnisia (ZTF19aavnrqt): off-axis;
    - Erebysia: single-scan dependent.
  - **Gaia's list**:
    - Donnisia's θE (2.9 mas along the refitted trajectory) drops to 0.9 without one scan; Gaia+ZTF give
      π_E ≈ 0.55, so M ≈ 0.6 M☉;
    - Tartarysia and Hecatysia are sub-solar because of their large π_E;
    - Balorysia's preferred branch gives a negative θE;
    - the others are not detected.
- Earlier uncalibrated runs (`results/candidates/`, `candidates_fs05/`, `newcand*/`, `verified_refit/`) are
  superseded and are not committed (`.gitignore`).

## 5. New events

- **4102798575018377600** (G = 17.0, peak 2019-03):
  - an aligned deflection, θE = 2.0 ± 0.6 mas (u0 > 0) or 2.5 ± 0.7 mas (u0 < 0), but only 3.5σ calibrated;
  - Gaia+ZTF photometry gives π_E ≈ 0.35 (0.20–0.57), and the joint posterior gives M ≈ 0.9–1.0 (0.4–1.8) M☉;
  - consistent with an ordinary star or a white dwarf, so not a black hole; worth re-checking with DR5.
- **4063542745780904448** (G = 19.6): θE ≈ 18 mas along Gaia's trajectory, but my photometric refit gives a very
  different trajectory (tE ≈ 33 d, π_E ≈ 2.3) along which there is no deflection. Not credible.

## 6. OGLE-2015-BLG-0142

- Fails the battery: the leave-one-scan-out minimum is at the 2018-10-04 scan, and z(0) = 1.6 (calibrated).
- The scan date: Gaia time 3198.1 d after J2010.0 is JD 2458395.6, i.e. 2018 October 4. rk-3 v2 had written
  October 1, a date-conversion error. It is now corrected there (rk-3/LOG.md §53).
- This is consistent with the version-2 correction (rk-3/paper/paper_v2.pdf). Its numbers are quoted in the campaign
  paper, not re-derived.

## 7. Data notes

- Epoch HDF5 files come from the Flatiron mirror (`code/fetch_epochs.py`, generic User-Agent). They are not
  committed (`.gitignore`).
- ZTF light curves come from IRSA (`data/ztf/`). Extinction is from the IRSA DUST service (SFD).
- OGLE and KMTNet photometry are not used or redistributed.
