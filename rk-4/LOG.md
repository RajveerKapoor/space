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

## 7. GaiaDR3-ULENS-023: a neutron-star candidate, retracted (code/candidate_audit.py with GAIA_XP, trajectory_grid.py, lens_light.py, luminous_lens_test.py)

- **Identity.** Gaia DR4 6059816980526317568 (G = 16.0, l = 302.3°, b = +4.0°) is GaiaDR3-ULENS-023 in the DR3
  microlensing catalogue (Wyrzykowski et al. 2023; VizieR J/A+A/674/A23, CfA mirror).
  - It peaked on 2016-12-04 at A ≈ 33.
  - It was never a Gaia Science Alert (I/358/scalerts empty) and has no TNS entry within 10″. The TNS search does
    find Gaia18bmt and Gaia18cov, so the empty result is real.
  - It is not on the Gaia DR4 team's dark-lens list. Kruszyńska et al. (2024) analysed it with OGLE and ASAS-SN
    photometry, without θE, and did not list it as a dark-lens candidate.
- **Why the catalogue missed it.** The DR4 parallax model (paczynski2) has no blending and gives π_E = 0.27, so
  the catalogue θE of 1.25 mas implies ≈ 0.6 M☉. The no-blend model is wrong for this event:
  - with source and blend fluxes free in G, BP and RP, the no-blend fit is worse by Δχ² = 1,456 (u0 < 0) and
    1,739 (u0 > 0), with errors rescaled;
  - the catalogue's own blended, no-parallax model (paczynski1) gives f_s,G = 0.43.
- **Photometric trajectory**, fitted on Gaia G+BP+RP (`results/xp_cal/`):
  - π_E = 0.152 ± 0.002 (u0 > 0) or 0.166 ± 0.002 (u0 < 0); tE = 146 or 139 d; u0 = ±0.030;
  - f_s = 0.54 in G, BP and RP alike, so the blend has the source's colour;
  - branch probabilities 0.60 / 0.40.
  - Independent check, the Kruszyńska et al. (2024) fit with Gaia DR3 + OGLE I + ASAS-SN V: (π_EN, π_EE) =
    (−0.05, 0.16) ± 0.01, tE = 136 ± 6 d, u0 = 0.03, f_b = 0.40. This agrees with mine. I use their published
    numbers only, not the OGLE data.
- **Astrometry.** θE = 2.30 ± 0.42 mas (u0 > 0) or 2.22 ± 0.41 mas (u0 < 0), 5.5σ with k(G) and with k(G,|z|).
  - φ_best = 0: the signal peaks exactly along the trajectory.
  - Leave-one-scan-out range 2.1–2.4 mas.
- **Mass.**
  - DR4 photometry + astrometry: M = 1.86 (1.48–2.24) M☉ for u0 > 0, 1.65 (1.31–1.98) for u0 < 0.
  - Kruszyńska π_E + DR4 astrometry: 1.54 (1.19–1.91) and 1.62 (1.26–2.02) (`results/ulens023/`).
  - For u0 < 0 the DR4 photometric best fit sits exactly at the ground π_E (Δχ² = 0).
- **Lens light** (A_G ≤ 1.77 = 1.3 × SFD; π_S = 0.283 ± 0.070 mas from DR4):
  - D_L = 1.6 (1.4–1.9) kpc. A main-sequence lens of that mass would have G ≈ 15.1–15.4, brighter than the whole
    blend (G ≈ 16.86).
  - P(MS allowed) = 0.08 (u0 > 0) / 0.13 (u0 < 0); P(dark and M > 1.4 M☉) = 0.89 / 0.77, about 0.84 weighted.
- **Caveat.** An unresolved close binary of two similar K dwarfs is faint enough to hide in the blend: allowed in
  68 % / 83 % of draws.
  - At u0 = 0.03 such a binary would perturb the peak unless its separation is ≲ 0.1 θE ≈ 0.3 AU.
  - DR4 has one point at A ≈ 33, 0.7 d after t0, that fits the single lens to 0.8σ. The ground light curve also
    fits a single lens.
- **Measured extinction** (`data/ext/gaia_dr3_gspphot_6059816980526317568_6arcmin.csv`, 2,862 DR3 stars within 6′;
  `lens_light.py` with `AG_FIELD`, `AG_PCT=84`):
  - Field stars at 1.5–1.7 kpc have A_G ≈ 0.3 (median). The 84th-percentile profile, forced to rise with distance,
    gives A_L ≈ 0.6 at D_L.
  - P(single MS lens allowed) = 0.03 / 0.05. P(twin K-dwarf binary allowed) = 0.42 / 0.55 (97.7th percentile:
    0.56 / 0.72).
- **No counterpart within 15′:** ATNF pulsars, 4FGL, CSC, 4XMM, 2SXPS (HEASARC TAP).
  - The nearest eRASS1 source is 143″ away; 2RXS has one source 15′ away.
  - At 1.6 kpc: L_X ≲ 2 × 10³¹ erg/s. That excludes accretion or a young cooling NS, not an old NS.
- **Kinematics** (`code/lens_kinematics.py`, `results/ulens023/kinematics_{p,m}.json`):
  - μ_rel,geo = 5.8 mas/yr along π_E. The heliocentric correction is π_rel v⊕,⊥, with v⊕,⊥ = (−2.95 E, 5.19 N) AU/yr.
  - Adding μ_S(DR4) = (−6.70, −0.85) gives μ_L ≈ (−2.2, −0.6) mas/yr. A circular orbit at D_L gives (−7.4, −0.8).
  - v_pec,⊥ = 39 (34–44) km/s. The same calculation for the source gives 8 km/s.
  - NS birth kicks projected on the sky give v⊥ below the 84th percentile in 1.4 % (Hobbs+05, σ = 265) or 7 %
    (Verbunt+17 bimodal) of cases. The likelihood ratio, star (σ⊥ = 30) vs NS, is 7–33.
- **Literature.**
  - Neither arXiv:2612.04044 (DR4 catalogue; Table 3 lists 17 NS and 11 BH mass candidates) nor arXiv:2612.06217
    (Kaczmarek+, the 28 remnant candidates) lists 6059816980526317568.
  - Kaczmarek+ state that NS masses have so far come only from binaries.
- **Binary-lens test** (`code/binary_peak_test.py`, `binary_peak_inspect.py`; `results/ulens023/binary_peak*.json`):
  - Data: Gaia G/BP/RP plus the public ASAS-SN V light curve (`data/asassn/ulens023_AP53935397.csv`, 178 points,
    peak sampled at −4.5, −3.5, +4.5, +6.5 d). Gaia has one point at +0.7 d.
  - Point-source binary lens (Witt & Mao 1995 quintic, batched companion matrices). Validated: s → 0 reproduces the
    single lens to 1e-4, and the wide-binary limit reproduces a single lens of one component.
  - Grid: q = 1 and 0.5; s = 0.02–1.0; 12 orientations; t0, u0, tE, π_E refitted; error scales fixed at the single
    lens; no clipping within 25 d of the peak.
  - Results (min Δχ² over orientation, binary − single):

    | s | p, q=0.5 | p, q=1 | m, q=0.5 | m, q=1 |
    |---|---|---|---|---|
    | 0.10 | −8.3 | −6.4 | −2.1 | −2.4 |
    | 0.14 | −15.2 | −9.3 | −3.1 | −3.3 |
    | 0.20 | −3.4 | +21.4 | +8.5 | +23.0 |
    | 0.30 | +531 | +565 | +247 | +547 |

  - The −15 improvement comes entirely from three ASAS-SN points at −3.5, −4.5 and +4.5 d (single-lens residuals
    +2.6, +2.1, −2.2σ). Without the ASAS-SN points within 10 d of the peak, Δχ² = +0.4. Not significant.
  - Allowed: s ≲ 0.2, i.e. a ≲ 0.7 au, P ≲ 165 d. A q = 0.5 pair (1.1 + 0.6 M☉) is too bright with the measured
    extinction, so only near-twins survive.
  - With ASAS-SN included, π_E = 0.155 (p) / 0.168 (m), so M = 1.83 M☉ (p). This confirms the parallax with public
    ground data.
- **Verdict (revised).** A dark lens of 1.3–2.2 M☉, missed by the catalogue. A neutron star needs a weak natal kick.
  A close (P ≲ 50 d) near-twin K-dwarf binary is not excluded, and a super-Chandrasekhar double white dwarf is a
  rarer option. A neutron-star candidate, not a confirmed neutron star and not a black hole.
  - Decisive follow-up: densely sampled peak photometry (ground archives), AO imaging once the lens and source
    separate (μ_rel,hel ≈ 4.5 mas/yr), and DR5.
- **Luminous-lens test: the neutron-star claim is retracted** (code/luminous_lens_test.py →
  results/ulens023/luminous_lens.json).
  - The flaw. The lens-light test above asked whether a main-sequence star *with the dark-lens θE* would fit in
    the blend. That is not self-consistent. If the blend light comes from the lens, the light centroid moves by
    θE u g(u), with g(u) = [fs A (u²+3)/(u²+2) + fb]/(fs A + fL + fb) − (fs + fb) and fs + fL + fb = 1. For fL = 0
    this is the diluted template used throughout (checked: maximum difference 1.4e-15). For fL > 0 the shift near
    the peak is larger, so the same data need a smaller θE.
  - All blend light from the lens, θE free: θE = 1.68 ± 0.34 mas (p) / 1.65 ± 0.33 (m), Δχ² = −0.9 against the
    dark fit (2.30 ± 0.47 / 2.22 ± 0.45).
  - Fully self-consistent main-sequence lens (no free parameter): M → θE = κ M π_E → D_L → G_L through the
    measured field extinction (median, 84th, 97.7th percentiles) → fL. Best: M = 0.95–1.2 M☉, D_L = 1.8–2.1 kpc,
    G_L = 16.9–17.4, fL = 0.27–0.42 (most of the blend). Δχ² = −0.7 to +1.6 against the dark lens. Not
    distinguishable.
  - The colour agrees: a 1.1 M☉ dwarf behind the field extinction has BP−RP ≈ 1.21; the blend has 1.20.
  - Its 39 km/s transverse velocity is ordinary for a thin-disc star; no X-ray, γ-ray or pulsar counterpart was
    expected.
  - **Verdict (final).** GaiaDR3-ULENS-023 is fully consistent with an ordinary ~1.1 M☉ main-sequence star that
    supplies most of the blend light. The dark-lens / neutron-star claim does not survive and is withdrawn from
    the paper. What remains is methodological: a dark-lens claim for a blended event must fit the luminous-lens
    centroid self-consistently, not test the brightness of a star with the dark-lens θE.
  - Anubysia (5254312773454650880, m branch, field extinction from its own 6′ GSP-Phot sample): a self-consistent
    luminous main-sequence lens of 1.15–1.7 M☉ fits within Δχ² = 0.5–2.7, so even a real deflection would not
    establish a black hole. Izanamisia and Asphodelysia have fs ≈ 1.27 (no blend light), so their conclusions do
    not change.

## 7b. Blended rescan of all events with a deflection above 3σ, and the one new lead (code/xp_scan_summary.py, vet_posterior.py, luminous_posterior.py, neighbour_test.py)

- **Rescan** (`results/xp_scan/`, summary in `results/xp_scan/summary.csv`): all 117 events with a physical
  deflection above 3σ refitted from Gaia G, BP and RP with separate source/blend fluxes per band.
  - 108 have a physical blended solution (9 have none with Gaia data alone); 38 keep θE ≥ 3σ along it.
  - Mass change from the catalogue trajectory: median factor 1.06 (16–84 %: 0.65–1.74); 1.30 for the 7 strongly
    blended ones (fs,G < 0.8). π_E blended/catalogue: median 1.04. Blending does not hide a population of heavy lenses.
  - Above 2 M☉: Izanamisia (5.2), Arawnisia (2.9), 1824543515127797376 (2.4), Anubysia (2.1).
  - Arawnisia: the Gaia-only blended solution (tE ≈ 3600 d, fs ≈ 0.1) is a degeneracy; its ZTF light curve gives
    tE ≈ 80–85 d, fs ≈ 1.2 and no deflection (results/candidates_cal).
- **1824543515127797376** (RA 296.5278, Dec +18.5294; l = 55.6, b = −3.1; G = 17.8). In neither arXiv:2612.04044 nor
  arXiv:2612.06217. Flagged in rk-3 as degenerate (M 1.7 or 3.2).
  - Public ZTF light curve (IRSA; 83 r + 50 g points, 2018–2025) covers the event (peak 2019 July, +0.45 mag in r).
  - Gaia G/BP/RP + ZTF (candidates_cal): u0 < 0 branch preferred (0.74). With the MAP source fraction for every draw
    (as candidate_audit does) M = 3.3 (1.9–6.2) M☉.
  - The source fraction is poorly constrained (0.15–1.17), so the dilution must follow each draw: vet_posterior.py.
    Then M = 7.1 (3.4–14.4) M☉ (u0 < 0), P(M > 3) = 0.88; best draws: fs ≈ 0.55, tE ≈ 97 d, π_E ≈ 0.07,
    θE = 4.7 ± 1.2 mas (z = 4.3), Student-t 4.0, blend-shift 4.6 ± 1.1.
    Controls with the same script: Izanamisia 5.2 M☉ at z = 7.4 (LOO 4.6 ± 0.6); ULENS-023 1.85 M☉ at z = 5.45.
  - Posterior luminous-lens test (luminous_posterior.py; validated on ULENS-023: Δχ² = +0.2, M = 1.1, as before):
    a luminous main-sequence lens fits worse by Δχ² = 4.4 (u0 > 0) to 7.5 (u0 < 0).
  - **But it is not a candidate.**
    - The photometric posterior leaves the trajectory direction unconstrained (α spans the full circle); the
      astrometry chooses it, so the direction test has no power.
    - One scan (t = 3622, two transits, A ≈ 1.1) carries 43 % of the signal; without it θE = 3.2 ± 1.4.
    - A DR3 star (1824543515127797248, G = 18.47, no BP−RP) lies 1.49″ away at PA 83°. In the t = 3622 scan it is
      0.16″ from the source along scan and 1.48″ across, i.e. 0.4″ beyond the across-scan window edge, where its
      light can leak in. Source flags: ipd_gof_harmonic_amplitude 0.44, ipd_frac_high_gof 18 %, two multi-peak
      transits, astrometric excess noise 0.25 mas.
    - A leak model (AL offset of the neighbour / source flux, leaked fraction k0 + k1 cos2ψ + k2 sin2ψ + k3 cos4ψ +
      k4 sin4ψ) with no lensing improves χ² by 14.9, against 14.2 for the lens (neighbour_test.py,
      results/vet/). Lens given leak: 11.6.
  - Verdict: no new heavy dark lens. The lead cannot be separated from a neighbour artefact with DR4; DR5 (more
    epochs after the event) can test it.

## 8. Gaia Science Alerts with ground-based parallaxes (code/wicker_dr4.py, trajectory_grid.py)

- Wicker et al. (2026, arXiv:2611.24561) fitted ground + Gaia light curves of 56 GSA events from 2017–2019. Their
  Tables 3–5 are in `data/ext/wicker2026_table3to5.json`; the DR3 cross-match (IRSA TAP, 1.4″) is in
  `data/ext/wicker2026_dr3_xmatch.json`. 42 of the 56 are in gaiadr4.vari_microlensing.
- **Gaia18bmt** (5892248423489188352, verified, θE = 0.76 ± 0.16 mas):
  - The ground-based π_E = 0.03 ± 0.02 would make it a 2.8 (1.4–6.3) M☉ lens.
  - But Gaia's own G photometry (130 points; baseline stable to 0.003 mag per season) rejects that trajectory by
    Δχ² = 81 / 75 (u0 > 0 / u0 < 0), with t0, u0 and tE re-optimised. It prefers π_E = 0.23 ± 0.02 and so
    0.42 M☉. The asymmetry is in the wings (0.026 mag between −76 d and +79 d).
  - Along the published trajectory the DR4 θE is −0.4 ± 0.3 mas. The astrometric direction matches Gaia's π_E
    direction.
  - Unresolved without the ground photometry, so Gaia18bmt is not a remnant candidate.
- **Gaia18dif:** θE = −0.35 ± 0.60 mas with π_E ≈ 0.09–0.10, so it is not a black hole.
- **Gaia17bdk, Gaia18cik:** no detection.
- **Gaia19dae** (= Arawnisia): the ground π_E (0.16–0.24) confirms it is not a black hole.
- **Gaia18ajz** (Howil et al. 2025, not in the DR4 catalogue; epoch data fetched from the Flatiron mirror):
  - The Gaia + ZTF fit gives tE ≈ 296 d and π_E = 0.17, and θE = 1.6 ± 3.7 mas (`results/alerts_cal/`).
  - A ~5 M☉ lens would need ~7 mas, so it cannot be tested. An ~11 M☉ lens would need ~15 mas and is 3.7σ away.

## 9. Data notes

- Epoch HDF5 files come from the Flatiron mirror (`code/fetch_epochs.py`, generic User-Agent). They are not
  committed (`.gitignore`).
- ZTF light curves come from IRSA (`data/ztf/`). Extinction is from the IRSA DUST service (SFD).
- OGLE and KMTNet photometry are not used or redistributed.
