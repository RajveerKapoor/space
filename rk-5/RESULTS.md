# rk-5 results: checkpoint 1 (2026-12-15)

## Score against the goal

This is **a checkpoint**: neither (a), (b) nor (c) has been reached yet.

What has been reached: five pre-registered kill tests were run on real public data, and every gap in the map that a
quick test could reach is now closed. Together they reduce the solution space to two single-cause routes, and both
already fail the brief's own 2σ standard. That reduction is a candidate (c) statement. It becomes decisive only if the
early-time route is shown to fail with real CMB likelihoods together with the age constraint (§4).

## 1. The fact everything is tested against

Inverse distance ladder (rk-4 C9; DESI DR2 BAO + Pantheon+, free-form flat-FLRW H(z), r_d = 147.09 Mpc):
- M_B(geometry) = −19.425 ± 0.015;
- M_B(calibrators, SH0ES R22) = −19.253 ± 0.029;
- ΔM_B = 0.172 ± 0.033 (5.2σ).

Equivalently, the ladder needs r_d = 135.9 ± 2.0 Mpc.

## 2. What the kill tests removed

| Route that could remove ΔM_B | Test | Result |
|---|---|---|
| Any physics, geometry or SN systematic confined to z < z_min (local void, late ΔH(z), low-z SN offset) | K2: M_B from SNe at z > z_min only, z_min = 0.023 to 0.40 | ΔM_B = 0.172–0.181, **≥ 5.2σ at every z_min**. Killed. |
| SN population difference via host mass | K3: Hubble flow matched to the calibrator mass range; mass split | 0.154 ± 0.034 (4.6σ); split 0.033 mag. Killed. |
| Photometric zero-point offset between legacy and modern surveys (Nájera+ 2026) | G6: calibrators against Hubble flow **within** each photometric system | Δ_s = 0.17–0.23 in all six legacy systems. Legacy and modern Hubble-flow M agree to 0.03. Killed. |
| Residual standardisation error (colour/dust, stretch, mass step) | G7: covariate shift | Predicts +0.0014 ± 0.0020 mag against 0.172 needed. Killed. The binned arm was underpowered (a design flaw, recorded). |
| Progenitor-age / local-sSFR mismatch | G7b (**post hoc**, two-mode stretch model) | Calibrator and Hubble-flow young fractions match: 0.63 ± 0.12 vs 0.52 ± 0.06. The largest published step implies ≤ 0.02 mag. |

**Not ours (cited).** The following routes are already excluded in the literature, as listed in SOLUTION_SPACE.md §2:
- **ΔN_eff, SIDR, WZDR, varying m_e, modified recombination, ΛsCDM, iDM-DE, free reionization:** each ≥ 4σ in H0
  World Cup II (arXiv:2607.13283).
- **CMB-side and BAO-side systematics:** Planck, ACT and SPT agree; DESI agrees with SDSS.
- **CDDR violation:** wrong sign (§4 of the map).

## 3. What survives, and how badly

1. **Early-time physics that shrinks r_d to ≈ 136 Mpc** (EDE family; the scaling symmetry).
   - Best published joint fit: EDE at Q_DMAP = 2.51σ (World Cup II; not yet reproduced here).
   - Independently, every member of this class predicts t_U = A/H0 with A ≤ 0.955 ± 0.009 (K1, model-independent). At
     the ladder H0 that is 12.65–12.78 Gyr, 2.3–3.4σ below the oldest stars (2.27–2.44σ for the conservative pair GC-III
     and SH0ES R22).
   - Both numbers exceed the brief's 2σ bar, but neither is decisive. Allowing a 30% non-diluting component at
     z = 2.4 brings the age arm down to 1.2–2.0σ.
2. **An "invisible" calibrator-specific offset of 0.17 mag.** After K2, K3, G6 and G7 it would have to be uncorrelated
   with redshift, host mass, colour, stretch and photometric system. H0DN (arXiv:2510.23823) reports that replacing SNe Ia with galaxy-based
   indicators changes H0 by < 0.1 km/s/Mpc, at twice the uncertainty. So it cannot be SN-Ia-specific. It would have to sit in the primary distance scale, which
   rk-4 found consistent across three geometric anchors (DR4 zp −1.4 ± 6.4 µas) and three stellar indicators.

**Consequence.** No single-cause class in the map brings every dataset within 2σ. The cheapest remaining world is a
two-cause one: modest early-time physics giving H0 ≈ 70–71, plus a ≈ 0.05–0.09 mag ladder offset of the size of the
CCHP−SH0ES difference. This is an inference, not a demonstration.

## 4. Next angle (directive 5: a different method, not more of the same)

Make route 1's exclusion rigorous with real likelihoods. The plan:
1. Run CAMB EarlyQuintessence (axion-like EDE) with Planck 2018 lite + ACT DR6 lite + SPT-3G D1 (where obtainable) +
   DESI DR2 + Pantheon+ + the ladder.
2. Add the K1 age likelihood.
3. Report the global fit and Q_DMAP, with and without ages.

Pre-registration:
- **Success for (c)** ("no single cause"): EDE + ages gives Q_DMAP ≥ 3σ, or the ages arm alone exceeds 2σ at the EDE
  best fit with the ladder.
- **Kill** (EDE survives as a (b) candidate): Q_DMAP < 2σ including ages, and no dataset above 2σ.

## Reproduce

```
python rk-5/code/age_factor.py      # A = H0 t0 with the tail bound
python rk-5/code/age_squeeze.py     # K1 (+ cosmic chronometers)
python rk-5/code/kill_tests.py      # K2, K3
python rk-5/code/survey_offsets.py  # G6
python rk-5/code/g7_covariates.py   # G7
```

Data:
- DESI DR2 BAO and Pantheon+, in rk-4/data;
- CC from gitlab.com/mmoresco/CCcovariance, in rk-5/data/cc.

Outputs are in rk-5/results/.
