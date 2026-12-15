# Anchor-independent H0 rulers (compiled 2026-12-15)

Data: `rulers.csv` (41 rows), `epm_vs_ladder.csv` (18 rows). All numbers checked against arXiv abstracts or full texts ("secondary" = checked via a later paper quoting them). † = systematic adopted here, not by the authors. Asymmetric errors are symmetrised.

## Best value per class

| Class | Adopted value | Basis | arXiv |
|---|---|---|---|
| 1 Masers (5 MCP galaxies, no NGC 4258) | 71.6 ± 3.65 ± 1.5† → **71.6 ± 4.0** | Spot-level re-fit, Manticore velocities. Reanalyses span 69.0–73.9 with the peculiar-velocity treatment. | 2609.17684 (2001.09213, 2608.06247, 2010.01119) |
| 2 SN II tailored EPM | 74.9 ± 1.9 ± 1.9† → **74.9 ± 2.7** | No numeric systematic; the authors call it "comparable to or less than" the statistical error. | 2411.04968 |
| 3 Time delays | TDCOSMO-2026 71.1 +2.4/−2.3 ⊕ lensed SNe 68.9 ± 2.8 → **70.2 ± 1.8** | Refsdal 66.6 +4.1/−3.3, H0pe 75.7 +8.1/−5.5, Encore 66.9 +11.2/−8.1, SN 2025wny 70.8 +8.2/−6.1 | 2610.14881, 2305.06367, 2403.18902, 2509.12301, 2608.28427 |
| 4 GW sirens | GWTC-5.0 + GW170817 **71.7 +9.4/−7.5** | Dark sirens alone 68.8 +14.2/−13.2; Ω_m fixed at 0.3065 | 2605.27227 |
| 5 SZ + X-ray | **67.3 +21.3/−13.3** | Includes the X-ray temperature calibration; Kozmanyan's 67 ± 3 omits it. | 2101.09389, 1809.09560 |
| 6 Other | SARM 69 +12/−10 ⊕ kilonova EPM 67.0 ± 3.6 → **67.2 ± 3.4** | Gamma-ray opacity and FRBs are "partial" (EBL / baryon models), excluded. | 2502.18856, 2306.12468 |

- **Shape:** masers, SN II, bright sirens, kilonova EPM and SARM are cosmology-free (z ≲ 0.2). Lenses, dark sirens and SZ assume flat ΛCDM.
- **Lens mass models:** TDCOSMO-2026 breaks the mass-sheet degeneracy with stellar kinematics (population λ_int; κ_ext from Euclid Flagship simulations). Adding SLACS+SL2S (71.3 +2.2/−2.1) assumes a shared λ_int population. H0LiCOW (73.3 +1.7/−1.8) assumes power-law/composite profiles and is not used. Cluster-lensed SNe depend on the cluster model.
- **Ladder-calibrated SN II (excluded):** de Jaeger 2022 75.4 +3.8/−3.7 ± 1.5; Holas 2026 70.6 +4.5/−4.3.

## Combination (inverse variance, classes 1, 3–6, with and without class 2)

| Set | H0 | χ²/dof | vs 67.5 | vs 73.5 |
|---|---|---|---|---|
| **Without SN II** | **69.9 ± 1.45** | 0.9/4 | +1.6σ | −2.5σ |
| **With SN II (sys = stat)** | **71.0 ± 1.3** | 3.6/5 | +2.7σ | −2.0σ |
| With SN II, stat only | 71.7 ± 1.15 | 5.3/5 | +3.7σ | −1.5σ |

- With reference errors (67.5 ± 0.5, 73.5 ± 0.81): 1.5σ/2.2σ without SN II, 2.6σ/1.7σ with it.
- Sensitivity (without SN II): Pesce masers 73.6 → 70.3 ± 1.4; no kilonova → 70.4 ± 1.6; Refsdal 8-model → 69.8 ± 1.5.
- SN II moves the result by +1.1 and flips which reference it is closer to.

## Common-host test: tailored EPM vs the ladder

Galaxies with a TARDIS tailored-EPM distance (Vogl's pipeline) and a Cepheid, TRGB or JAGB distance:

| Pair | D_SN/D_ladder |
|---|---|
| M51: SN 2005cs vs Cepheid (2305.13943) | 0.967 ± 0.064 |
| NGC 1637: SN 1999em vs Cepheid (1911.04444, astro-ph/0305259) | 0.974 ± 0.116 |
| NGC 6946: SNe 2004et + 2017eaw (6.26 ± 0.23) vs HST TRGB 7.72 ± 0.32 (2302.03112, 1807.05229) | 0.811 ± 0.045 |

**Inverse-variance mean D_SN/D_ladder:**
- **Baseline: 0.872 ± 0.035** (χ² = 4.8/2), 3.7σ below 1.
- Cepheid hosts only: 0.969 ± 0.056.
- NGC 6946 vs EDD TRGB 6.95 ± 0.20 (secondary): 0.925 ± 0.033.
- TRGB/JAGB only: 0.849 ± 0.031.

**Reading:** a shared scale predicts 74.9/73.5 → 0.98 ± 0.04; the baseline is 2.1σ (2.4σ stat-only) below. The deficit comes from TRGB comparisons (NGC 6946; M51 TRGB 8.58); Cepheid hosts agree with 1. NGC 6946 is heavily reddened (E(B−V) ≈ 0.38 for SN 2004et) and its TRGB distances span 6.95–7.83. With 2–3 galaxies the test is suggestive, not decisive.

**Excluded from the mean:** CMFGEN/SEAM (same SNe) give 0.98–1.17 vs Cepheids. Classical EPM (flagged CLASSICAL) gives 0.70–1.11; the dilution-factor set alone moves SN 1999em from 9.3 to 13.9 Mpc.

**No spectral-modelling distance found** for M101 (2023ixf), NGC 3621 (2024ggi), M95 (2012aw), NGC 3184 (1999gi), NGC 7793 (2008bk), NGC 2403 (2004dj). M61 has tailored EPM but no ladder distance.

## SN II systematic budget

- **Vogl Sec. 7.1:** radiative-transfer approximations (non-LTE, power-law density; dilution factors within 8% of CMFGEN), CSM interaction, R_V (−2%), photometric system. A local Hubble bubble at z < 0.04 is not treated. σ_int = 1.2 (+1.1/−0.7)% from 10 SNe may understate the scatter.
- **H0DN (2510.23823):** voted "astrophysically calibrated" SNe II out of the baseline (1 baseline / 22 variant / 3 exclude); refit 74.83 ± 1.85; only "sufficiently normal" SNe can be modelled.
- **Chen & Wang (2606.26831):** velocities, extinction, explosion diversity, atmosphere models, small samples.
- **No 2025–2026 tailored-EPM H0 update found.**

## Main caveats

1. SN II shifts the answer by ~1 km/s/Mpc and ~1σ per tension; its systematic is unquantified, and the common-host test hints its scale is shorter than TRGB's.
2. Masers are limited by peculiar velocities (69.0–73.9 from the same data).
3. TDCOSMO-2026 depends on its λ_int and κ_ext priors (companion paper not checked). The Refsdal analyses share one set of delays; only Kelly's is used.
4. The kilonova EPM shares GW170817's host velocity (class 4 weight ≈ 3%); treated as independent.
5. FRB, gamma-ray and Bora & Holanda SZ (SH0ES M_B prior) rows are in the CSV but excluded. No radio-SN VLBI or cosmological-range eclipsing binaries found.
6. Cross-class combinations (e.g. sirens + lenses, 74.0 +4.1/−3.7, 2612.15168) are not used, to avoid double counting.
