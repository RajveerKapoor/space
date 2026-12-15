# RK-5 · The Hubble-tension solution space (state of December 2026)

**Goal (set 15 Dec 2026).** Identify the cause of the Hubble tension with evidence a skeptic from either camp must
accept. Three ways to succeed:
- **(a)** a specific systematic: shown in ≥ 2 independent datasets, with a physical mechanism, and bringing early and
  late determinations within 2σ once corrected;
- **(b)** a physical model with no tension above 2σ in CMB, BAO, SNe, BBN or the ladder, and at least one falsifiable
  prediction that differs from ΛCDM;
- **(c)** a proof that a broad, precisely defined class cannot work.

Anything less is a checkpoint.

This file is the map: every serious class, the strongest current constraint on each, the existing no-go results with
their exact assumptions, and the gaps. Numbers are quoted from the papers named. Items marked *(summary)* come from
machine-extracted summaries of the paper and must be re-read before being relied on.

## 1. The measurements to reconcile (2026)

| Route | H0 [km/s/Mpc] | Source |
|---|---|---|
| Local consensus (H0DN; Cepheid/TRGB/JAGB/Mira/SBF/… combined) | 73.50 ± 0.81 | Casertano+26, arXiv:2510.23823 |
| SH0ES R22 | 73.04 ± 1.04 | arXiv:2112.04510 |
| SH0ES HST+JWST Cepheid+TRGB | 73.18 ± 0.88 *(summary)* | Riess+25 |
| CCHP TRGB (HST+JWST) | 70.39 ± 1.22 ± 1.33 ± 0.70 | Freedman+25, arXiv:2408.06153 v3 |
| CCHP JWST-only TRGB / JAGB | 68.81 ± 1.79 ± 1.32 / 67.80 ± 2.17 ± 1.64 | same |
| TDCOSMO-2025 time delays (+ Pantheon+ Ω_m) | 71.6 (+3.9/−3.3) | arXiv:2506.03023 |
| This project: DR4-recalibrated ladder, preferred | 73.05 ± 1.20 | rk-4, C10 |
| Planck 2018 ΛCDM | 67.27 ± 0.60 | — |
| SPT-3G D1 alone / Planck+ACT+SPT (CMB-SPA) | 66.66 ± 0.60 / 67.19 ± 0.38 (6.2σ / 6.4σ from SH0ES) | arXiv:2506.20707 |
| P-ACT-LB + DESI DR2 | 68.43 ± 0.27 | ACT DR6, arXiv:2503.14454 |
| BAO + BBN (DESI DR2) | ≈ 68.5 ± 0.5 | DESI DR2 |
| Sound-horizon-free (DESI DR1, θ* anchor) | 69.2 / 70.3 / 69.6 (≈ 2%) | Zaborowski+25, arXiv:2510.19149 |
| Sound-horizon-free compilation (58 measurements) | 69.37 ± 0.34 | Pantos & Perivolaropoulos, arXiv:2601.00650 |
| This project: inverse ladder in M_B (DESI DR2 + Pantheon+, free late H(z)) | M_B = −19.425 ± 0.015 vs SH0ES −19.253: **ΔM_B = 0.169 ± 0.033 (5.1σ)**; ladder needs r_d = 136.1 ± 2.0 Mpc | rk-4, C9 |

The robust core of the tension is therefore **not** "local H0 vs CMB H0". It is the mismatch between two absolute
calibrations of the SN Ia luminosity M_B:
- the geometric anchors and stellar distance indicators;
- the BAO ruler r_d, which is set by pre-recombination physics.

Each of these is close to model-independent on its own (rk-4 C9).

## 2. Classes of explanation: strongest constraint and status

The status column uses four labels:
- **killed**: excluded at ≥ 4σ with assumptions the proponents accept;
- **limited**: allowed, but leaves ≥ 2.5σ;
- **open**: not excluded, or not tested jointly against current data;
- **contested**: proponents and critics disagree on the facts.

| # | Class | Representative | Strongest current constraint | Joint test vs DESI DR2 + ACT DR6 + SPT + SNe + ladder? | Status |
|---|---|---|---|---|---|
| L1 | Cepheid / anchor systematics | crowding, metallicity, parallax zp | Three geometric anchors agree; the DR4 zp from N4258+LMC is −1.4 ± 6.4 µas (rk-4 C12); JWST reproduces HST Cepheid photometry; Cepheid−TRGB mean offset −0.025 ± 0.021 (CCHP); H0DN multi-route 73.50 ± 0.81 | n/a | **killed** as the whole explanation (rk-4; H0DN) |
| L2 | SN Ia calibrator vs Hubble-flow population (progenitor age, environment, dust, photometric system) | Rigault 2015/20; Son+25 / Chung+25 (age bias); Nájera+26 legacy offset | Contested in the literature. Wiseman+26 rebut S25. TITAN DR1 (arXiv:2604.16597) finds rung-3 progenitors only ≈ 0.15 Gyr younger than the calibrators. **rk-5 kill tests:**
  - K3 host-mass match leaves 4.6σ;
  - G6: inside each of six legacy photometric systems, Δ_s = 0.17–0.23;
  - G7: the covariate shift (c, x1, mass) predicts +0.001 mag;
  - G7b (post hoc): the x1 young-fraction match implies ≤ 0.02 mag even with the largest local-sSFR step | partial | **killed** for every mechanism that correlates with c, x1, host mass, survey or z; only an *invisible*, calibrator-specific 0.17 mag effect remains |
| L3 | Local void / inhomogeneity / expansion-history change at z < z_min (not luminosity physics inside the calibrator volume: see L5) | KBC void, Banik+ | Proponents: viable with DESI DR2 (arXiv:2606.02712, 2602.03928). **rk-5 K2:** ΔM_B = 0.172–0.181 at 5.2–5.4σ for every z_min from 0.023 to 0.40. A void inside z_min changes neither the calibrator M_B nor M_B(z > z_min). Prior art: Efstathiou 2021; Camarena & Marra 2021. Nájera+26 (arXiv:2610.23657) allow a late ΔH(z) at z < 0.09 with DES-only SNe; their own ΔM_B with DES is still ≈ 0.13 | yes (rk-5) | **killed** (≥ 5.2σ, any z_min ≤ 0.4) |
| L4 | Screened fifth force / local G change (Cepheids, SNe) | Desmond, Jain, Sakstein | Högås, Mörtsell, Desmond, Riess (arXiv:2512.14814): fifth force null; H0 = 73.1 ± 1.0 unchanged | ladder only | **killed** (ladder-level) |
| L5 | Low-z M_B / G_eff transition (z_t ≲ 0.01) | Marra & Perivolaropoulos | ΔBIC −36.9 at z_t ≃ 0.002 (Huang+, arXiv:2401.14170), which the authors themselves suspect is a local systematic; disputed (Banik+25 vs Perivolaropoulos & Ruchika 26). K2 cannot see this class (REVIEW_1). **rk-5 T1 (pre-registered):** a time-like step is allowed only at D_t ≈ 50–60 Mpc. There it is disfavoured relative to a method offset by Δχ² = 6.8 (nominal peculiar-velocity errors) or 3.7 (doubled). Nearby non-calibrator SNe show no step (0.04 ± 0.03 vs 0.172). The window rests on two distant calibrators (1999dq, 2007A). Matches the ~50 Mpc transition of Perivolaropoulos & Skara 2022 | yes (rk-5 T1) | **surviving, disfavoured at 2–2.6σ** |
| C1 | CMB-side systematics | calibration, foregrounds, τ | Planck, ACT DR6 and SPT-3G are independent instruments and agree (SPT alone 66.66 ± 0.60). Free reionization ("agnostic τ"): Q_DMAP 5.41σ, no help (H0 World Cup II, arXiv:2607.13283) | yes | **killed** |
| C2 | BAO-side systematics | ruler shift, fiber assignment | DESI DR2 internal tests; BAO+BBN 68.5; "BAO miscalibration cannot rescue late-time solutions" (arXiv:2510.01974) | yes | **killed** |
| E1 | Early dark energy (axion-like, NEDE, EMG, RnR) | Poulin+, Niedermann & Sloth | H0 World Cup II (Planck PR4 + ACT DR6 + SPT-3G D1 + DESI DR2 + Pantheon+, M_B prior): EDE Q_DMAP **2.51σ** (H0-shift 2.6σ, −ΔAIC 23.4); NEDE 3.06σ (H0-shift **2.2σ**); EMG 2.72σ; RnR 3.05σ *(summary)*. S8 prior adds up to +0.7σ, BBN +0.4–0.7σ. Earlier: EDE disfavoured by eBOSS Lyα (Goldstein+23) | **yes** (World Cup II) | **limited** (best 2.2–2.5σ before S8/BBN/Lyα) |
| E2 | Modified recombination / varying constants | varying m_e (±Ω_k), α, 4-parameter x_e(z) | World Cup II: varying m_e Q_DMAP 4.25σ; m_e+Ω_k 4.1σ in M_B; 4-param recombination 4.72σ. ACT DR6: α/α0 = 1.0043 ± 0.0017. Fan (arXiv:2508.19081) finds 4.2–3.8σ with curvature | yes | **limited / killed** |
| E3 | Primordial magnetic fields / baryon clumping | Jedamzik & Pogosian | ACT DR6: clumping b < 0.41 (95%); H0 = 69.1 ± 0.5. Electron-density fluctuations: variance < 0.21 (95%) (Lynch, Chluba+, arXiv:2610.05147). Linear PMF clumping too small (arXiv:2506.16517) | yes | **killed** as full solution |
| E4 | Extra radiation, interacting DR (ΔN_eff, SIDR, WZDR, DRMD) | — | ACT DR6 N_eff = 2.86 ± 0.13; World Cup II: radiation-based solutions "no longer competitive" (ΔN_eff 5.09σ, SIDR 5.26σ, WZDR 4.45σ) | yes | **killed** |
| E5 | Pure pre-recombination background (any H(z) before z*) | — | Linear-response reconstruction: needs δH/H ≈ 15% before recombination **and** a ≈ 8% post-recombination step (Pedrotti, arXiv:2604.25813: "hints" at a no-go; thermal-history and perturbation changes not covered) | no (geometric) | **limited** (near no-go) |
| E6 | Scaling symmetry + mirror dark sector | Cyr-Racine, Ge, Knox (arXiv:2107.13000); Cooray & Melchiorri (arXiv:2611.38373) | Cooray & Melchiorri allow H0 = 72–75 with P-ACT + lensing + DESI DR2 + Pantheon+ (no SPT-3G), with ΔS ≈ −1.6 to −3.4 vs ΛCDM. Broken by:
  - BBN: χ² = 159 for a thermal mirror unless α is lower by 2.4–3.7%;
  - ages: their 12.75 Gyr is 2.5σ (3.1σ with a formation delay) below the oldest GCs, so H0 ≲ 72 at 95%;
  - the equivalence principle;
  - no mechanism for the mirror baryon asymmetry.
Their own verdict: "a direction the data leave open, not yet a solution". rk-5 K1 applies to it exactly: t0 ≤ A_max/H0 = 12.70 ± 0.13 Gyr at H0 = 73.5 | partial | **limited** (≈ 2.5–3σ by ages, plus BBN) |
| T1 | Late-time smooth dark energy / w(z) / sign-switching Λ (ΛsCDM) | DESI w0wa, ΛsCDM | Inverse ladder: any flat-FLRW H(z) leaves ΔM_B 5.1σ (rk-4 C9; Efstathiou arXiv:2103.08723; Camarena & Marra arXiv:2101.08641). World Cup II: ΛsCDM Q_DMAP 5.15σ, thawing gravity 5.85σ | yes | **killed** |
| T2 | Interacting dark energy / dark matter | iDM-DE, S-IDE | World Cup II: iDM-DE 5.45σ; DESI DR2 IDE coupling 1–2σ only | yes | **killed** |
| T3 | Early + late hybrid, smooth | α-rescaling + smooth w(z) | Zhou+ (arXiv:2606.12822): BAO−SN ΔΩ_m = 0.037 is invariant under r_d rescaling; joint H0 = 70.3 ± 0.3, still 3.2σ below SH0ES (assumes smooth w(z), background only) | partial | **limited** |
| T4 | Distance-duality (CDDR) violation, photon non-conservation | axion–photon mixing, grey dust | The fix needs SNe *brighter* than geometry at z ≳ 0.3 (photon gain). Current CDDR tests sit at the edge of 2σ *(review arXiv:2606.20434)* | no | **killed** by sign (§4) |
| T5 | Modified gravity (G_eff, γ) | — | G_eff steps of 4–9% are needed; disputed (review arXiv:2606.20434 *(summary)*) | no | **contested** |
| X1 | **Any explanation in which the true global H0 equals the ladder value** (class 𝒞_E: all E-classes, E6, any late DE that fits DESI + SNe) | — | **rk-5 K1:** A = H0 t0 ≤ 0.955 ± 0.009 (free-form H(z), DESI DR2 + Pantheon+, f_x ≤ 0.1), so t_U ≤ 12.70 ± 0.13 Gyr at H0 = 73.5. Against oldest-star t_U: 2.0–3.0σ (Monte Carlo errors, Ω_k free, formation delay 0 or −0.1 Gyr; k1_mc.py). The 30%-non-diluting escape is **closed**: θ* + DESI z = 2.33 give f_x < 0.14–0.15 at 3σ (tail_closure.py), and energy exchange with ε = 0.1 is excluded at ≈ 4σ. The bound excludes dark-sector energy exchange stronger than that. Prior art: Bernal+21, Vagnozzi+21, Cimatti & Moresco 23, Tomasetti+25, Banik+26 (arXiv:2607.00764: 12.91 ± 0.18 Gyr for early-time solutions). **rk-5 U1 (pre-registered; corrected by REVIEW_U2 to the ladder-equivalent A_eff = 0.959 ± 0.009, giving t0 = 12.76 ± 0.19 Gyr and MSTO Z = 2.4 in quadrature, 1.9 linear):** originally t0 = 12.67 ± 0.20 Gyr against a 98-row clock compilation: MSTO Z = 2.2–2.5 (2.8–3.0 with a 0.2 Gyr delay; 2.9–3.1 with DES-Y5 A); WD, EB, seismic and U/Th classes Z < 1 → **disfavoured, not decisive**. Negative-energy tail loophole closed (needs ρ_x ≈ −0.5 to −0.7 ρ_m at 2.4 < z < 5–30, which moves D_M(z*) by 11–21%). **rk-5 U2 (post hoc):** combining the clocks with every anchor-independent ruler (masers, time delays, sirens, SZ, SARM + kilonova, CC) gives a ladder-free H0 = 69.1 ± 1.1 for any FLRW model, 2.3–3.0σ from H0DN for neutral input choices (0.7–3.8σ across all defensible ones; REVIEW_U2) and about 1σ from CMB-ΛCDM. This is a CMB-free disagreement between direct measurements, and it does not say which side is biased. Prior art: Krishnan+21, Pantos & Perivolaropoulos 2026 (69.37 ± 0.34) | yes (rk-5) | **limited** (≈ 2.5–3σ; not decisive) |

## 3. Existing no-go results and what each leaves open

1. **Late-time no-go (inverse ladder).** If CDDR holds, BAO measure D_M/r_d, and SNe are standard candles with one M_B,
   then M_B (or r_d) is fixed by geometry. Whatever happens in H(z) at z > 0, the ladder's M_B needs r_d ≈ 136 Mpc.
   - Prior work: Bernal, Verde & Riess 2016; Aylor+ 2019; Efstathiou 2021; Camarena & Marra 2021; Cai+ 2022.
   - With DESI DR2: rk-4 C9.
   - Open: CDDR violation (wrong sign, §4); M_B evolution (L2); r_d physics (E-classes).
2. **Pre-recombination geometric rigidity** (Pedrotti 2026). A pure change to the background H(z) before recombination
   cannot reduce r_s by 7% at fixed θ_s, θ_d and θ_eq without a further ≈ 8% change after recombination.
   - Open: thermal history; perturbation-level effects; n_s/ω_m co-shifts; m_e + Ω_k.
3. **Early + late smooth obstruction** (Zhou+ 2026). r_d rescaling cannot close the BAO−SN Ω_m gap, and smooth w(z)
   cannot help the ladder.
   - Open: non-smooth late features; clustering DE; modified gravity; perturbation effects.
4. **Comprehensive model competition** (H0 World Cup II, Schöneberg, Poulin+ 2026). Of 14 models, none resolves the
   tension, and the best is EDE at 2.5σ. Its stated omissions:
   - full-shape LSS;
   - self-interacting neutrinos, majorons and the mirror world;
   - non-minimal versions of each model;
   - oscillatory primordial features.

## 4. One inference that narrows the space at once (sign argument for T4)

In the inverse ladder, M_B(IDL) = m_SN − 5 log10 d_L^geom(BAO). Photon loss (dust, axion conversion) makes SNe fainter
than geometry and *raises* M_B(IDL). The data need the opposite: M_B(IDL) = −19.425 is 0.17 mag *brighter* than the
calibrators' −19.253. A CDDR violation that fixes the tension therefore needs photon *gain* along the line of sight,
amounting to (1+z)^ε with ε ≈ −0.2 at z ≈ 0.5. No standard mechanism produces that.

## 5. The gaps (escape routes left open by everything above)

| Gap | Why it is open | Promise | Decisive test available here? |
|---|---|---|---|
| G1 Scaling symmetry / mirror sector (E6) | Exact symmetry of dimensionless observables; not in World Cup II | **Highest in principle**: it is the only route that leaves all well-measured ratios unchanged. Breaking terms (BBN/He, Thomson rate, m_ν) decide it | BBN + direct Y_p + D/H + ν-mass against the λ needed (≈ 1.08) |
| G2 Local void (L3) | Proponents say viable after DESI DR2 | Low: the M_B argument suggests it cannot work at all | **Yes, fast**: inverse ladder from BAO + SNe at z > z_min only, which is immune to any void inside z_min |
| G3 EDE family + one extra ingredient | Best existing class at 2.2–2.5σ; World Cup II tested only minimal forms | Medium. Each ingredient costs priors, and S8/BBN/Lyα push the other way | Needs full CMB likelihoods (Planck + ACT + SPT): heavy |
| G4 SN Ia population (L2) | 2025–26 progenitor-age debate | Low–medium: needs ≈ 0.17 mag; measured effects are ≈ 0.05 | Yes: calibrator-matched Hubble-flow subsamples in the R22 system |
| G5 Hybrid pre/post-recombination with thermal history | Outside Pedrotti and Zhou+ | Unknown | Heavy |

## 6. Decision

The decision, with pre-registered criteria, is in [PLAN.md](PLAN.md).
