# rk-5 plan: pre-registered tests (written before the runs below)

The goal is (a), (b) or (c) from the brief. Anything less is recorded as a checkpoint.
The map is in [SOLUTION_SPACE.md](SOLUTION_SPACE.md).

**Order of work.** Cheap kill tests come first. The one candidate that could give a class-(c) statement comes next.
The heavy model search (G3/G5) waits until the cheap tests show where the remaining room is.

**Disclosure.** One screening number was computed before this file was written: `code/age_factor.py`, giving
A = H0 t0 ≤ 0.955 ± 0.010. The criteria for K1 below were set with that number known. They are stated so that it
cannot pass K1 by itself: K1 also needs the stellar-age side and a stress test of the systematics.

---

## K1: age–ladder squeeze (the class-(c) candidate)

**Class 𝒞_E, defined precisely.** It contains every explanation in which all of the following hold:

1. At z ≤ 2.4, light travels through a flat FLRW metric and distance duality holds. BAO and SNe then measure the
   real E(z) = H(z)/H0. A single SN M_B applies at z > 0.023.
2. The real global expansion rate today equals the ladder value. There is no local/global split, and the ladder is
   not biased.
3. At z > 2.4, every component has ρ ≥ 0. Components with w < 0 make up at most a fraction f_x of the density at
   z = 2.4.
4. Proper time obeys dt = −dz / ((1+z) H).

𝒞_E contains:
- EDE, NEDE, ADE and the other pre-recombination fluids;
- varying m_e and α;
- modified recombination and PMFs;
- ΔN_eff and dark radiation (SIDR, WZDR);
- the mirror/scaling-symmetry route;
- dark-sector interactions active only before z = 2.4;
- any late-time dark energy that fits DESI + SNe.

𝒞_E excludes:
- local voids;
- ladder systematics;
- CDDR violation;
- backreaction and non-FLRW geometry;
- negative energy densities at z > 2.4 beyond what is allowed for in the stress test;
- stellar-age systematics beyond those published.

**Prediction of the class.** t_U = A / H0 with A ≤ A_max(f_x). A comes from DESI DR2 BAO + SNe, using a free-form
(piecewise-linear) H(z).

**Test.** Compare t_U(H0_ladder) with published lower bounds on the age of the Universe:
- globular clusters (Valcin+ 2025 GC-III and 2026 GC-IV);
- field subgiants (Banik+ 2026);
- MSTO/SGB stars (Tomasetti+ 2025).

Add a second clock that is also blind to pre-recombination physics: cosmic chronometers, H0_CC = H(z)_CC / E(z).

**SUCCESS (decisive (c)).** Both of these must hold:
- There is no H0 within 2σ of both the ladder and the conservative age bound. The conservative bound is GC-III with
  its full systematic.
- The class is excluded at ≥ 3σ. This must hold for the conservative ladder value (SH0ES R22, 73.04 ± 1.04) and
  across f_x ∈ [0, 0.3], including a negative-Λ allowance of Ω_Λ− = −0.7 at z > 2.4.

**KILL.** Either of these kills K1:
- The exclusion is < 2σ for any one published age set with its full systematic.
- A 2σ-compatible window exists for the conservative inputs.

**PARTIAL.** Anything in between. It is then reported as a checkpoint ("strong but not decisive").

**Prior work (credited).**
- Bernal+ 2021, "The trouble with H0" (arXiv:2102.05066).
- Vagnozzi, Pacucci & Loeb 2021 (arXiv:2105.10421).
- Boylan-Kolchin & Weisz 2021.
- Cimatti & Moresco 2023.
- Tomasetti+ 2025 (arXiv:2509.02692).
- Banik+ 2026 (arXiv:2607.00764). It uses ΛCDM with a DESI Ω_m prior and finds 12.91 ± 0.18 Gyr for early-time
  solutions.
- Cooray & Melchiorri 2026 (arXiv:2611.38373). It names ages as a breaker of the scaling symmetry.

**What is new here, if anything.** The late-time shape is model-independent (free-form H(z) with DESI DR2 and SNe),
not ΛCDM. The tail has an explicit bound. The class is stated precisely. A second early-invariant clock (CC) is
added, so that this is a two-sided "window" statement against the ladder. This is incremental, and it is described
that way.

## K2: local void / low-z M_B step (gap G2): kill test

**Logic.** A void, or any physics confined to z < z_min, cannot change two quantities:
- M_B inferred from SNe at z > z_min tied to BAO geometry;
- M_B of the calibrators, which comes from geometric distances and not from redshifts.

**Test.** Run the inverse-ladder M_B for z_min ∈ {0.023, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30}.

**SUCCESS for G2** (the void stays viable): ΔM_B = M_cal − M_IDL falls below 2σ for z_min at or beyond the
proposed void edge (KBC, z ≈ 0.07).

**KILL:** ΔM_B ≥ 3σ for every z_min ≥ 0.07.

**Prior work.**
- Efstathiou 2021 ("To H0 or not to H0").
- Camarena & Marra 2021.
- Huang+ 2024 (arXiv:2401.14170).
- Nájera, Banik & Desmond 2026 (arXiv:2610.23657). They find that DES-only SNe allow a late-time ΔH(z) at z < 0.09,
  but legacy SNe do not, and that the legacy-sample offset is 0.065 ± 0.039 mag.

## K3: SN host population (gap G4): kill test

**Logic.** If M_B depends on host or progenitor properties not removed by standardisation, then the calibrators
(late-type, star-forming hosts) differ from the Hubble flow.

**Test.** Compute the inverse-ladder M_B using only high-z SNe whose host stellar mass lies within the calibrators'
range. Split by host mass at log M = 10.

**SUCCESS for G4:** the calibrator-matched ΔM_B falls below 2σ.

**KILL:** the matched ΔM_B stays ≥ 3σ, and the high-/low-mass split differs by < 0.05 mag.

**Prior work.**
- Riess+ 2022, which uses spiral hosts only.
- The TITAN DR1 study (arXiv:2604.16597). It finds a 0.15 Gyr difference in progenitor age between rungs 2 and 3.
- Chung+ 2025–26; Wiseman+ 2026.

## Deferred: G3/G5 model search with full CMB likelihoods

This starts only if K1 fails. If K1 holds, it caps every model in 𝒞_E, and a (b) solution is no longer possible
within 𝒞_E.

## G6 addendum: cross-survey SN photometric offset (added before running; prompted by Nájera+ 2026)

**Hypothesis.** The calibrator SNe come mostly from legacy low-z photometric systems (CfA, CSP, LOSS, SOUSA). The
high-z SNe that fix M_B(IDL) come from modern systems (PS1, DES, SNLS, SDSS). An offset between the two would appear
as ΔM_B.

**Test.** Fit the inverse ladder with one M_B per survey group and a shared H(z). For each group s, compare its own
calibrators with its own Hubble-flow SNe: Δ_s = M_cal,s − M_HF,s. A zero-point offset cancels inside one system.

**KILL.** Δ_s ≈ 0.17 (consistent within 2σ) in every legacy system with ≥ 3 calibrator rows.

**SUPPORT.** At least one system has Δ_s consistent with 0, and the systems disagree with each other at ≥ 3σ.

**Caveats, stated in advance.**
- Calibrator M uses Pantheon+ CEPH_DIST with an approximate 0.05 mag host-distance error. This is not the R22 GLS fit.
- Low-z groups have M_HF tied to the high-z groups only through the shared H(z) at z < 0.3. That link is anchored by
  SDSS and PS1, which overlap both ranges.

## G6 result (2026-12-15)

**KILLED.** Δ_s = 0.168–0.233 in all six legacy groups: CfA, CSP, LOSS, SOUSA, LOWZ, Foundation.

Legacy and modern M_HF agree to ≈ 0.03 mag: legacy −19.43 to −19.46; PS1 −19.430; DES −19.457; SNLS −19.410.

## G7 addendum: standardisation covariate shift (added before running)

**Hypothesis.** Calibrators differ from Hubble-flow SNe in colour c, stretch x1 or host mass. An unmodelled residual
slope on any of these, i.e. a dust-law, progenitor-age proxy or mass-step error, would produce ΔM_B.

**Test.**
1. Regress the Hubble-flow inverse-ladder residuals on c, x1 and log M, with a step at 10.
2. Predict the shift as Σ slope_k × (⟨k⟩_cal − ⟨k⟩_HF).
3. Separately, compute ΔM_B in bins of c and x1, using calibrator rows in the same bin.

**KILL.** The predicted |shift| is < 0.05 mag (less than a third of 0.17), and ΔM_B ≥ 3σ in every well-populated bin.

**SUPPORT.** The predicted shift is ≥ 0.10 mag, or ΔM_B is consistent with 0 in a well-populated bin.

---

# Results (2026-12-15), scored against the criteria above

| Test | Pre-registered verdict | Key numbers |
|---|---|---|
| K1 age–ladder squeeze | **KILLED as decisive (c)**; partial | Window open: GC-III vs SH0ES R22 is 2.44σ at f_x ≤ 0.06 and 2.27σ at f_x ≤ 0.10. f_x ≤ 0.3 gives 1.2–2.0σ. The ≥ 3σ cases need the H0DN ladder value together with GC-IV or Banik ages. CC adds about 0.2σ (H0_CC = 66.8 ± 4.0; 64.7 ± 6.0 with the stellar-library term). |
| K2 local void / z < z_min physics | **KILLED** (the void hypothesis) | ΔM_B = 0.172–0.181 at 5.2–5.4σ for every z_min from 0.023 to 0.40, i.e. with only SNe beyond z = 0.4. |
| K3 host mass | **KILLED** | Matched to the calibrator mass range: 0.154 ± 0.034 (4.6σ). High- vs low-mass split: 0.033 mag. |
| G6 cross-survey photometry | **KILLED** | Δ_s = 0.17–0.23 within each of six legacy systems. Legacy vs modern M_HF agree to ≈ 0.03 mag. |
| G7 covariate shift | **KILLED** on the shift arm; binned arm **underpowered** (criterion flaw) | Predicted shift +0.0014 ± 0.0020 mag against 0.172 needed. Bins have σ ≈ 0.07–0.10, so each is consistent with both 0 and 0.17. Requiring "≥ 3σ in every bin" was a design error: the bins never had that power. |
| G7b progenitor-age mix from x1 (**post hoc**, model-dependent) | n/a | Young fraction from the Nicolas+21 two-mode stretch model: calibrators 0.63 ± 0.12, Hubble flow (z < 0.15) 0.52 ± 0.06. Even the largest published local-sSFR step (0.163; Rigault+20) implies only +0.018 ± 0.021 mag. |

Two approaches on the class-(c) candidate (K1 and its CC extension) failed to reach the decisive level. Following
directive 5, the next angle is a different one; see RESULTS.md §4.

## K4 (registered in RESULTS.md §4 before any fit finished): EDE + ages with real likelihoods

Setup:
- **Code:** `code/cmb_pipeline.py`, using CAMB EarlyQuintessence (n = 3).
- **CMB:** Planck 2018 lite cut at the ACT multipoles, Planck low-ℓ TT, and a τ prior in place of Sroll2. ACT DR6 lite.
  SPT-3G D1 lite (candl).
- **Late-time data:** DESI DR2 BAO and Pantheon+, with M_B profiled.
- **Options:** the ladder as an M_B prior; ages as GC-III t_U.

Criteria:
- **Success (c, "no single cause"):** Q_DMAP(EDE, with ages) ≥ 3σ, **or** the ages arm > 2σ at the EDE + ladder best fit.
- **Kill:** Q_DMAP(EDE, with ages) < 2σ and no dataset above 2σ.

Prior art found while the fits were running (credited; it changes nothing above):
- Poulin, Smith, Calderón & Simon (arXiv:2505.08051, PRD 2026). EDE with Planck + ACT DR6 + lensing + Pantheon+ +
  DESI DR2 leaves ≈ 2σ residual tension with SH0ES. No SPT-3G, no ages.
- H0 World Cup II (arXiv:2607.13283). EDE Q_DMAP = 2.51σ with SPT-3G D1. No ages.
- arXiv:2610.27209. DESI w0wa against stellar-age lower bounds. Not EDE.

To our knowledge, no published EDE fit includes the stellar-age constraint.

## T1 (pre-registered 2026-12-15, before any computation): time-transition in SN Ia luminosity (map class L5, time-like)

**Why.** REVIEW_1 points out that K2 cannot see physics confined to z ≲ 0.01, and that a luminosity or G_eff transition (L5) is a surviving single cause. The uniform-shift diagnostic (code/shift_shape.py) shows calibrator M is flat with host distance from 7 to 80 Mpc. If L5 is a function of emission epoch, the transition must therefore sit beyond the farthest calibrators. That puts it in the redshift range covered by about 150 non-calibrator Pantheon+ SNe at 0.01 < z < 0.023. Those SNe test it directly, because they are at the same epoch as the calibrators but use redshift distances.

**Prior art.** Marra & Perivolaropoulos 2021 (arXiv:2102.06012); Alestas, Kazantzidis & Perivolaropoulos 2021 (arXiv:2012.13932); Perivolaropoulos & Skara 2022 (arXiv:2208.11169); Kenworthy et al. 2022, two-rung ladder (arXiv:2204.10866); Camarena & Marra 2021; Efstathiou 2021. As far as I know, the specific use of the calibrator-flatness window plus the same-epoch non-calibrator SNe as a kill is not in these papers. Check before claiming novelty.

**Set-up.**
- Rows: Pantheon+SH0ES non-calibrator SNe with 0.003 < zHD < 0.15, plus the 77 calibrator rows.
- Covariance: the released STAT+SYS submatrix for those rows.
- Distances:
  - non-calibrators use the K2 inverse-ladder geometry (kill_tests.Sub best fit, r_d = 147.09);
  - calibrators use CEPH_DIST.
- Model A (method offset; the null for this test): one M for all non-calibrators, plus a free offset δ for calibrators.
- Model B(D_t) (L5t): M = M_0 + Δ·[D < D_t] for every row. D is CEPH_DIST for calibrators and the IDL distance for non-calibrators. There is no method offset, Δ is free, and D_t is scanned over 10–300 Mpc.

**Kill.** L5t is killed if Model B is worse than Model A by Δχ² ≥ 9 at every D_t. The same two models have the same number of free parameters apart from the scanned D_t.

**Survive.** L5t survives if some D_t gives Δχ² < 4 and a fitted Δ consistent with 0.17 at 2σ.

**Also report.**
- The step fitted to non-calibrators only, Δ_nc(D_t) ± σ, where L5t requires 0.172.
- A version with the 250 km/s peculiar-velocity term doubled.

### T1 result (2026-12-15; code/t1_transition.py; results/t1_transition_pv1.csv, _pv2.csv)

**Model A** (method offset): δ = 0.171 ± 0.031, which reproduces ΔM_B.

**Model B(D_t)**, minimum Δχ²(B − A):

| PV errors | min Δχ² | at D_t | Fitted Δ_B |
|---|---|---|---|
| Nominal (250 km/s) | **6.8** | 60 Mpc | 0.113 ± 0.023 |
| Doubled | **3.7** | 55 Mpc | 0.147 ± 0.028 |

**Verdict under the pre-registered rule.**
- Nominal PV errors: **INCONCLUSIVE** (4 ≤ 6.8 < 9). L5t is disfavoured relative to a method offset at about 2.6σ.
- Doubled PV errors: **SURVIVES** (3.7 < 4, and Δ_B is consistent with 0.17).
- **T1 does not kill L5t.**

**Where it can sit.** The only allowed window is D_t ≈ 50–60 Mpc (z_t ≈ 0.012–0.014). Every other D_t from 10 to 300 Mpc gives Δχ² > 10. This window coincides with the ~50 Mpc transition reported by Perivolaropoulos & Skara (2022), which is credited.

**Secondary statistic (reported as pre-registered, not used for the verdict).**
- Non-calibrator SNe nearer than D_t show no step: Δ_nc = 0.04 ± 0.03 at D_t = 55–60 Mpc (nominal), against the 0.172 that L5t needs, a 3.7σ deficit.
- With doubled PV errors the deficit is 2.3σ.
- Nearby Hubble-diagram SNe are therefore not fainter than distant ones. The joint fit survives only because 73 of 77 calibrator rows sit before the window and carry the step.

**Interpretation.** Of all time-like transitions, only one at ~55 Mpc remains, and it is disfavoured at 2–2.6σ.

## B-criterion for goal (b) (written 2026-12-15 ~16:00, after the user said "whatever gets you closer to the goal")

**Disclosure.** I wrote this after seeing partial numbers from the f_EDE = 0.12 profile point (ladder pull 1.74σ at an unconverged point). The metric below was chosen not to depend on that: it is the standard Q_DMAP, the same one used in K4.

A model passes (b) only if all of the following hold, with SPA-cut + DESI DR2 + Pantheon+ + SH0ES (M_B prior) + BBN:
1. **Q_DMAP(ladder vs the rest) < 2σ**, where Q_DMAP = sqrt(χ²_min(with ladder) − χ²_min(without)) and both minima come from the free fit or the profile, whichever is lower.
2. **No other dataset is pushed by more than 2σ** at the joint best fit:
   - ΔBAO χ² vs ΛCDM-free fit < 4;
   - SN shape χ² rise < 4;
   - ω_b within 2σ of BBN D/H (0.02218 ± 0.00055, PRIMAT; Pitrou+21).
3. **A falsifiable prediction** that differs from ΛCDM.

**Stellar ages** (GC-III) are reported as an extra check, not as a requirement. The user named five datasets.

**Kill for EDE (n = 3).** Q_DMAP ≥ 2σ at the lowest χ² found across the free fit and the profile points f = 0.12 and 0.15.

### B-criterion result for EDE n = 3 (2026-12-15 ~16:30)

Lowest χ² found (SPA-cut + DESI DR2 + Pantheon+ + τ prior; files in results/cmbfit/):

| Fit | f_EDE | χ² | H0 | M_B | Note |
|---|---|---|---|---|---|
| no ladder, free | 0.057 | 1966.69 | 69.72 | −19.370 | best without ladder |
| no ladder, f fixed | 0.12 | 1970.25 | 71.72 | −19.309 | profile cost 3.6 |
| ladder, free | 0.092 | 1976.19 | 71.05 | −19.329 | optimizer stuck |
| **ladder, f fixed** | **0.12** | **1974.03** | **71.90** | **−19.303** | **lowest with ladder** |
| ladder, f fixed | 0.15 | 1975.02 | 72.78 | −19.277 | |

1. **Q_DMAP = sqrt(1974.03 − 1966.69) = 2.71σ. FAIL** (needs < 2σ, i.e. χ²_ladder < 1970.69).
   - This cannot be rescued by better minimisation. At f = 0.12 the no-ladder fit already costs 1970.25, and the ladder adds at least (pull 1.85σ)² ≈ 3.4. The bound is Q ≥ 2.64σ at f = 0.12. A parabola through f = 0.092, 0.12, 0.15 puts the minimum near f ≈ 0.125, Δχ² ≲ 0.2 lower.
2. Other datasets at the joint best fit: **PASS.**
   - BAO χ² 11.21 (better than the no-ladder 13.44).
   - SN shape χ² rises +0.9 (1393.60 − 3.43 ladder term − 1389.25).
   - ω_b = 0.02261, 0.8σ from BBN.
3. Prediction: n_s = 0.988, r_d = 140.7 Mpc, t0 = 13.13 Gyr. The stellar-age arm is 1.6σ (reported, not required). With ages added, χ² ≈ 1976.6 → Q_DMAP ≈ 3.1σ.

**Verdict: EDE (n = 3) is killed for goal (b) by the pre-registered rule.** The residual sits in the ladder pull (1.85σ) plus a CMB cost (ΔCMB = +4.3 vs the no-ladder EDE fit, mostly SPT +2.6 and lowℓ). This agrees with SPT-3G D1 (arXiv:2507.23355) and is slightly stronger than Poulin et al. 2025 (arXiv:2505.08051; ~2σ without SPT). A no-SPT profile point at f = 0.12 is running to make the comparison like for like.

## T2: ZTF DR2 test of the ~55 Mpc transition (L5t-Z). Pre-registered 2026-12-15 ~16:40. Result: NOT RUN, power gate failed.

**Plan.** The challenger's #2 candidate. Use ZTF SN Ia DR2 (Rigault et al. 2025; tables pulled by HTTP range from ztfcosmo.in2p3.fr). Test whether non-calibrator SNe Ia nearer than D_t = 50–60 Mpc are 0.172 mag brighter, relative to redshift distances, than those at z_t < z < 0.06.

**Power gate**, from the challenger, checked before any residual was computed:
- At least 15 standardisable SNe at D < 55 Mpc.
- σ_Δ ≤ 0.057, so that 0.172 sits at least 3σ from zero.

**Outcome.** The DR2 release gives SALT2 parameters only above z = 0.015.
- Below z = 0.0145 there are 46 SNe, 34 of them not peculiar. **None has released x1 or c.**
- Refitting the ~15–20 normal ones from the raw light curves would give σ_Δ ≈ 0.06–0.07, at best marginal.
- These SNe are also the ones most exposed to the DR2 "pocket effect" non-linearity at bright magnitudes, which the release itself flags.

**Gate failed; T2 is not run. No residuals were looked at.**

L5t stays at the T1 verdict: disfavoured at 2–2.6σ, and equivalent to a calibrator-only offset, because Hubble-flow SNe nearer than 55 Mpc show no step (Δ_nc = 0.04 ± 0.03).

**Related result (prior art).** ECH0EZ (arXiv:2610.36051) puts the 42 SH0ES calibrators on the ZTF volume-limited Hubble flow and finds H0 = 71.6 ± 1.5. A homogeneous, untargeted Hubble-flow sample therefore does not move the ladder value.

## New literature that changes the map (checked 2026-12-15)

- **Cooray & Melchiorri, arXiv:2611.38373 (27 Nov 2026).** The CGK scaling symmetry, realised with a mirror dark sector (dark atoms) and shifts in α and m_e.
  - Fits Planck + ACT DR6 + lensing + DESI DR2 + Pantheon+ at H0 = 72–75 with ΔS ≈ −1.7 / −3.3 vs ΛCDM.
  - With SH0ES: ΔS ≈ −31.4 / −33.0, so the ladder is fitted.
  - BBN needs α lowered by 2.4% if the mirror sector is present at BBN.
  - Their own age test: t0 = 12.75 Gyr at λ = 1.077, which is 2.5σ (3.1σ with a 0.2 Gyr formation delay) below the oldest globular clusters (13.61 ± 0.34) and 2.4σ below the oldest field stars.
  - SPT-3G is not included. The authors call the model a set of conditional benchmarks: no single parameter set was carried through BBN, thermalisation and the CMB.
  - **This is the closest existing candidate for goal (b), and it is prior art.**
- **arXiv:2607.00764 (Jul 2026).** Oldest of 146,810 Gaia/LAMOST halo stars: 13.80 (+0.20/−0.16) (stat) ± 0.4 (sys) Gyr. It argues that any pre-recombination-only solution (t0 ≈ 12.9 ± 0.2) is disfavoured.
- **Local Distance Network, arXiv:2510.23823.** Community consensus H0 = 73.50 ± 0.81. It is robust to dropping Cepheids or TRGB, or to replacing SNe Ia with galaxy-based indicators. It sits 5.0σ from BBN + DESI DR2 BAO.
- **ECH0EZ, arXiv:2610.36051.** H0 = 71.6 ± 1.5 on the ZTF volume-limited Hubble flow.

**Consequence.** Every dimensionless observable (CMB, BAO, SN shape) is blind to the scaling direction. Only absolute-scale data can separate the two remaining worlds:
- **(i)** the distance network is biased by about 8%;
- **(ii)** a scaling-type early universe, in which the clocks must then be wrong by about 7%.

Absolute rulers that do not depend on the anchors (masers, SN II EPM, time-delay lenses) lean towards (ii). Absolute clocks (MSTO ages) lean towards (i). The deciding question is whether the clocks are right.

## U1: universal clock test (pre-registered 2026-12-15 ~16:50, before the clock compilation exists)

**Disclosure.** Numbers I have already seen: Cooray & Melchiorri's 2.4–3.1σ for λ = 1.077; the two MSTO ages above; H0DN 73.50 ± 0.81. I have not compiled white-dwarf cooling, eclipsing-binary, asteroseismic or nucleocosmochronometric ages, and I have no current numbers for them.

**Class C_FLRW** contains every model that satisfies all of the following:
1. photons on null geodesics of an FLRW metric;
2. any physics at any epoch, provided the z < 2.33 expansion shape is the one DESI DR2 + Pantheon+ measure (free-form A = H0 t0 = 0.951 ± 0.010, rk-5 K1/MC);
3. exotic energy between z = 2.33 and z* within the tail-closure bound;
4. standard stellar physics in the Milky Way after the first 0.5 Gyr.

**Prediction.** Every member that reproduces the distance-network H0 has t0 = A/H0 = 12.65 ± 0.19 Gyr.

**Statistic.** Z_k = (T_k − t0)/σ for each clock class k, where T_k is the class's lower bound on the age of the Universe. The formation delay is 0 in the conservative case and 0.2 Gyr in the nominal case. Clock classes:
- MSTO in globular clusters;
- MSTO / subgiants in field stars;
- white-dwarf cooling;
- eclipsing binaries in globular clusters;
- asteroseismology;
- nucleocosmochronometry;
- cosmic chronometers.

**Clock-consistency sub-test.** If any two physically distinct clock classes disagree about the oldest objects at ≥ 2σ, the clocks are declared systematics-limited, and only the lowest class counts for the verdict.

**Verdict rules.**
- **(c) for C_FLRW (decisive):** the combined, mutually consistent clocks give Z ≥ 4 with systematics in quadrature, Z ≥ 3 with systematics added linearly, and zero formation delay.
- **Disfavoured:** 2 ≤ Z < 4.
- **Allowed:** Z < 2. In that case the scaling-type world, and with it the only known (b) candidate, survives every dataset at < 2σ. It would then be tested next against SPT-3G (not in Cooray & Melchiorri) and against small-scale dark-acoustic-oscillation limits.

**No-SPT check (like-for-like with Poulin et al. 2025).** With SPT-3G removed and the same SPA-cut + DESI DR2 + Pantheon+:
- EDE without the ladder: 1801.91 (f = 0.057).
- EDE with the ladder at f = 0.12: 1805.17, H0 = 71.97, M_B = −19.302 (pull 1.8σ).
- **Q_DMAP = 1.80σ.** This passes criterion 1. The commit message for this point says 1.86σ from an earlier log line; the final value is 1.80σ.

**Verdict.** EDE n = 3 passes the B-criterion with Planck + ACT and fails it (2.71σ) once SPT-3G D1 is included. Goal (b) names "CMB" without excluding any experiment, so the verdict stays **FAIL**. The dependence on SPT is itself the finding: SPT-3G is where the EDE solution breaks.

### U1 input check: A with a second SN sample (2026-12-15 ~21:00; code/age_factor_desy5.py; results/age_factor_sn/age_factor_desy5.csv)

The pre-registered A comes from DESI DR2 + Pantheon+. I re-measured it with DES-SN5YR in place of Pantheon+, using the full covariance: covsys_000 plus diag(MUERR_FINAL²), as in Cobaya's DESy5 likelihood. The H(z) nodes and the tail bound are the same as before.
- **DES-Y5, all 1829 SNe:** A = 0.934 ± 0.010 with an LCDM-like tail; A_max = 0.938 with f_x ≤ 0.10. Then t0(H0DN = 73.50) = 12.42 Gyr. χ² = 1637 for 1830 dof.
- **DES-Y5, z > 0.1:** H(z) below z = 0.1 is then unconstrained (σ_A = 0.12), so this cut carries no information.
- **Pantheon+ (pre-registered):** A = 0.951–0.954, giving t0 = 12.67 Gyr.

DES-Y5 lowers A by about 2σ of its own error, in the direction of a younger Universe. The pre-registered Pantheon+ value is therefore the conservative choice for U1: it gives the oldest Universe that any FLRW member reproducing H0DN can have. I keep it as pre-registered. DES-Y5 is reported only as a sensitivity, and it raises every Z by about 0.6. Union3 was not obtained: its Cobaya data are not on the raw GitHub mirror.

### U1 result (2026-12-15 ~21:40; code/u1_verdict.py → results/u1/u1_verdict.json; clocks from results/clocks/CLOCKS.md)

t0 = A/H0DN = **12.67 ± 0.20 Gyr**, using the pre-registered A from DESI DR2 + Pantheon+.

| Clock class (best entry for the oldest objects) | T (Gyr) | Z, quadrature, delay 0 | Z, linear, delay 0 | Z, quadrature, delay 0.2 |
|---|---|---|---|---|
| A: MSTO, oldest metal-poor GCs (Valcin+26) | 13.61 | 2.38 | 1.80 | 2.89 |
| A′: MSTO, GC-III 2025 | 13.39 | 2.24 | 1.86 | 2.86 |
| B: MSTO/SGB, field (2607.00764) | 13.80 | 2.37 | 1.90 | 2.80 |
| A + B, systematics fully correlated | 13.74 | 2.52 | 2.04 | 2.99 |
| C: WD cooling, NGC 6397 (Campos+16) | 12.93 | 0.45 | 0.35 | 0.79 |
| D: eclipsing binaries, 47 Tuc (not an oldest cluster) | 12.00 | −1.25 | −1.25 | −0.88 |
| E: asteroseismology, KIC 8144907 | 12.00 | −0.90 | −0.66 | −0.63 |
| E′: asteroseismology, HD 140283 (single pipeline; a second modelling gives ≈13) | 14.20 | 3.42 | 3.42 | 3.86 |
| F: U/Th, RAVE J2038 | 13.00 | 0.29 | 0.29 | 0.47 |

**Clock-consistency sub-test.**
- On the oldest objects, the modern analyses agree. MSTO and WD ages of NGC 6397 agree within 1σ. A and B agree. C agrees with A at about 1σ.
- Two same-object disagreements of ≥ 2σ exist, but neither is about the oldest objects:
  - NGC 6752: the GC-III MSTO age (10.94) is 2.7σ *younger* than the WD age.
  - 47 Tuc: the superseded Hansen+13 WD age; the JWST WD age agrees.
- I read the rule as written ("about the oldest objects"), so the sub-test does not trigger. A strict reading, under which any same-object disagreement triggers it, would leave only the lowest class (D or E) and give "allowed". Both readings are recorded here, because the reading changes the verdict.

**Pre-registered verdict: DISFAVOURED, not decisive.**
- The MSTO classes give Z = 2.2–2.5 (quadrature, no delay) and 1.8–2.0 with systematics added linearly. The (c) thresholds (Z ≥ 4 in quadrature and Z ≥ 3 linear) are not met.
- **Goal (c) for C_FLRW is NOT achieved.** Every member of C_FLRW that reproduces the distance network is disfavoured by the oldest-star clocks at 2.4σ (2.9σ with a 0.2 Gyr formation delay), not excluded.
- **Sensitivity checks:**
  - DES-Y5 for A raises the MSTO Z to 2.9–3.1 (3.4–3.7 with delay), still below 4.
  - If GC-IV's ±0.25 is a population width rather than the error on the mean, as the clocks agent flags, Z for class A rises to about 3.0.

**Tail loophole closed (quantified).** Can exotic physics at z > 2.4 make t0 = 13.6 Gyr with H0 = 73.5? The tail integral would have to grow by 43%. That needs a negative energy density of −0.52 to −0.72 ρ_m over 2.4 < z < 5–30. It also raises the z > 2.4 part of D_M(z*) by 20–38%, which is about 11–21% of the total. Holding θ* fixed would then require r_s to shrink by that much more, on top of whatever raised H0. This is excluded by every CMB fit in this project. C_FLRW item 3 (tail closure) is therefore not a hidden escape route.

## U2: ladder-free absolute scale for ANY FLRW model (post hoc, not pre-registered; 2026-12-15 ~21:45)

**Not pre-registered.** I designed this combination after seeing the provisional audit. The inputs were fixed by the rulers and clocks agents, one best value per class, before I ran it. I set no decision threshold in advance, so the numbers below are a checkpoint, not a verdict.

**Inputs** (results/u1/rulers_final*.csv, clocks_final_*.csv; agents' RULERS.md and CLOCKS.md):
- **Rulers (anchor-independent):**
  - masers: 71.6 ± 4.0 (Stiskalek & Desmond 2026);
  - time delays: 70.2 ± 1.8 (TDCOSMO-2026 ⊕ lensed SNe);
  - GW sirens: 71.7 ± 8.5;
  - SZ + X-ray: 67.3 ± 17.3;
  - SARM ⊕ kilonova EPM: 67.2 ± 3.4;
  - cosmic chronometers: 68.21 ± 3.93;
  - optionally, SN II tailored EPM: 74.9 ± 2.7, with the systematic set equal to the statistical error by us.
- **Clocks (one-sided, t0 = A/H0, valid for any FLRW model with the DESI + Pantheon+ shape):**
  - MSTO A + B: 13.74 ± 0.37;
  - WD NGC 6397: 12.93 ± 0.54;
  - U/Th: 13.0 ± 1.1.

**Result** (code/abs_scale_combined.py; results/u1/abs_scale_combined*.json/.txt):

| Set | H0 (ladder-free, any FLRW) | χ²/inputs | vs H0DN 73.50 ± 0.81 | vs CMB-ΛCDM 68.25 ± 0.45 |
|---|---|---|---|---|
| without SN II, delay 0 | **69.08 ± 1.14** | 1.65 / 9 | **3.14σ** | 0.69σ |
| without SN II, delay 0.2 | 68.76 ± 1.14 | 2.46 / 9 | 3.38σ | 0.43σ |
| with SN II, delay 0 | 69.97 ± 1.06 | 5.59 / 10 | 2.64σ | 1.51σ |
| with SN II, delay 0.2 | 69.70 ± 1.06 | 6.84 / 10 | 2.87σ | 1.27σ |

**Leave-one-out.** Without SN II, the lowest tension with H0DN after dropping any single input is 2.43σ (dropping the MSTO clocks). With SN II it is 1.92σ (dropping MSTO). The rulers alone give 69.66 ± 1.36 (2.42σ), or 70.73 ± 1.21 with SN II (1.90σ).

**What it means.**
- Every member of C_FLRW must explain the tension by making the true H0 equal the distance-network value: that is what "new physics" means for the five datasets. The ladder-independent absolute data, rulers and clocks together, place the true H0 at 69–70. That disfavours every such member at 2.6–3.4σ, whatever its early- or late-universe mechanism.
- The same data agree with the CMB-ΛCDM value within 0.4–1.5σ, and are internally consistent (χ² = 1.65 for 9 inputs without SN II).
- The data therefore favour world (i): a distance-network systematic. They do not identify that systematic, so goal (a) is not reached. The evidence is not decisive (< 4σ), so goal (c) is not reached either.
- **Main counter-evidence:** SN II tailored EPM (74.9), whose systematic budget is unquantified.
- **Main caveats:**
  - lenses and dark sirens assume a flat-ΛCDM shape;
  - TDCOSMO's λ_int/κ_ext priors;
  - the maser peculiar-velocity treatment spans 69–74;
  - the clocks depend on stellar physics;
  - the CC are clock-based and model-dependent.

### U2 addendum: the two orthogonal ladder paths against the ladder-free scale (2026-12-15 ~22:10)

Source: arXiv:2510.23823, Table 4 (read by a fetch agent; appendices C, D and F were unreadable).

**Robustness inside the network.** Every variant lies between 72.46 and 74.78:
- no Cepheids: 72.51 ± 1.30;
- no SNe Ia: 73.43 ± 1.80;
- no NGC 4258: 73.08 ± 0.92;
- no HST: 73.75 ± 1.33.

**The two orthogonal paths share no anchor and no indicator:**
- **O1** (MW + LMC/SMC, Cepheids, SNe Ia, FP) = 73.11 ± 0.92;
- **O2** (NGC 4258, TRGB, SBF, Hubble-flow masers) = 73.45 ± 1.78.
They agree (−0.17σ) and combine to 73.18 ± 0.82.

**Against the ladder-free absolute scale** (code: inline in the session; numbers reproducible from the values above):

| Ladder-free set | vs O1 | vs O2 | vs O1+O2 |
|---|---|---|---|
| rulers + clocks (69.08 ± 1.14) | 2.75σ | 2.07σ | 2.92σ |
| + SN II EPM (69.97 ± 1.06) | 2.24σ | 1.68σ | 2.40σ |
| rulers only (69.66 ± 1.36) | 2.10σ | 1.69σ | 2.22σ |

Three-way consistency of O1, O2 and the ladder-free scale: χ² = 8.6 for 2 dof (p = 0.014, 2.5σ). With SN II it is 5.8 for 2 dof (1.9σ).

**What this does to the two worlds.** Neither world closes below about 2.4σ without one family of *direct* local measurements being wrong:
- **World (ii), new physics with H0 = 73.2:** the ladder-free ensemble must be about 3σ low. Nothing links its members' systematics: lens kinematics, maser velocities, siren physics, stellar evolution and SPS ages are all different.
- **World (i), ladder systematic with H0 ≈ 69:** O1 must carry a calibration bias, which the inverse ladder already requires. O2, which shares nothing with O1, must also be about 2.1σ high, by chance or through a second bias. A local expansion excess cannot be the link, because the inverse-ladder M_B argument does not depend on local velocities (K2).

**This is a CMB-free, early-physics-free version of the Hubble tension** at 2.2–2.9σ: direct local measurements disagree with one another.
- No cosmological model in C_FLRW can remove it, because every member has one H0.
- Consequence for the goal: whatever the cause, it includes a measurement-level systematic (or underestimated errors) in at least one family of direct local measurements, at the 2.2–2.9σ level. New physics alone cannot be the whole answer.
- This is a (c)-type narrowing of the solution space, but at under 3σ it is not decisive.

### U2 corollary: a CMB-free sound horizon and SN Ia luminosity (2026-12-15 ~22:20)

The inverse ladder fixes the product H0·r_d and fixes M_B − 5 log10 H0 (rk-4 free H(z): H0 = 67.56 ± 0.66 at r_d = 147.09, M_B = −19.425, ρ = 0.77). So the ladder-free absolute scale converts, with no CMB and no assumption about early-universe physics, into:

| Absolute scale | r_d (Mpc) | Hubble-flow M_B | vs Cepheid M_cal (−19.253 ± 0.029) |
|---|---|---|---|
| ladder-free, rulers + clocks (69.08 ± 1.14) | **143.9 ± 2.8** | **−19.377 ± 0.038** | 2.6σ |
| ladder-free + SN II (69.97 ± 1.06) | 142.0 ± 2.6 | −19.349 ± 0.036 | 2.1σ |
| distance network O1+O2 (73.18 ± 0.82) | 135.8 ± 2.0 | −19.252 ± 0.028 | 0.0σ |

**How the measured r_d compares:**
- **ΛCDM** (rk-5 fit, 147.55): 1.3σ.
- **EDE no-ladder best fit** (best_ede_L0_A1_r2.json: f = 0.057, H0 = 69.71, r_d = 144.40, t0 = 13.49 Gyr): 0.2σ in r_d and 0.6σ in H0.

**Coincidence check.** Fitting CMB + BAO + SNe without the ladder, mild EDE lands where the ladder-free absolute data independently put H0 and r_d. ΛCDM lands within 1.3σ.

**Two-cause world.** On this evidence the cheapest world is still two-cause: no or mild early physics (H0 ≈ 68–70), plus a distance-network offset of 0.10–0.13 mag. This is an inference from about 3σ evidence, not an identification.

## REVIEW_U2 (adversarial referee, 2026-12-15 ~23:00; results/review_u2/REVIEW.md): corrections applied

The referee reimplemented U2 and reproduced every number exactly. Verdicts:
- U1: WEAKENED;
- U2 numbers: WEAKENED;
- U2 interpretation: WEAKENED (overstated);
- novelty: CONFIRMED, narrowly.

**1. H0 definition in t0 (a real error, now fixed).**
- **What was wrong:** the pre-registered A normalised H0 to the H(z = 0) node of the free-form fit. That node is extrapolated below the lowest SN redshift and ranges 0.949–0.991 across node sets. The ladder's H0 is instead the cosmographic intercept over 0.023 < z < 0.15.
- **The fix:** the ladder-equivalent A_eff = **0.959 ± 0.009**. It is stable at 0.9584–0.9593 across node sets (results/review_u2/a_nodes.csv) and is now the default in code/abs_scale_audit.py and code/u1_verdict.py.
- **Effect:** t0(H0DN) = **12.76 ± 0.19 Gyr**, and every Z drops by about 0.15.
- **Disclosure:** the pre-registered A is kept for comparison. The pre-registration used the wrong quantity, and that is now stated here.

**2. U1 corrected verdict** (u1_verdict.py, A_eff): **not decisive under every reading; "disfavoured" only with systematics in quadrature.**
- A + B (MSTO, correlated systematics): Z = 2.36 in quadrature, **1.90 added linearly**, 2.84 with a 0.2 Gyr delay.
- Single MSTO classes added linearly: 1.66–1.77, which the rules call "allowed".
- Two choices were made after seeing the data: quadrature as the default convention, and the narrow reading of the clock-consistency sub-test (NGC 6752).
- The Valcin 0.23 Gyr systematic looks optimistic. GC-III vs VandenBerg+13 for five shared clusters gives χ² = 12.65 for 4 dof, an error scale of about 1.8. The same group's earlier 0.5 Gyr systematic would give Z ≈ 1.3–1.6.

**3. Tail closure is an assumption, now stated as one.** f_x ≤ 0.10 at H0 = 73.5 requires ω_m(z = 2.4) ≥ 0.161. EDE-like members with ω_m ≈ 0.15 have f_x ≈ 0.15, which adds 0.08 Gyr to t0 (ΔZ ≈ −0.2). A member with ω_m = 0.143 has f_x ≈ 0.20, which adds 0.16 Gyr (ΔZ ≈ −0.4).

**4. U2 is a range, not a headline.** Recomputed with A_eff and the stellar-library CC covariance (68.5 ± 6.1); results/u1/abs_scale_combined_v2.txt:

| Selection | H0 | vs H0DN | vs CMB-ΛCDM |
|---|---|---|---|
| baseline v2 (no SN II; kilonova without added systematic) | 69.28 ± 1.17 | 2.96σ (3.21 with delay) | 0.8σ |
| both single-object EPMs out (SN II, kilonova) | 69.54 ± 1.23 | 2.66σ | 1.0σ |
| symmetric rule, both in with systematic = statistical | 70.31 ± 1.11 | 2.32σ | 1.7σ |
| referee's neutral range | 69.6–70.6 | 2.2–2.9σ | — |
| referee's ladder-friendly, defensible (TDCOSMO-2025 v4 74.3, SN II stat only, …) | 70.3–72.6 | 0.7–2.0σ | — |
| referee's CMB-friendly | 68.4 | 3.8σ | — |

- The time-delay class carries 57% of the ruler weight. The result swings with that one input.
- "Clocks only" is an upper limit, H0 ≤ 71.2 at 95%. The line "62.79 +7.04" printed earlier was an artefact of the scan edge.

**5. O1/O2 double counting fixed.** O2 contains the same MCP maser galaxies as the ruler set. With the masers removed from the rulers, the ladder-free value is 69.06 ± 1.22:
- vs O1 (73.11 ± 0.92): 2.65σ;
- vs O2: 2.03σ;
- vs O1+O2: 2.80σ.

**6. Corrected interpretation, replacing every earlier "favours a distance-network systematic".**
- What the data show: a **2–3σ disagreement between two families of direct local measurements** (distance network vs ladder-free rulers + clocks) that no FLRW model can remove.
- So **at least one family of direct local measurements is biased, or non-FLRW local physics acts.**
- What the data do not show: *which* side is biased.
  - **Ladder-camp case:** H0DN survives dropping any anchor or indicator; U2's precision rests on one lens analysis that moved by about 3 between releases, plus a thin MSTO systematic; SN II (74.9) agrees with the ladder.
  - **CMB-camp case:** any H0 = 73.5 FLRW universe with the measured shape is ≤ 12.76 Gyr old, below the oldest stars on three techniques; every ladder-free class except SN II sits at 67–72.
- The CMB-free r_d = 143.9 ± 2.8 and the "two-cause world" remark above are inferences that depend on the U2 selection.

**7. Prior art now credited:**
- Krishnan+21 (arXiv:2105.09790): the same ladder-vs-ages logic, read as an FLRW breakdown.
- Sousa-Neto+26 (arXiv:2610.27209): age floors applied to DESI fits.
- arXiv:2510.26355: an age-improved inverse distance ladder with lensing.
- Pantos & Perivolaropoulos 2026 (arXiv:2601.00650): a sound-horizon-free, ladder-independent average of 69.37 ± 0.34 already exists. The project's U2 central value agrees with it.
- Banik+26, the source of clock class B, read their own ages as favouring a local void. That is a non-FLRW member of "world (i)".

**Net score after review.** U1 and U2 are **checkpoints that narrow the solution space; they do not decide it.** Goals (a), (b) and (c) are all unmet.

## Challenger 2 (2026-12-16; results/challenger2/CHALLENGE.md, ceiling.py → ceiling.out): the "no decisive test now" assessment survives

An independent challenger was asked to attack the assessment, as the AION brief requires. It did not break it, and it made the reason exact.

1. **Scale symmetry: only absolute standards discriminate.** Rescale every length, time and mass by s, with c and G fixed. Both worlds then predict identical values for every observable built from redshifts, angles, flux ratios, Doppler velocities, distance ratios, D/r_d, growth or dynamics. Peculiar velocities, lens distance ratios, twin SNe, Local Group timing and dipoles therefore cannot decide.

   Only three kinds of standard can:
   - c×Δt rulers: lens delays, GW sirens, EPM, VLBI, dust parallax;
   - microphysical clocks: stellar ages, redshift drift;
   - microphysical densities: BBN, σ_T, k_eq. These are the early-universe chain itself.

   The concept is prior art (Greene & Cyr-Racine 2112.11567; Cyr-Racine, Ge & Knox 2107.13000; Bernal+21). Applying it to every candidate on the brief's list is new.
2. **Precision ceiling.**
   - The ladder-free data have σ ≈ 1.0–1.2. A 4σ decision needs σ ≤ 0.83 (if world (i)) or ≤ 1.06 (if world (ii)).
   - It also needs the value to land on one world's prediction. It landed midway (69.3–70.3).
   - At 70.3, even a *perfect* ladder-free measurement rejects (i) at only 3.6σ and (ii) at 3.5σ, because each world's prediction carries its own error.
   - Across defensible selections the likelihood ratio runs from −3.3 to +3.9σ-equivalent.
3. **No hidden common mode reaches 5–6%** (12 candidates tabulated).
   - Everything that enters through redshifts or flows (frame, CMB dipole, flow model, Malmquist, lumpy H0) has zero effect on ΔM_B (K2).
   - A local expansion excess at z < 0.023 is ≤ 4.7% at 2σ and affects O2 only.
   - The Gaia zero point is a small same-sign common mode between the ladder and the GC clocks. DR4 is out (2 Dec 2026, arXiv:2612.03531), with GC parallaxes good to about 9 µas.
4. **The costs of the two corners are about equal.**
   - World (i) needs an SN-host-specific bias that leaves NGC 4258 alone, *plus* O2 about 2σ high.
   - World (ii) needs the ladder-free family to be 2.2–2.9σ low, *plus* a model. EDE pays for SPT and Lyα; CGK pays for ages and BBN.

**New measurement: the same-galaxy c×t vs ladder test (TSCT prototype).** R = D(c×t)/D(ladder) is predicted to be 1.068 in world (i) and 1.000 in world (ii).

| c×t class | ⟨R⟩ | vs world (ii) | vs world (i) |
|---|---|---|---|
| kilonova, VLBI shock-front, dust parallax (3 galaxies) | 1.096 ± 0.065 | +1.5σ | +0.4σ |
| SN II tailored EPM (M51, NGC 1637, NGC 6946) | 0.918 ± 0.042 | −1.9σ | −3.6σ |
| all six | 0.971 ± 0.035 | −0.8σ | −2.8σ |

- The two c×t classes disagree with each other at 2.3σ.
- The verdict flips on the same input (SN II EPM) that moves U2.
- A decision needs σ(⟨R⟩) ≤ 0.017, i.e. at least 9 homogeneous galaxies at 5% each.
- The pre-registration of the homogeneous version (TSCT-H: consistency gate, power gate, success and kill rules) is in CHALLENGE.md §7. **Its power gate fails today**, so it is recorded and not run.

**What decides, and when:**
- **Primary:** LSST lensed SN Ia gold sample. SN Ia absolute magnitude from F·Δt² is free of H0, the mass sheet, the ladder and r_d; it needs 13 or more systems at 0.15 mag each. LSST started 29 June 2026 and should yield about 10 usable systems a year, so about 2029–2030.
- **Supporting:** TDCOSMO at about 2% (≥ 2028); O5 sirens; PLATO and Gaia DR5 clocks.
- **Cheapest step now:** tailored EPM for SNe II in ≥ 6 SH0ES/CCHP hosts (SN 2023ixf in M101, SN 2024ggi in NGC 3621, SN 2012aw in M95, …), plus homogeneous JWST TRGB for M51 and NGC 6946. This settles the SN II question that both U2 and TSCT turn on. No published spectral-modelling distance exists yet for those hosts.

**Open item:** the TDCOSMO-2026 letter (2610.14881) quotes a no-SN combination 3.7σ from Planck and a ladder-free one 2.7σ from Planck. Their contents are unverified.

## S: SN II spectral-modelling distances in ladder hosts (pre-registered 2026-12-16 ~06:30 UTC, before any model of a real SN is run)

**Why.** U2 and the TSCT prototype both turn on one input: SN II tailored-EPM distances. In the three common hosts they give R = D_EPM/D_ladder = 0.917 ± 0.042. That is below both worlds (i: 1.068, ii: 1.000). The other c×t methods give 1.096 ± 0.065. Either tailored EPM is biased, or the ladder distances of these hosts are, or N = 3 is a fluctuation.

**Literature check (2024–26).**
- Tailored-EPM distances exist for:
  - SN 1999em, 11.4 (+1.0/−0.9) Mpc (Vogl+20, 1911.04444; t0 prior taken from Dessart & Hillier 06);
  - SN 2005cs, 7.34 ± 0.39 Mpc (Csörnyei+23, 2305.13943);
  - SN 2004et / SN 2017eaw, 5.99 ± 0.36 / 6.44 ± 0.29 Mpc (Csörnyei+23, 2302.03112);
  - SN 2023zcu, 27.8 ± 2.0 Mpc (2601.14830; that number was earlier mis-attributed in this project to SN 2023ixf);
  - ten Hubble-flow SNe, giving H0 = 74.9 ± 1.9 (Vogl+25, 2411.04968).
- None found for SN 2012aw (M95), SN 2013ej (M74), SN 2008bk (NGC 7793), SN 1999gi (NGC 3184), SN 2004dj (NGC 2403), SN 2023ixf (M101) or SN 2024ggi (NGC 3621). New distances for these would be new.
- The Vogl emulator is not public. Vogl+25 quote ~1e5 s per model in C-TARDIS.
- TARDIS main (commit 416ddb3, 2026-12-15) now contains a Type IIP workflow (non-LTE H, bound-free/free-free, thermal balance). It is validated against C-TARDIS ("ct19") for the plasma state after the first update and the second transport pass, but not for converged spectra. Vogl's atomic data are public (christians_atomdata_converted_04Dec25.h5, sha256 9311…d831).
- Measured cost here: one iteration of the 19-element, 30-shell ct19 test model takes 90–155 s at 1e6 packets on 4 cores. A converged model is estimated at ~20–50 min.

**Method (fixed now).**
- Model set-up as Vogl+19/20, reproduced exactly from the ct19 test model:
  - power-law density with ρ_0 from Vogl+19 eq. 35 (μ_e = 1.52);
  - inner boundary at τ_e ≈ 20;
  - CNO-equilibrium composition (H/He = 5, N/He = 6.8e-3, C/He = 1.7e-4, O/He = 1e-4 by number) plus Z × solar metals, 19 elements;
  - T_inner fixed per model.
- T_ph is the electron temperature at τ_e = 2/3, as in Vogl+20.
- Θ is computed from my model's surface brightness: Θ = sqrt(4π f_obs / S_model), where S = L/(4π R_ph²). It is a least-squares fit over B, V and I to photometry corrected for MW extinction, with Θ/v = Θ/v_ph.
- In the kill test, T_ph is matched to the target by interpolating in log T_inner between models that bracket the target.

**S1 kill test, run first (forward reproduction, SN 2005cs).**
- Epochs 11.61, 14.21 and 19.12 d after MJD 53548.73. These are the three Csörnyei+23 Table 5 epochs that also have C20 values.
- Inputs at each epoch: the published t, n, v_ph and T_ph; Z = 1 baseline (Z = 0.5 and 2 as sensitivity); E(B−V) = 0.03, R_V = 3.1.
- Observed BVI: Pastorello+09 photometry from the Open Supernova Catalog, interpolated to each epoch.
- Primary statistic: r_e = (Θ/v)_mine / (Θ/v)_C23.
  - PASS if |⟨r⟩ − 1| ≤ 0.05 and every |r_e − 1| ≤ 0.10. The 0.10 is the per-epoch Θ/v error the authors themselves adopt, and their C20 → C23 emulator update moved Θ/v by 0–10%.
  - KILL (pipeline not credible; no new distances will be reported from it) if |⟨r⟩ − 1| > 0.05 or any |r_e − 1| > 0.10.
  - INFEASIBLE if ≥ 2 of the first 6 models fail to converge after one retry with 2× packets, or a converged model takes > 2 h wall time.
- Diagnostic only, not part of the criterion: the model BVI colours at the target T_ph against the observed colours, and the spectral shape against the observed spectrum.
- Second check, also before any new host: the same test on SN 1999em, Vogl+20's three epochs.

**S2 (only after S1 passes). New hosts.**
- Targets: SN 2012aw, 2013ej, 2008bk, 1999gi and 2004dj, plus any other ladder-host SN II with ≥ 2 spectra in the first ~30 d, BVI(or gri) photometry, and t0 known to ≤ 2 d.
- Fit per epoch: (T_ph, n) by matching colours and the Hα/Hβ profile on a small model grid; v_ph from the model fit to the Fe II λ5169 / Hβ absorption; Z fixed at 1, varied 0.5–2 as a systematic.
- Distance from the θ/v–t regression with the light-curve t0 prior. A distance counts only with ≥ 2 epochs and σ_D ≤ 10%.

**S3 success and kill for the programme.**
- R_SNII is computed on one homogeneous ladder scale: primary TRGB (EDD/CCHP); Cepheid (SH0ES / H0DN) secondary.
- SUCCESS: N ≥ 6 SN II hosts in total (published plus new), with σ(⟨R_SNII⟩) ≤ 0.03. The test is read as follows:
  - (i) if ⟨R⟩ is within 2σ of 1.068 and > 2σ from 1.000;
  - (ii) if the reverse holds;
  - (iii) "EPM biased low" if ⟨R⟩ < 1.000 by > 2σ. Then the Vogl+25 H0 is rescaled by ⟨R⟩ and the U2 SN II input is replaced.
  - inconclusive otherwise.
- KILL of the programme: S1 fails, or fewer than 6 hosts are reachable.
- Expected outcome (honest): S1 has maybe even odds, because the TARDIS-main IIP port is new and only validated at early iterations. Even on success, σ ≈ 0.03 may not separate (i) from (ii) (Δ = 0.068 ≈ 2.3σ).

### S1b: colour-matched variant (pre-registered 2026-12-16 06:53 UTC (commit f70fd78), before any bracketing model has finished)

**Why it is added, and what is already known.**
- Two models exist, both below target T_ph: cs_e1 (T_ph 6403) and em_1 (T_ph 6565).
- No model brackets any target yet, and no S1 r value has been computed at a target T_ph.
- Diagnostic (code/compare_v20.py, code/zeta_diag.py) on Vogl+20's published best-fit spectra, extracted from the vector figures of the arXiv source:
  - At the same T_ph, my models look 0.1–0.2 mag redder in intrinsic B−V than Vogl's emulator. For example, mine is 0.63 at 6403 K, against Vogl's 0.39–0.45 at 6350–6460 K.
  - Both codes define T_ph as T_e at τ_e = 2/3. So the T_ph label may not map to the same radiation field in the two codes.
- If so, matching T_ph (S1) tests label equivalence, not the distance method.
- S2 cannot use a published T_ph for new SNe at all. It must match the model to the observed spectrum.
- S1b therefore tests the method S2 will actually use.

**S1b method.**
- Same models, epochs, photometry, E(B−V) and statistic as S1.
- Only the choice of model differs. At each epoch, T_inner is chosen so that the model's synthetic B−V, reddened by the adopted E(B−V) and redshifted, equals the observed B−V.
- The choice interpolates linearly in log T_inner between the models that bracket the colour, extrapolating only if no bracket exists and flagging it.
- Θ is then fitted over BVI exactly as in S1.
- v* is held at the S1 value.

**S1b criteria.**
- Same as S1: PASS if |⟨r⟩ − 1| ≤ 0.05 and every |r_e − 1| ≤ 0.10; otherwise KILL.
- A colour extrapolated more than 0.10 mag beyond the hottest or coolest model makes that epoch INCOMPLETE. It needs another model, not a verdict.

**How S1 and S1b are read together.**
- S1 PASS and S1b PASS: pipeline credible; go to S2.
- S1 KILL and S1b PASS: the T_ph labels differ between codes, but the distance method reproduces. S2 may proceed with colour or spectrum matching. The S1 failure is reported prominently.
- S1b KILL: no new distances from this pipeline, whatever S1 gives. The programme switches angle.

### S1/S1b note on the statistic (written 2026-12-16 07:37 UTC, commit a45be82, before any epoch is bracketed)

**The inconsistency.**
- killtest_eval.py computes Θ = sqrt(f/S) with S = L/(4π R_m²), where R_m = v_ph,model × t_exp. That is the model's own photosphere.
- It then forms Θ/v with the published v_ph.
- The consistent pairing is Θ/v_ph,model = t_exp × sqrt(4π f/L) = t_exp / D_lum,model. In it, the photospheric radius cancels, and only the model luminosity at the observed flux matters.
- The pre-registered statistic therefore equals r_prereg = r_consistent × (v_ph,model / v_pub).
- The two agree when the model photosphere lands at the input velocity. My models miss it by up to ~10% (v_ph/v* = 0.81–0.98, set by partial recombination).

**How it will be reported.**
- The pre-registered r_prereg (S1, S1b) gives the formal verdict.
- r_consistent = D_pub/D_mine per epoch is reported next to it, labelled as a post-hoc correction of a definitional inconsistency.
- It is not used to overturn a pre-registered KILL. If the two disagree on PASS/KILL, the verdict is "pipeline equivalence not established". The disagreement itself measures how sensitive tailored EPM is to where the photosphere is placed.
- Interim numbers already seen at this point (extrapolated, not bracketed, so not results):
  - S1 r_prereg: cs_e1 0.945, em_1 0.902.
  - S1b r_prereg: cs_e1 0.907 (colour extrapolated by 0.37 mag), em_1 1.045.

### S3 status from the host census (2026-12-16 07:39 UTC, commit cef9419; results/snii/HOSTS.md), recorded before any S2 computation
- Reachable hosts meeting the pre-registered S2 data criteria: 3 published (NGC 1637, M51, NGC 6946) plus 2 new (M95/2012aw, M74/2013ej), so **N = 5 < 6**.
- **Programme-level S3: KILLED by data availability.**
- Every other candidate fails at least one pre-registered criterion. The candidates are:
  - the de Jaeger+22 calibrators;
  - the H0DN SN II list;
  - SN 2014bc in the maser anchor NGC 4258;
  - SN 2023ixf and SN 2024ggi;
  - the M61 pair.
- S1/S1b continue as a stand-alone cross-code test of tailored EPM. Any S2 distances are exploratory and are labelled post-kill.

### S1/S1b interpolation-accuracy rule (2026-12-16 08:05 UTC, commit a5f5545; applies uniformly to all six epochs)

**Why.**
- T_ph turned out to be a strongly nonlinear, jump-like function of T_inner near the H-ionization transition. For cs_e1, T_ph = 6595 K at T_inner 11293 and 8831 K at 17490.
- A two-model bracket can therefore span a large T_ph interval. Linear interpolation across that interval is not accurate.

**Rule.**
- An epoch's interpolation counts as final only if the bracketing interval satisfies both:
  - for S1, its T_ph span is ≤ 8%;
  - for S1b, its observed-colour bracket span in B−V is ≤ 0.15 mag.
- Otherwise a model is added at the secant point in ln T_inner. When the S1 and S1b points are within 3% of each other, their mean is used.
- The budget is up to 6 models per epoch.

**Reporting and verdict.**
- Values from coarse brackets are reported as superseded.
- The verdict uses the refined values. This holds whichever direction the refinement moves r.

**Values seen at the time of writing (coarse brackets):**

| Epoch | T_ph bracket | S1 r_prereg | S1 r_cons | S1b r_prereg | S1b r_cons | Final? |
|---|---|---|---|---|---|---|
| cs_e1 | 6595–8831 K, 34% | 1.124 | 1.233 | 0.940 | 0.988 | no, refine |
| em_1 | 7204–8062 K, 12% | 1.003 | 1.021 | 1.029 | 1.048 | no, refine |

### S1 convergence disclosure and pre-registered retry (2026-12-16 09:01 UTC, commit ca2cb1b; the retries were launched right after this commit)

**What I found.**
- Every finished S1 model reports TARDIS's own flag `converged = False`. That covers 11 models, including all of the first six: em_1_10771, cs_e1_9880, cs_e1_11293, em_1_13105, em_1_14531 and cs_e1_17490.
- TARDIS's criterion (config, from the ct19 test model): more than 80% of shells must have |Δt_rad|/t_rad and |ΔW|/W below 5%. This must hold for 4 consecutive iterations (hold_iterations = 3), checked on t_rad and W only.
- The models run a fixed 12 iterations (`stop_if_converged = False`). TARDIS logging was not captured, so I cannot tell from the existing logs whether the flag fails because of Monte Carlo noise in W at 5e5 packets or because the plasma state is still moving.
- I did not act on this when the first models finished. That is a protocol lapse, recorded here.

**What the pre-registration says.** "INFEASIBLE if ≥ 2 of the first 6 models fail to converge after one retry with 2× packets." I read "converge" as TARDIS's own flag, the strictest available reading.

**Retry (now).**
- code/snii/conv_diag.py reruns a model with identical set-up but 2× packets (1e6 per iteration, 4e6 final) and the same 12 iterations.
- It logs per iteration:
  - the fraction of shells inside the 5% threshold for t_rad and W;
  - the median and maximum relative changes;
  - the photospheric T_ph and v_ph.
- The first two of the first six models are retried first: em_1_10771 and cs_e1_9880.
  - If both fail the flag, S1 is **INFEASIBLE** as pre-registered, and no S1 PASS/KILL verdict will be given.
  - If both pass, em_1_13105, cs_e1_11293, em_1_14531 and cs_e1_17490 are retried in turn, until either two failures (INFEASIBLE) or five successes.
- **Diagnostic only, not part of any verdict:** how much T_ph, the BVI colours and Θ/v change between the 5e5 model and its 2× retry. This tells whether the baseline numbers can be used at all.

### S2 decision (2026-12-16 09:01 UTC, commit ca2cb1b; before any S2 computation): not run

The host census already KILLED programme-level S3 (N = 5 < 6). S2 was kept only as an exploratory extension. On checking the ladder distances of the two new hosts, it is not worth its cost:

- **M95 (SN 2012aw).** The ladder distance is ambiguous at the 0.5 mag level:
  - Cepheid μ = 29.85 ± 0.09 (Graham+97 / Freedman+01);
  - TRGB μ = 30.39 ± 0.13 (Sakai+04), or 29.92 (Rizzi+07).
- **M74 (SN 2013ej).** The TRGB values span 29.81 (JWST, 2503.10438) to 30.04 (Jang & Lee 14). Bose+15 also reports weak CSM interaction, which conflicts with the "normal SN II" pre-selection.
- **Expected gain.** Assume tailored-EPM errors of ~8% and these ladder spreads, giving per-host R errors of ~10% (M74) and ~15% (M95). Adding both hosts changes σ(⟨R_SNII⟩) from 0.042 to about 0.037. That cannot move any reading of the TSCT. It would cost about 24 model-hours.
- **Directive applied:** do not pursue demonstrably unproductive methods. S2 is dropped. The SN II line ends with S1, the cross-code reproduction of tailored-EPM Θ/v, and its verdict.

## S4: geometric-anchor test of tailored EPM on SN 1987A (pre-registered 2026-12-16 09:11 UTC, commit 243036d; before any SN 1987A model or velocity measurement)

**Why this test.**
- Every world-(i) scenario, including the G-step model, requires the ladder-free SN II tailored-EPM H0 (74.9 ± 1.9 stat, Vogl+25) to be biased high by about 8%. The TSCT host ratio R = 0.917 ± 0.042 points the same way, but its weight rests on ladder distances of non-calibrator galaxies that disagree with each other at the 10% level.
- An absolute test needs an SN II whose distance is geometric. The only one with photospheric-phase data is SN 1987A in the LMC:
  - its distance is set by detached eclipsing binaries, 49.59 ± 0.55 kpc (Pietrzyński+19);
  - its explosion time is exact (neutrino burst, MJD 46849.816), so each epoch gives a distance with no t0 lever.
- **Literature check (arXiv 2024–26).** No spectral-modelling ("tailored") EPM distance to SN 1987A was found. The older model-atmosphere EPM values (Eastman & Kirshner 1989, 49 ± 6 kpc; Schmidt+92) predate the modern method. SN 1987A is a blue-supergiant explosion, so a mismatch could be blamed on its peculiarity, but a match would be a real validation. The test is asymmetric in that sense, and that is stated here in advance.

**Condition.** S4 is run only if S1 is FEASIBLE and PASSES. A PASS means my pipeline reproduces the published Θ/v, so a result on SN 1987A transfers to the method behind 74.9.

**Inputs (fixed now).**
- t0 = MJD 46849.816.
- Photometry: Menzies+87 (SAAO; 1987MNRAS.227P..39M, Open Supernova Catalog source 47), BVI at the three epochs t = 2.05, 3.04 and 4.11 d. Observed B−V there is 0.23, 0.36 and 0.52.
  - These are the primary epochs; the verdict uses only them.
  - t = 5.04 d (B−V = 0.65, dereddened about 0.48, at the edge of the S1-validated colour range) is reported as secondary.
- Extinction: E(B−V)_tot = 0.17, R_V = 3.1, CCM89. Sensitivities: E = 0.15 and 0.19, and R_V = 3.4 for the LMC part.
- Velocity:
  - The Pun+95 CTIO/IUE spectra at t = 2.18, 3.18, 4.18 and 7.18 d (dates known to the day; I adopt +0.2 d for mid-night CTIO and ±0.2 d as the error) give the observed Hβ absorption-minimum velocity. Hα is a check.
  - A power law v(t) = a·t^(−b) fitted to these is evaluated at each photometric epoch.
  - The model v* is iterated until the model's Hβ absorption-minimum velocity matches within 3%, at most 3 models per epoch.
- Model:
  - set-up as S1 (power-law density, Vogl+19 ρ*, τ_in ≈ 20, CNO-equilibrium H/He envelope, 19 elements);
  - Z = 0.5 (LMC), with Z = 0.3 and 1.0 as sensitivities;
  - n = 10, with 8 and 12 as sensitivities at t = 3.04 d only;
  - T_inner colour-matched to the observed B−V (as in S1b), refined under the S1 interpolation rule.
- Per-epoch distance: D_e = t_e · v_ph,model / Θ_e, with Θ_e from the BVI least-squares fit. This is the consistent statistic. The pre-registered S1 pairing does not apply here, because v comes from my own fit.
- D_87A is the mean of the three primary epochs. σ is the larger of (scatter/√3) and (0.10/√3)·D. The 0.10 is the per-epoch Θ/v error Vogl+25 adopt.
- Reference distance: D_ref = 49.59 ± 0.55 (DEB) ⊕ 0.7 kpc (position of SN 1987A relative to the LMC barycentre, inclined disc), giving ±0.9 kpc. Cross-checks:
  - the light-echo distance to SN 1987A itself, 49.1 ± 2.2 kpc (2305.03456);
  - the ring geometry, 51.4 ± 1.2 kpc (Panagia).

**Readings (fixed now).** The statistic is Q = D_87A / D_ref.
- CONSISTENT: |Q − 1| ≤ 2σ_Q. It is labelled "validated at ≤ 5%" only if, in addition, |Q − 1| ≤ 0.05.
- EPM SHORT: Q < 1 − 2σ_Q. That supports the TSCT reading that EPM is biased short. In that case I report H0_EPM × Q, and the U2 SN II input is replaced.
- EPM LONG: Q > 1 + 2σ_Q.
- INFEASIBLE:
  - the velocity iteration does not match within 3 models at some primary epoch;
  - Hβ cannot be measured;
  - the S1 convergence rule fails.
- Whatever the outcome, Q is combined with the TSCT hosts, ⟨R⟩ is reported with and without SN 1987A, and the peculiarity caveat is stated.

**Timestamp correction (2026-12-16 09:15 UTC).**
- Three headers above were first written with estimated times: S1 convergence "09:05", S2 decision "09:05" and S4 "09:35". The S4 estimate was in the future.
- They are now corrected to the commit times: ca2cb1b at 09:01:10 and 243036d at 09:11:11.
- **Disclosure for S4.** Before writing S4, I had inspected SN 1987A's early BVI colours and the metadata and wavelength coverage of its spectra, in order to choose epochs. No model had been run and no velocity measured. The Hβ/Hα velocities were first measured at about 09:14, after commit 243036d (code/snii/linevel.py).

## T3: SBF-distance kill test of the SN-only time-like transition L5t (pre-registered 2026-12-16 09:20 UTC, before any SN − SBF residual was computed)

**Question.** T1 found L5t (all SNe Ia nearer than D_t ≈ 50–60 Mpc brighter by about 0.17 mag) disfavoured but not killed: min Δχ²(B−A) = 6.8 with nominal PV, 3.7 with doubled PV. The limiting factor was the peculiar-velocity noise of redshift distances inside 60 Mpc. T3 adds SN Ia hosts with IR SBF distances, which carry no PV error, on both sides of D_t. Only the step *within* SBF hosts is used: the SBF zero point is a free nuisance, so the test does not depend on the Cepheid-based SBF calibration.

**Scope (stated in advance).** T3 tests an SN-only luminosity transition. A universal G-step would also change SBF luminosities, so T3 does not test the GSM of 2408.03875, 2508.04395 and others. Credit: the SBF host sample and SN list are those of Garnavich+23 (arXiv 2204.12060), who used them to measure H0. I found no prior use of them to test a distance or lookback transition at about 50 Mpc.

**Data (fixed now).**
- SBF distances, Jensen+21 (arXiv 2105.08299) WFC3/IR table, total (m−M) errors. These errors are per-galaxy statistical plus population scatter, with no zero-point term. The hosts: IC 2597, NGC 383, 495, 524, 809, 890, 910, 1200, 1201, 1259, 1272, 1278, 2258, 2765, 2962, 3392, 4036, 4386, 5353, 5490, 5839, 6702, 6964, and ESO125-G006.
- Fornax hosts, Garnavich+23 Table 1 WFC3/IR column: NGC 1380 31.465 ± 0.075, NGC 1404 31.453 ± 0.084, NGC 1316 31.200 ± 0.093.
- SNe: every Pantheon+SH0ES row whose CID matches a Garnavich+23 SN, including PSNJ0107203 = SN 2015ar. All survey duplicates are kept, and the y-value is m_b_corr. In Pantheon+ there are 26 SNe across 24 hosts. Not in Pantheon+: 2000cx, 2003hv, 2006mr, 2015bo, 2016ajf, 2016arc, 2017hle.
- Covariance: the released STAT+SYS submatrix for these rows, as in T1, plus σ_μ,host² added to every pair of rows in the same host. This includes duplicates and different SNe in the same host. The released diagonal includes a PV-like term for some z < 0.01 rows. That inflates those rows' errors, which is conservative, and it is kept as released.

**Statistics.**
- **T3 alone (SBF rows only).**
  - Model A3: y = M + ε.
  - Model B3(D_t): y = M + Δ_SBF·[D_SBF < D_t] + ε.
  - I report Δ_SBF(D_t) ± σ and Δχ²_T3 = χ²_B3 − χ²_A3. D_t runs over the T1 grid where at least 3 SBF rows lie on each side.
  - The L5t prediction is the step Δ_B(D_t) from T1 model B. I report pull = (Δ_B,T1 − Δ_SBF)/√(σ_B² + σ_SBF²) at D_t = 50, 52.5, 55, 57.5 and 60.
- **Joint (decisive).** The rows are the T1 calibrators (Cepheid μ), the T1 non-calibrators with 0.003 < z < 0.15 (with SNe in SBF hosts removed), and the SBF rows (SBF μ). The covariance is the joint released submatrix plus the SBF host blocks.
  - Model A: y = M + δ·[cal] + s·[SBF].
  - Model B(D_t): y = M + Δ·[D < D_t] + s·[SBF], where D is the Cepheid, inverse-ladder (K2 geometry) or SBF distance as appropriate.
  - The two models have the same number of parameters. Δχ²(D_t) = χ²_B − χ²_A on the T1 grid, run for PV scale 1 and 2. The PV scale applies only to the z-based rows.

**Verdict on L5t (fixed now).** m is the minimum over D_t of the joint Δχ²(B−A).
- KILLED: m ≥ 9 at both PV scales.
- KILLED (nominal PV only): m ≥ 9 at PV×1 but < 9 at PV×2.
- SURVIVES: m < 4 at PV×1.
- INCONCLUSIVE: otherwise.
- REVIVED: T3 alone shows a step with Δχ²_T3 ≤ −9 at some D_t in [40, 70] Mpc, with pull < 2 against the T1 step. This overrides the above, and the joint result is reported beside it.

**Sensitivities (reported, not used for the verdict).**
- Fornax with the ACS values (31.609, 31.503, 31.583) in place of IR.
- NGC 1316 excluded: it is dusty, and its ACS and IR values differ at 3.4σ.
- A diagonal-plus-blocks covariance: RAW² + 0.10² on the diagonal, 0.10² between duplicate rows of the same SN, and σ_μ,host² between rows in the same host.
- SBF rows with D_SBF > 80 Mpc excluded (ESO125-G006).

**T3 result (2026-12-16 09:23 UTC; the header first read "09:33", a typo corrected in the next commit): INCONCLUSIVE.**
- Joint min Δχ²(B−A): 5.53 at D_t = 55 with PV×1; 1.27 with PV×2.
- SBF-only step at 55 Mpc: 0.082 ± 0.090. Pull against the T1 step: 0.39.
- REVIVED: no.
- Sensitivities: see RESULTS.md §5i. None meets the kill rule at both PV scales.
- L5t is parked after three attempts (directive 5).

**S4 literature correction (2026-12-16 09:27 UTC).** The S4 pre-registration said there was no tailored or spectral-modelling distance to SN 1987A. That holds only for 2024–26. Mitchell, Baron, Branch et al. 2002 (astro-ph/0204012, ApJ 574, 293) applied SEAM, with PHOENIX full-spectrum fits, to SN 1987A. They found μ_LMC = 18.5 ± 0.2 in the abstract, and 18.46 ± 0.12 as the value quoted in the LMC-distance review astro-ph/0310673. That is D ≈ 49.2 ± 2.7 kpc, or Q ≈ 0.99 ± 0.055 against D_ref. It is credited as prior art.
- **What it already says:** a full-spectrum-fitting EPM recovers the geometric distance of a SN II within about 6%. The 8% short bias that world (i) needs (Q ≈ 0.92) is disfavoured at only about 1.3σ.
- **What S4 adds, unchanged:** a test of the specific Vogl-type tailored-EPM pipeline that underlies the H0 = 74.9 result, at a target precision of about 4%. The S4 readings and conditions stand as written.

**SN II literature note (2026-12-16 09:37 UTC; first written as "09:52", corrected): SN 2023ixf (M101) and SN 2024ggi (NGC 3621).**
- **Li+25 (arXiv:2504.03856)** give an EPM distance to M101 of 6.35 (+0.31/−0.39) Mpc. Their EPM is *classical*: Eastman+96/Hamuy+01 dilution factors, Fe II 5169 velocities, BVI. Against the Cepheid distance of 6.85 ± 0.15 that gives R ≈ 0.93. Classical EPM with Eastman+96 dilution factors is known to run short, so this point is not evidence about *tailored* EPM. It is not added to the TSCT tailored-EPM set.
- **Dessart+26 (arXiv:2604.05145)** model SN 2023ixf with CMFGEN through the photospheric phase, but adopt the 6.85 Mpc distance rather than deriving one.
- **Zheng+25 (ApJ 988, 61; arXiv:2503.13974)** add SN 2023ixf to a light-curve-fitting sample and get H0 = 73.1 (+3.7/−3.5). That is a standard-candle route, not a geometric distance.
- **SN 2024ggi:** no EPM or tailored distance found.
- **Gap:** a tailored-EPM distance to M101, the best-calibrated SH0ES host and also the host of the SN Ia calibrator 2011fe, does not exist. It is the natural next SN II test (candidate S5), but only if S1 passes. It has not been pre-registered yet. The early CSM interaction restricts it to plateau epochs, about 20 d or later.

### S1′: conditional second approach to S1 (pre-registered 2026-12-16 09:50 UTC, before the S1 retry verdict is known)

**What the diagnostics show so far.** These are diagnostics only. Neither retry has finished, and no verdict has been reached.
- In the em_1_10771 2× retry, the median t_rad change per iteration falls from 0.113 (iteration 4) to 0.076, 0.052 and 0.034 (iterations 5–7). At iteration 7, every shell is within 5% (trad_frac = 1.00).
- W lags behind, with median changes of 0.136, 0.105 and 0.072 (W_frac 0.23–0.30).
- In a low-packet run (1e5, 20 iterations; scratchpad convdbg/), the dilute-blackbody t_rad estimate sits about 10–20% below the current outer-shell t_rad. Each damped step closes about half of that gap, while the estimate itself drifts down. This is a slow approach to a fixed point from the initial radiation field, not Monte Carlo noise.
- v_ph drifts at the same time: 7481, 7476, 7418, 7241, 7101, 6965, 6888 km/s (iterations 1–7). The 12-iteration baseline ended at 6668.
- In TypeIIPWorkflow, convergence is checked only at iterations 1–11 of a 12-iteration run, and the flag needs 4 consecutive converged checks. A model whose W settles at iteration 9 therefore fails the flag even when it is physically converged. **The likely failure mode is the iteration budget, not packet noise.**

**Trigger.** S1′ runs only if the pre-registered retry rule makes S1 INFEASIBLE, that is, if both em_1_10771_x2 and cs_e1_9880_x2 end with conv=False. S1′ counts as the second approach to the pipeline-validation candidate. If S1′ also fails, the TARDIS tailored-EPM line is closed (directive 5), and S4 and S5 are cancelled with it.

**Changes from S1. Nothing else changes: physics, set-up, T_inner choices, photometry, interpolation rule and verdict rule are all as in S1.**
- iterations = 31: up to 30 convergence checks, with stop_if_converged = True, so the run stops after 4 consecutive converged checks and then does the final iteration.
- Packets as in the S1 baseline: 5e5 per iteration and 2e6 for the final iteration.
- nthreads = 2 per model, so that two models share the 4 local cores without oversubscription.

**Validity.** A model counts only if TARDIS reports conv = True. S1′ is INFEASIBLE if 2 or more of its first 6 models fail to converge within 30 iterations.

**Model set and order.**
- Every baseline model that enters an S1 or S1b number is re-run at the same T_inner, starting with em_1 (10771, 13105, 14531, 14020), then cs_e1 (9880, 11293, 17490), em_2 (11500, 12010), cs_e2 (12500, 10000), cs_e3 (10500, 8400) and em_3 (10000).
- Refinement then follows the S1 bracketing rule, with at most 6 models per epoch. The S1b colour-matched models are rebuilt from the converged set by the same interpolation.

**Verdict.** As in S1: PASS if |⟨r⟩ − 1| ≤ 0.05 and every |r_e − 1| ≤ 0.10, with r_consistent reported alongside, and "pipeline equivalence not established" if r_prereg and r_consistent disagree.
- Reported as a diagnostic: Δ(T_ph, v_ph, B−V, V−I, Θ/v) between each 12-iteration baseline model and its converged counterpart.
- The 12-iteration S1 numbers are kept on record, but superseded.

**S1′ scheduling note (2026-12-16 09:58 UTC).**
- To save wall time, the worker session started S1′ speculatively at 09:58, on its idle cores, with queue_s1p_worker.txt (em_2, cs_e2, cs_e3, em_3).
- The local half (em_1, cs_e1) starts when the em_1 2× retry finishes.
- The S1′ outputs are not evaluated unless the S1 retry rule ends INFEASIBLE. If both retries converge, S1 continues as pre-registered, and the S1′ models are only reported as a convergence diagnostic.
- Separately, worker model cs_e3_8400 (S1, 12 iterations) crashed with a thermal-balance closure error (relative_level_residual 9.6e-5 > 2e-8). cs_e3 therefore has a single valid model (10500), and any refinement will need a T_inner between 8400 and 10500.

**Literature checks (2026-12-16 10:02 UTC); ideas dropped as prior art or infeasible.**
- **SN 2014bc in NGC 4258, the maser anchor.** It would give a geometric-anchor EPM test in a normal SN IIP, but there are only two spectra (+52 d and +102 d), and the SN lies 3.7″ from the nucleus. Polshaw+15 (arXiv:1509.00507) used it to calibrate the standardised-candle method, obtaining 7.08 ± 0.86 Mpc against the maser's 7.6. This is too late and too sparse for tailored EPM, so it is dropped. SN 1987A stays the S4 target.
- **Tailored EPM in 2026.** I found no follow-up to Vogl+25 (arXiv:2411.04968, A&A Oct 2025). The Local Distance Network report (arXiv:2510.23823) counts 19 published SNe II with modelling distances.
- **G-step paleoclimate or solar-luminosity kill.** This is prior art: Banik, Desmond & Samaras (arXiv:2411.15301) take L⊙ ∝ G^5.6, which implies a glaciation about 130 Myr ago, plus a stellar-age argument. The orbital-radius term (a ∝ 1/G) only strengthens it. Not pursued.
- **S5 data access.** WISeREP refuses automated access (HTTP 403). Optical photospheric spectra of SN 2023ixf are not in an open archive I can reach; there are NIR spectra on VizieR (arXiv:2507.11877) and raw data in the LT archive (PQ23A01). S5 is parked unless S1′ passes and a data route is found.

**S1 retry, first result (2026-12-16 10:32 UTC): em_1_10771_x2 ends with conv = False.**
- The run was 2× packets (1e6 per iteration, 4e6 final) and 12 iterations.
- Per-iteration convergence (results/snii/conv_retry/em_1_10771_x2.conv.txt):
  - t_rad: trad_frac reached 1.00 at iteration 7. The median change fell from 0.113 to 0.008 by iteration 11.
  - W: W_frac was 0.97 at iteration 10 and 1.00 at iteration 11.
  - That is only consec = 2 at the last check (iteration 11), against the 4 the flag requires.
- So the failure is the iteration budget, as anticipated in S1′, not Monte Carlo noise.
- **Pre-registered diagnostic (baseline 5e5/12 iterations → retry 1e6/12 iterations):**

| | Baseline | Retry |
|---|---|---|
| T_ph | 6565 | 6571 |
| v_ph | 6668 | 6654 |
| B−V | 0.551 | 0.563 |
| V−I | 0.631 | 0.636 |
| Θ/v (model v) | 2.291 | 2.273 |

  - That is a −0.8% change in Θ/v, about ten times smaller than the S1 tolerances.
- cs_e1_9880_x2 was not converged at iteration 7 (W_frac 0.17). It is left to finish for its diagnostic. The S1 INFEASIBLE / S1′ decision is recorded when it ends.

**S1 retry verdict (2026-12-16 10:35 UTC): S1 is INFEASIBLE as pre-registered; S1′ is triggered.**
- cs_e1_9880_x2 had consec = 0 at its iteration-8 check. Only checks 9–11 remained, so at most 3 consecutive checks could pass, against the 4 the flag needs (TARDIS: `consecutive_converges_count >= hold_iterations + 1`). conv = False was therefore certain, and I stopped the run at 10:34.
- The iteration-8 state is in results/snii/conv_retry/cs_e1_9880_x2.conv.txt: T_ph 6450, v_ph 3979, W_frac 0.20. The 12-iteration baseline ended at T_ph 6403, v_ph 3903.
- Both retries end with conv = False, so S1 gives no PASS/KILL verdict. S1′ runs as pre-registered; both local runners are active, on em_1_10771 and em_1_13105.
- The worker's "negative L" (cs_e2_10000) is a sign artefact: every stored spectrum has a descending wavelength grid, so the unsigned trapezoid integral is negative. Nothing else is affected.
- From 10:40 UTC the project switches to "breakthrough mode" (user directive). S1′ and S4 keep running in the background but get no attention unless a selected hypothesis needs them. See BREAKTHROUGH.md.
