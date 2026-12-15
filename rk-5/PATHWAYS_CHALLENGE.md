# Challenge: is there really no decisive pathway with current public data? (2026-12-15)

Numbers marked **[computed here]** come from light scripts in `/tmp/claude-0/s/917648213917/scratchpad/{tail,decomp,clockruler}.py`
(not committed). They are preliminary and unreviewed.

## 0. Verdict

**For localisation, the assessment largely survives.** It fails in one respect: two of the remaining escape routes can
be closed decisively in hours, and one of them is already closed below (preliminary).

Neither closure localises the 0.17 mag. They turn (c) from "two arms at ≈2–2.5σ, with escapes" into "two arms at
≈2–2.5σ, with no known escapes". Localisation is hard for a structural reason (§1): only absolute clocks and c×t rulers
break the ladder–r_d degeneracy, and their public versions disagree at 1.2–2.4σ.

## 1. Three structural facts that prune most ideas

1. **Rulers in ladder units are degenerate with r_d.** BAO in Cosmicflows-4 distance space, TF/FP inverse ladders
   (DESI PV) and Ho'oleilana-type shells all return r_d in ladder-Mpc: the 135.9 Mpc already known. None can localise.
2. **Sound-horizon-free does not mean early-physics-free.** The turnover scale scales as k_eq/h ∝ Ω_m·h/√ω_r. Under
   the Cyr-Racine–Ge–Knox scaling (h → λh, ω_r → λ²ω_r), this is invariant. So a k_eq analysis that assumes standard
   ω_r returns the *unscaled* h. The same holds for r_d-free CMB-lensing H0.
   - Consequence: the claim that the 88 r_d-free measurements (Pantos & Perivolaropoulos, arXiv:2601.00650) challenge
     early-time solutions does not hold for the scaling branch.
   - Only these break that branch: stellar clocks; c×t rulers at low z (masers, SN II EPM, time delays, sirens); T0;
     Y_p.
   - Implicit in arXiv:2107.13000; not found applied to the r_d-free compilations.
3. **The two breakers disagree [computed here].**
   - Clocks (GC-III ages with A = 0.951 ± 0.011, plus model-scaled CC): **68.5 ± 1.5**.
   - Rulers, with asymmetric errors symmetrised: masers 73.9 ± 3.0; tailored EPM 74.9 ± 1.9 (stat); TDCOSMO-2025 71.6;
     Refsdal 66.6; H0pe 75.4.
   - Results for the rulers, and the clock–ruler split:

     | Ruler set | Rulers | Split |
     |---|---|---|
     | EPM with statistical error only | 73.2 ± 1.3 | 2.35σ |
     | EPM with an *assumed* 1.5 systematic | 72.8 ± 1.5 | 2.05σ |
     | Without EPM | 71.5 ± 1.9 | 1.26σ |

   - Whichever family you trust decides the side. One measurement, tailored EPM, carries most of the leverage.

## 2. Ranked candidates

Score = P(decisive) × novelty. The criteria columns are: (i) public data, a few hours; (ii) can be decisive; (iii) not
published, based on a 2023–2026 search.

| # | Test | Side or class | P | Nov. | Score | (i) | (ii) | (iii) |
|---|---|---|---|---|---|---|---|---|
| 1 | **Tail closure:** CMB θ* + DESI z = 2.33 bound the K1 high-z loophole | 𝒞_E escape routes | 0.9 | 0.5 | 0.45 | yes (minutes) | yes, for the class; does not localise | not found; the idea that θ* bounds high-z DE is textbook |
| 2 | **L5t-Z:** close the last 50–60 Mpc transition window with post-2018 low-z SNe; extend to z_t = 0.3 | L5t (time-like SN-luminosity step) | 0.4 | 0.5 | 0.20 | yes | yes, for L5t | not found |
| 3 | **Common-host EPM:** tailored-EPM vs Cepheid/TRGB distances in the same galaxies (anchor-free, void-immune) | local scale vs r_d (**localising**) | 0.1 | 0.8 | 0.08 | compilation yes; re-modelling no | yes, if ≥ 6 hosts at ≤ 4% each | H0DN (2510.23823) lists it as future work |
| 4 | **Clock–ruler split** as a formal no-go for single-cause FLRW worlds | union of early and local single causes | 0.1 | 0.7 | 0.07 | yes (done, §1.3) | not now (≤ 2.4σ) | arXiv:2601.00650 splits by model dependence, not by clock vs ruler |
| 5 | **Gaia DR4 GC distances** feeding the GC-III distance prior | ages arm | 0.05 | 0.9 | 0.05 | yes | **no** (see note) | DR4 is 2 weeks old |

Note on 5: GC-III (arXiv:2503.19481) distances are "dominated by the prior" (EDR3), and its ≈ 5% shift from V20
distances left the oldest ages unchanged. DR4 cannot move t_U by the ≥ 0.3 Gyr that matters.

Note on 3: the one published Cepheid-host comparison found is SN 2023ixf in M101, using *classical* EPM:
6.35 (+0.31/−0.39) Mpc against 6.85 ± 0.15 Mpc (A&A 2025, aa55030-25).
- That is shorter, the wrong direction for "ladder distances too short".
- Tailored-EPM distances exist for SNe 1999em, 2005cs and 2017eaw (Vogl+20; Csörnyei+23, arXiv:2302.03112).
- More needs the TARDIS emulator (public availability unverified): days, not hours.
- Value: an EPM/ladder ratio of 1.00 ± 0.025 would exclude "local scale 8% short" at ≥ 3σ, independently of every
  anchor. **This is the single highest-value missing measurement.**

## 3. Top 2: pre-registration

### #1 Tail closure (preliminary result in hand)

**Class.** K1's escape routes at z > 2.4: a fraction f_x of non-diluting (w = −1) density at z = 2.33, or energy
exchange that makes the total matter density scale as ρ ∝ (1+z)^(3−ε). The first escape lowers K1 to 1.2–2.0σ at
f_x = 0.3. The second is referee issue K1-1.

**Statistic.** Θ ≡ [D_M(z*) − D_M(2.33)]/r_d.
- Observed: Θ_obs = (r_*/r_d)/θ* − D_M(2.33)/r_d.
- Predicted: Θ(f_x) = (D_H(2.33)/r_d) ∫_{2.33}^{z*} E(2.33)/E(z) dz, with matter, radiation (z_eq ∈ [3000, 4000]) and
  f_x.
- Use the full DESI covariance between D_M and D_H at z = 2.33, plus a 0.3–0.5% systematic on r_*/r_d.

**Data and URLs.**
- DESI DR2 BAO at z = 2.33: rk-4/data/bao, mirroring github.com/CobayaSampler/bao_data.
- Planck 2018: 100θ* = 1.04110 ± 0.00031, r_* ≈ 144.4 Mpc, r_drag = 147.09 Mpc (arXiv:1807.06209, Table 2).
- Cross-checks: θ* from ACT DR6 (arXiv:2503.14454) and SPT-3G D1 (arXiv:2506.20707), with values to be copied from
  those papers.
- r_*/r_d at the EDE best fit: one CAMB call (code/cmb_pipeline.py).

**Success.** Both conditions must hold:
- the 3σ upper bound on f_x is below 0.15 for both r_*/r_d systematics (0.3% and 0.5%), both z_eq values, and every
  θ* source;
- ε = 0.1 is excluded at ≥ 3σ.

K1 is then re-quoted with f_x set by the data, and the "1.2–2.0σ" escape is deleted from RESULTS and the map.

**Kill.** Either of these:
- the 3σ bound on f_x is ≥ 0.3;
- the bound moves by > 0.05 between θ* sources, or between ΛCDM and EDE values of r_*/r_d.

**Preliminary [computed here], Planck θ*.**
- Θ_obs = 55.30 ± 0.70.
- Predictions:

  | Case | Θ |
  |---|---|
  | f_x = 0.06 (the Λ fraction in ΛCDM at z = 2.33) | 55.32 |
  | f_x = 0.10 | 56.35 |
  | f_x = 0.20 | 59.21 |
  | f_x = 0.30 | 62.60 |
  | Matter only | 53.89 |

- Bounds on f_x:

  | r_*/r_d systematic | 2σ bound | 3σ bound | f_x = 0.3 excluded at |
  |---|---|---|---|
  | 0.3% | 0.114 | 0.140 | 9.7σ |
  | 0.5% | 0.121 | 0.150 | 8.7σ |

- ε = 0.10 gives Θ = 58.39, excluded at ≈ 4σ.

**Consequence.** K1 falls back to its f_x ≤ 0.10 value: 2.27σ for GC-III against R22, ≈ 2.0–2.3σ after the referee's
σ_A correction. **The arm is robust but still not decisive.**

### #2 L5t-Z: the last time-like transition window

**Class.** M = M0 + Δ·[D_emit < D_t], with a sharp step (width < 0.3 D_t), for any D_t from 10 Mpc to 1.2 Gpc. T1
leaves only D_t ≈ 50–60 Mpc. There, the 73/77 calibrator rows carry the step, while the 61 non-calibrator rows nearer
than D_t show Δ_nc = 0.036 ± 0.037 against the 0.172 needed. That deficit is 3.7σ with nominal peculiar-velocity (PV)
errors and 2.3σ with doubled PV errors.

**Data and URLs.**
- ZTF SN Ia DR2 (Rigault+25, A&A 694, A1). The table is at ztfcosmo.in2p3.fr/download/data, the path cited in
  arXiv:2605.14437 (/download returned 404 here). It is accessible through `pip install ztfidr`.
- Pantheon+ (local; github.com/PantheonPlusSH0ES/DataRelease).
- Flow model:
  - Pantheon+ VPEC/zHD (2M++);
  - for ZTF, CF4 from EDD (edd.ifa.hawaii.edu), or the treatment in Carreres+ (arXiv:2405.20409).
- Pocket-effect notes: arXiv:2509.04073 and 2508.20023, which adopts 0.026 mag.

**Protocol.**
1. Fit α, β, a host step and a *free* ZTF zero point M_ZTF on ZTF SNe at z > 0.02. The unknown ZTF absolute
   calibration (arXiv:2611.07794) then cancels.
2. Add the ZTF rows that are not in Pantheon+ (no match within 2″ and the same epoch) to T1's Models A and B.
3. Rerun the D_t scan from 10 to 300 Mpc with σ_v = 250 and 500 km/s.
4. Extend the scan to z_t ≤ 0.3 with free-form H(z) and Pantheon+, as a discontinuity search.

**Power gate.** Run the test only if both hold:
- ≥ 15 new SNe sit at D < 55 Mpc after cuts. My rate estimate is ≈ 20 for 2018–2020; it is unverified.
- The forecast σ(Δ_nc) for the joint sample with doubled PV errors is ≤ 0.045.

**Kill L5t.** All three must hold:
- Δχ²(B − A) ≥ 9 at every D_t with σ_v = 500 km/s;
- the joint Δ_nc is below 0.172 at ≥ 3σ throughout 45–65 Mpc;
- the discontinuity at z_t ∈ (0.07, 0.3) is excluded at ≥ 5σ.

**Survive.** Some D_t gives Δχ² < 4, with the joint Δ_nc within 2σ of 0.172.

**Controls.** Pre-November-2019 ZTF photometry only (or +0.026 mag); ZTF-only and Pantheon+-only Δ_nc agree within 2σ.

**Resolve first.** Perivolaropoulos & Stamou (arXiv:2604.12587) report ΔM ≈ 0.19 at 20 Mpc in Pantheon+; T1 rejects
D_t = 20 Mpc (Δχ² ≈ 31). The step set-ups differ; find out why before claiming a kill.

**Prior art.** 2208.11169, 2301.01024; PRD 110, L021304; ECH0EZ (2610.36051; ZTF H0, no transition test). No
ZTF-based transition test found.

## 4. Dead-simple finding: the target itself is model-dependent by ≈ 0.04 mag [computed here]

**BAO-only flat ΛCDM** (r_d = 147.09 Mpc): H0 = 69.03 ± 0.50, Ω_m = 0.2975 ± 0.0086.

**Pantheon+ M_B** in that geometry, with the full covariance:

| Sample | M_B |
|---|---|
| Hubble flow, 0.023 < z < 0.15 (N = 496) | −19.386 ± 0.007 |
| 0.3 < z < 2.3 (N = 494) | −19.399 ± 0.010 |
| Free-form inverse ladder, for comparison | −19.425 |

**So ΔM_B = 0.172 splits into three parts:**
- **0.133**: calibrators against Hubble-flow SNe (ΛCDM geometry);
- **+0.013**: low-z against high-z SNe;
- **+0.026**: the free-form H(z) following the departures of individual DESI points from ΛCDM. These are the same
  points that drive the w0wa preference.

The rk-4 joint ΛCDM fit gives 0.152. The needed r_d is 135.9 (free-form), 137.5 or 138.2 Mpc (ΛCDM, high- or low-z).
Quote EDE and K1 exclusions at both ends.

## 5. What would actually localise

Either would: **#3 done properly** (tailored EPM for ≥ 6 Cepheid/TRGB hosts at ≤ 4%: SNe 2023ixf, 2024ggi, 2017eaw,
2012aw, 2004dj, 1999em), or **t_U with a stellar-physics systematic ≤ 0.15 Gyr**. Neither is public data plus a few
hours. That is the defensible core of the original assessment.

## Sources

Checked on arXiv or abstract pages this session: 2503.19481, 2603.04872, 2411.04968, 2302.03112, aa55030-25,
2601.00650, 2604.12587, 2208.11169, 2301.01024, 2405.20409, 2509.04073, 2610.36051, 2611.07794, 2605.14437, 2510.23823.
TITAN DR1 (2604.16597) does not state its data availability. Quoted from memory or the brief, not re-verified: H0pe 75.4
(+8.1/−5.5), Refsdal 66.6 (+4.1/−3.3), MCP masers 73.9 ± 3.0.
