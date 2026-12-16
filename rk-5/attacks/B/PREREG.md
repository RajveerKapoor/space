# Attack B: pre-registration (refines BREAKTHROUGH.md Phase 3, "Attack B")

Written 2026-12-16 12:24 UTC (from `date -u`), **before any Attack-B likelihood evaluation**. This file may tighten the
BREAKTHROUGH.md criteria. It does not loosen them. Prior of this attack: *the CMB/BAO inference of H0 is wrong because of
new pre-recombination physics*. I argue for that prior as hard as the data allow. If the data kill it, the deliverable is
the strongest rigorous E-family no-go result.

## 0. Literature check (done before writing this file)

| Work | Data | Result relevant here |
|---|---|---|
| Bella, Poulin, Vagnozzi & Knox, arXiv:2604.13535 | Planck NPIPE (CamSpec PR4) + PR3 lensing + DESI DR2 + Pantheon+ (+ H0DN 73.50 ± 0.81) | n = 3 axions, θ_i = 2.8 fixed, one field per log10 z_c bin. Q_DMAP: 1 field 2.6σ, **2 fields 1.5σ**, 3 fields 1.3σ. Profile-likelihood H0 without H0DN: 70.59 (+1.66/−1.24) for 2 fields. ω_b tension with BBN grows to 2.8σ for 2 fields (their text). **No ACT DR6, no SPT-3G** ("natural avenues for future work"). Code is public: mAxiCLASS, github.com/marcobeIIa/mAxiCLASS (cloned at commit b5a3af98). |
| Khalife et al. (SPT-3G), arXiv:2507.23355 | SPT-3G D1 ± ACT ± Planck ± DESI | Single-field EDE: SPT alone 2.3σ, SPT + DESI 1.5σ, Planck + ACT + SPT ≈ 3.6σ (as quoted in the brief). |
| H0 World Cup II, arXiv:2607.13283 | Planck PR4 + ACT DR6 + SPT-3G D1 + DESI DR2 + Pantheon+ + M_B prior | Single-field EDE Q_DMAP 2.51σ; NEDE 3.06σ; EMG 2.72σ; RnR 3.05σ. Other E-classes 4.2–5.4σ. No multi-field EDE. |
| Du, Li, Zhang & Zhang, arXiv:2611.32552 | Planck (ℓ-cut) + ACT DR6 + SPT-3G D1 + joint lensing + DESI DR2 + **JWST UVLF z = 7–12.5**; **no SNe** | Single-field EDE Q_DMAP 0.1σ, but only because the z = 11–12.5 UV luminosity function is added; without z ≥ 11 bins Q = 1.4σ; EDE + α_s without JWST Q = 1.8σ (H0 69.80). No SNe, no per-dataset tensions, posterior means only. Credited. The JWST UVLF is astrophysics-model-dependent and is **not** in our dataset list; it is not used for the (b) verdict. |
| rk-5 PLAN.md (this project) | our SPA-cut + DESI DR2 + Pantheon+ (+ M_B prior) | Single-field EDE ladder Q_DMAP **2.71σ with SPT**, **1.86σ without SPT**. SPT-3G D1 is the decisive dataset. |

**Conclusion.** As of this date I found no published test of **multi-field EDE**, or of any E-family model, against
Planck + ACT DR6 + SPT-3G D1 + DESI DR2 + SNe + ladder under a "no dataset > 2σ" criterion. The gap named in BREAKTHROUGH.md is
real, and candidate 1 fills it.

## 1. Data (fixed now)

This is `rk-5/code/cmb_pipeline.py`, unchanged except for the theory code:
- Planck 2018 plik-lite cut at the ACT multipoles (TT < 1000, TE/EE < 600), Planck 2018 low-ℓ TT, τ ~ N(0.0566, 0.0058);
- ACT DR6 CMB-only lite, with A_act ~ N(1, 0.003);
- SPT-3G D1 T&E lite (candl, internal Tcal/Ecal priors);
- DESI DR2 BAO (13 points);
- Pantheon+ with zHD > 0.01 and no calibrators, M_B profiled analytically. **Variant:** DES-Y5 in place of Pantheon+;
- ladder: M_B ~ N(−19.253, 0.027);
- BBN: ω_b ~ N(0.02218, 0.00055) (PRIMAT, as in PLAN.md). **Tightening:** BBN must also pass with
  ω_b ~ N(0.02236, 0.00036). This is the "standard-rates" alternative, used here as a stricter second BBN arm. If I can't verify it from a paper, I drop it and say so; it is never used to pass a model.

The **U2** ladder-free absolute scale H0 ~ N(69.1, 1.1) and the **ages** t_U ~ N(13.57, 0.275) Gyr (GC-III, as in the pipeline) are **not** in the (b) criterion. They enter the reported global fit (§5).

Theory codes:
- ΛCDM and single-field EDE: CAMB, as before.
- Multi-field EDE: mAxiCLASS through its classy wrapper, at accuracy settings matched to CAMB for ℓ ≤ 9000. Before use, I validate against single-field CAMB EarlyQuintessence: the same (f, z_c, θ_i) must give CMB χ² within 1.0 of CAMB at a reference point. The ΛCDM limits must also agree within 0.5.

## 2. Candidates (order fixed now)

1. **C1: two-field axion EDE**, exactly as in Bella+26:
   - n = 3 and θ_i = 2.8 for both fields;
   - log10 z_c,1 ∈ [3, 3.75] and log10 z_c,2 ∈ [3.75, 4.5];
   - f_1, f_2 ∈ [0, 0.3].
2. **C2: three-field axion EDE with free initial angles**: N = 3 fields in Bella's three bins, each with θ_i,k ∈ [0.5, 3.05]. This is the most flexible member of the axion-EDE family that the public code supports, i.e. "EDE plus one ingredient" (extra fields and freed angles).

If C1 and C2 both fail, I change angle as BREAKTHROUGH.md requires (§4). A third candidate is added only with its own
dated pre-registration appended below, never retroactively.

## 3. Criteria

Define χ²_tot = CMB + BAO + SN + priors (+ BBN). The **ladder Q_DMAP** is sqrt(χ²_min(all + ladder) − χ²_min(all)). Both minima are the lowest found by any start or profile point for that model.

**Kill test (first, before anything else).** For the candidate, compute the MAP of "all, no ladder" and the MAP of "all + ladder", with SPT-3G D1 included. Rules:
- Use at least 3 starts per fit, because EDE posteriors are multimodal: the published 2-field best fit region, a low-f start, and a high-f start (f_1 + f_2 ≈ 0.15).
- Add a profile in total f_EDE at fixed points if the free fit stalls.
- Use the minimiser only (L-BFGS-B then Powell, as in the pipeline). No MCMC.

**Kill.** C_k is killed if **Q_DMAP(ladder) ≥ 2.0σ**. In addition:
- Minimiser noise is known to be about 0.3–1 in χ². If Q_DMAP sits in [1.8, 2.2]σ, I run two more starts before deciding.
- The decision uses the lowest χ² pair found. Better minimisation of the *no-ladder* fit can only raise Q, so stopping early on that fit cannot help a candidate.

**Success (b).** All of the following must hold at the joint fit:
1. Q_DMAP(ladder) < 2σ.
2. **Leave-one-out Q_DMAP ≤ 2σ for every other dataset d** ∈ {Planck-cut + lowℓ + τ, ACT DR6, SPT-3G D1, DESI DR2, Pantheon+ (and DES-Y5 as a variant), BBN (both arms)}. Here Q_d = sqrt(χ²_min(all) − χ²_min(all∖d) − χ²_min(d alone, same model)).
   - For the ladder and BBN, χ²_min(d alone) = 0.
   - For DESI and the SNe, the d-alone fit is a background-only fit.
   - For each CMB experiment, the d-alone fit uses the same model, minimised with 2 starts.
3. **A prediction** in which the model's best fit and the best ΛCDM refit to the same data differ by **Δχ² ≥ 9** for at least one of:
   - SO baseline (TT/TE/EE, ℓ ≤ 5000; white noise and beams from SO science goals 2019);
   - SPT-3G full survey;
   - CMB-S4;
   - DESI DR3 (forecast errors scaled from DR2 by √(volume)).
   The refit is a ΛCDM fit to the noiseless model spectra, with ΛCDM parameters free (a **tighter** rule than an unrefitted difference).

## 4. If both candidates fail: the no-go deliverable

**Class 𝒜.** Axion-like EDE with N ≤ 3 fields, V_k ∝ (1 − cos θ)^3, and log10 z_c ∈ [3, 4.5]. Single-field results (CAMB) and multi-field results (mAxiCLASS) are both included. The no-go reports:
- the lowest ladder Q_DMAP found over 𝒜, with its data and its minimiser caveat;
- the **midpoint profile**: Δχ²(H0 fixed at 70.8, no ladder) − χ²_min(no ladder), the cost of reaching the minimum H0 that goal (b) needs. Implemented as a Gaussian H0 prior of width 0.05;
- the joint likelihood with **U2 and the ages as an independent arm**: Q_DMAP(ladder | all + U2 + ages), and the significance of the ladder against the combination.

The claim is limited to class 𝒜 and to these likelihoods (Planck 2018 lite, not PR4). Any loss of precision from that choice is stated.

## 5. Reporting, if any candidate is positive

- The global fit with U2 and the ages added.
- Every dataset's χ² against ΛCDM.
- S8.
- ω_b against BBN.
- The prediction.

A positive is marked "candidate (b), pending adversarial review", never "solved".

## 6. Environment record (filled in as it is built)

- pip: camb 2.0.5, cobaya 3.6.2, candl-like 2.2.0, classy 3.4.5.0 (installed 2026-12-16).
- Cloned (untrusted, into /home/user/ext/): mAxiCLASS @ b5a3af98, spt_candl_data (depth 1).
- The rest is recorded in RESULT.md.
