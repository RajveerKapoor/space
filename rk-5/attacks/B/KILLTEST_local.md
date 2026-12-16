# Attack B, candidate C1 (two-field axion EDE): kill test run in the coordinator session

The user approved running this test in the coordinator session ("Run it here instead"). Session B's container refused the
mAxiCLASS build, so nothing was circumvented: the build and the run both happen here, with the user's approval.
**Session B does not run this test.**

Criteria, data and candidate are exactly those of `PREREG.md` (written by B at 12:24 UTC, before any likelihood evaluation).
This file records the numerical implementation, the validation, any deviation, and the result.

## 1. Environment (12:28–12:45 UTC, 2026-12-16)

- **Code.** mAxiCLASS, cloned from github.com/marcobeIIa/mAxiCLASS.
  - HEAD is `b5a3af98`, the same commit B pinned.
  - The owner name is spelled "marcobeIIa", with capital I's. Before cloning, I checked that this is the authors' own link: footnote 1 of arXiv:2604.13535 (Bella, Poulin, Vagnozzi & Knox) points to it.
  - Clone location: /home/user/marcobeiia/maxiclass.
- **Build.**
  - `make libclass.a class` with `-fopenmp`.
  - The Python wrapper (Cython 3.1.8, in a separate build venv) is built into `/home/user/ext/maxiclass_build/python`. It is **not installed**: the system classy 3.4.5.0 used by the rest of rk-5 is untouched.
  - `mfede_local.py` asserts at start-up that it imported the isolated build.
- **Shooting settings.** These are the authors' own (their driver `maxiCLASSy.py`): `tol_shooting_deltax = tol_shooting_deltaF = 0.01`, `background_Nloga = 100000`. With CLASS defaults, two-field shooting fails.
- **Code.**
  - `mfede_local.py` is B's `mfede_fit.py` with the numerical changes listed in its docstring.
  - `mfede_validate.py` is the pre-registered validation.

## 2. Accuracy settings

Every C1 fit, ladder and no-ladder, uses identical settings, so all differences cancel in Q:
- lensed C_ℓ to ℓ = 6500, zero-padded to 9000. The ACT DR6 lite windows end at ℓ = 6325 (checked from the sacc file), SPT-3G D1 lies below ℓ = 4000, and Planck lite is cut at ℓ < 1000;
- `delta_l_max = 1000`, halofit, HyRec (the CLASS default);
- `accurate_lensing = 0`.

**Why `accurate_lensing = 0`.**
- With `accurate_lensing = 1`, a single evaluation peaks at 5.6–5.8 GB of RSS. Four parallel fits exceeded the 14.3 GB memory limit. Two fits were OOM-killed in the first minute. The other two, still in their first evaluations, I stopped and restarted.
- Their partial logs are kept in `results_local/aborted_al1/`.
- With `accurate_lensing = 0` the peak is 1.1 GB.
- Measured cost at a two-field test point: total CMB Δχ² = +0.11 (SPT +0.13, ACT −0.01). That point has χ² ≈ 852, far from any fit; near the best fits the effect is smaller.

**ℓ_max 6500 vs 9000.** Both with `accurate_lensing = 1` and mPk: Δχ² = −0.35 at the ΛCDM point and −0.40 at the EDE point.

## 3. Pre-registered validation against CAMB (`results_local/validation*.json`)

Method:
- Same likelihood stack and same nuisance values.
- CMB χ² is summed over Planck-cut + low-ℓ TT, ACT DR6, and SPT-3G D1.
- The C_ℓ are fed to identical Cobaya likelihood objects.

| Test | Tolerance (PREREG §1) | mAxiCLASS − CAMB | Verdict |
|---|---|---|---|
| ΛCDM at the rk-5 ΛCDM best fit (HyRec) | 0.5 | **+1.09** (ACT DR6 +0.85, SPT +0.23, Planck-cut −0.04, low-ℓ +0.04) | **FAIL** |
| ΛCDM, CLASS switched to RECFAST | – (diagnostic) | +1.32 (ACT +1.27) | the offset is not recombination |
| Single-field EDE at the rk-5 CAMB ladder best fit (f_peak 0.0917, log10 z_c 3.518, θ_i 2.814), HyRec | 1.0 | **+0.30** (ACT +0.66, Planck-cut −0.50, SPT +0.12) | PASS |
| same, RECFAST | – | +0.59 | PASS |

Notes on the EDE row:
- For the EDE test, the mAxiCLASS inputs (f(a_c) = 0.0895, log10 z_c(a_c) = 3.516) were solved so that the peak of ρ_EDE/ρ_tot matches CAMB's `use_zc` definition: z_peak = 3298, f_peak = 0.09165.
- r_drag agrees to 0.005% (142.464 vs 142.458 Mpc).
- A first EDE test point was mismatched (a CAMB best-fit cosmology with a different EDE, χ² ≈ 900, Δ = −13.5). It is superseded and not used. It is kept in `validation.json` for the record.

**The ΛCDM criterion fails as pre-registered.**
- The offset is a code-level difference concentrated in ACT DR6. It appears at both points: +0.85 at ΛCDM and +0.66 at EDE.
- It is not specific to EDE, since the EDE implementation passes.
- **Its consequence for Q:** the offset is larger at the ΛCDM-like point (+1.09) than at the EDE point (+0.30). So relative to CAMB, mAxiCLASS can raise χ²_min(no ladder) more than χ²_min(ladder), and lower Q² by up to ≈ 0.8.
- **The bias therefore favours the candidate.** A **kill** found with mAxiCLASS would stand with CAMB. A **pass** would not be trusted until this is calibrated.
- Calibration plan: rerun the *single-field* kill test with mAxiCLASS (N = 1) and compare it with CAMB's single-field Q_DMAP = 2.71σ (PLAN.md).

## 4. Fits

- 2 data sets × 3 starts:
  - L0 (no ladder) and L1 (ladder);
  - starts A (the published two-field region: H0 70.5, f = 0.06/0.04), B (low f: 0.02/0.01) and C (high f: f_1 + f_2 = 0.15, H0 72.8).
- "all" = CMB + DESI DR2 + Pantheon+ + τ prior + ACT calibration prior + BBN (PRIMAT).
- Minimiser:
  - Py-BOBYQA over the 10 expensive parameters, with the 4 calibration nuisances profiled at each Boltzmann call;
  - then a Powell polish.
- Phase 1, started 12:56 UTC: L0_A, L0_C, L1_A, L1_C.
- Phase 2: L0_B, L1_B, and the single-field mAxiCLASS calibration.

## 5. Result

*(pending)*
