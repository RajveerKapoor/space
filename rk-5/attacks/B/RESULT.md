# Attack B: result (INTERIM: kill test not yet run)

Status at 2026-12-16 ~12:40 UTC: **no Attack-B likelihood has been evaluated yet.** Two environment steps were refused by the session's automatic permission check and are waiting for the user's approval:
- compiling mAxiCLASS (the public two-field EDE code, cloned to /home/user/ext/mAxiCLASS_src @ b5a3af98);
- `pip install` of the cloned spt_candl_data package, together with the Cobaya data fetch (`rk-5/code/fetch_cobaya_data.py`). The fetch supplies the Planck lite and low-ℓ files and the Pantheon+ covariance; the covariance is git-ignored in rk-4.

ACT DR6 CMB-only lite data must also be downloaded.

The kill-test code is written: `mfede_fit.py`. It uses the rk-5 likelihood stack with mAxiCLASS as the Boltzmann code and runs as soon as the environment exists.

## Screening estimate (TOY, not a result; from published and earlier rk-5 numbers only)

| Ingredient | Value |
|---|---|
| rk-5, 1-field EDE, ladder Δχ², our stack without SPT | 3.46 (Q 1.86σ) |
| rk-5, 1-field EDE, ladder Δχ², with SPT-3G D1 | 7.34 (Q 2.71σ) → SPT adds ≈ +3.9 |
| Bella+26, NPIPE stack: 1-field Q² → 2-field Q² | 6.76 → 2.25 (Δ = −4.5) |

The two ways of combining these effects bracket the answer:
- Treating the second field's gain as transferable to our stack gives Q² ≈ 7.34 − 4.5 ≈ 2.8, so **Q ≈ 1.7σ**.
- Treating the SPT penalty as additive on Bella's number gives Q² ≈ 2.25 + 3.9 ≈ 6.2, so **Q ≈ 2.5σ**.

The screening therefore **cannot decide** whether C1 is killed. The 2σ line sits inside the bracket, so the real-likelihood kill test is necessary.

One caveat makes the optimistic end less likely. Bella's gain comes mostly from Planck high-ℓ, which our stack cuts at ℓ < 1000 (TT) and replaces with ACT and SPT. Bella's own text also reports a 2.8σ ω_b–BBN tension for two fields. Section (i) below shows that figure holds only with PRIMAT nuclear rates; under the pre-registered BBN arm the tension is ≤ 0.9σ.

## (i) Independent BBN check on two-field EDE, from published numbers only (no new fits)

Bella+26 posterior means, 100ω_b (Tables S2/S3):
- 2 fields: 2.248 ± 0.017 (PD), 2.267 ± 0.017 (PDH0).
- ΛCDM: 2.228 ± 0.012 (PD), 2.242 ± 0.011 (PDH0).

BBN ω_b values are taken from Schöneberg 2024 (arXiv:2401.15054), Eq. 4 and Table 2. Tension = Δ / sqrt(σ_CMB² + σ_BBN²):

| BBN determination (100 Ω_b h²) | 2-field PD | 2-field PDH0 | ΛCDM PDH0 |
|---|---|---|---|
| **PREREG arm:** Schöneberg recommended, PDG abundances, 2.218 ± 0.055 | 0.5σ | 0.9σ | 0.4σ |
| PArthENoPE v3.0 (LUNA-era rates), PDG, 2.225 ± 0.033 | 0.6σ | 1.1σ | 0.5σ |
| PRyMordial with PRIMAT rates, PDG, 2.166 ± 0.039 | 1.9σ | 2.4σ | 1.9σ |
| Yeh+2022 D/H, PRyMordial (PRIMAT), 2.173 ± 0.036 | 1.9σ | 2.4σ | 1.8σ |

Bella+ quote 2.0σ for ΛCDM and 2.8σ for two fields against "PRIMAT" (Pitrou+21, arXiv:2011.11320). The PRIMAT ω_b value they use is not printed in the text I could read, so I cannot reproduce their 2.8σ exactly. It is consistent with the PRIMAT-rate rows above.

**Verdict for (i): not an independent kill under the pre-registration.** The BBN tension depends on the d(p,γ) rate:
- With the theory-based PRIMAT rate it is 2.4–2.8σ, which would fail the criterion. ΛCDM itself already sits at about 2σ on that rate.
- With the PDG / PArthENoPE (LUNA-calibrated) determination it is ≤ 1.1σ.

The pre-registered arm (0.02218 ± 0.00055) passes. The "tighter second arm" 0.02236 ± 0.00036 in PREREG §1 could not be verified as a BBN-only number: the closest printed value, 2.236 ± 0.034, is a BAO+BBN combination. As PREREG requires, **it is dropped**.

The PRIMAT-rate tension is reported as a disclosed systematic. It is not a criterion. The fits will recompute ω_b at our own MAP points with ACT and SPT included; higher-ℓ data may move ω_b.

## (ii)/(iii) Ready-to-run machinery (written; not executed)

- `mfede_fit.py`: the options `u2`, `ages` and `h0_pin` (midpoint profile, H0 fixed at 70.8 by a σ = 0.05 Gaussian) implement PREREG §4 and §5.
- `configs/`: three kill-test starts are prepared for each of no-ladder and ladder:
  - the published 2-field region;
  - low f;
  - high f.
- Further configs:
  - a ΛCDM reference;
  - the midpoint profile `C1_mid708`;
  - the global fit (+U2 + ages), with and without the ladder.
- `run_killtest.sh` runs the kill test two fits at a time. `summarize.py` computes the ladder Q_DMAP from the lowest χ² pair found.

## Environment log

- 2026-12-16: the user approved and ran the mAxiCLASS build (commit b5a3af98, `make -j4 libclass.a class` in /home/user/ext/maxiclass_build), exit 0.
  - The Makefile has OMPFLAG = -pthread, so CLASS runs single-threaded.
  - The Python wrapper (classy) is not built yet.
  - Still pending approval: the classy wrapper build, spt_candl_data plus the Cobaya data fetch, and the ACT DR6 lite data.

## BBN standard-rates arm: verification attempt (2026-12-16)

- I could not find the PREREG value N(0.02236, 0.00036) as a printed BBN-only number. It stays dropped, as PREREG requires.
- The nearest verified number is the LUNA d(p,γ) result of Mossa et al. 2020 (Nature 587, 210): Ω_b h² = 0.02233 ± 0.00036. Pisanti et al. (arXiv:2011.11537) give an empirical-rate value of 0.02235 ± 0.00037.
- I report the Mossa number as an extra BBN variant. It is not a criterion: it was chosen after the fact, so it cannot be used to pass a model.
- Against Bella+'s two-field posterior means, this LUNA arm gives:
  - 0.4σ for PD, 100ω_b = 2.248 ± 0.017;
  - 0.9σ for PDH0, 2.267 ± 0.017.

## DES-Y5 variant prep

`des_y5.py` drops in for the SN χ²:
- It profiles the offset analytically.
- Its covariance is covsys_000 + diag(MUERR_FINAL²), as in Cobaya.
- With DES-Y5, the ladder enters as a prior H0 ~ N(73.04, 1.04), because an M_B prior is undefined on the DES-Y5 magnitude scale.

It needs the sn_data DESY5 files, which come from the fetch that is still pending approval. Not yet run.
