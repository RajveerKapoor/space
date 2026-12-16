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

One caveat makes the optimistic end less likely. Bella's gain comes mostly from Planck high-ℓ, which our stack cuts at ℓ < 1000 (TT) and replaces with ACT and SPT. Bella's own text also reports a 2.8σ ω_b–BBN tension for two fields, which would fail the leave-one-out BBN criterion on its own even if the ladder passed.
