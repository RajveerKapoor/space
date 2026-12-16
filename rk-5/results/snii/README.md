# SN II spectral-modelling distances (project S; pre-registration in PLAN.md §S)

- `code/snii/iip_model.py`: one Vogl-style SN II model with the TARDIS-main Type IIP workflow. The set-up is copied from the regression model `ctardis_complex.yml`: CNO-equilibrium envelope, Z × Asplund09 metals, ρ0 from Vogl+19 eq. 35, inner boundary at τ_e ≈ 20, fixed T_inner. It also records v_ph and T_ph at τ_e = 2/3.
- `code/snii/theta_fit.py`: Bessell BVI synthetic photometry (Vega = 0.03, CALSPEC alpha_lyr_stis_012), CCM89 reddening, Θ = sqrt(f_obs/S), Θ/v in d/Mpc.
- `code/snii/drive_killtest.py`: driver that runs two or three models per epoch, bracketing the target T_ph.
- `code/snii/killtest_eval.py`: compares Θ/v from these models with the published tailored-EPM values. The primary comparison is SN 2005cs against Csörnyei+23 Table 5; the second is SN 1999em against Vogl+20.
- Environment: TARDIS main at commit 416ddb3 (2026-12-15), conda-lock environment (Python 3.14, numba 0.65.1), atomic data christians_atomdata_converted_04Dec25.h5 (sha256 9311…d831, from tardis-regression-data via Git LFS).
- Cost measured here: about 4–5 min per iteration at 5e5 packets with two models sharing 4 cores. 12 iterations plus a 2e6-packet final pass come to about 1 h per model.
