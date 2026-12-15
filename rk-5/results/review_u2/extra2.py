"""Third batch: TD analysis-choice systematic; kilonova-GW170817 shared peculiar-velocity covariance (GLS).
Usage: python -I -B extra2.py"""
import sys, numpy as np
sys.path.insert(0, "/home/user/space/rk-5/results/review_u2")
import combine as cb
# TD class: TDCOSMO-2026 with +1.5 analysis-choice sys (half the 2025-v4 -> 2026 shift of the SLACS+SL2S-combined value)
s_tdc = np.hypot(2.35, 1.5)
m_sn, s_sn = 68.9, 2.83
w = np.array([1/s_tdc**2, 1/s_sn**2]); mu = (w @ [71.1, m_sn]) / w.sum(); s = 1/np.sqrt(w.sum())
cb.R["TD_infl"] = ("TD_TDC26(+1.5sys)+lensedSN", mu, s, s)
base_R = ["maser_SD26", "TD_rk5", "GW_rk5", "SZ_rk5", "SARMkn_rk5", "CC_rk5"]
base_C = ["MSTO_rk5", "WD", "UTh"]
r = cb.run("TD with +1.5 analysis sys", [("TD_infl" if k == "TD_rk5" else k) for k in base_R], base_C)
print(f"TD class -> {mu:.2f} +- {s:.2f}; combined H0 = {r['H0']:.2f} [{r['lo']:.2f},{r['hi']:.2f}], T_DN = {r['T_DN']:.2f}, T_CMB = {r['T_CMB']:.2f}")
# GLS for rulers only, with a shared NGC 4993 peculiar-velocity error between kilonova (inside SARM+kn) and GWTC-5 (GW170817-dominated)
names = ["maser", "TD", "GW", "SZ", "SARMkn", "CC"]
mu = np.array([71.6, 70.2, 71.7, 67.3, 67.2, 68.21]); sg = np.array([4.0, 1.8, 8.5, 17.3, 3.4, 3.93])
for shared in (0.0, 3.0, 3.4):
    C = np.diag(sg**2)
    # kilonova weight inside SARM+kn ~ 0.92 -> shared part of SARM+kn ~ 0.92*shared
    C[2, 4] = C[4, 2] = 0.92 * shared * shared
    Ci = np.linalg.inv(C); one = np.ones(len(mu))
    h = one @ Ci @ mu / (one @ Ci @ one); e = 1/np.sqrt(one @ Ci @ one)
    print(f"rulers-only GLS, shared pec-vel {shared}: H0 = {h:.2f} +- {e:.2f}; T_DN = {(73.5-h)/np.hypot(e,0.81):.2f}")
