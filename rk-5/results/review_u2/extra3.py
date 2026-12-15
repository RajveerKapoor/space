"""Neutral selection with the kilonova error as published (no extra peculiar-velocity term). python -I -B extra3.py"""
import sys
sys.path.insert(0, "/home/user/space/rk-5/results/review_u2")
import combine as cb
AE, sAE = 0.9590, 0.0085
for lab, rk in [("NEUTRAL-b (kn as published 67.0+-3.6)", ["maser_H0DN", "TD_rk5", "GW_rk5", "SZ_rk5", "SARMkn_rk5", "CC_stlib", "SNII_rk5"]),
                ("NEUTRAL-b without SN II", ["maser_H0DN", "TD_rk5", "GW_rk5", "SZ_rk5", "SARMkn_rk5", "CC_stlib"])]:
    r = cb.run(lab, rk, ["MSTO_rk5", "WD", "UTh"], A=AE, sA=sAE)
    print(f"{lab}: H0 = {r['H0']:.2f} [{r['lo']:.2f}, {r['hi']:.2f}], chi2 = {r['chi2min']:.2f}/{r['n']}, T_DN = {r['T_DN']:.2f}, T_CMB = {r['T_CMB']:.2f}")
