"""U1 Z-statistic recomputed under alternative (defensible) t0 definitions and clock error budgets (referee review_u2).
Usage: python -I -B u1_recheck.py  -> prints a table, writes u1_recheck.csv"""
import numpy as np, pandas as pd
K, H0, eH0 = 977.792, 73.50, 0.81
T0 = {"rk5 A=0.9526+-0.0107 (H(z=0) node)": (0.9526, 0.0107),
      "A_eff=0.959+-0.0085 (ladder-equivalent H0)": (0.9590, 0.0085),
      "A_eff, f_x<=0.15 (EDE-like omega_m)": (0.9647, 0.0085),
      "A_eff, f_x<=0.20 (omega_m=0.143 at H0=73.5)": (0.9709, 0.0085),
      "DES-Y5 A_max=0.9378 (H(0) node)": (0.9378, 0.0097)}
def combo(ta, sa, ya, tb, sb, yb, mode):
    if mode == "rk5":   # stat weights, linear sum of sys (as u1_verdict.combine_mstos)
        w = np.array([1/sa**2, 1/sb**2]); w /= w.sum()
        return w @ [ta, tb], np.sqrt((w**2 * [sa**2, sb**2]).sum()), w @ [ya, yb]
    C = np.array([[sa**2+ya**2, ya*yb], [ya*yb, sb**2+yb**2]]); Ci = np.linalg.inv(C); w = Ci.sum(1)/Ci.sum()
    return w @ [ta, tb], np.sqrt(1/Ci.sum()), 0.0
CLK = {"A GC-IV 13.61 (0.25, 0.23)": (13.61, 0.25, 0.23), "A' GC-III 13.39 (0.10, 0.23)": (13.39, 0.10, 0.23),
       "A GC-IV with GC-I sys 0.5": (13.61, 0.25, 0.5), "B Banik 13.80 (0.16, 0.40)": (13.80, 0.16, 0.40),
       "B Banik with sys 0.8": (13.80, 0.16, 0.8), "M92 Ying+23 13.80 (0.75 total)": (13.80, 0.75, 0.0),
       "B' Tomasetti 13.6 (1.0, 1.3)": (13.6, 1.0, 1.3)}
CLK["A+B rk5 combo (0.23/0.40)"] = combo(13.61, 0.25, 0.23, 13.80, 0.16, 0.40, "rk5")
CLK["A+B BLUE full cov (0.23/0.40)"] = combo(13.61, 0.25, 0.23, 13.80, 0.16, 0.40, "blue")
CLK["A+B rk5 combo (sys 0.5/0.8)"] = combo(13.61, 0.25, 0.5, 13.80, 0.16, 0.8, "rk5")
rows = []
for tn, (A, sA) in T0.items():
    t0 = A*K/H0; et = t0*np.hypot(sA/A, eH0/H0)
    for cn, (T, s, y) in CLK.items():
        zq = (T - t0)/np.hypot(np.hypot(s, y), et); zl = (T - t0)/np.hypot(s + y, et)
        zq2 = (T + 0.2 - t0)/np.hypot(np.hypot(s, y), et)
        rows.append(dict(t0_def=tn, t0=round(t0, 3), et0=round(et, 3), clock=cn, T=round(T, 3), Zq_d0=zq, Zlin_d0=zl, Zq_d02=zq2))
D = pd.DataFrame(rows); pd.set_option("display.width", 250)
print(D.round(2).to_string(index=False)); D.to_csv("/home/user/space/rk-5/results/review_u2/u1_recheck.csv", index=False)
