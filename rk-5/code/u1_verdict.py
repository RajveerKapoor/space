"""U1 universal clock test: apply the pre-registered statistic (PLAN.md, U1) to the compiled clocks.

t0 = A / H0DN for every member of C_FLRW that reproduces the distance-network H0.
A (DESI DR2 + Pantheon+, pre-registered) = 0.9526 +- 0.0107 (curved) ; sensitivity: DES-Y5 A = 0.9337 +- 0.0096.
Z_k = (T_k - delay - t0) / sqrt(sig_k^2 + sig_t0^2), sig_k with systematics in quadrature or added linearly.
Clock per class = the class's best measurement for the oldest objects, as selected in results/clocks/CLOCKS.md
(one row per class; no averaging over rows that share data).
"""
import numpy as np, json

GYR = 977.792
H0, eH0 = 73.50, 0.81
A_SETS = {"A_eff ladder-equivalent (REVIEW_U2 correction)": (0.959, 0.009),
          "PP node-based (pre-registered)": (0.9526, 0.0107), "DES-Y5 node-based (sensitivity)": (0.9337, 0.0096)}

# class: (label, age, err_stat_low, err_sys, source)
CLOCKS = {
    "A GC MSTO": ("oldest metal-poor GCs, Valcin+26 GC-IV", 13.61, 0.25, 0.23, "arXiv:2603.04872"),
    "A' GC MSTO (GC-III)": ("oldest GCs, GC-III 2025", 13.39, 0.10, 0.23, "arXiv:2503.19481"),
    "B field MSTO/SGB": ("oldest of 146,810 LAMOST/Gaia stars", 13.80, 0.16, 0.40, "arXiv:2607.00764"),
    "C WD cooling": ("NGC 6397, Campos+16 (+0.5 model)", 12.93, 0.21, 0.50, "arXiv:1512.03114"),
    "D eclipsing binaries": ("47 Tuc, Thompson+20 (not an oldest cluster)", 12.00, 0.50, 0.0, "arXiv:2001.01481"),
    "E asteroseismology": ("KIC 8144907 ([Fe/H] = -2.66)", 12.00, 0.60, 0.40, "arXiv:2407.17566"),
    "E' asteroseismology (HD 140283, single pipeline)": ("HD 140283 TESS; a second modelling gives ~13", 14.20, 0.40, 0.0, "arXiv:2510.11532"),
    "F U/Th": ("RAVE J2038-0023", 13.00, 1.10, 0.0, "arXiv:1706.02934"),
}


def t0_of(A, eA):
    t0 = A * GYR / H0
    et = t0 * np.hypot(eA / A, eH0 / H0)
    return t0, et


def z(T, es, sy, t0, et, delay, linear):
    sig = (es + sy) if linear else np.hypot(es, sy)
    return (T - delay - t0) / np.hypot(sig, et)


def combine_mstos(t0, et, delay, linear):
    # A and B: independent statistics, fully correlated isochrone systematics
    a, b = CLOCKS["A GC MSTO"], CLOCKS["B field MSTO/SGB"]
    w = np.array([1 / a[2] ** 2, 1 / b[2] ** 2]); w /= w.sum()
    T = w @ [a[1], b[1]]
    es = np.sqrt(w[0] ** 2 * a[2] ** 2 + w[1] ** 2 * b[2] ** 2)
    sy = w @ [a[3], b[3]]
    return T, es, sy, z(T, es, sy, t0, et, delay, linear)


out = {}
for aname, (A, eA) in A_SETS.items():
    t0, et = t0_of(A, eA)
    print(f"\n=== A from {aname}: t0(H0DN) = {t0:.3f} +- {et:.3f} Gyr")
    print(f"{'class':50s} {'T':>6s} {'Zq d=0':>7s} {'Zlin d=0':>8s} {'Zq d=.2':>8s}")
    rows = {}
    for k, (lab, T, es, sy, src) in CLOCKS.items():
        r = [z(T, es, sy, t0, et, 0.0, False), z(T, es, sy, t0, et, 0.0, True), z(T, es, sy, t0, et, -0.2, False)]
        rows[k] = dict(T=T, err_stat=es, err_sys=sy, Zq_d0=r[0], Zlin_d0=r[1], Zq_d02=r[2], source=src, what=lab)
        print(f"{k:50s} {T:6.2f} {r[0]:7.2f} {r[1]:8.2f} {r[2]:8.2f}")
    Tc, esc, syc, zq = combine_mstos(t0, et, 0.0, False)
    zl = combine_mstos(t0, et, 0.0, True)[3]
    zd = combine_mstos(t0, et, -0.2, False)[3]
    print(f"{'A+B combined (sys fully correlated)':50s} {Tc:6.2f} {zq:7.2f} {zl:8.2f} {zd:8.2f}   (+-{esc:.2f} stat +-{syc:.2f} sys)")
    rows["A+B combined"] = dict(T=Tc, err_stat=esc, err_sys=syc, Zq_d0=zq, Zlin_d0=zl, Zq_d02=zd)
    out[aname] = dict(t0=t0, et0=et, clocks=rows)

json.dump(out, open("/home/user/space/rk-5/results/u1/u1_verdict.json", "w"), indent=1)
