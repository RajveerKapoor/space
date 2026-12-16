"""Attack A, PREREG section 5: mechanisms for the absolute-method split (alpha3).
M-ext: d lnD / dE(B-V) for an EPM-type BVI blackbody Theta fit and for the TRGB ladder distance (A_F814W = 1.725 E).
M-het: R_SNII and the split significance under every published stellar distance choice for the SN II / c x t hosts."""
import json, itertools
import numpy as np
from scipy.optimize import least_squares

h, c, k = 6.626e-34, 2.998e8, 1.381e-23
LAM = np.array([0.44, 0.55, 0.80])  # B, V, I (micron)

def ccm(lam, Rv=3.1):  # Cardelli, Clayton & Mathis 1989, optical/NIR, A_lambda/A_V
    x = 1 / lam
    out = []
    for xi in x:
        if xi >= 1.1:
            y = xi - 1.82
            a = 1 + 0.17699*y - 0.50447*y**2 - 0.02427*y**3 + 0.72085*y**4 + 0.01979*y**5 - 0.77530*y**6 + 0.32999*y**7
            b = 1.41338*y + 2.28305*y**2 + 1.07233*y**3 - 5.38434*y**4 - 0.62251*y**5 + 5.30260*y**6 - 2.09002*y**7
        else:
            a, b = 0.574 * xi**1.61, -0.527 * xi**1.61
        out.append(a + b / Rv)
    return np.array(out)

AL = ccm(LAM) * 3.1  # A_lambda per unit E(B-V)

def bb(lam_um, T):
    l = lam_um * 1e-6
    return 2*h*c**2 / l**5 / np.expm1(h*c / (l*k*T))

def theta_fit(T_true, E_true, E_assumed):
    f_obs = bb(LAM, T_true) * 10**(-0.4 * AL * E_true)   # theta=1
    f_der = f_obs * 10**(0.4 * AL * E_assumed)
    res = least_squares(lambda p: np.log(p[0]**2 * bb(LAM, p[1]) / f_der), x0=[1.0, T_true])
    return res.x[0], res.x[1]

def m_ext():
    rows = []
    for T in [5000, 6000, 7000, 8000, 10000]:
        th, Tf = theta_fit(T, 0.30, 0.35)   # assumed E too high by 0.05
        rows.append({"T": T, "dlnD_EPM_per_+0.05E": round(float(-np.log(th)), 4), "T_fit": round(float(Tf))})
    dlnD_trgb = float(-0.4 * np.log(10) / 2 * 1.725 * 0.05 * 2)  # mu = m - A; A too high by 1.725*0.05 -> mu too small
    dlnD_trgb = float(np.log(10) / 5 * (-1.725 * 0.05))
    # R = D_EPM / D_ladder ; effect of E assumed +0.05 on both
    out = {"EPM_blackbody": rows, "TRGB_dlnD_per_+0.05E": round(dlnD_trgb, 4)}
    worst = max(abs(r["dlnD_EPM_per_+0.05E"]) for r in rows) + abs(dlnD_trgb)
    out["max_|dlnR|_for_|dE|=0.05"] = round(worst, 4)
    out["verdict"] = "ACCEPT" if worst >= 0.10 else "REJECT (extinction cannot move R(N6946) by >= 0.10)"
    return out

def wmean(R, s):
    w = 1 / np.asarray(s)**2
    m = float(np.sum(w * R) / np.sum(w)); e = float(1 / np.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (np.asarray(R) - m)**2))
    return m, e, chi2

def ratio(D, sD, L, sL, extra=0.0):
    R = D / L
    return R, R * np.sqrt((sD / D)**2 + (sL / L)**2 + extra**2)

def m_het():
    # EPM / c x t distances (as in results/challenger2/ceiling.py)
    snii = {"M51": (7.34, 0.39), "NGC1637": (11.4, 0.95), "NGC6946": (6.26, 0.23)}
    ladder = {"M51": [("Cepheid 7.59", 7.59, 0.30), ("TRGB 8.58", 8.58, 0.30)],
              "NGC1637": [("JAGB 11.38", 11.38, 0.58)],
              "NGC6946": [("TRGB Anand+18 7.72", 7.72, 0.32), ("TRGB EDD 6.95", 6.95, 0.30), ("mean 7.34", 7.34, 0.39)]}
    other = {"NGC4993": (44.5, 0.8, [("SBF 40.7", 40.7, 2.4)]),
             "M81": (3.96, np.hypot(0.05, 0.29), [("Ceph 3.60", 3.60, 0.12), ("TRGB 3.73", 3.73, 0.12), ("TRGB 3.85", 3.85, 0.12)]),
             "NGC4151": (19.0, 2.5, [("Cepheid 15.8", 15.8, 0.4)])}
    res = []
    for choice in itertools.product(*[ladder[g] for g in snii]):
        Rs = [ratio(*snii[g], L, sL, 0.03) for g, (_, L, sL) in zip(snii, choice)]
        a, ea, _ = wmean([r for r, _ in Rs], [s for _, s in Rs])
        for och in itertools.product(*[other[g][2] for g in other]):
            Ro = [ratio(other[g][0], other[g][1], L, sL, np.hypot(0.03, 0.05)) for g, (_, L, sL) in zip(other, och)]
            b, eb, _ = wmean([r for r, _ in Ro], [s for _, s in Ro])
            res.append({"snii_choice": [c[0] for c in choice], "other_choice": [c[0] for c in och],
                        "R_SNII": round(a, 3), "sR_SNII": round(ea, 3), "R_other": round(b, 3), "sR_other": round(eb, 3),
                        "split_sigma": round((b - a) / np.hypot(ea, eb), 2)})
    sp = [r["split_sigma"] for r in res]
    return {"choices": res, "split_sigma_range": [min(sp), max(sp)],
            "verdict": "alpha3 not a constraint (some defensible choice < 1.5 sigma)" if min(sp) < 1.5 else "split robust to ladder choice (>= 1.5 sigma for all)"}

if __name__ == "__main__":
    out = {"M_ext": m_ext(), "M_het": m_het()}
    json.dump(out, open("/home/user/space/rk-5/attacks/A/split_mech.json", "w"), indent=1)
    print(json.dumps(out["M_ext"], indent=1))
    for r in out["M_het"]["choices"]:
        print(r["snii_choice"], r["other_choice"][1], r["R_SNII"], r["sR_SNII"], r["R_other"], r["split_sigma"])
    print(out["M_het"]["split_sigma_range"], out["M_het"]["verdict"])
