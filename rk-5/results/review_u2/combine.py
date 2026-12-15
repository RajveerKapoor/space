"""Independent re-implementation of the U2 ladder-free combination (referee review_u2).

Written from scratch (does not import the project code). Reproduces abs_scale_combined.py, then varies:
  - input selection (ladder-friendly / CMB-friendly / alternative per-class choices),
  - asymmetric errors (Barlow 2004 'variable-width Gaussian') instead of symmetrised errors,
  - clock likelihood: profile over formation lag (max(z,0)^2, as rk-5), marginal over a flat lag
    (-2 ln Phi), or two-sided Gaussian,
  - the age-factor error A treated as one common nuisance for all clocks (profiled) instead of
    added independently to every clock.
Usage: python -I -B combine.py   (writes results/review_u2/scenarios.csv and prints a table)
"""
import numpy as np, pandas as pd
from scipy.stats import norm, chi2 as chi2d

K = 977.792
A0, sA0 = 0.95258, 0.01065          # pre-registered A (DESI DR2 + Pantheon+, curved, f_x <= 0.10)
H = np.linspace(55.0, 85.0, 30001)
DN = (73.50, 0.81)
CMB = (68.245, 0.45)


def ruler_chi2(mu, sp, sm, asym):
    if not asym:
        s = 0.5 * (sp + sm)
        return ((H - mu) / s) ** 2
    # Barlow (2004) variable-width Gaussian: sigma(x) = s1 + s2 (x - mu)
    s1 = 2 * sp * sm / (sp + sm)
    s2 = (sp - sm) / (sp + sm)
    sig = np.clip(s1 + s2 * (H - mu), 0.2 * min(sp, sm), None)
    return ((H - mu) / sig) ** 2


def clock_chi2(T, s, delay, A, sA, mode, commonA):
    """chi2 contribution of one clock as a function of H (if commonA, sA handled outside)."""
    tb = T + delay
    t0 = A * K / H
    st0 = 0.0 if commonA else t0 * sA / A
    sig = np.hypot(s, st0)
    z = (tb - t0) / sig
    if mode == "profile":
        return np.maximum(z, 0) ** 2
    if mode == "marginal":   # flat prior on lag >= 0 (unbounded): L ~ Phi((t0 - tb)/sig); normalised to 0 at t0 >> tb
        return -2 * norm.logcdf(-z)
    if mode == "gauss":
        return z ** 2
    raise ValueError(mode)


def total_chi2(rulers, clocks, asym=False, mode="profile", commonA=False, A=A0, sA=sA0):
    c = np.zeros_like(H)
    for r in rulers:
        c += ruler_chi2(r[1], r[2], r[3], asym)
    if not clocks:
        return c
    if not commonA:
        for k in clocks:
            c += clock_chi2(k[1], k[2], k[3], A, sA, mode, False)
        return c
    # A as a single nuisance shared by all clocks: profile over a
    best = np.full_like(H, np.inf)
    for a in A + sA * np.linspace(-4, 4, 161):
        cc = ((a - A) / sA) ** 2
        for k in clocks:
            cc = cc + clock_chi2(k[1], k[2], k[3], a, sA, mode, True)
        best = np.minimum(best, cc)
    return c + best


def summarise(c):
    i = np.argmin(c)
    ok = H[c <= c[i] + 1]
    t = lambda ref: np.sqrt(max((c + ((H - ref[0]) / ref[1]) ** 2).min() - c.min(), 0))
    return dict(H0=H[i], lo=ok.min(), hi=ok.max(), chi2min=c[i], T_DN=t(DN), T_CMB=t(CMB))


# ---------------------------------------------------------------- inputs: (name, mu, sig_plus, sig_minus)
R = {
    "maser_SD26": ("maser_SD26", 71.6, 4.0, 4.0),                  # rk-5 adopted (3.65 stat (+) 1.5 sys)
    "maser_SD26_asym": ("maser_SD26", 71.6, np.hypot(3.8, 1.5), np.hypot(3.5, 1.5)),
    "maser_P20": ("maser_Pesce20", 73.9, 3.0, 3.0),
    "maser_H0DN": ("maser_2M++_noN4258", 72.1, 2.7, 2.7),
    "maser_WF26": ("maser_Watkins26", 69.7, 2.7, 2.7),
    "maser_BHL21": ("maser_Boruah21", 69.0, 2.9, 2.8),
    "TD_rk5": ("TD_TDC26+lensedSN", 70.2, 1.8, 1.8),
    "TDC26": ("TDCOSMO26", 71.1, 2.4, 2.3),
    "TDC26_SLACS": ("TDCOSMO26+SLACS+SL2S", 71.3, 2.2, 2.1),
    "TDC25v4": ("TDCOSMO25v4+SLACS+SL2S+PP", 74.3, 3.1, 3.7),
    "H0LiCOW": ("H0LiCOW_XIII", 73.3, 1.7, 1.8),
    "Refsdal_K23": ("Refsdal_Kelly23_2best", 66.6, 4.1, 3.3),
    "Refsdal_K23_8": ("Refsdal_Kelly23_8model", 64.8, 4.4, 4.3),
    "H0pe": ("H0pe", 75.7, 8.1, 5.5),
    "Encore": ("Encore", 66.9, 11.2, 8.1),
    "SN2025wny": ("SN2025wny", 70.8, 8.2, 6.1),
    "GW_rk5": ("GW_GWTC5", 71.7, 8.5, 8.5),
    "GW_asym": ("GW_GWTC5", 71.7, 9.4, 7.5),
    "GW_Alf26": ("GW_Alfradique26", 69.9, 4.1, 4.0),
    "SZ_rk5": ("SZ_Xray", 67.3, 17.3, 17.3),
    "SZ_asym": ("SZ_Xray", 67.3, 21.3, 13.3),
    "SARMkn_rk5": ("SARM+kilonova", 67.2, 3.4, 3.4),
    "SARM": ("SARM", 69.0, 12.0, 10.0),
    "kn": ("kilonovaEPM", 67.0, 3.6, 3.6),
    "kn_pv": ("kilonovaEPM_pv250", 67.0, np.hypot(3.6, 5.6), np.hypot(3.6, 5.6)),
    "CC_rk5": ("CC_IMF+SPS", 68.21, 3.93, 3.93),
    "CC_stlib": ("CC_IMF+SPS+stlib", 68.50, 6.08, 6.08),
    "SNII_rk5": ("SNII_EPM_sys=stat", 74.9, 2.7, 2.7),
    "SNII_stat": ("SNII_EPM_stat", 74.9, 1.9, 1.9),
    "SNII_DN": ("SNII_EPM_H0DNrefit", 74.83, 1.85, 1.85),
    "SNII_sys2x": ("SNII_EPM_sys=2stat", 74.9, np.hypot(1.9, 3.8), np.hypot(1.9, 3.8)),
}
# clocks: (name, T, sigma, delay)
C = {
    "MSTO_rk5": ("MSTO_A+B", 13.74, 0.372, 0.0),
    "MSTO_rk5_d02": ("MSTO_A+B", 13.74, 0.372, 0.2),
    "WD": ("WD_NGC6397", 12.93, 0.54, 0.0),
    "UTh": ("UTh_J2038", 13.0, 1.1, 0.0),
    "GCIII": ("GC-III", 13.39, np.hypot(0.10, 0.23), 0.0),
    "GCIII_sys05": ("GC-III sys0.5", 13.39, np.hypot(0.10, 0.5), 0.0),
    "GCIV": ("GC-IV", 13.61, np.hypot(0.25, 0.23), 0.0),
    "GCIV_sys05": ("GC-IV sys0.5", 13.61, np.hypot(0.25, 0.5), 0.0),
    "M92_Ying": ("M92 Ying+23", 13.80, 0.75, 0.0),
    "Banik": ("field Banik26", 13.80, np.hypot(0.16, 0.4), 0.0),
    "Banik_sys08": ("field Banik26 sys0.8", 13.80, np.hypot(0.16, 0.8), 0.0),
    "Tomasetti": ("field Tomasetti25", 13.6, np.hypot(1.0, 1.3), 0.0),
}


def msto_combo(ta, sa, ya, tb, sb, yb):
    """A+B with fully correlated systematics, BLUE weights (full covariance)."""
    Cv = np.array([[sa ** 2 + ya ** 2, ya * yb], [ya * yb, sb ** 2 + yb ** 2]])
    Ci = np.linalg.inv(Cv)
    w = Ci.sum(1) / Ci.sum()
    return float(w @ [ta, tb]), float(np.sqrt(1 / Ci.sum())), w


def run(label, rk, ck, asym=False, mode="profile", commonA=False, A=A0, sA=sA0, extra_clocks=()):
    rul = [R[k] for k in rk]
    clk = [C[k] for k in ck] + list(extra_clocks)
    s = summarise(total_chi2(rul, clk, asym, mode, commonA, A, sA))
    s.update(label=label, n=len(rul) + len(clk), rulers="|".join(r[0] for r in rul),
             clocks="|".join(f"{c[0]}:{c[1]:.2f}+-{c[2]:.2f}(d{c[3]})" for c in clk), asym=asym, clock_mode=mode,
             commonA=commonA, A=A)
    return s


def lensed_sn_combo(keys):
    w = np.array([1 / (0.5 * (R[k][2] + R[k][3])) ** 2 for k in keys])
    m = np.array([R[k][1] for k in keys])
    return float((w * m).sum() / w.sum()), float(1 / np.sqrt(w.sum()))


if __name__ == "__main__":
    base_R = ["maser_SD26", "TD_rk5", "GW_rk5", "SZ_rk5", "SARMkn_rk5", "CC_rk5"]
    base_C = ["MSTO_rk5", "WD", "UTh"]
    rows = []
    add = lambda *a, **k: rows.append(run(*a, **k))
    # --- reproduction
    add("rk5 baseline (no SN II, d=0)", base_R, base_C)
    add("rk5 baseline d=0.2", base_R, ["MSTO_rk5_d02", "WD", "UTh"])
    add("rk5 + SN II (sys=stat)", base_R + ["SNII_rk5"], base_C)
    add("rk5 rulers only", base_R, [])
    add("rk5 rulers + SN II only", base_R + ["SNII_rk5"], [])
    # --- statistics variants on the baseline set
    add("baseline, asymmetric errors where available", ["maser_SD26_asym", "TD_rk5", "GW_asym", "SZ_asym", "SARMkn_rk5", "CC_rk5"], base_C, asym=True)
    add("baseline, clock marginal (-2lnPhi)", base_R, base_C, mode="marginal")
    add("baseline, clock two-sided Gaussian", base_R, base_C, mode="gauss")
    add("baseline, common A nuisance", base_R, base_C, commonA=True)
    add("baseline, A from DES-Y5 (0.9378 max)", base_R, base_C, A=0.93785, sA=0.00968)
    # --- one-at-a-time ladder-friendly swaps (no SN II)
    for lab, swap in [("maser -> Pesce20 73.9+-3.0", ("maser_SD26", "maser_P20")),
                      ("maser -> H0DN's 72.1+-2.7", ("maser_SD26", "maser_H0DN")),
                      ("TD -> TDCOSMO26 alone 71.1", ("TD_rk5", "TDC26")),
                      ("TD -> TDCOSMO26+SLACS+SL2S 71.3", ("TD_rk5", "TDC26_SLACS")),
                      ("TD -> TDCOSMO25v4 74.3", ("TD_rk5", "TDC25v4")),
                      ("TD -> H0LiCOW 73.3", ("TD_rk5", "H0LiCOW")),
                      ("SARM+kn -> SARM only (drop kilonova)", ("SARMkn_rk5", "SARM")),
                      ("CC -> stlib 68.5+-6.1", ("CC_rk5", "CC_stlib"))]:
        rr = [swap[1] if k == swap[0] else k for k in base_R]
        add("swap: " + lab, rr, base_C)
    add("drop CC", [k for k in base_R if k != "CC_rk5"], base_C)
    for lab, ck in [("MSTO -> GC-III only (13.39+-0.25)", ["GCIII", "WD", "UTh"]),
                    ("MSTO -> GC-IV only (13.61+-0.34)", ["GCIV", "WD", "UTh"]),
                    ("MSTO -> Banik only (13.80+-0.43)", ["Banik", "WD", "UTh"]),
                    ("MSTO -> GC-III, sys 0.5 (GC-I budget)", ["GCIII_sys05", "WD", "UTh"]),
                    ("MSTO -> M92 Ying+23 13.80+-0.75", ["M92_Ying", "WD", "UTh"]),
                    ("MSTO -> Tomasetti field 13.6+-1.6", ["Tomasetti", "WD", "UTh"])]:
        add("swap: " + lab, base_R, ck)
    # A+B with larger systematics (GC sys 0.5, field sys 0.8), fully correlated
    T_ab, s_ab, w_ab = msto_combo(13.61, 0.25, 0.5, 13.80, 0.16, 0.8)
    add(f"swap: MSTO A+B with sys 0.5/0.8 -> {T_ab:.2f}+-{s_ab:.2f}", base_R, ["WD", "UTh"],
        extra_clocks=[("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)])
    # SN II variants
    add("+ SN II stat only (74.9+-1.9)", base_R + ["SNII_stat"], base_C)
    add("+ SN II H0DN refit (74.83+-1.85)", base_R + ["SNII_DN"], base_C)
    add("+ SN II sys = 2 stat", base_R + ["SNII_sys2x"], base_C)
    # lensed-SN handling inside the TD class
    m1, s1 = lensed_sn_combo(["Refsdal_K23_8", "H0pe", "Encore", "SN2025wny"])
    mu_td = (71.1 / 2.35 ** 2 + m1 / s1 ** 2) / (1 / 2.35 ** 2 + 1 / s1 ** 2); s_td = 1 / np.sqrt(1 / 2.35 ** 2 + 1 / s1 ** 2)
    R["TD_8model"] = ("TDC26+lensedSN(Refsdal 8-model)", mu_td, s_td, s_td)
    add("swap: TD with Refsdal 8-model", [("TD_8model" if k == "TD_rk5" else k) for k in base_R], base_C)
    # rebuild TD class with asymmetric components as separate inputs
    add("TD split into components, asym errors",
        ["maser_SD26_asym", "TDC26", "Refsdal_K23", "H0pe", "Encore", "SN2025wny", "GW_asym", "SZ_asym", "SARMkn_rk5", "CC_rk5"],
        base_C, asym=True)
    # --- ladder-friendly composite scenarios
    LF1_R = ["maser_P20", "TDC25v4", "Refsdal_K23", "H0pe", "Encore", "SN2025wny", "GW_asym", "SZ_asym", "SARM", "CC_stlib"]
    add("LADDER-FRIENDLY 1: P20 masers, TDC25v4, no kilonova, CC stlib, asym; rk5 MSTO", LF1_R, base_C, asym=True)
    add("LADDER-FRIENDLY 2: LF1 + MSTO sys 0.5/0.8", LF1_R, ["WD", "UTh"], asym=True,
        extra_clocks=[("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)])
    add("LADDER-FRIENDLY 3: LF2 + SN II stat-only", LF1_R + ["SNII_stat"], ["WD", "UTh"], asym=True,
        extra_clocks=[("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)])
    LF4_R = ["maser_P20", "H0LiCOW", "GW_asym", "SZ_asym", "SARM", "CC_stlib"]
    add("LADDER-FRIENDLY 4 (aggressive): P20, H0LiCOW, no lensed SNe, no kn; MSTO big sys", LF4_R, ["WD", "UTh"], asym=True,
        extra_clocks=[("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)])
    add("LADDER-FRIENDLY 5 (aggressive): LF4 + SN II stat-only", LF4_R + ["SNII_stat"], ["WD", "UTh"], asym=True,
        extra_clocks=[("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)])
    add("LADDER-FRIENDLY 6 (moderate): P20, TDC26+SLACS+SL2S + lensed SNe, no kn, CC stlib, SN II sys=stat, rk5 MSTO",
        ["maser_P20", "TDC26_SLACS", "Refsdal_K23", "H0pe", "Encore", "SN2025wny", "GW_asym", "SZ_asym", "SARM", "CC_stlib", "SNII_rk5"],
        base_C, asym=True)
    # --- CMB-friendly composite
    add("CMB-FRIENDLY: WF26 masers, TDC26 + Refsdal 8-model, kn, CC, no SN II, MSTO d=0.2, DES-Y5 A",
        ["maser_WF26", "TD_8model", "GW_Alf26", "SZ_rk5", "SARMkn_rk5", "CC_rk5"], ["MSTO_rk5_d02", "WD", "UTh"],
        A=0.93785, sA=0.00968)
    D = pd.DataFrame(rows)
    cols = ["label", "H0", "lo", "hi", "chi2min", "n", "T_DN", "T_CMB"]
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 95)
    print(D[cols].round(2).to_string(index=False))
    D.to_csv("/home/user/space/rk-5/results/review_u2/scenarios.csv", index=False)
    # goodness of fit of the baseline
    print("\nP(chi2_5 <= 1.24) =", chi2d.cdf(1.24, 5), "; P(chi2_5 <= 1.65)=", chi2d.cdf(1.65, 5), " P(chi2_6<=1.65)=", chi2d.cdf(1.65, 6))
    print("MSTO A+B BLUE (rk5 sys 0.23/0.40):", msto_combo(13.61, 0.25, 0.23, 13.80, 0.16, 0.40))
    print("MSTO A+B BLUE (sys 0.5/0.8):", (T_ab, s_ab, w_ab))


def extra():
    """Second batch (after the A-definition check in a_nodes.py): A relative to the ladder-equivalent H0 and
    symmetric treatment of single-object / unquantified-systematics inputs."""
    base_R = ["maser_SD26", "TD_rk5", "GW_rk5", "SZ_rk5", "SARMkn_rk5", "CC_rk5"]
    base_C = ["MSTO_rk5", "WD", "UTh"]
    AE, sAE = 0.9590, 0.0085           # a_nodes.py: A_eff (cosmographic q0=-0.55 H0 over 0.023<z<0.15), all node sets
    AE15 = AE + 0.0057                 # f_x <= 0.15 (EDE-like omega_m at H0 = 73.5)
    rows = []
    add = lambda *a, **k: rows.append(run(*a, **k))
    add("baseline, A_eff (ladder-equivalent H0 definition)", base_R, base_C, A=AE, sA=sAE)
    add("baseline, A_eff + f_x<=0.15", base_R, base_C, A=AE15, sA=sAE)
    add("baseline, A_eff, + SN II sys=stat", base_R + ["SNII_rk5"], base_C, A=AE, sA=sAE)
    add("no SN II, no kilonova (symmetric exclusion)", [("SARM" if k == "SARMkn_rk5" else k) for k in base_R], base_C)
    add("SN II sys=stat, no kilonova", [("SARM" if k == "SARMkn_rk5" else k) for k in base_R] + ["SNII_rk5"], base_C)
    T_ab, s_ab, _ = msto_combo(13.61, 0.25, 0.5, 13.80, 0.16, 0.8)
    NEU_R = ["maser_H0DN", "TD_rk5", "GW_rk5", "SZ_rk5", "SARM", "kn_pv", "CC_stlib", "SNII_rk5"]
    add("NEUTRAL: H0DN masers, TD rk5, kn with pv 250 km/s, CC stlib, SN II sys=stat, rk5 MSTO, A_eff", NEU_R, base_C, A=AE, sA=sAE)
    add("NEUTRAL without SN II", [k for k in NEU_R if k != "SNII_rk5"], base_C, A=AE, sA=sAE)
    add("NEUTRAL, MSTO sys 0.5/0.8", NEU_R, ["WD", "UTh"], A=AE, sA=sAE, extra_clocks=[("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)])
    # rk-5 style A+B (stat weights, linear sys) with sys 0.5 / 0.8
    w = np.array([1 / 0.25 ** 2, 1 / 0.16 ** 2]); w /= w.sum()
    T2, s2 = float(w @ [13.61, 13.80]), float(np.hypot(np.sqrt((w ** 2 * [0.25 ** 2, 0.16 ** 2]).sum()), w @ [0.5, 0.8]))
    add(f"NEUTRAL, MSTO rk5-style combo with sys 0.5/0.8 -> {T2:.2f}+-{s2:.2f}", NEU_R, ["WD", "UTh"], A=AE, sA=sAE,
        extra_clocks=[("MSTO_A+B_bigsys_rk5style", T2, s2, 0.0)])
    D = pd.DataFrame(rows)
    print(D[["label", "H0", "lo", "hi", "chi2min", "n", "T_DN", "T_CMB"]].round(2).to_string(index=False))
    D.to_csv("/home/user/space/rk-5/results/review_u2/scenarios_extra.csv", index=False)


if __name__ == "__main__":
    print("\n===== extra scenarios =====")
    extra()
