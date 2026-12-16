"""Challenger 3 (Agent X), rk-5, 2026-12-16.

Joint likelihood of the worlds W_E (new pre-recombination physics), W_L (biased ladder) and W_both
(both chains right, SN Ia physics changes between z<0.01 and z>0.023), on public numbers only.

Profiled parameters, per world member:
  h  = true H0;  f = local expansion excess at z < ~0.03 (prior from rk-5 T1: 0.019 +- 0.014);
  s  = ladder bias D_true/D_ladder for non-anchor galaxies (P1 members);  b = SN II tailored-EPM bias D_EPM/D_true.

Data blocks (all Gaussian except U2, which is the full ladder-free likelihood of results/review_u2/combine.py):
  O1   H0DN orthogonal path 1 (MW+LMC, Cepheids, SNe Ia, FP)          73.11 +- 0.92   arXiv:2510.23823 (Sec V.3.1)
  SBF  JWST-TRGB (anchored on NGC 4258) -> SBF, Cepheid-free           73.8 +- 0.7 +- 2.3  arXiv:2502.15935
  TF   Cepheid+TRGB-calibrated Tully-Fisher                             76.3 +- 2.1 +- 1.5  arXiv:2412.08449 (var.: 73.3+-2.1+-3.5, Boubel+24)
  SCM  SN II standardised candle, Cepheid/TRGB calibrated: de Jaeger+22 75.4(+3.8-3.7)+-1.5 (2203.08974) (+) Holas+26 70.6(+4.5-4.3)+-1.4 (2609.39804)
  N42  NGC 4258-only prediction of the MW Cepheid zero point, -0.028 +- 0.043 mag  (rk-4 results/anchor_consistency_zp.csv)
  TSCT non-EPM c x t / ladder ratio, M81 (SN 1993J VLBI) and NGC 4151 (dust parallax); NGC 4993 dropped (kilonova is in U2)
  EPM  SN II tailored EPM: host ratio R = 0.918 +- 0.042 (Challenger 2, 3% ladder term) and Hubble-flow H0 = 74.9 +- 1.9 (2411.04968)
  U2   ladder-free rulers + clocks (any FLRW), SN II removed (it enters through EPM); several selections (REVIEW_U2)
  early chain (W_L, W_both): BAO+BBN 68.5 +- 0.5 | CMB-LCDM (rk-5 fit) 68.245 +- 0.45 | CMB-SPA 67.19 +- 0.38
  EDE  (W_E-EDE, CMB variant only): rk-5 fits, chi2(h) = -3.51 + ((h-69.72)/1.10)^2 relative to LCDM best fit
  T1   (W_both-time only): penalty of a time-like SN step vs a calibrator offset, Delta chi2 = 6.8 (nominal PV) / 3.7 (doubled)

Run: python3 -I -B joint.py > joint.out
"""
import importlib.util
import itertools
import json
import math

import numpy as np
from scipy.stats import norm, chi2 as chi2d

spec = importlib.util.spec_from_file_location("cb", "/home/user/space/rk-5/results/review_u2/combine.py")
cb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cb)

K = 977.792
AE, sAE = 0.9590, 0.0085                         # REVIEW_U2 ladder-equivalent A_eff
hgrid = np.arange(60.0, 80.0001, 0.05)           # true H0
fgrid = np.linspace(-0.03, 0.07, 41)             # local expansion excess
sgrid = np.linspace(0.97, 1.17, 41)              # ladder bias (P1 members)
bgrid = np.linspace(0.70, 1.25, 221)             # EPM bias


def gauss(m, s):
    return (float(m), float(s))


def ivw(*pairs):
    w = np.array([1 / s ** 2 for _, s in pairs]); m = np.array([x for x, _ in pairs])
    return float((w * m).sum() / w.sum()), float(1 / math.sqrt(w.sum()))


# ------------------------------------------------------------------ data
D = dict(
    O1=gauss(73.11, 0.92),
    SBF=gauss(73.8, math.hypot(0.7, 2.3)),
    TF=gauss(76.3, math.hypot(2.1, 1.5)),
    SCM=ivw((75.4, math.hypot(3.75, 1.5)), (70.6, math.hypot(4.4, 1.4))),
    N42=gauss(-0.028, 0.043),
    TSCT=ivw((1.062, 0.101), (1.203, 0.172)),
    EPMR=gauss(0.918, 0.042),
    EPMH=gauss(74.9, 1.9),
)
TF_ALT = gauss(73.3, math.hypot(2.1, 3.5))
PAIRCOV = None     # optional pairwise anchor-correlation model (used by anchorcorr.py); None -> uniform ANC
ANC = 0.008        # common anchor-calibration fraction shared by O1, SBF, TF, SCM (N4258 1.5%, MW+LMC ~1%; partial overlap)

# ------------------------------------------------------------------ U2 selections (SN II removed everywhere)
T_ab, s_ab, _ = cb.msto_combo(13.61, 0.25, 0.5, 13.80, 0.16, 0.8)
base_R = ["maser_SD26", "TD_rk5", "GW_rk5", "SZ_rk5", "SARMkn_rk5", "CC_rk5"]
base_C = [cb.C[k] for k in ("MSTO_rk5", "WD", "UTh")]
NEU_R = ["maser_H0DN", "TD_rk5", "GW_rk5", "SZ_rk5", "SARM", "kn_pv", "CC_stlib"]
LF1_R = ["maser_P20", "TDC25v4", "Refsdal_K23", "H0pe", "Encore", "SN2025wny", "GW_asym", "SZ_asym", "SARM", "CC_stlib"]
LF6_R = ["maser_P20", "TDC26_SLACS", "Refsdal_K23", "H0pe", "Encore", "SN2025wny", "GW_asym", "SZ_asym", "SARM", "CC_stlib"]
m8, s8 = cb.lensed_sn_combo(["Refsdal_K23_8", "H0pe", "Encore", "SN2025wny"])
mu_td = (71.1 / 2.35 ** 2 + m8 / s8 ** 2) / (1 / 2.35 ** 2 + 1 / s8 ** 2); s_td = 1 / math.sqrt(1 / 2.35 ** 2 + 1 / s8 ** 2)
cb.R["TD_8model"] = ("TDC26+lensedSN(Refsdal 8-model)", mu_td, s_td, s_td)
CMBF_R = ["maser_WF26", "TD_8model", "GW_Alf26", "SZ_rk5", "SARMkn_rk5", "CC_rk5"]
CMBF_C = [cb.C[k] for k in ("MSTO_rk5_d02", "WD", "UTh")]
BIG = [("MSTO_A+B_bigsys", T_ab, s_ab, 0.0)] + [cb.C[k] for k in ("WD", "UTh")]
SEL = {  # name: (ruler keys, clocks, asym, A, sA)
    "CMB-friendly": (CMBF_R, CMBF_C, False, 0.93785, 0.00968),
    "baseline v2": (base_R, base_C, False, AE, sAE),
    "neutral": (NEU_R, base_C, False, AE, sAE),
    "LF1": (LF1_R, base_C, True, AE, sAE),
    "LF6": (LF6_R, base_C, True, AE, sAE),
    "LF2 (MSTO sys 0.5/0.8)": (LF1_R, BIG, True, AE, sAE),
}


def u2_curve(rkeys, clocks, asym, A, sA, shift_to=None):
    """Delta chi2(h) of the ladder-free set; if shift_to is given, every input is moved to the value predicted
    by a true H0 = shift_to (Asimov data): rulers to shift_to, clocks to t0 = A K / shift_to."""
    rul = [cb.R[k] for k in rkeys]
    clk = list(clocks)
    if shift_to is not None:
        rul = [(r[0], shift_to, r[2], r[3]) for r in rul]
        clk = [(c[0], A * K / shift_to - c[3], c[2], c[3]) for c in clk]
    c = cb.total_chi2(rul, clk, asym, "profile", False, A, sA)
    c = c - c.min()
    out = np.interp(hgrid, cb.H, c)
    lo = cb.H[c <= 1].min(); hi = cb.H[c <= 1].max()
    return out, float(cb.H[np.argmin(c)]), 0.5 * float(hi - lo)


# ------------------------------------------------------------------ world members
EARLY = {"BAO+BBN": (68.5, 0.5), "CMB-LCDM": (68.245, 0.45), "CMB-SPA": (67.19, 0.38)}
MEMBERS = ["E-CGK", "E-EDE", "L-P2", "L-P1g", "L-P1x", "B-time"]
WORLD = {"E-CGK": "W_E", "E-EDE": "W_E", "L-P2": "W_L", "L-P1g": "W_L", "L-P1x": "W_L", "B-time": "W_both"}
DESC = {
    "E-CGK": "W_E, exact scaling (CGK/mirror): every dimensionless early-universe observable unchanged; no CMB cost",
    "E-EDE": "W_E, axion-like EDE: CMB+BAO+SN profile from the rk-5 fits (needs a CMB early-chain variant)",
    "L-P2": "W_L, calibrator SN Ia offset; Cepheid/TRGB host distances right (SBF, TF, SN II SCM unbiased)",
    "L-P1g": "W_L, stellar distances short at host-like distances incl. NGC 4258 (crowding/photometry/distance)",
    "L-P1x": "W_L, stellar distances short in every galaxy except the three anchors (no known mechanism)",
    "B-time": "W_both, SN Ia luminosity step in time between the calibrator volume and z > 0.023",
}


def ladder_pred(member, h, f, s):
    """Predictions for O1, SBF, TF, SCM (None = block uninformative in this member)."""
    hf = h * (1 + f)
    if member in ("E-CGK", "E-EDE"):
        return dict(O1=h * np.ones_like(hf), SBF=hf, TF=hf, SCM=hf)
    if member in ("L-P2", "B-time"):
        return dict(O1=None, SBF=hf, TF=hf, SCM=hf)
    if member == "L-P1g":   # N4258-anchored SBF immune; MW/LMC-anchored TF and SCM calibrations biased
        return dict(O1=h * s, SBF=hf, TF=hf * s, SCM=hf * s)
    if member == "L-P1x":
        return dict(O1=h * s, SBF=hf * s, TF=hf * s, SCM=hf * s)
    raise ValueError(member)


_EPM_CACHE = {}


def epm_block(p1, bprior, R, Hd, shape):
    key = (p1, bprior, R, Hd, shape)
    if key not in _EPM_CACHE:
        H, F, S = np.meshgrid(hgrid, fgrid, sgrid if p1 else np.array([1.0]), indexing="ij")
        k = S if p1 else np.ones_like(S)
        best = np.full(H.shape, np.inf)
        for bb in bgrid:
            cc = ((bb * k - R[0]) / R[1]) ** 2 + ((H * (1 + F) / bb - Hd[0]) / Hd[1]) ** 2
            if bprior is not None:
                cc = cc + ((bb - 1) / bprior) ** 2
            best = np.minimum(best, cc)
        _EPM_CACHE[key] = best
    return _EPM_CACHE[key]


_U2_CACHE = {}


def total_chi2(member, data, u2, early, bprior, fprior, use=("O1", "SBF", "TF", "SCM", "N42", "TSCT", "EPM"),
               t1pen=6.8, return_grid=False):
    """Profiled chi2 over (f, s, b) as a function of h; returns min and argmin h."""
    H, F, S = np.meshgrid(hgrid, fgrid, sgrid if member in ("L-P1g", "L-P1x") else np.array([1.0]), indexing="ij")
    c = np.zeros(H.shape)
    # ladder blocks with a common anchor term
    lp = ladder_pred(member, H, F, S)
    keys = [k for k in ("O1", "SBF", "TF", "SCM") if k in use and lp[k] is not None]
    if keys:
        mu = np.array([data[k][0] for k in keys]); sg = np.array([data[k][1] for k in keys])
        if PAIRCOV is None:
            Cm = np.diag(sg ** 2) + (ANC * 73.0) ** 2 * (1 - np.eye(len(keys)))
        else:   # pairwise common-calibration fractions {frozenset((k1, k2)): fraction}
            Cm = np.diag(sg ** 2)
            for i, ki in enumerate(keys):
                for j, kj in enumerate(keys):
                    if i != j:
                        Cm[i, j] = (PAIRCOV.get(frozenset((ki, kj)), 0.0) * 73.0) ** 2
        Ci = np.linalg.inv(Cm)
        r = np.stack([lp[k] - data[k][0] for k in keys], axis=-1)
        c += np.einsum("...i,ij,...j->...", r, Ci, r)
    # NGC 4258 transfer check and TSCT
    if "N42" in use:
        pred = -5 * np.log10(S) if member == "L-P1g" else 0.0 * S
        c += ((pred - data["N42"][0]) / data["N42"][1]) ** 2
    if "TSCT" in use:
        pred = S if member in ("L-P1g", "L-P1x") else 1.0 + 0 * S
        c += ((pred - data["TSCT"][0]) / data["TSCT"][1]) ** 2
    # EPM block, profiled over b (cached: depends only on the member type, the b prior and the EPM data)
    if "EPM" in use:
        c += epm_block(member in ("L-P1g", "L-P1x"), bprior, data["EPMR"], data["EPMH"], H.shape)
    # local-flow prior
    c += ((F - fprior[0]) / fprior[1]) ** 2
    # absolute ladder-free scale
    c += u2[:, None, None]
    # early chain / mechanism
    if WORLD[member] in ("W_L", "W_both"):
        m, sd = EARLY[early]
        c += ((H - m) / sd) ** 2
    if member == "E-EDE":
        c += -3.51 + ((H - 69.72) / 1.10) ** 2
    if member == "B-time":
        c += t1pen
    prof = c.reshape(len(hgrid), -1).min(axis=1)
    i = int(np.argmin(prof))
    if return_grid:
        return prof
    return float(prof[i]), float(hgrid[i])


def sig_eq(d):
    return math.copysign(math.sqrt(abs(d)), d)


def member_set(early):
    return [m for m in MEMBERS if not (m == "E-EDE" and early == "BAO+BBN")]


def run_config(selname, early, bprior, fprior, data, use, t1pen=6.8, u2override=None):
    rk, ck, asym, A, sA = SEL[selname]
    if u2override is None:
        if selname not in _U2_CACHE:
            _U2_CACHE[selname] = u2_curve(rk, ck, asym, A, sA)
        u2, h_u2, s_u2 = _U2_CACHE[selname]
    else:
        u2, h_u2, s_u2 = u2override
    res = {}
    for m in member_set(early):
        res[m] = total_chi2(m, data, u2, early, bprior, fprior, use, t1pen)
    return res, (h_u2, s_u2)


def summarise(res):
    best = {}
    for w in ("W_E", "W_L", "W_both"):
        cands = [(v[0], m) for m, v in res.items() if WORLD[m] == w]
        best[w] = min(cands)
    phys_L = min((res[m][0], m) for m in ("L-P2", "L-P1g"))
    return best, phys_L


if __name__ == "__main__":
    out = {}
    print("=" * 110)
    print("0. Inputs")
    print("=" * 110)
    for k, v in D.items():
        print(f"  {k:5s} {v[0]:8.3f} +- {v[1]:.3f}")
    print(f"  TF alternative (Boubel+24) {TF_ALT[0]} +- {TF_ALT[1]:.2f};  common anchor fraction {ANC}")
    for name in SEL:
        rk, ck, asym, A, sA = SEL[name]
        _, hb, sb = u2_curve(rk, ck, asym, A, sA)
        print(f"  U2 selection {name:24s}: H0 = {hb:.2f} +- {sb:.2f} (SN II removed)")

    # ------------------------------------------------------------ A. realized joint likelihood
    print("\n" + "=" * 110)
    print("A. Realized joint likelihood: chi2_min per member (h, f, s, b profiled); LR between worlds")
    print("   sigma-eq = sign * sqrt(|chi2_L - chi2_E|), positive favours W_E")
    print("=" * 110)
    BPRI = {"b free": None, "b~N(1,0.025)": 0.025, "b~N(1,0.05)": 0.05}
    FPRI = {"f~N(0.019,0.014)": (0.019, 0.014), "f~N(0,0.014)": (0.0, 0.014)}
    rows = []
    for selname, early, (bl, bp), (fl, fp) in itertools.product(SEL, EARLY, BPRI.items(), FPRI.items()):
        res, (hu, su) = run_config(selname, early, bp, fp, D, ("O1", "SBF", "TF", "SCM", "N42", "TSCT", "EPM"))
        best, phys = summarise(res)
        row = dict(sel=selname, early=early, b=bl, f=fl, U2=f"{hu:.2f}+-{su:.2f}",
                   **{m: round(res[m][0], 2) for m in res},
                   bestE=best["W_E"][1], bestL=best["W_L"][1],
                   LR_EvsL=sig_eq(best["W_L"][0] - best["W_E"][0]),
                   LR_EvsLphys=sig_eq(phys[0] - best["W_E"][0]),
                   LR_EvsBoth=sig_eq(best["W_both"][0] - best["W_E"][0]),
                   LR_LvsBoth=sig_eq(best["W_both"][0] - best["W_L"][0]))
        rows.append(row)
    hdr = f"{'U2 selection':24s} {'early':9s} {'b prior':13s} {'f prior':17s} " + " ".join(f"{m:>7s}" for m in MEMBERS) + \
          f" {'LR E:L':>7s} {'E:Lphys':>7s} {'E:both':>7s}"
    print(hdr)
    for r in rows:
        vals = " ".join(f"{r.get(m, float('nan')):7.2f}" for m in MEMBERS)
        print(f"{r['sel']:24s} {r['early']:9s} {r['b']:13s} {r['f']:17s} {vals} {r['LR_EvsL']:+7.2f} {r['LR_EvsLphys']:+7.2f} {r['LR_EvsBoth']:+7.2f}")
    lr = np.array([r["LR_EvsL"] for r in rows]); lrp = np.array([r["LR_EvsLphys"] for r in rows]); lrb = np.array([r["LR_EvsBoth"] for r in rows])
    print(f"\n  W_E vs W_L (all members):          LR range {lr.min():+.2f} .. {lr.max():+.2f} sigma-eq; median {np.median(lr):+.2f}")
    print(f"  W_E vs W_L (physical: P2, P1g):    LR range {lrp.min():+.2f} .. {lrp.max():+.2f}; median {np.median(lrp):+.2f}")
    print(f"  W_E vs W_both (time step):         LR range {lrb.min():+.2f} .. {lrb.max():+.2f}; median {np.median(lrb):+.2f}")
    from collections import Counter
    print("  best W_L member counts:", dict(Counter(r["bestL"] for r in rows)), "; best W_E member counts:", dict(Counter(r["bestE"] for r in rows)))
    out["A_rows"] = rows

    # neutral reference configuration: per-member goodness of fit against the most flexible (two-cause) fit
    print("\n  Reference configuration: neutral U2, CMB-LCDM early chain, b~N(1,0.05), f~N(0.019,0.014)")
    rk, ck, asym, A, sA = SEL["neutral"]
    u2n = u2_curve(rk, ck, asym, A, sA)
    ref, _ = run_config("neutral", "CMB-LCDM", 0.05, (0.019, 0.014), D, ("O1", "SBF", "TF", "SCM", "N42", "TSCT", "EPM"), u2override=u2n)
    # two-cause reference: W_E-like ladder (O1 free = dropped) and no early prior -> the most flexible single-h fit
    # remove early prior for the two-cause fit
    def chi2_noearly(member):
        EARLY["_flat"] = (70.0, 1e6)
        v = total_chi2(member, D, u2n[0], "_flat", 0.05, (0.019, 0.014), ("SBF", "TF", "SCM", "N42", "TSCT", "EPM"))
        del EARLY["_flat"]
        return v
    tc = chi2_noearly("L-P2")
    print(f"  two-cause reference (h free, O1 free, early chain free): chi2 = {tc[0]:.2f} at h = {tc[1]:.2f}")
    for m, v in ref.items():
        print(f"    {m:7s} chi2 = {v[0]:6.2f} at h = {v[1]:.2f}; excess over two-cause = {v[0]-tc[0]:+6.2f} -> {sig_eq(v[0]-tc[0]):+.2f} sigma-eq")

    # ------------------------------------------------------------ B. Asimov power
    print("\n" + "=" * 110)
    print("B. Asimov power: data set equal to one member's predictions (real errors); best other-world fit")
    print("=" * 110)
    TRUTH = {
        "E-CGK": dict(h=73.18, f=0.019, s=1.0, b=1.0),
        "L-P2": dict(h=68.5, f=0.019, s=73.18 / 68.5, b=1.0),
        "L-P1x": dict(h=68.5, f=0.019, s=73.18 / 68.5, b=1.0),
        "L-P1g": dict(h=68.5, f=0.019, s=73.18 / 68.5, b=1.0),
    }

    def asimov_data(member, t):
        h, f, s, b = t["h"], t["f"], t["s"], t["b"]
        lp = ladder_pred(member, np.array(h), np.array(f), np.array(s))
        d = dict(D)
        for k in ("O1", "SBF", "TF", "SCM"):
            val = lp[k] if lp[k] is not None else h * s       # O1 biased in W_L: reads h*s
            d[k] = (float(val), D[k][1])
        d["N42"] = (float(-5 * math.log10(s)) if member == "L-P1g" else 0.0, D["N42"][1])
        d["TSCT"] = (float(s) if member in ("L-P1g", "L-P1x") else 1.0, D["TSCT"][1])
        d["EPMR"] = (float(b * (s if member in ("L-P1g", "L-P1x") else 1.0)), D["EPMR"][1])
        d["EPMH"] = (float(h * (1 + f) / b), D["EPMH"][1])
        return d

    ast = []
    for truth, t in TRUTH.items():
        dA = asimov_data(truth, t)
        for selname in ("CMB-friendly", "neutral", "LF6"):
            rk, ck, asym, A, sA = SEL[selname]
            u2A = u2_curve(rk, ck, asym, A, sA, shift_to=t["h"])
            for early in ("BAO+BBN", "CMB-SPA"):
                ra, _ = run_config(selname, early, 0.05, (0.019, 0.014), dA, ("O1", "SBF", "TF", "SCM", "N42", "TSCT", "EPM"), u2override=u2A)
                best, phys = summarise(ra)
                own = ra[truth][0]
                other = "W_L" if WORLD[truth] == "W_E" else "W_E"
                rej_other = best[other][0] - own
                rej_phys = (phys[0] - own) if other == "W_L" else None
                ast.append(dict(truth=truth, sel=selname, early=early, own=own, other_best=best[other][1],
                                reject_other=sig_eq(rej_other), reject_Lphys=(sig_eq(rej_phys) if rej_phys is not None else None),
                                **{m: round(ra[m][0] - own, 2) for m in ra}))
    print(f"{'truth':7s} {'U2 sel':13s} {'early':8s} " + " ".join(f"{m:>7s}" for m in MEMBERS) + "  best-other  sigma(other)  sigma(L phys)")
    for a in ast:
        vals = " ".join(f"{a.get(m, float('nan')):7.2f}" for m in MEMBERS)
        lp = "" if a["reject_Lphys"] is None else f"{a['reject_Lphys']:+.2f}"
        print(f"{a['truth']:7s} {a['sel']:13s} {a['early']:8s} {vals}  {a['other_best']:10s}  {a['reject_other']:+.2f}        {lp}")
    out["B_asimov"] = ast

    # ------------------------------------------------------------ C. precision needed (W_L true -> reject W_E-CGK)
    print("\n" + "=" * 110)
    print("C. Why the W_L -> W_E direction is power-capped: W_E's H0 is the ladder's own (O1 +- 0.92)")
    print("=" * 110)
    d_needed = (73.11 - 68.5) / 4
    print(f"  4-sigma rejection of W_E-CGK when everything non-ladder sits at 68.5 needs sqrt(sig_O1^2 + sig_rest^2) <= {d_needed:.3f}")
    print(f"  -> sig_rest <= {math.sqrt(max(d_needed**2 - 0.92**2, 0)):.2f} km/s/Mpc (sig_O1 = 0.92); with H0DN all-routes (0.81) as W_E's anchor: "
          f"{math.sqrt(max(((73.50-68.5)/4)**2 - 0.81**2, 0)):.2f}")

    # ------------------------------------------------------------ D. single tests: predictions, measurement, separations
    print("\n" + "=" * 110)
    print("D. Single tests. Predictions: W_E h = 73.18 +- 0.82 (O1+O2); W_L, W_both h = 68.5 +- 0.5 (BAO+BBN); ladder bias")
    print("   s = 1.068; local flow 1.019 +- 0.014 on z < 0.04 routes. best(E) = lands on W_E, rejects the W_L member;")
    print("   best(L) = lands on the W_L member, rejects W_E; Fisher = |dmu| / sqrt(sig_m^2 + both prediction errors);")
    print("   now = sign*sqrt(chi2_L - chi2_E) at the measured value (positive favours W_E)")
    print("=" * 110)
    hE, sE, hL, sL, sb, fl, sfl = 73.18, 0.82, 68.5, 0.5, 73.18 / 68.5, 1.019, 0.014
    rk, ck, asym, A, sA = SEL["neutral"]; _, hn, sn = _U2_CACHE.get("neutral", u2_curve(rk, ck, asym, A, sA))
    rk, ck, asym, A, sA = SEL["CMB-friendly"]; _, hc, sc = _U2_CACHE.get("CMB-friendly", u2_curve(rk, ck, asym, A, sA))
    rk, ck, asym, A, sA = SEL["LF6"]; _, h6, s6 = _U2_CACHE.get("LF6", u2_curve(rk, ck, asym, A, sA))
    t0E = AE * K / hE; st0E = t0E * math.hypot(sAE / AE, sE / hE); t0L = AE * K / hL; st0L = t0L * math.hypot(sAE / AE, sL / hL)
    rel = lambda x, sx, f=True: (x * (fl if f else 1), x * (fl if f else 1) * math.hypot(sx / x, sfl if f else 0))
    T = [  # name, measured, sig_m, (muE, sE), {member: (muL, sL)}, note
        ("U2 ladder-free, neutral (no SN II)", hn, sn, (hE, sE), {"all W_L / W_both": (hL, sL)}, "absolute"),
        ("U2 ladder-free, CMB-friendly", hc, sc, (hE, sE), {"all W_L / W_both": (hL, sL)}, "absolute"),
        ("U2 ladder-free, LF6 (no SN II)", h6, s6, (hE, sE), {"all W_L / W_both": (hL, sL)}, "absolute"),
        ("SBF, N4258-anchored JWST TRGB (Jensen+25)", D["SBF"][0], D["SBF"][1], rel(hE, sE), {"P2, P1g, both": rel(hL, sL), "P1x": rel(hE, sE)}, "relative witness"),
        ("TF, Cepheid+TRGB (Scolnic+24)", D["TF"][0], D["TF"][1], rel(hE, sE), {"P2, both": rel(hL, sL), "P1g, P1x": rel(hE, sE)}, "relative witness"),
        ("TF, Cepheid+TRGB (Boubel+24, conservative)", TF_ALT[0], TF_ALT[1], rel(hE, sE), {"P2, both": rel(hL, sL)}, "relative witness"),
        ("SN II SCM (de Jaeger+22 (+) Holas+26)", D["SCM"][0], D["SCM"][1], rel(hE, sE), {"P2, both": rel(hL, sL)}, "relative witness"),
        ("H0DN O2 (N4258+TRGB+SBF+masers)", 73.451, 1.777, rel(hE, sE), {"any single-cause W_L": rel(hL, sL)}, "overlaps SBF, masers"),
        ("H0DN V13 no SNe Ia (= SBF + masers)", 73.434, 1.795, rel(hE, sE), {"P2, both": rel(hL, sL)}, "overlaps SBF, masers"),
        ("N4258 Cepheid transfer (mag)", D["N42"][0], D["N42"][1], (0.0, 0.0), {"P1g": (-5 * math.log10(sb), 5 / math.log(10) * 0.0136)}, "relative"),
        ("TSCT non-EPM ratio (M81, NGC 4151)", D["TSCT"][0], D["TSCT"][1], (1.0, 0.0), {"P1g, P1x": (sb, 0.0136 * sb)}, "absolute (c x t)"),
        ("SN II EPM, R_host x H_flow (b cancels)", 0.918 * 74.9, 0.918 * 74.9 * math.hypot(0.042 / 0.918, 1.9 / 74.9), rel(hE, sE),
         {"P2, both": rel(hL, sL), "P1g, P1x": rel(hE, sE)}, "absolute x ladder"),
        ("SN II EPM flow, b = 1 +- 0.025", 74.9, math.hypot(1.9, 74.9 * 0.025), rel(hE, sE), {"all W_L / W_both": rel(hL, sL)}, "absolute"),
        ("SN II EPM host ratio, b = 1 +- 0.025", 0.918, math.hypot(0.042, 0.025), (1.0, 0.0), {"P2, both": (1.0, 0.0), "P1g, P1x": (sb, 0.0136 * sb)}, "absolute"),
        ("MSTO clocks t0 (Gyr; two-sided approx.)", 13.74, 0.37, (t0E, st0E), {"all W_L / W_both": (t0L, st0L)}, "absolute (b)"),
        ("TDCOSMO-2026", 71.1, 2.35, (hE, sE), {"all W_L / W_both": (hL, sL)}, "absolute"),
        ("lensed SNe (Refsdal 8-model, H0pe, Encore, 2025wny)", m8, s8, (hE, sE), {"all W_L / W_both": (hL, sL)}, "absolute"),
        ("megamasers (Stiskalek & Desmond 26)", 71.6, 4.0, rel(hE, sE), {"all W_L / W_both": rel(hL, sL)}, "absolute"),
        ("GWTC-5 sirens", 71.7, 8.5, (hE, sE), {"all W_L / W_both": (hL, sL)}, "absolute"),
    ]
    trows = []
    for name, m, sm, (mE, sEp), Ls, note in T:
        for lab, (mL, sLp) in Ls.items():
            d = abs(mE - mL)
            bE = d / math.hypot(sm, sLp); bL = d / math.hypot(sm, sEp); fi = d / math.sqrt(sm ** 2 + sEp ** 2 + sLp ** 2)
            cE = (m - mE) ** 2 / (sm ** 2 + sEp ** 2); cL = (m - mL) ** 2 / (sm ** 2 + sLp ** 2)
            now = sig_eq(cL - cE)
            trows.append(dict(test=name, member=lab, measured=m, sig=sm, muE=mE, muL=mL, bestE=bE, bestL=bL, fisher=fi, now=now, note=note))
            print(f"  {name:52s} [{lab:18s}] meas {m:8.3f}+-{sm:6.3f}  E {mE:7.3f}  L {mL:7.3f}  best(E) {bE:4.2f} best(L) {bL:4.2f}"
                  f"  Fisher {fi:4.2f}  now {now:+5.2f}")
    out["D_tests"] = trows

    with open("/home/user/space/rk-5/results/challenger3/joint.json", "w") as fh:
        json.dump(out, fh, indent=1, default=float)
