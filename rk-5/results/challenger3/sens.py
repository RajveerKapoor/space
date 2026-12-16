"""Challenger 3: sensitivities of joint.py and the probability that present public data could have decided.

For every variant: realized LR range over the 108 configurations of joint.py section A (6 U2 selections x 3 early chains
x 3 EPM-bias priors x 2 local-flow priors), and Asimov power for the scale-dual pair (L-P1x vs E-CGK) and for the
physical ladder members, with P(Delta chi2 >= 16) from the Gaussian approximation Delta chi2 ~ N(A, 4A).
Run: python3 -I -B sens.py > sens.out
"""
import importlib.util
import itertools
import math

import numpy as np
from scipy.stats import norm

spec = importlib.util.spec_from_file_location("jt", "/home/user/space/rk-5/results/challenger3/joint.py")
jt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(jt)

USE_ALL = ("O1", "SBF", "TF", "SCM", "N42", "TSCT", "EPM")
BPRI = {"b free": None, "b~N(1,0.025)": 0.025, "b~N(1,0.05)": 0.05}
FPRI = {"f~N(0.019,0.014)": (0.019, 0.014), "f~N(0,0.014)": (0.0, 0.014)}


def realized(data, use, t1pen=6.8):
    lr, lrp, lrb, bestL = [], [], [], []
    for sel, early, bp, fp in itertools.product(jt.SEL, jt.EARLY, BPRI.values(), FPRI.values()):
        res, _ = jt.run_config(sel, early, bp, fp, data, use, t1pen)
        best, phys = jt.summarise(res)
        lr.append(jt.sig_eq(best["W_L"][0] - best["W_E"][0]))
        lrp.append(jt.sig_eq(phys[0] - best["W_E"][0]))
        lrb.append(jt.sig_eq(best["W_both"][0] - min(best["W_E"][0], best["W_L"][0])))
        bestL.append(best["W_L"][1])
    return np.array(lr), np.array(lrp), np.array(lrb), bestL


def asimov(data, use, truth, early="BAO+BBN", sel="neutral", t1pen=6.8):
    T = {"E-CGK": dict(h=73.18, f=0.019, s=1.0, b=1.0),
         "L-P1x": dict(h=68.5, f=0.019, s=73.18 / 68.5, b=1.0),
         "L-P2": dict(h=68.5, f=0.019, s=73.18 / 68.5, b=1.0)}[truth]
    h, f, s, b = T["h"], T["f"], T["s"], T["b"]
    lp = jt.ladder_pred(truth, np.array(h), np.array(f), np.array(s))
    d = dict(data)
    for k in ("O1", "SBF", "TF", "SCM"):
        val = lp[k] if lp[k] is not None else h * s
        d[k] = (float(val), data[k][1])
    d["N42"] = (0.0, data["N42"][1])
    d["TSCT"] = (float(s) if truth == "L-P1x" else 1.0, data["TSCT"][1])
    d["EPMR"] = (float(b * (s if truth == "L-P1x" else 1.0)), data["EPMR"][1])
    d["EPMH"] = (float(h * (1 + f) / b), data["EPMH"][1])
    rk, ck, asym, A, sA = jt.SEL[sel]
    u2A = jt.u2_curve(rk, ck, asym, A, sA, shift_to=h)
    res, _ = jt.run_config(sel, early, 0.05, (0.019, 0.014), d, use, t1pen, u2override=u2A)
    own = res[truth][0]
    if truth.startswith("E"):
        return dict(P1x=res["L-P1x"][0] - own, phys=min(res["L-P2"][0], res["L-P1g"][0]) - own, both=res["B-time"][0] - own)
    return dict(CGK=res["E-CGK"][0] - own, EDE=res.get("E-EDE", (np.nan,))[0] - own)


def pdec(A):
    """P(Delta chi2 >= 16) for Delta chi2 ~ N(A, 4A)."""
    return float(norm.sf((16 - A) / (2 * math.sqrt(A)))) if A > 0 else 0.0


if __name__ == "__main__":
    D0 = dict(jt.D)
    variants = [
        ("baseline (joint.py)", D0, USE_ALL, 6.8, None),
        ("TF -> Boubel+24 73.3 +- 4.1", {**D0, "TF": jt.TF_ALT}, USE_ALL, 6.8, None),
        ("no SN II SCM", D0, tuple(u for u in USE_ALL if u != "SCM"), 6.8, None),
        ("no SN II EPM block", D0, tuple(u for u in USE_ALL if u != "EPM"), 6.8, None),
        ("no TSCT", D0, tuple(u for u in USE_ALL if u != "TSCT"), 6.8, None),
        ("no TF, no SCM (SBF only as P2 witness)", D0, tuple(u for u in USE_ALL if u not in ("TF", "SCM")), 6.8, None),
        ("EPM host R without ladder term, 0.917 +- 0.038", {**D0, "EPMR": (0.917, 0.038)}, USE_ALL, 6.8, None),
        ("anchor common fraction 0", D0, USE_ALL, 6.8, 0.0),
        ("anchor common fraction 0.015", D0, USE_ALL, 6.8, 0.015),
        ("T1 penalty 3.7 (doubled PV)", D0, USE_ALL, 3.7, None),
    ]
    print(f"{'variant':48s} {'LR E:L all':>16s} {'LR E:L phys':>16s} {'LR both':>16s}  Asimov (neutral U2, BAO+BBN | CMB-SPA)")
    for name, data, use, t1, anc in variants:
        if anc is not None:
            old = jt.ANC; jt.ANC = anc
        jt._EPM_CACHE.clear()
        lr, lrp, lrb, bestL = realized(data, use, t1)
        aE = asimov(data, use, "E-CGK"); aEs = asimov(data, use, "E-CGK", early="CMB-SPA")
        aL = asimov(data, use, "L-P1x"); aL2 = asimov(data, use, "L-P2")
        print(f"{name:48s} {lr.min():+6.2f}..{lr.max():+6.2f} {lrp.min():+6.2f}..{lrp.max():+6.2f} {lrb.min():+6.2f}..{lrb.max():+6.2f}"
              f"  E true: P1x {math.sqrt(aE['P1x']):.2f}|{math.sqrt(aEs['P1x']):.2f} (P>=4sig {pdec(aE['P1x']):.2f}|{pdec(aEs['P1x']):.2f}),"
              f" phys {math.sqrt(aE['phys']):.2f}|{math.sqrt(aEs['phys']):.2f}, both {math.sqrt(aE['both']):.2f};"
              f"  P1x true: CGK {math.sqrt(aL['CGK']):.2f} (P {pdec(aL['CGK']):.2f}); P2 true: CGK {math.sqrt(aL2['CGK']):.2f} (P {pdec(aL2['CGK']):.2f})"
              f"; best L: {sorted(set(bestL))}")
        if anc is not None:
            jt.ANC = old
