"""Challenger 3, part 2: two inputs that appeared in the project on 2026-12-16 while this challenge ran.

(1) SS: attack A's same-scale calibrator vs non-calibrator SN Ia test (rk-5/attacks/A/RESULT.md, built on public
    Li+25 arXiv:2504.08921 Table 3, Pantheon+SH0ES, Jensen+21/+25 SBF). Delta = <M_B>(non-cal) - <M_B>(R22 cal)
    = -0.035 +- 0.041 (combined GLS). Prediction under L-P2: -delta with delta = 5 log10(O1/h) the calibrator offset
    implied by the ladder and the member's own true H0 (-0.141 +- 0.027 at h = 68.5; attack A used -0.172, which is
    the inverse-ladder Delta M_B and corresponds to h = 67.5, without its +-0.033). 0 under W_E, L-P1g, L-P1x and the
    photon-gain member; not used for B-time (its D2 arm overlaps T1/T3, which already set the B-time penalty).
(2) B-gain: attack C's least-constrained W_both escape S2 (rk-5/attacks/C/RESULT.md): every optical-NIR photon in
    flight 0.16-0.20 Gyr ago gains 17% achromatically. Both calibration chains right, true H0 = early chain.
    Every flux-based Hubble-flow distance beyond D_t ~ 55 Mpc is short by the factor s (profiled), local ones are
    right. Predictions: O1 = h s; SBF, TF, SCM = h(1+f) s; N4258 transfer 0; TSCT 1; SN II EPM host ratio b,
    EPM flow h(1+f) s / b; SS 0; plus the T1 transition penalty 6.8 (nominal PV) / 3.7 (doubled PV), which is the
    2.6 / 1.9 sigma attack C quotes for S2.
B-gain is the W_both analogue of L-P1x: relative to the ladder every Hubble-flow indicator reads the ladder value.

Run: python3 -I -B variants2.py > variants2.out
"""
import importlib.util
import itertools
import math

import numpy as np

spec = importlib.util.spec_from_file_location("sn", "/home/user/space/rk-5/results/challenger3/sens.py")
sn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sn)
jt = sn.jt

SS = (-0.035, 0.041)
MEM2 = ["E-CGK", "E-EDE", "L-P2", "L-P1g", "L-P1x", "B-time", "B-gain"]
WORLD2 = dict(jt.WORLD, **{"B-gain": "W_both"})
SGRID_MEMBERS = ("L-P1g", "L-P1x", "B-gain")
_EPMG = {}


def epm_gain(bprior, R, Hd):
    key = (bprior, R, Hd)
    if key not in _EPMG:
        H, F, S = np.meshgrid(jt.hgrid, jt.fgrid, jt.sgrid, indexing="ij")
        best = np.full(H.shape, np.inf)
        for bb in jt.bgrid:
            cc = ((bb - R[0]) / R[1]) ** 2 + ((H * (1 + F) * S / bb - Hd[0]) / Hd[1]) ** 2
            if bprior is not None:
                cc = cc + ((bb - 1) / bprior) ** 2
            best = np.minimum(best, cc)
        _EPMG[key] = best
    return _EPMG[key]


def chi2_v2(member, data, u2, early, bprior, fprior, use_ss=True, t1pen=6.8):
    if member != "B-gain":
        prof = jt.total_chi2(member, data, u2, early, bprior, fprior, sn.USE_ALL, t1pen, return_grid=True)
        if use_ss and member != "B-time":
            if member == "L-P2":   # calibrator offset delta = 5 log10(O1/h), with O1's error carried into the prediction
                pred = -5 * np.log10(data["O1"][0] / jt.hgrid)
                sd = math.hypot(data["SS"][1], 5 / math.log(10) * data["O1"][1] / data["O1"][0])
            else:
                pred, sd = 0.0, data["SS"][1]
            prof = prof + ((pred - data["SS"][0]) / sd) ** 2
        i = int(np.argmin(prof))
        return float(prof[i]), float(jt.hgrid[i])
    H, F, S = np.meshgrid(jt.hgrid, jt.fgrid, jt.sgrid, indexing="ij")
    c = np.zeros(H.shape)
    hf = H * (1 + F)
    lp = dict(O1=H * S, SBF=hf * S, TF=hf * S, SCM=hf * S)
    keys = ["O1", "SBF", "TF", "SCM"]
    sg = np.array([data[k][1] for k in keys])
    Cm = np.diag(sg ** 2) + (jt.ANC * 73.0) ** 2 * (1 - np.eye(4))
    Ci = np.linalg.inv(Cm)
    r = np.stack([lp[k] - data[k][0] for k in keys], axis=-1)
    c += np.einsum("...i,ij,...j->...", r, Ci, r)
    c += ((0.0 - data["N42"][0]) / data["N42"][1]) ** 2
    c += ((1.0 - data["TSCT"][0]) / data["TSCT"][1]) ** 2
    c += epm_gain(bprior, data["EPMR"], data["EPMH"])
    c += ((F - fprior[0]) / fprior[1]) ** 2
    c += u2[:, None, None]
    m, sd = jt.EARLY[early]
    c += ((H - m) / sd) ** 2
    c += t1pen
    if use_ss:
        c += ((0.0 - data["SS"][0]) / data["SS"][1]) ** 2
    prof = c.reshape(len(jt.hgrid), -1).min(axis=1)
    i = int(np.argmin(prof))
    return float(prof[i]), float(jt.hgrid[i])


def run2(sel, early, bp, fp, data, use_ss, t1pen, u2override=None):
    if u2override is None:
        if sel not in jt._U2_CACHE:
            rk, ck, asym, A, sA = jt.SEL[sel]
            jt._U2_CACHE[sel] = jt.u2_curve(rk, ck, asym, A, sA)
        u2 = jt._U2_CACHE[sel][0]
    else:
        u2 = u2override[0]
    mems = [m for m in MEM2 if not (m == "E-EDE" and early == "BAO+BBN")]
    return {m: chi2_v2(m, data, u2, early, bp, fp, use_ss, t1pen) for m in mems}


def best_of(res, world, only=None):
    c = [(v[0], m) for m, v in res.items() if WORLD2[m] == world and (only is None or m in only)]
    return min(c)


def asimov2(truth, early, use_ss, t1pen, sel="neutral"):
    data = dict(jt.D, SS=SS)
    h = 73.18 if truth == "E-CGK" else 68.5
    s = 1.0 if truth == "E-CGK" else 73.18 / 68.5
    f, b = 0.019, 1.0
    d = dict(data)
    if truth == "E-CGK":
        d.update(O1=(h, data["O1"][1]), SBF=(h * (1 + f), data["SBF"][1]), TF=(h * (1 + f), data["TF"][1]),
                 SCM=(h * (1 + f), data["SCM"][1]), EPMR=(b, data["EPMR"][1]), EPMH=(h * (1 + f) / b, data["EPMH"][1]))
    elif truth == "B-gain":
        d.update(O1=(h * s, data["O1"][1]), SBF=(h * (1 + f) * s, data["SBF"][1]), TF=(h * (1 + f) * s, data["TF"][1]),
                 SCM=(h * (1 + f) * s, data["SCM"][1]), EPMR=(b, data["EPMR"][1]), EPMH=(h * (1 + f) * s / b, data["EPMH"][1]))
    d.update(N42=(0.0, data["N42"][1]), TSCT=(1.0, data["TSCT"][1]), SS=(0.0, SS[1]))
    rk, ck, asym, A, sA = jt.SEL[sel]
    u2A = jt.u2_curve(rk, ck, asym, A, sA, shift_to=h)
    res = run2(sel, early, 0.05, (0.019, 0.014), d, use_ss, t1pen, u2override=u2A)
    own = res[truth][0] - (t1pen if truth == "B-gain" else 0.0)   # Asimov: the true member pays no transition penalty
    return {m: v[0] - own for m, v in res.items()}


if __name__ == "__main__":
    D2 = dict(jt.D, SS=SS)
    BP = {"b free": None, "b~N(1,0.025)": 0.025, "b~N(1,0.05)": 0.05}
    FP = {"f~N(0.019,0.014)": (0.019, 0.014), "f~N(0,0.014)": (0.0, 0.014)}
    for use_ss, t1 in ((False, 6.8), (True, 6.8), (True, 3.7)):
        jt._EPM_CACHE.clear(); _EPMG.clear()
        lrL, lrP, lrB, lrBg, bestL, bestB = [], [], [], [], [], []
        for sel, early, bp, fp in itertools.product(jt.SEL, jt.EARLY, BP.values(), FP.values()):
            res = run2(sel, early, bp, fp, D2, use_ss, t1)
            E = best_of(res, "W_E"); L = best_of(res, "W_L"); B = best_of(res, "W_both")
            Lp = min(res["L-P2"][0], res["L-P1g"][0])
            lrL.append(jt.sig_eq(L[0] - E[0])); lrP.append(jt.sig_eq(Lp - E[0]))
            lrB.append(jt.sig_eq(B[0] - E[0])); lrBg.append(jt.sig_eq(res["B-gain"][0] - E[0]))
            bestL.append(L[1]); bestB.append(B[1])
        lrL, lrP, lrB, lrBg = map(np.array, (lrL, lrP, lrB, lrBg))
        tag = f"SS {'on ' if use_ss else 'off'}, T1 penalty {t1}"
        print(f"[{tag}] realized over 108 configurations (sigma-eq, positive favours W_E):")
        print(f"   W_E vs W_L (all):        {lrL.min():+.2f} .. {lrL.max():+.2f}  (>=4: {np.sum(lrL >= 4)}, <=-4: {np.sum(lrL <= -4)})")
        print(f"   W_E vs W_L (P2, P1g):    {lrP.min():+.2f} .. {lrP.max():+.2f}  (>=4: {np.sum(lrP >= 4)}, <0: {np.sum(lrP < 0)})")
        print(f"   W_E vs W_both (best):    {lrB.min():+.2f} .. {lrB.max():+.2f}  (>=4: {np.sum(lrB >= 4)}, <0: {np.sum(lrB < 0)}); best W_both member {sorted(set(bestB))}")
        print(f"   W_E vs B-gain:           {lrBg.min():+.2f} .. {lrBg.max():+.2f}")
        for early in ("BAO+BBN", "CMB-SPA"):
            aE = asimov2("E-CGK", early, use_ss, t1)
            aG = asimov2("B-gain", early, use_ss, t1)
            bestE = min(v for m, v in aG.items() if WORLD2[m] == "W_E")
            print(f"   Asimov ({early}): E-CGK true -> reject B-gain {math.sqrt(max(aE['B-gain'], 0)):.2f}, "
                  f"P2 {math.sqrt(max(aE['L-P2'], 0)):.2f}, P1x {math.sqrt(max(aE['L-P1x'], 0)):.2f}; "
                  f"B-gain true (no penalty) -> reject best W_E {math.sqrt(max(bestE, 0)):.2f} (P>=4sig {sn.pdec(bestE):.2f})")
