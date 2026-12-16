"""Challenger 3: sensitivity of the W_L(P2)-true power to the anchor-correlation model among O1, SBF, TF, SCM.

The uniform model of joint.py puts the same common term (ANC x 73 km/s/Mpc) between every pair. That is physical
only while (ANC x 73)^2 < var(O1) = 0.846, i.e. ANC < 0.0126; sens.py's 0.015 variant breaks this bound (common
variance 1.20 > O1's whole variance), so its 'P2 true: CGK 4.89' entry is an artefact and is superseded here.
Pairwise models: O1 is MW+LMC/SMC-anchored, SBF (Jensen+25) is NGC 4258-anchored only (no shared anchor with O1),
TF (Scolnic+24) and SN II SCM use Cepheid+TRGB calibrators tied to all three anchors.
Run: python3 -I -B anchorcorr.py > anchorcorr.out
"""
import importlib.util
import math

import numpy as np

spec = importlib.util.spec_from_file_location("sn", "/home/user/space/rk-5/results/challenger3/sens.py")
sn = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sn)
jt = sn.jt
P = lambda a, b: frozenset((a, b))

MODELS = [
    ("uniform 0.000", None, 0.000),
    ("uniform 0.008 (joint.py baseline)", None, 0.008),
    ("uniform 0.012 (near the physical bound 0.0126)", None, 0.012),
    ("pairwise physical: O1-SBF 0, O1-TF/SCM 0.008, TF-SCM 0.008, SBF-TF/SCM 0.006",
     {P("O1", "TF"): 0.008, P("O1", "SCM"): 0.008, P("TF", "SCM"): 0.008, P("SBF", "TF"): 0.006, P("SBF", "SCM"): 0.006}, None),
    ("pairwise maximal: O1-SBF 0, O1-TF/SCM 0.0125, TF-SCM 0.0125, SBF-TF/SCM 0.010",
     {P("O1", "TF"): 0.0125, P("O1", "SCM"): 0.0125, P("TF", "SCM"): 0.0125, P("SBF", "TF"): 0.010, P("SBF", "SCM"): 0.010}, None),
]

if __name__ == "__main__":
    print(f"{'anchor model':80s} {'LR E:L all':>15s} {'LR E:L phys':>15s}  Asimov (neutral U2; BAO+BBN | CMB-SPA)")
    for name, pc, anc in MODELS:
        jt.PAIRCOV = pc
        if anc is not None:
            jt.ANC = anc
        jt._EPM_CACHE.clear()
        lr, lrp, lrb, bestL = sn.realized(jt.D, sn.USE_ALL)
        out = []
        for early in ("BAO+BBN", "CMB-SPA"):
            aE = sn.asimov(jt.D, sn.USE_ALL, "E-CGK", early=early)
            aL = sn.asimov(jt.D, sn.USE_ALL, "L-P1x", early=early)
            aL2 = sn.asimov(jt.D, sn.USE_ALL, "L-P2", early=early)
            bE1 = min(aL["CGK"], aL["EDE"]) if not np.isnan(aL["EDE"]) else aL["CGK"]
            bE2 = min(aL2["CGK"], aL2["EDE"]) if not np.isnan(aL2["EDE"]) else aL2["CGK"]
            out.append(f"E true->P1x {math.sqrt(aE['P1x']):.2f} phys {math.sqrt(aE['phys']):.2f}; "
                       f"P1x true->best W_E {math.sqrt(bE1):.2f}; P2 true->best W_E {math.sqrt(bE2):.2f} (P>=4sig {sn.pdec(bE2):.2f})")
        print(f"{name:80s} {lr.min():+6.2f}..{lr.max():+6.2f} {lrp.min():+6.2f}..{lrp.max():+6.2f}  " + " | ".join(out))
