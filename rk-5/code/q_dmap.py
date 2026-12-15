"""Post-process the joint fits: Q_DMAP, the global-fit chi2 breakdown, and the pre-registered K4 verdict.

Q_DMAP = sqrt(chi2_min(D + ladder) - chi2_min(D)) (Raveri & Hu 2019), as used in the H0 World Cup.
"""
import json, glob, os
import numpy as np, pandas as pd

R = "/home/user/space/rk-5/results/cmbfit/"
AGE = (13.57, 0.275)


def load(m, L, A):
    fs = [f for f in sorted(glob.glob(R + f"best_{m}_L{L}_A{A}*.json")) if "nospt" not in f]  # same data set only
    if not fs:
        return None
    best = min((json.load(open(f)) for f in fs), key=lambda d: d["tot"])
    return best


rows = []
for m in ("lcdm", "ede"):
    for L in (0, 1):
        for A in (0, 1):
            d = load(m, L, A)
            if d is None:
                continue
            rows.append(dict(model=m, ladder=L, ages=A, chi2=d["tot"], cmb=d["cmb"], lowlTT=d.get("cmb_planck_2018_lowl.TT"),
                             planck_cut=d.get("cmb_act_dr6_cmbonly.PlanckActCut"), act=d.get("cmb_act_dr6_cmbonly"),
                             spt=d.get("cmb_spt"), bao=d["bao"], sn=d["sn"], M_B=d["M_B"], age_chi2=d["age_chi2"],
                             H0=d["H0"], age=d["age"], rdrag=d["rdrag"], Om=d["Om"], fede=d.get("fede", 0.0),
                             log10zc=d.get("log10zc"), omch2=d["omch2"], ns=d["ns"], tau=d["tau"]))
df = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(df.round(3).to_string(index=False))
df.to_csv(R + "summary.csv", index=False)


def q(m, A):
    a, b = load(m, 1, A), load(m, 0, A)
    if a is None or b is None:
        return None
    return np.sqrt(max(a["tot"] - b["tot"], 0))


out = {}
for m in ("lcdm", "ede"):
    for A in (0, 1):
        v = q(m, A)
        if v is not None:
            out[f"Q_DMAP_{m}_ages{A}"] = v
            print(f"Q_DMAP {m:4s} ages={A}: {v:.2f} sigma")
e = load("ede", 1, 0)
if e is not None:
    s = (AGE[0] - e["age"]) / AGE[1]
    out["ages_arm_at_EDE_ladder_bestfit_sigma"] = s
    print(f"EDE + ladder best fit: H0 = {e['H0']:.2f}, t0 = {e['age']:.3f} Gyr -> ages arm {s:.2f} sigma (GC-III)")
    # ladder pull at the best fit (M_B vs prior)
    print(f"   M_B(best) = {e['M_B']:.3f} vs ladder -19.253 +- 0.027 -> {(e['M_B'] + 19.253) / 0.027:+.2f} sigma")
json.dump(out, open(R + "qdmap.json", "w"), indent=1)

# pre-registered verdict (RESULTS.md section 4)
qa = out.get("Q_DMAP_ede_ages1")
arm = out.get("ages_arm_at_EDE_ladder_bestfit_sigma")
if qa is not None or arm is not None:
    succ = (qa is not None and qa >= 3) or (arm is not None and arm > 2)
    kill = qa is not None and qa < 2
    print("K4 verdict:", "SUCCESS (c): no single cause" if succ else ("KILL: EDE survives as (b) candidate" if kill else "PARTIAL"))
