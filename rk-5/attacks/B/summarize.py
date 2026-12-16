"""Collect best_*.json and compute ladder Q_DMAP = sqrt(min chi2(L1) - min chi2(L0)) per candidate (PREREG section 3)."""
import glob, json, re, sys
import numpy as np
R = "/home/user/space/rk-5/attacks/B/results/"
best = {}
for f in glob.glob(R + "best_*.json"):
    d = json.load(open(f)); tag = d["config"]["tag"]
    m = re.match(r"(C\d)_L(\d)_(\w+)", tag)
    print(f"{tag:22s} tot={d['tot']:.2f} H0={d['H0']:.2f} " + " ".join(f"{k}={d[k]:.3g}" for k in ("f1", "f2", "f3", "omega_b", "bao", "sn", "bbn") if k in d))
    if m and m.group(3) not in ("U2ages",):
        key = (m.group(1), int(m.group(2)))
        best[key] = min(best.get(key, np.inf), d["tot"])
for c in sorted({k[0] for k in best}):
    if (c, 0) in best and (c, 1) in best:
        dchi = best[(c, 1)] - best[(c, 0)]
        print(f"{c}: chi2_min L0={best[(c,0)]:.2f} L1={best[(c,1)]:.2f} dchi2={dchi:.2f} Q_DMAP(ladder)={np.sqrt(max(dchi,0)):.2f} sigma")
