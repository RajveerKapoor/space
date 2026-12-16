"""Summarise the C1 kill-test fits: lowest chi2 per data set over all starts, ladder Q_DMAP, per-dataset breakdown."""
import json, glob, os, sys
import numpy as np

D = "/home/user/space/rk-5/attacks/B/results_local/"
prefix = sys.argv[1] if len(sys.argv) > 1 else "c1"
KEYS = ["tot", "cmb", "cmb_planck_2018_lowl.TT", "cmb_act_dr6_cmbonly.PlanckActCut", "cmb_act_dr6_cmbonly", "cmb_spt",
        "bao", "sn", "bbn", "tau_prior", "cal_prior", "H0", "omega_b", "omega_cdm", "n_s", "logA", "tau", "f1", "f2",
        "lzc1", "lzc2", "M_B", "rdrag", "age_Gyr", "u2", "age"]
best = {}
rows = []
for f in sorted(glob.glob(D + f"{prefix}_L*_*.log")):
    tag = os.path.basename(f)[:-4]
    L = [json.loads(l) for l in open(f) if l.strip()]
    ok = [x for x in L if x.get("tot", 1e10) < 1e9]
    if not ok:
        continue
    b = min(ok, key=lambda x: x["tot"])
    lad = tag.split("_")[1]
    done = os.path.exists(D + f"best_{tag}.json")
    rows.append((tag, len(L), len(L) - len(ok), b["tot"], done))
    if lad not in best or b["tot"] < best[lad]["tot"]:
        best[lad] = dict(b, tag=tag)
for r in rows:
    print("%-12s nev %4d fails %3d best %.3f %s" % (r[0], r[1], r[2], r[3], "DONE" if r[4] else "running"))
if "L0" in best and "L1" in best:
    q2 = best["L1"]["tot"] - best["L0"]["tot"]
    print("\nQ_DMAP(ladder) = sqrt(%.3f - %.3f) = %.3f sigma  [L0 from %s, L1 from %s]" % (
        best["L1"]["tot"], best["L0"]["tot"], np.sqrt(max(q2, 0)), best["L0"]["tag"], best["L1"]["tag"]))
    for k in KEYS:
        if k in best["L0"]:
            print("  %-36s L0 %12.4f   L1 %12.4f   diff %9.4f" % (k, best["L0"][k], best["L1"][k],
                                                                  best["L1"][k] - best["L0"][k]))
